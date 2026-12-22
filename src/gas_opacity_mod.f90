module gas_opacity_mod
!---------------------------------------------------------------------------
! MoCHII: ionizing-band dust optics and the leaf state the packet opacity is
! built from.
!
! A packet's absorption coefficient per CODE LENGTH is evaluated at its own
! photon energy by ion_packet_opacity (ion_packet_mod):
!   kap = nH * [ x_HI sigma_HI(E) +
!                y_He (x_HeI sigma_HeI(E) + x_HeII sigma_HeII(E)) + metals ]
!         * distance2cm   (+ grey dust rhokap when par%ion_add_dust)
! with y_He = par%abund_He = n_He/n_H.  This module owns the two leaf-resident
! ingredients of that expression: the dust extinction table (read once, then
! evaluated at the exact energy through ion_dust_optics_at), and the grey grain
! extinction density rhokap, which follows the live ionization state.
! gas_opacity_fill refreshes them between transport passes; the grey s_ext
! rescale of the dust SED band does NOT apply here.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use define
  use octree_mod,    only : amr_grid, amr_opacity_sync
  use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_nleaf
  implicit none
  private

  public :: gas_opacity_setup, gas_opacity_fill, dust_reference_extinction
  public :: dust_optics_load, ion_dust_optics_at, dust_absorption_table

  !--- Ionizing-band dust optics relative to the reference extinction, at a
  !--- packet's exact energy E (ion_dust_optics_at):
  !---   s_abs(E) = (1 - albedo(E)) C_ext(E) / C_ext(lambda_ref),
  !---   s_sca(E) = albedo(E) C_ext(E) / C_ext(lambda_ref),
  !---   <cos>(E), the Henyey-Greenstein asymmetry,
  !--- each split into the model's non-PAH and PAH grains, which a leaf mixes
  !--- in its own proportion (physics_amr_mod::dust_leaf_opacity_mix).
  !--- The (lambda[um], albedo, <cos>, C_ext/H) optics come from one of two
  !--- sources: par%ion_dust_kext (a kext file: MoCafe table format, D03 and
  !--- astrodust layouts share these first four columns) when it is set, which
  !--- OVERRIDES the model; otherwise the SEDust grain model itself
  !--- (grain_model_mod), so extinction/absorption and the reemitted IR refer
  !--- to the same grains.  The leaf grey rhokap (reference extinction per
  !--- code length) times these ratios gives the band opacity.  With
  !--- par%ion_dust_scatter the scattering joins the extinction and
  !--- interactions are sampled; without it the scattered fraction passes
  !--- (absorption-only treatment: dropped from the dust budget, not
  !--- redistributed).
  !--- The sorted extinction table is retained (read once) and evaluated at
  !--- each photon's energy.
  real(kind=wp), allocatable :: dust_tab_lam(:), dust_tab_alb(:)
  real(kind=wp), allocatable :: dust_tab_gcos(:), dust_tab_cext(:)
  !--- the PAH grains' share of C_abs and of C_sca, and <cos> of the non-PAH
  !--- and of the PAH grains, on the same wavelengths (grain_pah_extinction).
  !--- The shares are interpolated linearly in lambda like the albedo, so the
  !--- two parts always add up to the curve above.  A kext file carries no PAH
  !--- curve: the shares are then 0 and both <cos> are the table's.
  real(kind=wp), allocatable :: dust_tab_fabs_pah(:), dust_tab_fsca_pah(:)
  real(kind=wp), allocatable :: dust_tab_g_np(:), dust_tab_g_pah(:)
  integer       :: dust_tab_n    = 0
  real(kind=wp) :: dust_tab_cref = 0.0_wp
  logical       :: dust_tab_from_model = .false.

  !--- how far par%cext_dust, when a run states one outright, may sit from the
  !--- table's own C_ext/H at par%lambda_ref before the run says so.  What this
  !--- has to catch is a value left over from OTHER grains, which is O(1) --
  !--- astrodust to MRN is 1.68x -- so 1% is loose by two orders and still
  !--- unmissable.  Tighter would cry wolf on a deliberately rounded
  !--- normalization: the 19 inputs on the WD01/D03 kext file pin 4.868e-22,
  !--- the quoted Milky Way C_ext(V) per H, where that file interpolated at
  !--- 0.55 um gives 4.8606e-22 -- 0.15% apart, and the rounded number is the
  !--- one they mean.
  real(kind=wp), parameter :: CEXT_DUST_TOL = 1.0e-2_wp

contains

  !=========================================================================
  subroutine gas_opacity_setup()
    use mpi
    implicit none
    if (par%ion_add_dust) call ion_dust_read()
    call gas_opacity_fill()
  end subroutine gas_opacity_setup

  !=========================================================================
  !=========================================================================
  !--- The extinction of the grains this run carries, at par%lambda_ref, and
  !--- the (lambda, albedo, <cos>, C_ext/H) table it is interpolated from.
  !---
  !--- This is what par%cext_dust IS.  Every leaf's grey opacity is built as
  !--- n_dust C_ext(lambda_ref) per code length (grid_mod_amr), so that number
  !--- is a PROPERTY OF THE NAMED GRAINS, not an independent choice: it is the
  !--- same C_ext/H the band ratios below are divided by.  It used to be typed
  !--- into the namelist beside par%dust_model, which gave one quantity two
  !--- sources -- and the wrong one is silent, because a stale value does not
  !--- fail, it just scales every leaf's dust optical depth.  So par%cext_dust
  !--- < 0, the default, means "the grains this run carries", and a value given
  !--- outright is still taken as given, with both numbers printed so that a
  !--- deliberate renormalization stays visible and an accidental one does not.
  !---
  !--- Called BEFORE the grid is built (main.f90), because grid_create_amr
  !--- multiplies par%cext_dust into every leaf's rhokap.  Loading the table
  !--- depends on nothing but par% and the files it names, so that order is
  !--- free; the band tabulation ion_dust_read does with the same table needs
  !--- the band, which needs the grid, and stays where it is.
  !---
  !--- A run with no dust in the band loads no optics and has no reference
  !--- extinction to speak of: par%cext_dust < 0 becomes 0 there, and the grey
  !--- rhokap it would otherwise scale is read by nothing (the dust heating,
  !--- the SED and the packet opacity are all under par%ion_add_dust).
  subroutine dust_reference_extinction()
    use grain_model_mod, only : dmodel
    use physics_amr_mod, only : dust_law_is_laursen, dust_pah_ref_share
    implicit none
    real(kind=wp) :: cref, given
    integer :: n
    logical, save :: done = .false.

    if (done) return
    done = .true.
    dust_law_is_laursen = trim(par%dust_density_law) == 'laursen09' .or. &
                          trim(par%dust_density_law) == 'laursen09_live'

    if (.not. par%ion_add_dust) then
       if (par%cext_dust < 0.0_wp) par%cext_dust = 0.0_wp
       return
    end if

    call dust_optics_load()
    n = dust_tab_n;  cref = dust_tab_cref

    !--- resolve par%cext_dust against the table just loaded.
    given = par%cext_dust
    if (given < 0.0_wp) par%cext_dust = cref

    if (mpar%p_rank == 0) then
       if (dust_tab_from_model) then
          write(*,'(3a,i0,a)') ' ION: dust optics = ', trim(par%dust_model), &
             ' (SEDust grain model, ', n, ' wavelengths)'
          write(*,'(a,es10.3,a,es10.3,a,f7.1,a)') &
             ' ION: model grid [um]           = [', dust_tab_lam(1), ', ', &
             dust_tab_lam(n), '] (to ', hc_eVum/dust_tab_lam(1), ' eV)'
          !--- the model name does not identify the optics: the curve above is
          !--- the size-integrated table the builder loaded, and which table it
          !--- was decides the extinction this run transports.
          write(*,'(2a)') ' ION: extinction table          = ', &
             trim(dmodel%kext_path)
          write(*,'(a,f8.5)') ' ION: PAH share of C_ext(ref)   = ', dust_pah_ref_share
       else
          write(*,'(2a)')       ' ION: dust kext table = ', trim(par%ion_dust_kext)
          if (dust_law_is_laursen) write(*,'(a)') ' ION: NOTE: a kext table '// &
             'carries no PAH curve; the opacity takes all its grains as non-PAH'// &
             ' (f_ion_pah enters the grain physics only)'
       end if
       write(*,'(a,es11.4)') ' ION: C_ext/H at lambda_ref     = ', cref
       if (given < 0.0_wp) then
          write(*,'(a)') ' ION: cext_dust                 = that value (par%cext_dust < 0)'
       else
          write(*,'(a,es11.4,a,f9.5,a)') &
             ' ION: cext_dust                 = ', given, ' as given (x', &
             given/max(cref, tiny(1.0_wp)), ' of the table)'
          if (abs(given/max(cref, tiny(1.0_wp)) - 1.0_wp) > CEXT_DUST_TOL) then
             write(*,'(a)') ' ION: WARNING: par%cext_dust is not this table''s '// &
                'C_ext/H at lambda_ref, so the'
             write(*,'(a)') ' ION:          grid dust optical depth is scaled by '// &
                'the ratio above.  Leave'
             write(*,'(a)') ' ION:          par%cext_dust negative to take the '// &
                'grains'' own value.'
          end if
       end if
    end if
  end subroutine dust_reference_extinction

  !=========================================================================
  !--- Load the (lambda, albedo, <cos>, C_ext/H) table and its PAH split, and
  !--- set the PAH share of C_ext(lambda_ref) (physics_amr_mod).  Once for each
  !--- run; dust_reference_extinction calls it with par%ion_add_dust, and
  !--- dust_temp_mod for the grains of the gas-grain physics.
  subroutine dust_optics_load()
    use grain_model_mod, only : grain_extinction_table, grain_pah_extinction
    use physics_amr_mod, only : dust_pah_ref_share
    implicit none
    real(kind=wp), allocatable :: lam(:), alb(:), cext(:), gcos(:)
    real(kind=wp), allocatable :: cabs_p(:), csca_p(:), gnum_p(:)
    character(len=512) :: line
    real(kind=wp) :: v(4), cref, lam_short, lam_long, ca, cs, csn
    integer :: unit, ios, n, i
    logical :: from_model

    if (dust_tab_n > 0) return

    !--- optics source: a kext file OVERRIDES the model (backward compatible);
    !--- an empty par%ion_dust_kext takes the (lambda, albedo, <cos>, C_ext/H)
    !--- from the SEDust grain model so extinction and emission share grains.
    from_model = (len_trim(par%ion_dust_kext) == 0)
    if (.not. from_model) then
       open(newunit=unit, file=trim(par%ion_dust_kext), status='old', iostat=ios)
       if (ios /= 0) then
          call abort_run('cannot open par%ion_dust_kext = '// &
             trim(par%ion_dust_kext))
       end if
       !--- count numeric rows, then read (lambda, albedo, -, C_ext)
       n = 0
       do
          read(unit,'(a)',iostat=ios) line
          if (ios /= 0) exit
          read(line,*,iostat=ios) v
          if (ios == 0 .and. v(1) > 0.0_wp) n = n + 1
       end do
       allocate(lam(n), alb(n), cext(n), gcos(n))
       rewind(unit)
       i = 0
       do
          read(unit,'(a)',iostat=ios) line
          if (ios /= 0) exit
          read(line,*,iostat=ios) v
          if (ios == 0 .and. v(1) > 0.0_wp) then
             i = i + 1
             lam(i) = v(1);  alb(i) = v(2);  gcos(i) = v(3);  cext(i) = v(4)
          end if
       end do
       close(unit)
    else
       call grain_extinction_table(lam, alb, gcos, cext, n)
    end if
    !--- sort ascending in lambda (the D03 file is NOT monotonic: it has an
    !--- out-of-order seam, so a simple reversal is not enough; the model grid
    !--- is already ascending, so this is a no-op there).
    call sort4(lam, alb, gcos, cext, n)

    !--- the model grid must span lambda_ref AND the whole transported band,
    !--- because the interpolators clamp at the grid edges: an unextended
    !--- astrodust or DL07 grid stops at the T-matrix Q table's 0.0912 um end
    !--- and would silently freeze the EUV optics at that value.  (Zubko never
    !--- does: its own DustEM optics already reach 0.001 um.)
    if (from_model) then
       lam_short = hc_eVum/par%eion_max
       if (par%add_fuv) then
          lam_long = hc_eVum/par%efuv_min
       else
          lam_long = hc_eVum/par%eion_min
       end if
       if (lam(1) > lam_short*1.0001_wp .or. lam(n) < lam_long*0.9999_wp .or. &
           par%lambda_ref < lam(1) .or. par%lambda_ref > lam(n)) then
          block
            character(len=128) :: grid_line, need_line
            write(grid_line,'(a,es10.3,a,es10.3,a)') '       model grid [um] = [', &
               lam(1), ', ', lam(n), ']'
            write(need_line,'(a,es10.3,a,es10.3,a,es10.3)') &
               '       band + ref need [um] = [', lam_short, ', ', lam_long, &
               '] and ', par%lambda_ref
            call abort_run('par%dust_model = '''//trim(par%dust_model)// &
               ''' does not cover the ionizing band;'//new_line('a')// &
               trim(grid_line)//new_line('a')//trim(need_line)//new_line('a')// &
               '       set par%ion_dust_kext to a table that covers it.')
          end block
       end if
    end if

    cref = interp_log(lam, cext, n, par%lambda_ref)
    !--- retain the sorted table: the bin arrays and the exact-energy
    !--- evaluator (ion_dust_optics_at) are both built on it, so they cannot
    !--- come from two different reads.
    dust_tab_n = n;  dust_tab_cref = cref;  dust_tab_from_model = from_model
    allocate(dust_tab_lam(n), dust_tab_alb(n), dust_tab_gcos(n), dust_tab_cext(n))
    allocate(dust_tab_fabs_pah(n), dust_tab_fsca_pah(n), dust_tab_g_np(n), &
             dust_tab_g_pah(n))
    dust_tab_lam  = lam(1:n);   dust_tab_alb  = alb(1:n)
    dust_tab_gcos = gcos(1:n);  dust_tab_cext = cext(1:n)
    dust_tab_fabs_pah = 0.0_wp;  dust_tab_fsca_pah = 0.0_wp
    dust_tab_g_np = gcos(1:n);   dust_tab_g_pah = gcos(1:n)
    dust_pah_ref_share = 0.0_wp

    !--- the PAH grains of the model, on the model grid (= this table's grid,
    !--- ascending, so the sort above left it in place).  The non-PAH grains
    !--- are the curve minus the PAHs.
    if (from_model) then
       call grain_pah_extinction(cabs_p, csca_p, gnum_p)
       if (size(cabs_p) /= n) call abort_run('grain_pah_extinction: the PAH '// &
          'curve is not on the extinction table''s wavelengths')
       do i = 1, n
          ca = (1.0_wp - alb(i))*cext(i)
          cs = alb(i)*cext(i)
          if (ca > 0.0_wp) dust_tab_fabs_pah(i) = min(max(cabs_p(i)/ca, 0.0_wp), 1.0_wp)
          if (cs > 0.0_wp) dust_tab_fsca_pah(i) = min(max(csca_p(i)/cs, 0.0_wp), 1.0_wp)
          if (csca_p(i) > 0.0_wp) &
             dust_tab_g_pah(i) = min(max(gnum_p(i)/csca_p(i), -1.0_wp), 1.0_wp)
          csn = cs - csca_p(i)
          if (csn > 0.0_wp) dust_tab_g_np(i) = &
             min(max((gcos(i)*cs - gnum_p(i))/csn, -1.0_wp), 1.0_wp)
       end do
       if (maxval(cabs_p + csca_p) > 0.0_wp) dust_pah_ref_share = min(max( &
          interp_log(lam, cabs_p + csca_p, n, par%lambda_ref)/cref, 0.0_wp), 1.0_wp)
       deallocate(cabs_p, csca_p, gnum_p)
    end if
    deallocate(lam, alb, cext, gcos)
  end subroutine dust_optics_load

  !=========================================================================
  !--- The absorption of the retained table, relative to the reference
  !--- extinction, on its own wavelengths: s_abs of the non-PAH (sabs(:,1))
  !--- and of the PAH (sabs(:,2)) grains.  dust_temp_mod integrates the
  !--- grain emission function on it.
  subroutine dust_absorption_table(lam, sabs)
    real(kind=wp), allocatable, intent(out) :: lam(:), sabs(:,:)
    real(kind=wp) :: st
    integer :: i
    call dust_optics_load()
    allocate(lam(dust_tab_n), sabs(dust_tab_n, 2))
    lam = dust_tab_lam
    do i = 1, dust_tab_n
       st = (1.0_wp - dust_tab_alb(i))*dust_tab_cext(i)/dust_tab_cref
       sabs(i, 1) = (1.0_wp - dust_tab_fabs_pah(i))*st
       sabs(i, 2) = dust_tab_fabs_pah(i)*st
    end do
  end subroutine dust_absorption_table

  !=========================================================================
  !--- Load the extinction table the band optics are evaluated from, and
  !--- report them at the two edges of the transported band.
  subroutine ion_dust_read()
    use ion_band_mod, only : ion_eedge
    implicit none
    logical, save :: done = .false.
    real(kind=wp) :: elo, ehi, sa_lo(2), ss_lo(2), g_lo(3), sa_hi(2), ss_hi(2), g_hi(3)

    if (done) return
    done = .true.
    call dust_reference_extinction()
    elo = ion_eedge(1);  ehi = ion_eedge(size(ion_eedge))
    call ion_dust_optics_at(elo, sa_lo, ss_lo, g_lo)
    call ion_dust_optics_at(ehi, sa_hi, ss_hi, g_hi)
    if (mpar%p_rank == 0) then
       write(*,'(a,2f8.3)')  ' ION: sabs at band edges        = ', &
          sum(sa_lo), sum(sa_hi)
       if (par%ion_dust_scatter) write(*,'(a,2f8.3,a,2f7.3)') &
          ' ION: ssca at band edges        = ', &
          sum(ss_lo), sum(ss_hi), ',  g = ', g_lo(1), g_hi(1)
    end if
  end subroutine ion_dust_read

  !--- Dust optics at a photon's exact energy E [eV] from the retained
  !--- extinction table: log-log in C_ext, linear in albedo, <cos> and the PAH
  !--- shares, over wavelength.  sabs / ssca = s_abs / s_sca of the non-PAH (1)
  !--- and PAH (2) grains relative to C_ext(lambda_ref); g = <cos> of all
  !--- grains, of the non-PAH and of the PAH.  Called for every packet
  !--- (ion_packet_mod) and for the infrared emission bands
  !--- (dust_emis_transport_mod).
  subroutine ion_dust_optics_at(E, sabs, ssca, g)
    real(kind=wp), intent(in)  :: E
    real(kind=wp), intent(out) :: sabs(2), ssca(2), g(3)
    real(kind=wp) :: lb, alb, cx, fa, fs
    lb  = hc_eVum/E
    alb = interp_lin(dust_tab_lam, dust_tab_alb, dust_tab_n, lb)
    cx  = interp_log(dust_tab_lam, dust_tab_cext, dust_tab_n, lb)/dust_tab_cref
    fa  = interp_lin(dust_tab_lam, dust_tab_fabs_pah, dust_tab_n, lb)
    fs  = interp_lin(dust_tab_lam, dust_tab_fsca_pah, dust_tab_n, lb)
    sabs = [(1.0_wp - fa), fa]*(1.0_wp - alb)*cx
    ssca = [(1.0_wp - fs), fs]*alb*cx
    g(1) = interp_lin(dust_tab_lam, dust_tab_gcos, dust_tab_n, lb)
    g(2) = interp_lin(dust_tab_lam, dust_tab_g_np, dust_tab_n, lb)
    g(3) = interp_lin(dust_tab_lam, dust_tab_g_pah, dust_tab_n, lb)
  end subroutine ion_dust_optics_at

  subroutine sort4(x, y1, y2, y3, n)
    implicit none
    integer,       intent(in)    :: n
    real(kind=wp), intent(inout) :: x(n), y1(n), y2(n), y3(n)
    real(kind=wp) :: tx, t1, t2, t3
    integer :: i, j
    do i = 2, n                       ! insertion sort (n ~ 1e3, setup only)
       tx = x(i);  t1 = y1(i);  t2 = y2(i);  t3 = y3(i)
       j = i - 1
       do while (j >= 1)
          if (x(j) <= tx) exit
          x(j+1) = x(j);  y1(j+1) = y1(j);  y2(j+1) = y2(j);  y3(j+1) = y3(j)
          j = j - 1
       end do
       x(j+1) = tx;  y1(j+1) = t1;  y2(j+1) = t2;  y3(j+1) = t3
    end do
  end subroutine sort4

  real(kind=wp) function interp_log(x, y, n, x0) result(y0)
    integer,       intent(in) :: n
    real(kind=wp), intent(in) :: x(n), y(n), x0
    integer :: i
    real(kind=wp) :: w
    if (x0 <= x(1)) then
       y0 = y(1);  return
    else if (x0 >= x(n)) then
       y0 = y(n);  return
    end if
    do i = 1, n-1
       if (x0 < x(i+1)) exit
    end do
    w = log(x0/x(i))/log(x(i+1)/x(i))
    y0 = exp(log(max(y(i),tinest))*(1.0_wp-w) + log(max(y(i+1),tinest))*w)
  end function interp_log

  real(kind=wp) function interp_lin(x, y, n, x0) result(y0)
    integer,       intent(in) :: n
    real(kind=wp), intent(in) :: x(n), y(n), x0
    integer :: i
    real(kind=wp) :: w
    if (x0 <= x(1)) then
       y0 = y(1);  return
    else if (x0 >= x(n)) then
       y0 = y(n);  return
    end if
    do i = 1, n-1
       if (x0 < x(i+1)) exit
    end do
    w = (x0 - x(i))/(x(i+1) - x(i))
    y0 = y(i)*(1.0_wp-w) + y(i+1)*w
  end function interp_lin

  !=========================================================================
  ! (Re)build the leaf-resident ingredients of the packet opacity from the
  ! current gas state: the metal stage fractions and, for a live dust model,
  ! the grey grain extinction density.  Called at setup and after every
  ! equilibrium update (opacity feedback: the stellar tally must be recomputed
  ! each iteration).
  !=========================================================================
  subroutine gas_opacity_fill()
    use mpi
    use physics_amr_mod, only : dust_survival, dust_opac_norm
    use species_mod,     only : n_elements, species_stage_cache_refresh
    implicit none
    integer  :: il, ierr

    if (par%use_metals .and. n_elements > 0) call species_stage_cache_refresh()
    call amr_opacity_sync()
    if (mpar%h_rank == 0) then
       !--- dust density tied to the COMPUTED ionization state, refreshed
       !--- every iteration: f_ion_dust of the dust survives in ionized gas
       !--- and f_ion_pah of its PAHs (physics_amr_mod::dust_survival;
       !--- default 0 = PAHs destroyed in ionized gas).  dust_opac_norm is
       !--- the scale solved once from par%taumax/par%tauhomo at grid setup
       !--- (1 without a target); reapplying it here is what makes the
       !--- target the optical depth of the INITIAL state rather than a
       !--- value discarded at the first refill.  It is never re-solved, so
       !--- the realized tau then follows the grain survival factor freely.
       if (dust_opacity_used() .and. &
           trim(par%dust_density_law) == 'laursen09_live') then
          do il = 1, gas_nleaf
             amr_grid%rhokap(il) = (par%Z_global/max(par%Z_ref,1.0e-30_wp)) &
                * gas_nH(il)*dust_survival(gas_xHI(il), gas_xHII(il)) &
                * par%cext_dust * par%relative_DGR * par%distance2cm &
                * dust_opac_norm
          end do
       end if
    end if
    call amr_opacity_sync()
  end subroutine gas_opacity_fill

end module gas_opacity_mod
