module grain_photoelectric_mod
!---------------------------------------------------------------------------
! MoCHII: grain charge distribution, photoelectric heating of the gas and
! cooling of the gas by charged-particle accretion onto grains, after
! Weingartner & Draine (2001, ApJS 134, 263; WD01), for the grains of the run
! (grain_size_bins_mod) in the radiation field the transport has in
! each leaf.
!
! Physics (WD01 equation numbers):
!   thresholds   IP_V(Z) eq. 2; EA(Z) eq. 4 (carbonaceous), eq. 5 (silicate,
!                E_bg = 5 eV); E_min(Z<0) eq. 7; h nu_pet eq. 6;
!                h nu_pdt eq. 18;
!   yield        Y = y_2 min(y_0 y_1, 1), eqs. 8-17: Theta eq. 9, parabolic
!                photoelectron distribution eq. 10, y_2 eq. 11, y_1 eq. 13
!                (l_e = 10 A), y_0 eq. 16 (carbonaceous) / eq. 17 (silicate);
!   photodetachment  sigma_pdt eq. 19 with Delta E = 3 eV, f_pdt = 0.5, the
!                constant evaluated from eq. 19 (1.2197e-17 cm^2; eq. 20
!                prints it rounded to 1.2e-17), electron energy
!                h nu - h nu_pdt + E_min;
!   charge range Z_max eq. 22 (h nu_max = top of the transported band),
!                Z_min eqs. 23-24;
!   charging     f(Z+1)/f(Z) = [J_pe(Z) + J_ion(Z)]/J_e(Z+1), eq. 21;
!                J_pe eq. 25; accretion J_i eq. 26 with the Draine & Sutin
!                (1987, ApJ 320, 803; DS87) reduced rates J~ (their eqs.
!                3.3-3.5, theta_nu by eq. 2.4a);
!   sticking     s_e eqs. 28-30 (N_C = 468 (a/10 A)^3 for both materials),
!                s_i = 1 (sec. 3.2);
!   heating      Gamma_pe = Sum_Z f(Z) [Gamma'_pe,v(Z) + Gamma'_pd(Z)],
!                eqs. 38-40, with the photoelectron energy at infinity
!                averaged over eq. 10 between 0 (or E_min) and E_high;
!   cooling      Lambda_gr eq. 42: kT Lambda~ (DS87 eqs. 3.8-3.10) for each
!                colliding species, plus f(Z_min) J_e(Z_min) EA(Z_min).
!
! Colliders: electrons; H+, He+ (charge 1, 4 m_H), He2+ (charge 2), and the
! metal ions, as one species of charge 1 and mass 12 m_H (C+, which WD01 and
! Draine's charging code take for the metal ions), with the density that
! closes charge neutrality, n_e - n(H+) - n(He+) - 2 n(He2+), when positive.
!
! Two readings of WD01 that the paper leaves open, stated here:
!   (a) eq. 42's second term returns EA(Z_min) when a grain at Z_min captures
!       an electron and the state Z_min - 1 autoionizes.  With s_e(Z_min) = 0
!       (eq. 29) that capture never happens in eq. 21, so the term would
!       vanish; it is evaluated with the sticking of the neutral grain,
!       s_e(Z=0) (eq. 28), as the only reading in which the term exists, and
!       the energy the arriving electrons carry in is counted with it.
!   (b) an ion that reaches a grain is neutralized and returns to the gas as
!       an atom accommodated to the grain, carrying 2 k T_d per atom
!       (Hollenbach & McKee 1979, sec. IIIe: charged particles accommodate
!       with alpha of order unity).  eq. 42 counts the energy the ions bring
!       in; the 2 k T_d they take back is subtracted from Lambda_gr here.
!       T_d is the leaf's equilibrium mixture temperature (dust_temp_mod).
!
! Radiation field: the band tally jt_ion_sum of the leaf, the bin-integrated
! 4 pi J_nu of every transported packet over [efuv_min, eion_max] (stellar,
! diffuse and dust-scattered), taken constant in nu inside a band bin; the
! energy grid of grain_size_bins_mod resolves the yield inside the
! bins.  Photons below par%efuv_min are not transported, so their
! photodetachment of negative grains and the photoemission of large
! carbonaceous grains between W = 4.4 eV and efuv_min are not counted;
! tests/grain_photoelectric measures that cut on the WD01 ISRF.
!
! Cost: the photoemission rates of a leaf depend on the field only, so they
! are computed once for each leaf and charge and kept while the thermal
! bisection varies T, n_e and the ions (photo_cache).  For grains whose charge
! window spans many states the rates are evaluated every CHARGE_STRIDE
! charges, with CHARGE_STRIDE e^2/a <= DE_STRIDE = 0.05 eV, and interpolated
! linearly between (they vary on the scale of an eV of threshold shift).
!
! Default on with dust (par%grain_pe; setup.f90): photoelectric emission and
! electron capture by grains are physically present wherever grains meet a
! radiation field and a plasma; WD01 find the photoelectric heating
! comparable to the photoionization heating in H II regions when
! G/n_H >~ 5 cm^3 (their sec. 7.1).
!---------------------------------------------------------------------------
  use define
  use grain_size_bins_mod, only : grain_bin_type, CARBONACEOUS, SILICATE, &
                                          gbin, n_gbin, egrid, n_egrid
  use rank_sum_mod, only : sum_to_all_ranks
  implicit none
  private

  public :: grain_photoelectric_setup, grain_field_load, grain_charge_terms
  public :: grain_bin_terms, grain_collider_type, grain_photoelectric_leaf
  public :: grain_bin_charge_range, grain_field_forget

  !--- one colliding species: density [cm^-3], charge [e], mass [g]
  type :: grain_collider_type
     real(kind=wp) :: n = 0.0_wp, q = 1.0_wp, m = 0.0_wp
  end type grain_collider_type

  real(kind=wp), parameter :: E2_EV_ANG = 14.39964548_wp      ! e^2 [eV Angstrom]
  real(kind=wp), parameter :: E_ESU = 4.80320471e-10_wp       ! e [esu]
  real(kind=wp), parameter :: AMU = 1.66053907e-24_wp         ! [g]
  real(kind=wp), parameter :: M_PROTON = 1.67262192e-24_wp    ! [g]
  real(kind=wp), parameter :: W_CARB = 4.4_wp, W_SIL = 8.0_wp, EBG_SIL = 5.0_wp
  real(kind=wp), parameter :: L_ESCAPE_ANG = 10.0_wp
  real(kind=wp), parameter :: DE_PDT = 3.0_wp, F_PDT = 0.5_wp
  real(kind=wp), parameter :: DE_STRIDE = 0.05_wp
  !--- f(Z)/f(mode) is followed out from the mode until it falls below this
  real(kind=wp), parameter :: F_FLOOR = 2.061153622438558e-9_wp   ! exp(-20)
  !--- charges with a tabulated band response: (Z+1) e^2/a from -PHI_TABLE up
  !--- to h nu_max.  Below it (more negative than any plasma at te_max makes a
  !--- grain) the rates are summed over the energy grid as they are needed.
  real(kind=wp), parameter :: PHI_TABLE = 12.0_wp                 ! [eV]
  real(kind=wp) :: sigma_pdt0 = 0.0_wp   ! eq. 19 constant [cm^2]
  real(kind=wp) :: e_top = 0.0_wp        ! h nu_max [eV]

  !--- per bin: charge limits, stride, and the photo rates of the loaded field
  type :: photo_cache_type
     integer :: zmin = 0, zmax = 0, stride = 1, nnode = 0
     integer :: zmode_last = 0      ! the last mode found: the search starts there
     integer :: node_first = 0, node_last = -1   ! nodes in the response table
     integer :: row = 0                          ! table column of node_first, less 1
     integer(kind=int64), allocatable :: stamp(:)
     real(kind=wp), allocatable :: jpe(:), gpe(:)
  end type photo_cache_type
  type(photo_cache_type), allocatable :: cache(:)
  real(kind=wp), allocatable :: nphot_loaded(:)

  !--- Response of the photo rates to the band field.  J_pe and the heating of
  !--- a grain at a charge are linear in the field, so for a field given by its
  !--- band integrals fband(b) [erg cm^-2 s^-1]
  !---    J_pe = sum_b response(b,1,node) fband(b),   heating likewise with 2.
  !--- One table for the threads of a process.
  real(kind=wp), allocatable :: response(:,:,:)                     ! (band, 2, node)
  real(kind=wp), allocatable :: fband_loaded(:)
  logical :: band_field = .false.              ! the loaded field is fband_loaded

  !--- what the bins need to know of the plasma: the fluxes n v [cm^-2 s^-1] of
  !--- the electrons and of the ions, summed over the ions of equal charge
  integer, parameter :: MAX_CHARGES = 4        ! different ion charges
  type :: plasma_type
     real(kind=wp) :: kT = 0.0_wp, kTd = 0.0_wp          ! [erg]
     real(kind=wp) :: flux_e = 0.0_wp
     integer       :: n_charges = 0
     real(kind=wp) :: q(MAX_CHARGES) = 0.0_wp, flux(MAX_CHARGES) = 0.0_wp
  end type plasma_type

  integer(kind=int64) :: field_stamp = 0       ! one more for each leaf solved
  integer :: leaf_loaded = -1
  logical :: ready = .false.
  !--- Each thread keeps the field and the photo rates of the leaf it solves.
  !--- grain_photoelectric_setup and grain_field_forget run outside parallel
  !--- regions and cannot reach the copies of the other threads: they advance
  !--- the shared counts below, and a thread whose copy carries an older count
  !--- builds its cache (setup) or loads its field (field) again.
  integer :: setup_count = 0, field_count = 0
  integer :: cache_setup = -1, leaf_field = -1
  !$omp threadprivate(cache, nphot_loaded, field_stamp, leaf_loaded, cache_setup, leaf_field, &
  !$omp&              fband_loaded, band_field)

contains

  !=========================================================================
  ! Charge limits and caches for the bins of grain_size_bins_mod.
  !=========================================================================
  subroutine grain_photoelectric_setup()
    sigma_pdt0 = twopi*E_ESU**2*h_planck_cgs*F_PDT &
                 /(3.0_wp*me_cgs*clight_cgs*DE_PDT*ev2erg)
    e_top = egrid(n_egrid)
    setup_count = setup_count + 1
    call grain_cache_build()
    call response_table_setup()
    ready = .true.
  end subroutine grain_photoelectric_setup

  !=========================================================================
  ! The response table: photo_cross_sections at every tabulated charge, summed
  ! over the energies of each band with the photon rates of a unit band field
  ! (photon_rates_from_band).
  !=========================================================================
  subroutine response_table_setup()
    use ion_band_mod,        only : ion_eedge, nnu_band
    use grain_size_bins_mod, only : photon_rates_from_band, egrid_band, egrid_de
    real(kind=wp) :: photons(n_egrid), sj(n_egrid), sg(n_egrid), unit_field(nnu_band)
    integer, allocatable :: bin_of_row(:), charge_of_row(:)
    integer :: ib, j, k, row, nrow, k0

    if (allocated(response)) deallocate(response)
    !--- on an energy grid other than that of the transport bands (a field
    !--- given to grain_field_load) the rates are summed over the grid
    if (.not. grid_of_bands()) return
    if (n_gbin == 0) return

    nrow = cache(n_gbin)%row + cache(n_gbin)%node_last - cache(n_gbin)%node_first + 1
    allocate(response(nnu_band,2,nrow), bin_of_row(nrow), charge_of_row(nrow))
    response = 0.0_wp
    do ib = 1, n_gbin
       do j = cache(ib)%node_first, cache(ib)%node_last
          row = cache(ib)%row + j - cache(ib)%node_first + 1
          bin_of_row(row)    = ib
          charge_of_row(row) = cache(ib)%zmin + j*cache(ib)%stride
       end do
    end do

    unit_field = 1.0_wp
    call photon_rates_from_band(unit_field, ion_eedge(1:nnu_band+1), photons)
    !$omp parallel do schedule(dynamic, 64) private(row, k, k0, sj, sg)
    do row = mpar%p_rank + 1, nrow, mpar%nproc
       call photo_cross_sections(gbin(bin_of_row(row)), charge_of_row(row), sj, sg, k0)
       do k = k0, n_egrid
          response(egrid_band(k),1,row) = response(egrid_band(k),1,row) + photons(k)*sj(k)
          response(egrid_band(k),2,row) = response(egrid_band(k),2,row) + photons(k)*sg(k)
       end do
    end do
    !$omp end parallel do
    call sum_to_all_ranks(response)
    if (mpar%p_rank == 0) write(*,'(a,i0,a,f8.1,a)') ' GRAIN PE: response table of ', nrow, &
         ' charge states,', 16.0_wp*nnu_band*nrow/1.0e6_wp, ' MB in each process'

  contains

    !--- each energy interval lies inside its transport band, and together
    !--- they fill the bands
    logical function grid_of_bands() result(same)
      real(kind=wp) :: tol
      same = .false.
      if (.not. allocated(ion_eedge)) return
      if (maxval(egrid_band) /= nnu_band) return
      tol = 1.0e-9_wp*ion_eedge(nnu_band+1)
      if (any(egrid - 0.5_wp*egrid_de < ion_eedge(egrid_band)   - tol)) return
      if (any(egrid + 0.5_wp*egrid_de > ion_eedge(egrid_band+1) + tol)) return
      same = abs(sum(egrid_de) - (ion_eedge(nnu_band+1) - ion_eedge(1))) <= tol
    end function grid_of_bands
  end subroutine response_table_setup

  !=========================================================================
  ! The cache of the calling thread for the present bins.
  !=========================================================================
  subroutine grain_cache_build()
    use ion_band_mod, only : nnu_band
    integer :: ib, zmin, zmax, s, nrow
    real(kind=wp) :: e2a

    if (allocated(cache)) deallocate(cache)
    allocate(cache(n_gbin))
    nrow = 0
    do ib = 1, n_gbin
       call grain_bin_charge_range(gbin(ib), zmin, zmax)
       e2a = E2_EV_ANG/gbin(ib)%a_ang
       s = max(1, int(DE_STRIDE/e2a))
       cache(ib)%zmin = zmin;  cache(ib)%zmax = zmax;  cache(ib)%stride = s
       cache(ib)%nnode = (zmax - zmin)/s + 2
       allocate(cache(ib)%stamp(0:cache(ib)%nnode), cache(ib)%jpe(0:cache(ib)%nnode), &
                cache(ib)%gpe(0:cache(ib)%nnode))
       cache(ib)%stamp = -1
       cache(ib)%node_first = max(0, int((-PHI_TABLE*gbin(ib)%a_ang/E2_EV_ANG &
                                          - 1.0_wp - real(zmin, wp))/real(s, wp)))
       cache(ib)%node_last  = cache(ib)%nnode
       cache(ib)%row        = nrow
       nrow = nrow + cache(ib)%node_last - cache(ib)%node_first + 1
    end do
    if (allocated(fband_loaded)) deallocate(fband_loaded)
    allocate(fband_loaded(nnu_band))
    fband_loaded = 0.0_wp
    band_field = .false.
    if (allocated(nphot_loaded)) deallocate(nphot_loaded)
    allocate(nphot_loaded(n_egrid))
    nphot_loaded = 0.0_wp
    field_stamp = 0
    leaf_loaded = -1
    cache_setup = setup_count
  end subroutine grain_cache_build

  !--- int[x] of WD01: the greatest integer less than x
  pure integer function int_below(x) result(n)
    real(kind=wp), intent(in) :: x
    n = ceiling(x) - 1
  end function int_below

  !=========================================================================
  ! Z_min (eqs. 23-24) and Z_max (eq. 22, h nu_max = top of the energy grid)
  !=========================================================================
  subroutine grain_bin_charge_range(b, zmin, zmax)
    type(grain_bin_type), intent(in) :: b
    integer, intent(out) :: zmin, zmax
    real(kind=wp) :: a, uait, w
    a = b%a_ang
    if (b%material == CARBONACEOUS) then
       uait = -(3.9_wp + 0.12_wp*a + 2.0_wp/a)
       w = W_CARB
    else
       uait = -(2.5_wp + 0.07_wp*a + 8.0_wp/a)
       w = W_SIL
    end if
    zmin = int_below(uait/E2_EV_ANG*a) + 1
    zmax = int_below(((egrid(n_egrid) - w)/E2_EV_ANG*a + 0.5_wp - 0.3_wp/a) &
                     /(1.0_wp + 0.3_wp/a))
    zmax = max(zmax, 0)
  end subroutine grain_bin_charge_range

  !=========================================================================
  ! Load a radiation field: photon rates on the energy grid [cm^-2 s^-1].
  ! Every cached photoemission rate is invalidated.
  !=========================================================================
  subroutine grain_field_load(nphot)
    real(kind=wp), intent(in) :: nphot(:)
    if (cache_setup /= setup_count) call grain_cache_build()
    nphot_loaded = nphot
    band_field = .false.
    field_stamp = field_stamp + 1
    leaf_loaded = -1
  end subroutine grain_field_load

  !--- the band tally changes between iterations and leaves are renumbered by
  !--- re-refinement: the next leaf loads its field afresh
  subroutine grain_field_forget()
    field_count = field_count + 1
  end subroutine grain_field_forget

  !=========================================================================
  ! The field of leaf il from the band tally, loaded once for each leaf
  ! (photon_rates_from_band); then the heating and cooling at the state.
  ! Returns [erg cm^-3 s^-1]: gamma = photoelectric + photodetachment heating,
  ! lambda = accretion cooling net of the energy the neutralized ions return.
  !=========================================================================
  subroutine grain_photoelectric_leaf(il, T, Td, nH, ne, nHII, nHeII, nHeIII, &
                                      gamma, lambda)
    use jtally_mod,   only : jt_ion_sum
    use ion_band_mod, only : ion_eedge, nnu_band
    use cellinfo_mod, only : leaf_volume
    use grain_size_bins_mod, only : photon_rates_from_band, grain_leaf_scale
    integer,       intent(in)  :: il
    real(kind=wp), intent(in)  :: T, Td, nH, ne, nHII, nHeII, nHeIII
    real(kind=wp), intent(out) :: gamma, lambda
    real(kind=wp) :: s_other, s_pah, fac, nphot(n_egrid), fband(nnu_band)
    type(grain_collider_type) :: ions(4)

    gamma = 0.0_wp;  lambda = 0.0_wp
    call grain_leaf_scale(il, nH, s_other, s_pah)
    if (s_other <= 0.0_wp .and. s_pah <= 0.0_wp) return
    if (il /= leaf_loaded .or. leaf_field /= field_count .or. &
        cache_setup /= setup_count) then
       fac = 1.0_wp/(leaf_volume(il)*par%distance2cm**2)
       fband = jt_ion_sum(1:nnu_band, il)*fac
       call photon_rates_from_band(fband, ion_eedge(1:nnu_band+1), nphot)
       call grain_field_load(nphot)
       if (allocated(response)) then
          fband_loaded = fband
          band_field = .true.
       end if
       leaf_loaded = il
       leaf_field = field_count
    end if
    ions(1) = grain_collider_type(nHII, 1.0_wp, M_PROTON)
    ions(2) = grain_collider_type(nHeII, 1.0_wp, 4.002602_wp*AMU)
    ions(3) = grain_collider_type(nHeIII, 2.0_wp, 4.002602_wp*AMU)
    ions(4) = grain_collider_type(max(ne - nHII - nHeII - 2.0_wp*nHeIII, 0.0_wp), &
                                  1.0_wp, 12.0_wp*AMU)
    call grain_charge_terms(T, Td, ne, ions, nH*s_other, nH*s_pah, gamma, lambda)
  end subroutine grain_photoelectric_leaf

  !=========================================================================
  ! Sum over the bins of the loaded field: [erg cm^-3 s^-1] with dens_other
  ! (dens_pah) the H density times the abundance scale of the non-PAH (PAH)
  ! bins.
  !=========================================================================
  subroutine grain_charge_terms(T, Td, ne, ions, dens_other, dens_pah, gamma, lambda)
    real(kind=wp), intent(in) :: T, Td, ne, dens_other, dens_pah
    type(grain_collider_type), intent(in) :: ions(:)
    real(kind=wp), intent(out) :: gamma, lambda
    real(kind=wp) :: g1, l1, d
    type(plasma_type) :: plasma
    integer :: ib
    gamma = 0.0_wp;  lambda = 0.0_wp
    plasma = plasma_state(T, Td, ne, ions)
    do ib = 1, n_gbin
       d = (1.0_wp - gbin(ib)%pah_share)*dens_other + gbin(ib)%pah_share*dens_pah
       if (d <= 0.0_wp) cycle
       call bin_charge_balance(ib, plasma, g1, l1)
       gamma  = gamma  + d*gbin(ib)%n_per_H*g1
       lambda = lambda + d*gbin(ib)%n_per_H*l1
    end do
  end subroutine grain_charge_terms

  !=========================================================================
  ! One grain of bin ib at (T, n_e, ions) in the loaded field: the charge
  ! distribution, then the heating g1 and cooling l1 per grain [erg s^-1].
  ! Optional: zmean = <Z>, f_neutral = f(Z=0).
  !=========================================================================
  subroutine grain_bin_terms(ib, T, Td, ne, ions, g1, l1, zmean, f_neutral)
    integer,       intent(in)  :: ib
    real(kind=wp), intent(in)  :: T, Td, ne
    type(grain_collider_type), intent(in) :: ions(:)
    real(kind=wp), intent(out) :: g1, l1
    real(kind=wp), intent(out), optional :: zmean, f_neutral
    call bin_charge_balance(ib, plasma_state(T, Td, ne, ions), g1, l1, zmean, f_neutral)
  end subroutine grain_bin_terms

  !--- mean speeds sqrt(8 k T/(pi m)); ions of equal charge act on a grain
  !--- through the sum of their n v alone
  function plasma_state(T, Td, ne, ions) result(p)
    real(kind=wp), intent(in) :: T, Td, ne
    type(grain_collider_type), intent(in) :: ions(:)
    type(plasma_type) :: p
    integer :: i, k

    p%kT     = kboltz_cgs*T
    p%kTd    = kboltz_cgs*Td
    p%flux_e = ne*sqrt(8.0_wp*p%kT/(pi*me_cgs))
    do i = 1, size(ions)
       if (ions(i)%n <= 0.0_wp) cycle
       do k = 1, p%n_charges
          if (p%q(k) == ions(i)%q) exit
       end do
       if (k > p%n_charges) then
          if (k > MAX_CHARGES) error stop 'grain charging: more ion charges than MAX_CHARGES'
          p%n_charges = k
          p%q(k)      = ions(i)%q
       end if
       p%flux(k) = p%flux(k) + ions(i)%n*sqrt(8.0_wp*p%kT/(pi*ions(i)%m))
    end do
  end function plasma_state

  !=========================================================================
  ! The charge distribution of a grain of bin ib and its heating and cooling.
  !=========================================================================
  subroutine bin_charge_balance(ib, p, g1, l1, zmean, f_neutral)
    integer,           intent(in)  :: ib
    type(plasma_type), intent(in)  :: p
    real(kind=wp),     intent(out) :: g1, l1
    real(kind=wp),     intent(out), optional :: zmean, f_neutral

    !--- one charge state: rates out of it upward and downward [s^-1],
    !--- photoelectric heating and collisional cooling [erg s^-1]
    type :: state_type
       real(kind=wp) :: up, down, heat, cool
    end type state_type
    type(state_type) :: mode, here, next
    real(kind=wp) :: area, tau_e, se0, sep, ncarb
    real(kind=wp) :: tau_q(MAX_CHARGES), inv_q(MAX_CHARGES)
    real(kind=wp) :: f, fsum, gsum, lsum, zsum, up, down, fzero, kap
    integer :: zmin, zmax, lo, hi, mid, zmode, z, step, s

    associate (c => cache(ib))
    zmin  = c%zmin
    zmax  = c%zmax
    area  = pi*gbin(ib)%a_cm**2
    tau_e = gbin(ib)%a_cm*p%kT/E_ESU**2
    do s = 1, p%n_charges
       inv_q(s) = 1.0_wp/p%q(s)
       tau_q(s) = tau_e*inv_q(s)**2
    end do
    ncarb = 468.0_wp*(gbin(ib)%a_ang/10.0_wp)**3
    sep   = 0.5_wp*(1.0_wp - exp(-gbin(ib)%a_ang/L_ESCAPE_ANG))
    se0   = sep/(1.0_wp + exp(min(20.0_wp - ncarb, 700.0_wp)))

    !--- mode: the largest Z with f(Z) > f(Z-1), i.e. up(Z-1) > down(Z);
    !--- up(Z) falls and down(Z) rises with Z, so the test is monotone.  The
    !--- bracket is found by doubling steps from the last mode of this bin
    !--- (the search for T moves it little), then bisected.
    z = min(max(c%zmode_last, zmin), zmax)
    if (rising(z)) then
       lo = z;  s = 1
       do
          hi = min(lo + s, zmax)
          if (hi == lo) exit
          if (.not. rising(hi)) then
             hi = hi - 1;  exit
          end if
          lo = hi;  s = 2*s
       end do
    else
       hi = z - 1;  s = 1
       do
          lo = max(hi - s, zmin)
          if (lo == zmin) exit
          if (rising(lo)) exit
          hi = lo - 1;  s = 2*s
       end do
    end if
    do while (hi > lo)
       mid = (lo + hi + 1)/2
       if (rising(mid)) then
          lo = mid
       else
          hi = mid - 1
       end if
    end do
    zmode = lo
    c%zmode_last = zmode

    !--- f by eq. 21 outward from the mode.  Where the distribution spans many
    !--- charges (large grains) it is sampled every `step` charges, each
    !--- sample standing for `step` states and f advanced by r^step with r the
    !--- ratio at the middle of the step; step is at most the photo-rate
    !--- stride and at most half the width sigma = kappa^(-1/2),
    !--- kappa = -d ln r/dZ at the mode, so the error is O((step/sigma)^2).
    step = 1
    if (c%stride > 1 .and. zmode - c%stride > zmin .and. zmode + c%stride < zmax) then
       kap = (log_ratio(zmode - c%stride) - log_ratio(zmode + c%stride)) &
             /real(2*c%stride, wp)
       if (kap > 0.0_wp) step = max(1, min(c%stride, int(0.5_wp/sqrt(kap))))
    end if
    fsum = 0.0_wp;  gsum = 0.0_wp;  lsum = 0.0_wp;  zsum = 0.0_wp;  fzero = 0.0_wp
    call evaluate(zmode, mode)
    call accumulate(zmode, mode, real(step, wp))

    f = 1.0_wp
    z = zmode
    here = mode
    do while (z < zmax)
       s = min(step, zmax - z)
       if (s == 1) then
          if (here%up <= 0.0_wp) exit
          call evaluate(z + 1, next)
          f = f*(here%up/next%down)
          if (f < F_FLOOR) exit
       else
          up   = rate_up(z + (s-1)/2)
          down = rate_down(z + (s-1)/2 + 1)
          if (up <= 0.0_wp) exit
          f = f*(up/down)**s
          if (f < F_FLOOR) exit
          call evaluate(z + s, next)
       end if
       z = z + s
       here = next
       call accumulate(z, here, f*real(s, wp))
    end do

    f = 1.0_wp
    z = zmode
    here = mode
    do while (z > zmin)
       s = min(step, z - zmin)
       if (s == 1) then
          if (here%down <= 0.0_wp) exit
          call evaluate(z - 1, next)
          f = f*(here%down/next%up)
          if (f < F_FLOOR) exit
       else
          down = rate_down(z - (s+1)/2 + 1)
          up   = rate_up(z - (s+1)/2)
          if (down <= 0.0_wp) exit
          f = f*(down/up)**s
          if (f < F_FLOOR) exit
          call evaluate(z - s, next)
       end if
       z = z - s
       here = next
       call accumulate(z, here, f*real(s, wp))
    end do
    g1 = gsum/fsum
    l1 = lsum/fsum
    if (present(zmean)) zmean = zsum/fsum
    if (present(f_neutral)) f_neutral = fzero/fsum
    end associate

  contains

    !--- rates, heating and cooling of a grain at charge zz.  The cooling is
    !--- the kinetic energy brought in by the electrons and ions that stick,
    !--- less (b) the 2 k T_d with which the neutralized ions return as atoms,
    !--- plus (a) eq. 42's second term at Z_min.
    subroutine evaluate(zz, state)
      integer,          intent(in)  :: zz
      type(state_type), intent(out) :: state
      real(kind=wp) :: jpe, j_e, l_e, j_q, l_q, ion_rate, ion_energy, stick
      integer :: k

      call photo_rates(ib, zz, jpe, state%heat)
      ion_rate   = 0.0_wp
      ion_energy = 0.0_wp
      do k = 1, p%n_charges
         call reduced_rate_cooling(tau_q(k), real(zz, wp)*inv_q(k), j_q, l_q)
         ion_rate   = ion_rate   + p%flux(k)*j_q
         ion_energy = ion_energy + p%flux(k)*l_q
      end do
      call reduced_rate_cooling(tau_e, -real(zz, wp), j_e, l_e)

      stick      = electron_sticking(zz)
      state%up   = jpe + ion_rate*area
      state%down = p%flux_e*stick*area*j_e
      state%cool = area*(p%flux_e*stick*p%kT*l_e + ion_energy*p%kT - ion_rate*2.0_wp*p%kTd)
      if (zz == zmin .and. zmin < 0) &
         state%cool = state%cool + p%flux_e*se0*area &
                      *(p%kT*l_e + j_e*electron_affinity(zz)*ev2erg)
    end subroutine evaluate

    !--- sums over the distribution; ff = f(Z) times the states it stands for
    subroutine accumulate(zz, state, ff)
      integer,          intent(in) :: zz
      type(state_type), intent(in) :: state
      real(kind=wp),    intent(in) :: ff
      fsum = fsum + ff
      gsum = gsum + ff*state%heat
      lsum = lsum + ff*state%cool
      zsum = zsum + ff*real(zz, wp)
      if (zz == 0) fzero = ff
    end subroutine accumulate

    !--- f(Z) > f(Z-1) (Z_min counts as rising: nothing lies below it)
    logical function rising(zz) result(r)
      integer, intent(in) :: zz
      if (zz <= zmin) then
         r = .true.
      else
         r = rate_up(zz-1) > rate_down(zz)
      end if
    end function rising

    !--- ln [f(Z+1)/f(Z)]
    real(kind=wp) function log_ratio(zz) result(lr)
      integer, intent(in) :: zz
      real(kind=wp) :: u, d
      u = rate_up(zz);  d = rate_down(zz+1)
      if (u > 0.0_wp .and. d > 0.0_wp) then
         lr = log(u/d)
      else
         lr = 0.0_wp
      end if
    end function log_ratio

    !--- rate out of Z upward: photoemission + photodetachment + ion capture
    real(kind=wp) function rate_up(zz) result(r)
      integer, intent(in) :: zz
      real(kind=wp) :: jpe, gpe
      integer :: k
      call photo_rates(ib, zz, jpe, gpe)
      r = jpe
      do k = 1, p%n_charges
         r = r + p%flux(k)*area*reduced_rate(tau_q(k), real(zz, wp)*inv_q(k))
      end do
    end function rate_up

    !--- rate into Z from Z+1... i.e. electron capture by a grain of charge zz
    real(kind=wp) function rate_down(zz) result(r)
      integer, intent(in) :: zz
      r = p%flux_e*electron_sticking(zz)*area*reduced_rate(tau_e, -real(zz, wp))
    end function rate_down

    !--- WD01 eqs. 28-30
    real(kind=wp) function electron_sticking(zz) result(s)
      integer, intent(in) :: zz
      if (zz > 0) then
         s = sep
      else if (zz > zmin) then
         s = se0
      else
         s = 0.0_wp
      end if
    end function electron_sticking

    !--- EA(Z) [eV], eqs. 4-5
    real(kind=wp) function electron_affinity(zz) result(ea)
      integer, intent(in) :: zz
      real(kind=wp) :: e2a
      e2a = E2_EV_ANG/gbin(ib)%a_ang
      if (gbin(ib)%material == CARBONACEOUS) then
         ea = W_CARB + (real(zz, wp) - 0.5_wp)*e2a &
              - e2a*4.0_wp/(gbin(ib)%a_ang + 7.0_wp)
      else
         ea = W_SIL - EBG_SIL + (real(zz, wp) - 0.5_wp)*e2a
      end if
    end function electron_affinity

  end subroutine bin_charge_balance

  !=========================================================================
  ! Photoemission rate J_pe [s^-1] and heating Gamma'_pe + Gamma'_pd
  ! [erg s^-1] of one grain of bin ib at charge z in the loaded field; nodes
  ! every stride charges, cached, linear in z between nodes.
  !=========================================================================
  subroutine photo_rates(ib, z, jpe, gpe)
    integer,       intent(in)  :: ib, z
    real(kind=wp), intent(out) :: jpe, gpe
    integer :: j, s, z0
    real(kind=wp) :: w, j0, g0, j1, g1
    associate (c => cache(ib))
    s = c%stride
    if (s == 1) then
       call node(z - c%zmin, z, jpe, gpe)
       return
    end if
    j = (z - c%zmin)/s
    z0 = c%zmin + j*s
    if (z0 == z) then
       call node(j, z0, jpe, gpe)
       return
    end if
    call node(j, z0, j0, g0)
    call node(j+1, z0 + s, j1, g1)
    w = real(z - z0, wp)/real(s, wp)
    jpe = (1.0_wp - w)*j0 + w*j1
    gpe = (1.0_wp - w)*g0 + w*g1
    end associate
  contains
    subroutine node(jn, zn, jv, gv)
      integer,       intent(in)  :: jn, zn
      real(kind=wp), intent(out) :: jv, gv
      associate (c => cache(ib))
      if (c%stamp(jn) /= field_stamp) then
         if (band_field .and. jn >= c%node_first .and. jn <= c%node_last) then
            call photoemission_band(size(fband_loaded), fband_loaded, &
                 response(:,:,c%row + jn - c%node_first + 1), c%jpe(jn), c%gpe(jn))
         else
            call photoemission(gbin(ib), zn, nphot_loaded, c%jpe(jn), c%gpe(jn))
         end if
         c%stamp(jn) = field_stamp
      end if
      jv = c%jpe(jn);  gv = c%gpe(jn)
      end associate
    end subroutine node
  end subroutine photo_rates

  !--- the photo rates in the loaded band field, from the response table
  pure subroutine photoemission_band(nb, fband, resp, jpe, gpe)
    integer,       intent(in)  :: nb
    real(kind=wp), intent(in)  :: fband(nb), resp(nb,2)
    real(kind=wp), intent(out) :: jpe, gpe
    integer :: b
    jpe = 0.0_wp
    gpe = 0.0_wp
    do b = 1, nb
       jpe = jpe + resp(b,1)*fband(b)
       gpe = gpe + resp(b,2)*fband(b)
    end do
  end subroutine photoemission_band

  !--- the photo rates in the photon rates nphot [cm^-2 s^-1] on the energy grid
  subroutine photoemission(b, z, nphot, jpe, gpe)
    type(grain_bin_type), intent(in) :: b
    integer,              intent(in) :: z
    real(kind=wp),        intent(in) :: nphot(:)
    real(kind=wp),        intent(out) :: jpe, gpe
    real(kind=wp) :: sj(n_egrid), sg(n_egrid)
    integer :: k, k0
    call photo_cross_sections(b, z, sj, sg, k0)
    jpe = 0.0_wp
    gpe = 0.0_wp
    do k = k0, n_egrid
       jpe = jpe + nphot(k)*sj(k)
       gpe = gpe + nphot(k)*sg(k)
    end do
  end subroutine photoemission

  !=========================================================================
  ! WD01 eqs. 2-20, 25, 39-40 for one grain at charge z: what one photon cm^-2
  ! at each energy of the grid does, sj(k) = electrons emitted [cm^2] and
  ! sg(k) = energy given to the gas [erg cm^2], for k >= k0 (zero below).
  !=========================================================================
  subroutine photo_cross_sections(b, z, sj, sg, k0)
    type(grain_bin_type), intent(in) :: b
    integer,              intent(in) :: z
    real(kind=wp),        intent(out) :: sj(:), sg(:)
    integer,              intent(out) :: k0
    real(kind=wp) :: a, e2a, w, ipv, emin, epet, epdt, ea1, phi, x
    real(kind=wp) :: e, theta, t, y0, eh, el, y2, ymin, ke, cabs, sig, epd
    real(kind=wp) :: zz
    integer :: k
    logical :: carb

    a = b%a_ang
    zz = real(z, wp)
    e2a = E2_EV_ANG/a
    carb = b%material == CARBONACEOUS
    w = merge(W_CARB, W_SIL, carb)
    ipv = w + (zz + 0.5_wp)*e2a + (zz + 2.0_wp)*e2a*0.3_wp/a
    if (z < -1) then
       emin = -(zz + 1.0_wp)*e2a/(1.0_wp + (27.0_wp/a)**0.75_wp)
    else
       emin = 0.0_wp
    end if
    if (z >= -1) then
       epet = ipv
    else
       epet = max(ipv + emin, 0.0_wp)
    end if
    epdt = huge(1.0_wp)
    if (z < 0) then
       if (carb) then
          ea1 = W_CARB + (zz + 0.5_wp)*e2a - e2a*4.0_wp/(a + 7.0_wp)
       else
          ea1 = W_SIL - EBG_SIL + (zz + 0.5_wp)*e2a
       end if
       epdt = max(ea1 + emin, 0.0_wp)
    end if
    phi = (zz + 1.0_wp)*e2a
    sj = 0.0_wp;  sg = 0.0_wp
    !--- first grid energy above the lower threshold
    k0 = first_above(min(epet, epdt))
    do k = k0, n_egrid
       e = egrid(k)
       if (e > epet) then
          if (z >= 0) then
             theta = e - epet + phi
          else
             theta = e - epet
          end if
          t = theta/w
          if (carb) then
             t = t*t*t*t*t
             y0 = 9.0e-3_wp*t/(1.0_wp + 3.7e-2_wp*t)
          else
             y0 = 0.5_wp*t/(1.0_wp + 5.0_wp*t)
          end if
          ymin = min(y0*b%y1(k), 1.0_wp)
          if (z == 0) then
             cabs = b%cabs_neutral(k)
          else
             cabs = b%cabs_charged(k)
          end if
          if (z >= 0) then
             !--- eq. 10 between E_low = -phi and E_high, escape above 0:
             !--- y_2 = E_h^2 (E_h - 3 E_l)/Theta^3 and the escaping
             !--- energy Int_0^E_h E f dE = E_h^3 (E_h - 2 E_l)/(2 Theta^3)
             eh = e - epet;  el = -phi
             y2 = eh*eh*(eh - 3.0_wp*el)/theta**3
             ke = eh**3*(eh - 2.0_wp*el)/(2.0_wp*theta**3)
             sj(k) = cabs*y2*ymin
             sg(k) = cabs*ymin*ke
          else
             !--- every attempting electron escapes; mean energy midway
             !--- between E_min and E_min + h nu - h nu_pet
             sj(k) = cabs*ymin
             sg(k) = cabs*ymin*(emin + 0.5_wp*(e - epet))
          end if
       end if
       if (z < 0 .and. e > epdt) then
          x = (e - epdt)/DE_PDT
          sig = sigma_pdt0*abs(zz)*x/(1.0_wp + x*x/3.0_wp)**2
          epd = e - epdt + emin
          sj(k) = sj(k) + sig
          sg(k) = sg(k) + sig*epd
       end if
    end do
    sg = sg*ev2erg
  end subroutine photo_cross_sections

  pure integer function first_above(e0) result(k)
    real(kind=wp), intent(in) :: e0
    integer :: lo, hi, mid
    if (egrid(1) > e0) then
       k = 1;  return
    end if
    lo = 1;  hi = n_egrid + 1
    do while (hi - lo > 1)
       mid = (lo + hi)/2
       if (egrid(mid) > e0) then
          hi = mid
       else
          lo = mid
       end if
    end do
    k = hi
  end function first_above

  !=========================================================================
  ! DS87 reduced collision rate J~(tau, nu), nu = Z e/q: eqs. 3.3-3.5, with
  ! theta_nu = nu/(1 + nu^(-1/2)) (eq. 2.4a)
  !=========================================================================
  pure real(kind=wp) function reduced_rate(tau, nu) result(j)
    real(kind=wp), intent(in) :: tau, nu
    real(kind=wp) :: th
    if (nu == 0.0_wp) then
       j = 1.0_wp + sqrt(pi/(2.0_wp*tau))
    else if (nu < 0.0_wp) then
       j = (1.0_wp - nu/tau)*(1.0_wp + sqrt(2.0_wp/(tau - 2.0_wp*nu)))
    else
       th = nu/(1.0_wp + 1.0_wp/sqrt(nu))
       if (th/tau > 700.0_wp) then
          j = 0.0_wp
       else
          j = (1.0_wp + 1.0_wp/sqrt(4.0_wp*tau + 3.0_wp*nu))**2*exp(-th/tau)
       end if
    end if
  end function reduced_rate

  !=========================================================================
  ! DS87 reduced cooling Lambda~(tau, nu): eqs. 3.8-3.10, and with it the
  ! reduced rate of reduced_rate
  !=========================================================================
  pure subroutine reduced_rate_cooling(tau, nu, j, l)
    real(kind=wp), intent(in)  :: tau, nu
    real(kind=wp), intent(out) :: j, l
    real(kind=wp) :: x, boltz
    if (nu == 0.0_wp) then
       x = sqrt(pi/(2.0_wp*tau))
       j = 1.0_wp + x
       l = 2.0_wp + 1.5_wp*x
    else if (nu < 0.0_wp) then
       x = nu/tau
       j = (1.0_wp - x)*(1.0_wp + sqrt(2.0_wp/(tau - 2.0_wp*nu)))
       l = (2.0_wp - x)*(1.0_wp + 1.0_wp/sqrt(tau - nu))
    else
       x = nu/((1.0_wp + 1.0_wp/sqrt(nu))*tau)
       if (x > 700.0_wp) then
          j = 0.0_wp
          l = 0.0_wp
       else
          boltz = exp(-x)
          j = (1.0_wp + 1.0_wp/sqrt(4.0_wp*tau + 3.0_wp*nu))**2*boltz
          l = (2.0_wp + nu/tau)*(1.0_wp + 1.0_wp/sqrt(1.5_wp/tau + 3.0_wp*nu))*boltz
       end if
    end if
  end subroutine reduced_rate_cooling

end module grain_photoelectric_mod
