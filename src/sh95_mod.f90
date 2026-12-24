module sh95_mod
!---------------------------------------------------------------------------
! MoCHII: line emissivities on a (T, n_e) grid:
! H I (ion 1) and He II (ion 2) are recombination line emissivities from
! Storey & Hummer (1995, MNRAS 272, 41) via tools/fitting/make_sh95_lines.py,
! in the case set by the fate of the Lyman-line photons, par%lyman_lines:
! sh95_{hi,heii}_caseB.txt when they are absorbed on the spot (default,
! case B), sh95_{hi,heii}_caseA.txt when they escape (case A).
! He I (ion 3, hei_porter_caseB.txt) from Porter et al. (2012, 2013) via
! tools/fitting/make_hei_lines.py is a case-B collisional-radiative total
! (it already includes collisional excitation out of the 2^3S metastable, so
! it is density-dependent, not pure recombination; case B only — there is no
! case-A Porter set).
! Bilinear interpolation in (log T, log n_e), clamped at the grid edges.
! sh95_emis returns 4 pi j / (n_e n_ion) [erg cm^3 s^-1] with n_ion =
! n_p (H I), n_HeIII (He II) or n_HeII (He I).  The ion argument is
! optional and defaults to 1 (H I) for the original callers.
!---------------------------------------------------------------------------
  use define
  implicit none
  private

  public :: sh95_setup, sh95_nlines, sh95_label, sh95_wl, sh95_emis

  public :: sh95_levels

  integer, parameter :: MAXL = 12

  type sh95_tab_type
     integer :: nT = 0, nD = 0, nlin = 0
     real(kind=wp), allocatable :: tgrid(:), dgrid(:), etab(:,:,:)
     character(len=12) :: labels(MAXL)
     real(kind=wp)     :: wls(MAXL)
     integer :: upper(MAXL), lower(MAXL)
  end type sh95_tab_type
  type(sh95_tab_type) :: tab(3)

  character(len=5), parameter :: SERIES_NAME(3) = ['H I  ', 'He II', 'He I ']
  !--- warn once for each series (not at each of the millions of leaf x line
  !--- evaluations) when T exceeds the maximum of its table (case B: 30000 K
  !--- for H I, 100000 K for He II, 25000 K for He I): the line emissivity is
  !--- then frozen at the grid edge, which under the default te_max = 50000 K
  !--- can affect hot cells.  Low-T and low/high-ne clamps are benign.
  logical :: warned_above_table(3) = .false.

contains

  integer function ion_of(ion)
    integer, intent(in), optional :: ion
    ion_of = 1
    if (present(ion)) ion_of = ion
  end function ion_of

  integer function sh95_nlines(ion)
    integer, intent(in), optional :: ion
    sh95_nlines = tab(ion_of(ion))%nlin
  end function sh95_nlines

  character(len=12) function sh95_label(k, ion)
    integer, intent(in) :: k
    integer, intent(in), optional :: ion
    sh95_label = tab(ion_of(ion))%labels(k)
  end function sh95_label

  real(kind=wp) function sh95_wl(k, ion)
    integer, intent(in) :: k
    integer, intent(in), optional :: ion
    sh95_wl = tab(ion_of(ion))%wls(k)
  end function sh95_wl

  !=========================================================================
  subroutine sh95_levels(k, ion, lower, upper)
    integer, intent(in) :: k, ion
    integer, intent(out) :: lower, upper
    lower = tab(ion)%lower(k)
    upper = tab(ion)%upper(k)
  end subroutine sh95_levels

  subroutine sh95_setup()
    use mpi
    implicit none
    character(len=64) :: hi_file, heii_file
    !--- Select the SH95 tables by the fate of the Lyman-LINE photons
    !--- (par%lyman_lines), not by the continuum (par%recombination_continuum):
    !--- a nebula whose diffuse Lyman continuum is transported explicitly
    !--- still traps its Lyman lines and therefore radiates case-B Balmer
    !--- lines.
    if (trim(par%lyman_lines) == 'escaping') then
       hi_file   = 'sh95_hi_caseA.txt'
       heii_file = 'sh95_heii_caseA.txt'
    else
       hi_file   = 'sh95_hi_caseB.txt'
       heii_file = 'sh95_heii_caseB.txt'
    end if
    call sh95_load(trim(par%atomic_dir)//'/'//trim(hi_file), tab(1), &
                   'H I', required=.true.)
    call sh95_load(trim(par%atomic_dir)//'/'//trim(heii_file), tab(2), &
                   'He II', required=.false.)
    !--- He I Porter is case B only (no case-A Porter set) regardless of case.
    call sh95_load(trim(par%atomic_dir)//'/hei_porter_caseB.txt', tab(3), &
                   'He I', required=.false.)
  end subroutine sh95_setup

  !=========================================================================
  subroutine sh95_load(fname, t, name, required)
    use mpi
        use utility, only : abort_run
implicit none
    character(len=*),    intent(in)    :: fname, name
    type(sh95_tab_type), intent(inout) :: t
    logical,             intent(in)    :: required
    character(len=256) :: line
    character(len=16)  :: key
    integer :: unit, ios, ia, islash

    if (t%nlin > 0) return                     ! already loaded
    open(newunit=unit, file=fname, status='old', iostat=ios)
    if (ios /= 0) then
       if (required) then
          call abort_run('cannot open '//trim(fname)//' (par%atomic_dir)')
       end if
       return
    end if
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       read(line,*) key
       select case (trim(key))
       case ('GRID')
          read(line,*) key, t%nT, t%nD
          allocate(t%tgrid(t%nT), t%dgrid(t%nD), t%etab(t%nT, t%nD, MAXL))
       case ('T')
          read(line,*) key, t%tgrid
       case ('NE')
          read(line,*) key, t%dgrid
       case ('LINE')
          t%nlin = t%nlin + 1
          read(line,*) key, t%labels(t%nlin), t%upper(t%nlin), &
               t%lower(t%nlin), t%wls(t%nlin)
          do ia = 1, t%nT
             read(unit,*) t%etab(ia, :, t%nlin)
          end do
       end select
    end do
    close(unit)
    !--- report the actual file loaded (its name encodes the case).
    islash = index(fname, '/', back=.true.)
    if (mpar%p_rank == 0) write(*,'(5a,i0,a)') &
       ' SH95: ', trim(name), ' emissivities loaded from ', &
       trim(fname(islash+1:)), ' (', t%nlin, ' lines)'
  end subroutine sh95_load

  !=========================================================================
  real(kind=wp) function sh95_emis(k, T, ne, ion) result(e)
    implicit none
    integer,       intent(in) :: k
    real(kind=wp), intent(in) :: T, ne
    integer,       intent(in), optional :: ion
    real(kind=wp) :: lt, ld, wT, wD
    integer :: iT, iD, io

    io = ion_of(ion)
    associate(nT => tab(io)%nT, nD => tab(io)%nD, &
              tgrid => tab(io)%tgrid, dgrid => tab(io)%dgrid, &
              etab => tab(io)%etab)
    if (T > tgrid(nT)) then
       !$omp critical (sh95_warning)
       if (.not. warned_above_table(io) .and. mpar%p_rank == 0) write(*,'(a,f0.0,a)') &
          ' SH95: WARNING - T exceeds the table max ', tgrid(nT), &
          ' K of '//trim(SERIES_NAME(io))//' in some cells; '// &
          'its line emissivity is frozen at the grid edge (shown once).'
       warned_above_table(io) = .true.
       !$omp end critical (sh95_warning)
    end if
    lt = min(max(T,  tgrid(1)), tgrid(nT))
    ld = min(max(ne, dgrid(1)), dgrid(nD))
    do iT = 1, nT-1
       if (lt < tgrid(iT+1)) exit
    end do
    do iD = 1, nD-1
       if (ld < dgrid(iD+1)) exit
    end do
    !--- at the top node (lt = tgrid(nT) or ld = dgrid(nD)) the loops run to
    !--- completion and leave iT = nT / iD = nD; the last interval with weight
    !--- 1 is the grid-edge value the warning above announces
    iT = min(iT, nT-1)
    iD = min(iD, nD-1)
    wT = log(lt/tgrid(iT)) / log(tgrid(iT+1)/tgrid(iT))
    wD = log(ld/dgrid(iD)) / log(dgrid(iD+1)/dgrid(iD))
    e = exp( log(etab(iT,  iD,  k))*(1.0_wp-wT)*(1.0_wp-wD) &
           + log(etab(iT+1,iD,  k))*wT*(1.0_wp-wD) &
           + log(etab(iT,  iD+1,k))*(1.0_wp-wT)*wD &
           + log(etab(iT+1,iD+1,k))*wT*wD )
    end associate
  end function sh95_emis

end module sh95_mod
