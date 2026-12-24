module gas_state_mod
!---------------------------------------------------------------------------
! MoCHII: persistent gas leaf state.
!
! nH/xHI are read from the AMR file and used for the dust-density step;
! MoCHII keeps them as leaf arrays and adds the He
! ionization fractions and T_e/n_e.
!
! Hydrogen's state is carried as BOTH fractions, x_HI and x_HII, each to its
! own relative precision; x_HI + x_HII = 1 to rounding.  Beyond the
! ionization front x_HII falls to 1e-10 .. 1e-17 (and below), where
! 1 - x_HI keeps none of its digits or rounds to zero, so every consumer of
! n_HII reads gas_xHII instead of forming it from x_HI.  The cell solves
! produce both (ion_balance_mod::hydrogen_ionization_balance).
!
! Helium likewise carries all three fractions, x_HeI, x_HeII, x_HeIII, each
! to its own relative precision (x_HeI + x_HeII + x_HeIII = 1 to rounding):
! the cell solve forms them from the stage ratios, and in radiation-starved
! gas 1 - x_HeI - x_HeII rounds to one unit of rounding (1.1e-16) where
! x_HeIII is << 1e-30, which the He2+ + H exchange term then carries.
!
! The state is INITIALIZED (from the file columns where present,
! else from par%xHI_init etc.); when gas_niter = 0 it is never updated —
! no equilibrium solve, no opacity feedback.  grid_create_amr allocates
! gas_nH (gas_density_allocate), fills it and then
! calls gas_state_setup for the rest of the state.
!
! Where the cell solves run.  Every process holds a complete copy of the
! state; the ionization/thermal solves of the leaves are divided over ALL
! ranks of MPI_COMM_WORLD, rank p taking the leaves gas_leaf_owner_first() +
! k gas_leaf_owner_stride() (cyclic, as the SEDust solve and the dust
! emission launch divide theirs), so adding processes divides the work.  The
! update is in place: each rank stores the new state of a leaf over the old
! one once it has formed that leaf's change measures (a cell solve reads
! the state of its own leaf only).  gas_state_update_end then completes
! every copy, which holds the new state of the rank's own leaves only
! (rank_sum_mod::complete_cyclic_elements).
!---------------------------------------------------------------------------
  use define
  use utility, only : abort_run
  use grid_array_mod, only : allocate_grid_array, free_grid_array
  use rank_sum_mod, only : complete_cyclic_elements
  implicit none
  private

  public :: gas_state_release

  public :: gas_density_allocate, gas_state_setup, gas_state_recreate
  public :: gas_state_update_end
  public :: gas_leaf_owner_first, gas_leaf_owner_stride
  public :: gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, gas_xHeIII
  public :: gas_ne, gas_Te
  public :: gas_nleaf
  public :: helium_starts_as_hydrogen

  real(kind=wp), pointer, contiguous :: gas_nH(:)    => null()  ! H number density [cm^-3]
  real(kind=wp), pointer, contiguous :: gas_xHI(:)   => null()  ! n_HI / n_H
  real(kind=wp), pointer, contiguous :: gas_xHII(:)  => null()  ! n_HII / n_H
  real(kind=wp), pointer, contiguous :: gas_xHeI(:)  => null()  ! n_HeI / n_He
  real(kind=wp), pointer, contiguous :: gas_xHeII(:) => null()  ! n_HeII / n_He
  real(kind=wp), pointer, contiguous :: gas_xHeIII(:) => null() ! n_HeIII / n_He
  real(kind=wp), pointer, contiguous :: gas_ne(:)    => null()  ! electron density [cm^-3]
  real(kind=wp), pointer, contiguous :: gas_Te(:)    => null()  ! electron temperature [K]
  integer :: gas_nleaf = 0
  !--- set by setup.f90 (read_parameters_with_implicit_defaults): conv_crit =
  !--- 'cell_fraction' with xHeI_init and xHeII_init both left out of the
  !--- input, so gas_state_setup starts helium as hydrogen in each leaf
  logical :: helium_starts_as_hydrogen = .false.

contains

  !=========================================================================
  ! The hydrogen density of each leaf, allocated (zeroed) ahead of the rest
  ! of the state so that the grid builder writes it in place (density cube,
  ! leaf file or clump table, then the density model of grid_create_amr).
  !=========================================================================
  subroutine gas_density_allocate(nleaf)
    implicit none
    integer, intent(in) :: nleaf
    gas_nleaf = nleaf
    call allocate_grid_array(gas_nH, [nleaf])
  end subroutine gas_density_allocate

  !=========================================================================
  ! gas_nH is filled (gas_density_allocate); xHI is optional
  ! (file column) — when absent every leaf starts at par%xHI_init. x_HII
  ! starts at 1 - x_HI (the only information the file or the namelist
  ! gives). He fractions start at par%xHeI_init / par%xHeII_init (no He
  ! columns in the generic format), x_HeIII at max(0, 1 - xHeI_init -
  ! xHeII_init); with helium_starts_as_hydrogen (conv_crit =
  ! 'cell_fraction', both He items left out of the input) at x_HeI = x_HI,
  ! x_HeII = x_HII, x_HeIII = 0 in each leaf, as MOCASSIN starts. T_e starts
  ! at par%te_start with solve_te and is held at par%te_fixed without it.
  !=========================================================================
  subroutine gas_state_setup(xHI, Te)
    implicit none
    real(kind=wp), intent(in), optional :: xHI(:), Te(:)
    integer :: il, nleaf

    if (.not. associated(gas_nH)) &
       call abort_run('gas_state_setup: gas_nH is not allocated (gas_density_allocate)')
    nleaf = gas_nleaf
    call allocate_grid_array(gas_xHI, [nleaf])
    call allocate_grid_array(gas_xHII, [nleaf])
    call allocate_grid_array(gas_xHeI, [nleaf])
    call allocate_grid_array(gas_xHeII, [nleaf])
    call allocate_grid_array(gas_xHeIII, [nleaf])
    call allocate_grid_array(gas_ne, [nleaf])
    call allocate_grid_array(gas_Te, [nleaf])

    if (present(xHI)) then
       do il = 1, nleaf
          gas_xHI(il) = xHI(il)
       end do
    else
       gas_xHI(:) = par%xHI_init
    end if
    do il = 1, nleaf
       gas_xHII(il) = 1.0_wp - gas_xHI(il)
    end do
    if (helium_starts_as_hydrogen) then
       do il = 1, nleaf
          gas_xHeI(il)   = gas_xHI(il)
          gas_xHeII(il)  = gas_xHII(il)
          gas_xHeIII(il) = 0.0_wp
       end do
    else
       gas_xHeI(:)  = par%xHeI_init
       gas_xHeII(:) = par%xHeII_init
       gas_xHeIII(:) = max(0.0_wp, 1.0_wp - par%xHeI_init - par%xHeII_init)
    end if
    do il = 1, nleaf
       gas_ne(il) = gas_nH(il) * ( gas_xHII(il) &
                    + par%abund_He*(gas_xHeII(il) + 2.0_wp*gas_xHeIII(il)) )
    end do
    if (par%solve_te) then
       gas_Te(:) = par%te_start
       if (present(Te)) gas_Te(:) = Te
    else
       gas_Te(:) = par%te_fixed
    end if

    if (mpar%p_rank == 0) then
       write(*,'(a,i12)')    ' GAS: leaf state allocated, nleaf = ', nleaf
       if (present(xHI) .and. par%grid_type == 'clump') then
          write(*,'(a)') ' GAS: x_HI initialized from the clump table'
       else if (present(xHI)) then
          write(*,'(a)')     ' GAS: x_HI initialized from the AMR file column'
       else
          write(*,'(a,es13.6)') ' GAS: x_HI initialized to ', par%xHI_init
       end if
       if (helium_starts_as_hydrogen .and. present(xHI)) then
          write(*,'(a)')     ' GAS: x_HeI = x_HI, x_HeII = 1 - x_HI, '// &
                             'x_HeIII = 0 in each leaf (helium starts as hydrogen)'
       else if (helium_starts_as_hydrogen) then
          write(*,'(a,2es13.6,a)') ' GAS: x_HeI, x_HeII initialized to ', &
                             par%xHI_init, 1.0_wp - par%xHI_init, &
                             ' (helium starts as hydrogen)'
       else
          write(*,'(a,2es13.6)') ' GAS: x_HeI, x_HeII initialized to ', &
                             par%xHeI_init, par%xHeII_init
       end if
       if (present(Te) .and. par%solve_te) then
          write(*,'(a,2es14.5)') ' GAS: min and max initial T_e from clump table [K] ', minval(gas_Te), maxval(gas_Te)
       else if (par%solve_te) then
          write(*,'(a,f10.1,a)') ' GAS: T_e initialized to ', par%te_start, &
             ' K (te_start, the start of the thermal solve)'
       else
          write(*,'(a,f10.1,a)') ' GAS: T_e held at ', par%te_fixed, &
             ' K in every leaf (te_fixed; solve_te = F)'
       end if
       write(*,'(a,f8.4)')   ' GAS: He abundance n_He/n_H = ', par%abund_He
    end if
  end subroutine gas_state_setup

  !=========================================================================
  ! Recreate the state on a re-refined tree: new arrays (the caller freed
  ! the old ones, amr_refine_mod step 4b), filled from position-mapped local
  ! arrays.
  !=========================================================================
  subroutine gas_state_recreate(nleaf, nHv, x1, x1p, x2, x3, x4, nev, tev)
    implicit none
    integer,       intent(in) :: nleaf
    real(kind=wp), intent(in) :: nHv(nleaf), x1(nleaf), x1p(nleaf), &
                                 x2(nleaf), x3(nleaf), x4(nleaf), &
                                 nev(nleaf), tev(nleaf)
    gas_nleaf = nleaf
    call allocate_grid_array(gas_nH, [nleaf])
    call allocate_grid_array(gas_xHI, [nleaf])
    call allocate_grid_array(gas_xHII, [nleaf])
    call allocate_grid_array(gas_xHeI, [nleaf])
    call allocate_grid_array(gas_xHeII, [nleaf])
    call allocate_grid_array(gas_xHeIII, [nleaf])
    call allocate_grid_array(gas_ne, [nleaf])
    call allocate_grid_array(gas_Te, [nleaf])
    gas_nH(1:nleaf)    = nHv
    gas_xHI(1:nleaf)   = x1
    gas_xHII(1:nleaf)  = x1p
    gas_xHeI(1:nleaf)  = x2
    gas_xHeII(1:nleaf) = x3
    gas_xHeIII(1:nleaf) = x4
    gas_ne(1:nleaf)    = nev
    gas_Te(1:nleaf)    = tev
  end subroutine gas_state_recreate

  !--- the first leaf this rank solves, and the step to its next one: leaf
  !--- il belongs to world rank mod(il - 1, nproc), the division
  !--- rank_sum_mod::complete_cyclic_elements assumes
  integer function gas_leaf_owner_first() result(i)
    i = mpar%p_rank + 1
  end function gas_leaf_owner_first

  integer function gas_leaf_owner_stride() result(i)
    i = mpar%nproc
  end function gas_leaf_owner_stride

  !=========================================================================
  ! After the cell solves this rank's copy holds the new state of the leaves
  ! it solved and the old state of the others; the ranks exchange them.
  ! T_e is exchanged only when the update solved it (a fixed-temperature
  ! solve leaves it untouched).  Collective.
  !=========================================================================
  subroutine gas_state_update_end(temperature_solved)
    logical, intent(in) :: temperature_solved
    call complete_cyclic_elements(gas_xHI)
    call complete_cyclic_elements(gas_xHII)
    call complete_cyclic_elements(gas_xHeI)
    call complete_cyclic_elements(gas_xHeII)
    call complete_cyclic_elements(gas_xHeIII)
    call complete_cyclic_elements(gas_ne)
    if (temperature_solved) call complete_cyclic_elements(gas_Te)
  end subroutine gas_state_update_end

  subroutine gas_state_release()
    call free_grid_array(gas_nH)
    call free_grid_array(gas_xHI)
    call free_grid_array(gas_xHII)
    call free_grid_array(gas_xHeI)
    call free_grid_array(gas_xHeII)
    call free_grid_array(gas_xHeIII)
    call free_grid_array(gas_ne)
    call free_grid_array(gas_Te)
    gas_nleaf = 0
  end subroutine gas_state_release

end module gas_state_mod
