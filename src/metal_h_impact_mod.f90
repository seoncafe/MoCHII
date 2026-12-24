! Metal line cooling by collisions with neutral hydrogen (C I, C II, O I).
! At each node solve statistical equilibrium twice with all levels. Store
! q = [P(e + H) - P(e)] / n_HI in erg cm^3 s^-1, where P is the radiated
! power of one ion. Interpolate in log T, log n_e and log n_HI, using log q
! only for eight positive values. The increment can have either sign.
!
! For a temperature solve (0 < te_min < te_max), use the table from
! te_min to te_max and up to 1e4 cm^-3 in both densities. Below n_e = 1e-5
! or n_HI = 1e-3 cm^-3, hold q at the nearest density boundary and retain
! the actual n_HI in dP. At higher densities or outside the temperature
! interval use the direct solve with its original level selection.
!
! The steps of 0.02 dex in T and 0.05 dex in each density resolve the
! variation of the rates and the onset of collisional de-excitation.
! For 200,000 log-uniform states (3000 to 30000 K, both density ranges
! above, CHIANTI, five metals with the ionized fraction of hydrogen),
! the absolute relative error in total cooling against full level solves
! at the same state was 0.0164% or less for 99% of states and at most
! 0.0242%. At 8,388,608 states from four solves of the 128^3 fBm cube
! the maximum was 0.01131%. Neither test bounds changes after transport.
module metal_h_impact_mod
  use define, only : wp, par, mpar
  use iso_fortran_env, only : int64
  use nlevel_mod, only : nlevel_atom_type, hcoll_cooling_lowest_levels, nlevel_hcoll_cooling
  use rank_sum_mod, only : sum_to_all_ranks
  implicit none
  private
  public :: metal_h_impact_table, tabulate_metal_h_impact, metal_h_impact_power

  real(wp), parameter :: temperature_step = 0.02_wp, density_step = 0.05_wp  ! dex
  real(wp), parameter :: spacing_dex(3) = [temperature_step, density_step, density_step]
  real(wp), parameter :: log_ne_min = -5.0_wp, log_nHI_min = -3.0_wp, log_density_max = 4.0_wp

  type metal_h_impact_table
     real(wp) :: origin(3)
     real(wp), allocatable :: q(:,:,:)
  end type metal_h_impact_table

contains

  subroutine tabulate_metal_h_impact(atom, table)
    type(nlevel_atom_type), intent(in) :: atom
    type(metal_h_impact_table), target, intent(out) :: table
    real(wp), contiguous, pointer :: values(:)
    integer(int64) :: node, n(3)
    real(wp) :: T, ne, nHI
    integer :: i, j, k

    table%origin = [log10(par%te_min), log_ne_min, log_nHI_min]
    n = 1 + ceiling(([log10(par%te_max), log_density_max, log_density_max] - table%origin)/spacing_dex)
    n(1) = max(2_int64, n(1))
    allocate(table%q(n(1),n(2),n(3)), source=0.0_wp)

    ! Each node belongs to one rank and one thread. Combine the disjoint
    ! contributions after the threads finish, then only read the table.
    !$omp parallel do schedule(static) private(i,j,k,T,ne,nHI)
    do node = mpar%p_rank, product(n)-1, mpar%nproc
       i = mod(node,n(1))
       j = mod(node/n(1),n(2))
       k = node/(n(1)*n(2))
       T   = 10.0_wp**(table%origin(1) + i*temperature_step)
       ne  = 10.0_wp**(log_ne_min + j*density_step)
       nHI = 10.0_wp**(log_nHI_min + k*density_step)
       table%q(i+1,j+1,k+1) = hcoll_cooling_lowest_levels(atom, T, ne, nHI, atom%nlev)/nHI
    end do
    !$omp end parallel do
    values(1:product(n)) => table%q
    call sum_to_all_ranks(values)
  end subroutine tabulate_metal_h_impact

  ! Increment in the radiated power of one ion [erg s^-1].
  real(wp) function metal_h_impact_power(atom, table, T, ne, nHI, T_levels) result(dP)
    type(nlevel_atom_type), intent(in) :: atom
    type(metal_h_impact_table), intent(in) :: table
    real(wp), intent(in) :: T, ne, nHI, T_levels
    real(wp) :: x(3), f(3), v(2,2,2), plane(2,2), line(2)
    integer :: lo(3)
    logical :: positive

    dP = 0.0_wp
    if (nHI <= 0.0_wp) return
    if (.not. allocated(table%q) .or. T < par%te_min .or. T > par%te_max .or. &
        max(ne,nHI) > 10.0_wp**log_density_max) then
       dP = nlevel_hcoll_cooling(atom, T, ne, nHI, T_levels)
       return
    end if
    x = (log10([T, max(ne,10.0_wp**log_ne_min), max(nHI,10.0_wp**log_nHI_min)]) - table%origin)/spacing_dex
    lo = max(0, min(floor(x), shape(table%q)-2))
    f = max(0.0_wp, min(x-lo, 1.0_wp))
    v = table%q(lo(1)+1:lo(1)+2, lo(2)+1:lo(2)+2, lo(3)+1:lo(3)+2)
    positive = all(v > 0.0_wp)
    if (positive) v = log(v)
    plane = (1-f(1))*v(1,:,:) + f(1)*v(2,:,:)
    line = (1-f(2))*plane(1,:) + f(2)*plane(2,:)
    dP = (1-f(3))*line(1) + f(3)*line(2)
    if (positive) dP = exp(dP)
    dP = nHI*dP
  end function metal_h_impact_power
end module metal_h_impact_mod
