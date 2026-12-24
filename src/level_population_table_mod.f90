module level_population_table_mod
!---------------------------------------------------------------------------
! Populations of chosen levels of an atom on a grid of T and n_e, for the
! line emission of many cells.
!
! Without photoexcitation and hydrogen impact the populations relative to the
! ion depend on T and n_e alone.  The table holds ln(n_u/n_e) at the
! solutions of the complete atom (nlevel_mod::nlevel_populations) on the grid
! spacing of the cooling tables (nlevel_cooling_mod): 0.01 dex in T, 0.1 dex
! in n_e.  n_u/n_e is constant at low density and falls as 1/n_e above the
! critical density; its logarithm is smooth in both variables.
!
! Interpolation is by the cubic polynomial through the four nearest grid
! points in log T and in log n_e.  Relative error against the direct solution
! for the levels that emit more than 1e-6 of the ion's line power, 1e2-1e6 K
! and 1e-24-1e10 cm^-3 (tests/level_population_table): of order 1e-5, and up
! to 9e-4 (CHIANTI) or 1.3e-2 (N I of mocassin_v2) within one grid interval of
! a temperature where the collision strengths of the source have a kink or a
! step.  Where one of the 16 values is
! not a positive number (an upper level so high above kT that its population
! underflows), n_u/n_e is interpolated linearly between the four corners.
!
! The grid covers the range of the cells and one more point on each side, so
! no cell is extrapolated; its points are at multiples of the spacing, so an
! interpolated value does not depend on the range.
!
! The temperatures are divided over the processes, and over the threads of
! each.
!---------------------------------------------------------------------------
  use define, only : wp, mpar
  use rank_sum_mod, only : sum_to_all_ranks
  use nlevel_mod, only : nlevel_atom_type, nlevel_cooling_prepT, nlevel_populations
  implicit none
  private
  public :: level_population_table_type, level_population_table_points
  public :: level_population_table_build, level_populations_from_table

  real(kind=wp), parameter :: POINTS_T = 100.0_wp   ! per decade of T
  real(kind=wp), parameter :: POINTS_NE = 10.0_wp   ! per decade of n_e
  real(kind=wp), parameter :: NO_LOGARITHM = -1.0e300_wp

  type level_population_table_type
     integer :: first_T = 0, first_ne = 0            ! grid point = index/POINTS_*
     real(kind=wp), allocatable :: ln_pop(:,:,:)     ! (level, n_e, T)
  end type level_population_table_type

contains

  !--- first and last grid point (in units of the spacing) for values between
  !--- low and high
  pure subroutine grid_range(low, high, points, first, last)
    real(kind=wp), intent(in) :: low, high, points
    integer, intent(out) :: first, last
    first = floor(log10(low)*points) - 1
    last  = floor(log10(high)*points) + 2
  end subroutine grid_range

  !--- number of (T, n_e) points of the table for these ranges, i.e. of
  !--- solutions of the atom needed to fill it
  pure integer function level_population_table_points(T_low, T_high, ne_low, ne_high) result(number)
    real(kind=wp), intent(in) :: T_low, T_high, ne_low, ne_high
    integer :: t1, t2, n1, n2
    call grid_range(T_low, T_high, POINTS_T, t1, t2)
    call grid_range(ne_low, ne_high, POINTS_NE, n1, n2)
    number = (t2 - t1 + 1)*(n2 - n1 + 1)
  end function level_population_table_points

  subroutine level_population_table_build(table, atom, levels, T_low, T_high, ne_low, ne_high)
    type(level_population_table_type), intent(out) :: table
    type(nlevel_atom_type), intent(in) :: atom
    integer, intent(in) :: levels(:)
    real(kind=wp), intent(in) :: T_low, T_high, ne_low, ne_high
    real(kind=wp), allocatable :: electron(:,:), radiative(:,:), pop(:)
    real(kind=wp) :: ne
    integer :: it, in, i, last_T, last_ne

    call grid_range(T_low, T_high, POINTS_T, table%first_T, last_T)
    call grid_range(ne_low, ne_high, POINTS_NE, table%first_ne, last_ne)
    allocate(table%ln_pop(size(levels), last_ne-table%first_ne+1, last_T-table%first_T+1))
    allocate(electron(atom%nlev,atom%nlev), radiative(atom%nlev,atom%nlev), pop(atom%nlev))
    table%ln_pop = 0.0_wp
    !$omp parallel do schedule(dynamic, 1) private(it, in, i, ne, electron, radiative, pop)
    do it = 1+mpar%p_rank, size(table%ln_pop, 3), mpar%nproc
       call nlevel_cooling_prepT(atom, 10.0_wp**((table%first_T+it-1)/POINTS_T), electron, radiative)
       do in = 1, size(table%ln_pop, 2)
          ne = 10.0_wp**((table%first_ne+in-1)/POINTS_NE)
          call nlevel_populations(atom, electron, radiative, ne, pop)
          do i = 1, size(levels)
             if (pop(levels(i)) > tiny(1.0_wp)) then
                table%ln_pop(i,in,it) = log(pop(levels(i))) - log(ne)
             else
                table%ln_pop(i,in,it) = NO_LOGARITHM
             end if
          end do
       end do
    end do
    !$omp end parallel do
    !--- one process filled each temperature; the others hold zero
    if (mpar%nproc > 1) call sum_to_all_ranks(table%ln_pop)
  end subroutine level_population_table_build

  !--- n_u/n_ion of the levels of the table at T and n_e, both within the
  !--- ranges the table was built for; without electrons nothing is excited
  pure subroutine level_populations_from_table(table, T, ne, pop)
    type(level_population_table_type), intent(in) :: table
    real(kind=wp), intent(in)  :: T, ne
    real(kind=wp), intent(out) :: pop(:)
    real(kind=wp) :: x, y, cx(4), cy(4), w, corner
    logical :: smooth(size(pop))
    integer :: i, j, k, it, in

    if (ne <= 0.0_wp) then
       pop = 0.0_wp
       return
    end if
    x = log10(T)*POINTS_T;    it = floor(x);  x = x - it;  it = it - table%first_T + 1
    y = log10(ne)*POINTS_NE;  in = floor(y);  y = y - in;  in = in - table%first_ne + 1
    cx = cubic_weights(x);  cy = cubic_weights(y)
    pop = 0.0_wp
    smooth = .true.
    do k = 1, 4
       do j = 1, 4
          w = cx(k)*cy(j)
          do i = 1, size(pop)
             smooth(i) = smooth(i) .and. table%ln_pop(i,in+j-2,it+k-2) > NO_LOGARITHM
             pop(i) = pop(i) + w*table%ln_pop(i,in+j-2,it+k-2)
          end do
       end do
    end do
    do i = 1, size(pop)
       if (smooth(i)) then
          pop(i) = ne*exp(pop(i))
       else
          pop(i) = 0.0_wp
          do k = 0, 1
             do j = 0, 1
                corner = table%ln_pop(i,in+j,it+k)
                if (corner > NO_LOGARITHM) pop(i) = pop(i) + &
                   merge(x, 1.0_wp-x, k == 1)*merge(y, 1.0_wp-y, j == 1)*exp(corner)
             end do
          end do
          pop(i) = ne*pop(i)
       end if
    end do
  end subroutine level_populations_from_table

  !--- weights of the points at -1, 0, 1, 2 of the cubic through them, at x
  !--- between 0 and 1
  pure function cubic_weights(x) result(c)
    real(kind=wp), intent(in) :: x
    real(kind=wp) :: c(4)
    c(1) = -x*(x-1.0_wp)*(x-2.0_wp)/6.0_wp
    c(2) = (x+1.0_wp)*(x-1.0_wp)*(x-2.0_wp)/2.0_wp
    c(3) = -(x+1.0_wp)*x*(x-2.0_wp)/2.0_wp
    c(4) = (x+1.0_wp)*x*(x-1.0_wp)/6.0_wp
  end function cubic_weights
end module level_population_table_mod
