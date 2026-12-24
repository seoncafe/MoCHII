module ion_stage_equilibrium_mod
! Adjacent ionization stages in stationary balance. Rates include all
! ionization and recombination processes in each direction, in s^-1.
! Nonadjacent transitions such as Auger ionization require a different
! balance equation and must not be represented by an adjacent rate here.
  use define, only : wp
  use, intrinsic :: iso_fortran_env, only : int64
  implicit none
  private
  public :: adjacent_ion_fractions
contains
  subroutine adjacent_ion_fractions(ionization, recombination, fractions, status)
    real(kind=wp), intent(in) :: ionization(:), recombination(:)
    real(kind=wp), intent(out) :: fractions(:)
    integer, intent(out) :: status
    real(kind=wp) :: log_population(size(fractions)), normalization
    integer :: ns, first, last, lower, upper, nclosed, i
    logical :: closed
    integer(int64), parameter :: EXPONENT_BITS = int(z'7FF0000000000000', int64)
    integer(int64) :: up, down
    !--- the bits of a positive IEEE number grow with it, so comparing them as
    !--- integers also leaves out zeros, negative numbers, infinities and NaNs
    integer(int64), parameter :: RATE_LOW  = transfer(1.0e-80_wp, 0_int64), &
                                 RATE_HIGH = transfer(1.0e80_wp, 0_int64)
    real(kind=wp), parameter :: POP_LOW = 1.0e-140_wp, POP_HIGH = 1.0e140_wp
    logical :: products

    fractions = 0.0_wp
    status = 1                       ! invalid input
    ns = size(fractions)
    if (ns < 1) return
    if (size(ionization) /= ns-1 .or. size(recombination) /= ns-1) return
    !--- every rate positive and far from the limits of the numbers: all stages
    !--- are linked, and the populations relative to the first are products of
    !--- the rate ratios.  Where a product nears those limits, the logarithms
    !--- at the end of this routine give the same fractions.
    products = .true.
    do i = 1, ns-1
       up   = transfer(ionization(i), 0_int64)
       down = transfer(recombination(i), 0_int64)
       products = products .and. up   > RATE_LOW .and. up   < RATE_HIGH &
                           .and. down > RATE_LOW .and. down < RATE_HIGH
    end do
    if (products) then
       fractions(1) = 1.0_wp
       normalization = 1.0_wp
       do i = 1, ns-1
          fractions(i+1) = fractions(i)*(ionization(i)/recombination(i))
          products = products .and. fractions(i+1) > POP_LOW .and. fractions(i+1) < POP_HIGH
          if (.not. products) exit
          normalization = normalization + fractions(i+1)
       end do
       if (products) then
          normalization = 1.0_wp/normalization
          fractions = fractions*normalization
          status = 0
          return
       end if
       fractions = 0.0_wp
    end if

    !--- every rate finite and not negative, from the bits of the IEEE
    !--- 64-bit number: all exponent bits set is an infinity or a NaN, also
    !--- where the compiler assumes that neither occurs; the sign bit alone
    !--- is a zero
    do i = 1, ns-1
       up   = transfer(ionization(i), 0_int64)
       down = transfer(recombination(i), 0_int64)
       if (iand(up, EXPONENT_BITS) == EXPONENT_BITS) return
       if (iand(down, EXPONENT_BITS) == EXPONENT_BITS) return
       if (up < 0 .and. ibclr(up, 63) /= 0) return
       if (down < 0 .and. ibclr(down, 63) /= 0) return
    end do

    ! Bidirectional positive-rate links connect intervals of stages.
    ! Stationary populations can occupy only intervals with no loss to
    ! another interval. More than one such interval leaves their relative
    ! populations undetermined by stationary balance: report this rather
    ! than replacing exact zeros with an arbitrary rate floor.
    nclosed = 0
    lower = 1
    upper = ns
    first = 1
    do while (first <= ns)
       last = first
       do while (last < ns)
          if (ionization(last) == 0.0_wp .or. recombination(last) == 0.0_wp) exit
          last = last + 1
       end do
       closed = .true.
       if (first > 1) closed = recombination(first-1) == 0.0_wp
       if (last < ns) closed = closed .and. ionization(last) == 0.0_wp
       if (closed) then
          nclosed = nclosed + 1
          lower = first
          upper = last
       end if
       first = last + 1
    end do
    status = 2                       ! nonunique stationary populations
    if (nclosed /= 1) return

    ! Separate logarithms avoid overflow in an individual rate ratio and
    ! in a cumulative population product. Subtract the largest logarithm
    ! before exponentiation; negligible populations can underflow to zero.
    log_population(lower) = 0.0_wp
    do i = lower, upper-1
       log_population(i+1) = log_population(i) &
            + log(ionization(i)) - log(recombination(i))
    end do
    fractions(lower:upper) = exp(log_population(lower:upper) &
                                    - maxval(log_population(lower:upper)))
    normalization = sum(fractions(lower:upper))
    fractions(lower:upper) = fractions(lower:upper)/normalization
    status = 0
  end subroutine adjacent_ion_fractions
end module ion_stage_equilibrium_mod
