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
    real(kind=wp) :: log_population(size(fractions)), normalization, ratio
    integer :: ns, first, last, lower, upper, nclosed, i, span
    logical :: closed

    fractions = 0.0_wp
    status = 1                       ! invalid input
    ns = size(fractions)
    if (ns < 1) return
    if (size(ionization) /= ns-1 .or. size(recombination) /= ns-1) return
    do i = 1, ns-1
       if (.not. valid_rate(ionization(i)) .or. .not. valid_rate(recombination(i))) return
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

    ! Populations by cumulative products of the rate ratios, the last one
    ! kept at 1 whenever it would grow, where the binary exponents of the
    ! ratios add up to less than the range of a real64 (no product of them
    ! can overflow or underflow).
    span = 0
    do i = lower, upper-1
       span = span + abs(exponent(ionization(i)) - exponent(recombination(i))) + 1
    end do
    if (span < 1000) then
       fractions(lower) = 1.0_wp
       normalization    = 1.0_wp
       do i = lower, upper-1
          if (ionization(i) <= recombination(i)) then
             fractions(i+1) = fractions(i)*(ionization(i)/recombination(i))
             normalization  = normalization + fractions(i+1)
          else
             ratio = (recombination(i)/ionization(i))/fractions(i)
             fractions(lower:i) = fractions(lower:i)*ratio
             fractions(i+1)     = 1.0_wp
             normalization      = normalization*ratio + 1.0_wp
          end if
       end do
       fractions(lower:upper) = fractions(lower:upper)/normalization
       status = 0
       return
    end if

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

  !--- finite and not negative.  Read from the bits: an exponent field of
  !--- all ones is an infinity or a NaN whatever the floating-point model of
  !--- the compiler assumes, and the library function is not inlined.
  pure logical function valid_rate(x)
    real(kind=wp), intent(in) :: x
    integer(kind=int64), parameter :: EXPONENT_BITS = int(z'7FF0000000000000', int64)
    valid_rate = iand(transfer(x, 0_int64), EXPONENT_BITS) /= EXPONENT_BITS .and. x >= 0.0_wp
  end function valid_rate
end module ion_stage_equilibrium_mod
