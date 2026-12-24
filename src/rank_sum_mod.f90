!---------------------------------------------------------------------------
! MoCHII: sums and copies of leaf arrays over the processes of MPI_COMM_WORLD.
!
! Every process holds its own copy of the grid (grid_array_mod).  All routines
! are collective, are called outside OpenMP parallel regions, and send at most
! SUM_CHUNK values at a time, so that an array may hold more than 2^31 values.
!   sum_over_ranks(scores, total)   total = sum of scores, on every rank;
!                                   scores is unchanged
!   sum_to_all_ranks(array)         array = its sum, on every rank
!   sum_to_root(array)              array = its sum on rank 0; on the others
!                                   it keeps their own contribution
!   mark_on_any_rank(marks)         a mark set (1) on any rank is set on every rank
!   complete_cyclic_elements(array) every element from the rank that solved it
!   copy_from_root(array)           array of rank 0 on every rank
!   largest_change_over_ranks(...)  the largest change and the leaf that holds it
!---------------------------------------------------------------------------
module rank_sum_mod
  use utility, only : abort_run
  use iso_fortran_env, only : real64, int8, int64
  use mpi
  implicit none
  private

  public :: sum_over_ranks, sum_to_all_ranks, sum_to_root, complete_cyclic_elements
  public :: largest_change_over_ranks, mark_on_any_rank, copy_from_root

  integer(int64), parameter :: SUM_CHUNK = 16777216_int64

  interface sum_over_ranks
    module procedure sum_over_ranks_1d, sum_over_ranks_2d, sum_over_ranks_3d
  end interface
  interface sum_to_all_ranks
    module procedure sum_to_all_ranks_1d, sum_to_all_ranks_2d, sum_to_all_ranks_3d
  end interface
  interface sum_to_root
    module procedure sum_to_root_1d, sum_to_root_2d
    module procedure sum_to_root_3d, sum_to_root_4d
  end interface

contains

  subroutine sum_values(scores, total, n)
    integer(int64), intent(in)  :: n
    real(real64),   intent(in)  :: scores(n)
    real(real64),   intent(out) :: total(n)
    integer(int64) :: i0
    integer :: m, ierr
    i0 = 1_int64
    do while (i0 <= n)
       m = int(min(SUM_CHUNK, n - i0 + 1_int64))
       call MPI_ALLREDUCE(scores(i0), total(i0), m, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
       i0 = i0 + int(m, int64)
    end do
  end subroutine sum_values

  subroutine sum_in_place(values, n)
    integer(int64), intent(in)    :: n
    real(real64),   intent(inout) :: values(n)
    integer(int64) :: i0
    integer :: m, ierr
    i0 = 1_int64
    do while (i0 <= n)
       m = int(min(SUM_CHUNK, n - i0 + 1_int64))
       call MPI_ALLREDUCE(MPI_IN_PLACE, values(i0), m, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
       i0 = i0 + int(m, int64)
    end do
  end subroutine sum_in_place

  subroutine sum_at_root(values, n)
    integer(int64), intent(in)    :: n
    real(real64),   intent(inout) :: values(n)
    real(real64) :: unused(1)
    integer(int64) :: i0
    integer :: m, rank, ierr
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    i0 = 1_int64
    do while (i0 <= n)
       m = int(min(SUM_CHUNK, n - i0 + 1_int64))
       if (rank == 0) then
          call MPI_REDUCE(MPI_IN_PLACE, values(i0), m, MPI_REAL8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
       else
          call MPI_REDUCE(values(i0), unused, m, MPI_REAL8, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
       end if
       i0 = i0 + int(m, int64)
    end do
  end subroutine sum_at_root

  subroutine sum_over_ranks_1d(scores, total)
    real(real64), contiguous, intent(in)  :: scores(:)
    real(real64), contiguous, intent(out) :: total(:)
    if (any(shape(scores) /= shape(total))) call abort_run('sum_over_ranks: shapes differ')
    call sum_values(scores, total, size(scores, kind=int64))
  end subroutine sum_over_ranks_1d

  subroutine sum_over_ranks_2d(scores, total)
    real(real64), contiguous, intent(in)  :: scores(:,:)
    real(real64), contiguous, intent(out) :: total(:,:)
    if (any(shape(scores) /= shape(total))) call abort_run('sum_over_ranks: shapes differ')
    call sum_values(scores, total, size(scores, kind=int64))
  end subroutine sum_over_ranks_2d

  subroutine sum_over_ranks_3d(scores, total)
    real(real64), contiguous, intent(in)  :: scores(:,:,:)
    real(real64), contiguous, intent(out) :: total(:,:,:)
    if (any(shape(scores) /= shape(total))) call abort_run('sum_over_ranks: shapes differ')
    call sum_values(scores, total, size(scores, kind=int64))
  end subroutine sum_over_ranks_3d

  subroutine copy_from_root(array)
    real(real64), contiguous, intent(inout) :: array(:)
    integer(int64) :: i0, n
    integer :: m, ierr
    n = size(array, kind=int64)
    i0 = 1_int64
    do while (i0 <= n)
       m = int(min(SUM_CHUNK, n - i0 + 1_int64))
       call MPI_BCAST(array(i0), m, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       i0 = i0 + int(m, int64)
    end do
  end subroutine copy_from_root

  subroutine mark_on_any_rank(marks)
    integer(int8), contiguous, intent(inout) :: marks(:)
    integer(int64) :: i0, n
    integer :: m, ierr
    n = size(marks, kind=int64)
    i0 = 1_int64
    do while (i0 <= n)
       m = int(min(SUM_CHUNK, n - i0 + 1_int64))
       call MPI_ALLREDUCE(MPI_IN_PLACE, marks(i0), m, MPI_BYTE, MPI_BOR, MPI_COMM_WORLD, ierr)
       i0 = i0 + int(m, int64)
    end do
  end subroutine mark_on_any_rank

  subroutine sum_to_all_ranks_1d(array)
    real(real64), contiguous, intent(inout) :: array(:)
    call sum_in_place(array, size(array, kind=int64))
  end subroutine sum_to_all_ranks_1d

  subroutine sum_to_all_ranks_2d(array)
    real(real64), contiguous, intent(inout) :: array(:,:)
    call sum_in_place(array, size(array, kind=int64))
  end subroutine sum_to_all_ranks_2d

  subroutine sum_to_all_ranks_3d(array)
    real(real64), contiguous, intent(inout) :: array(:,:,:)
    call sum_in_place(array, size(array, kind=int64))
  end subroutine sum_to_all_ranks_3d

  subroutine sum_to_root_1d(array)
    real(real64), contiguous, intent(inout) :: array(:)
    call sum_at_root(array, size(array, kind=int64))
  end subroutine sum_to_root_1d

  subroutine sum_to_root_2d(array)
    real(real64), contiguous, intent(inout) :: array(:,:)
    call sum_at_root(array, size(array, kind=int64))
  end subroutine sum_to_root_2d

  subroutine sum_to_root_3d(array)
    real(real64), contiguous, intent(inout) :: array(:,:,:)
    call sum_at_root(array, size(array, kind=int64))
  end subroutine sum_to_root_3d

  subroutine sum_to_root_4d(array)
    real(real64), contiguous, intent(inout) :: array(:,:,:,:)
    call sum_at_root(array, size(array, kind=int64))
  end subroutine sum_to_root_4d

  !--- Element i was solved by rank mod(i - 1, number of ranks) alone (the
  !--- division of the leaves in gas_state_mod); the other ranks still hold
  !--- its old value.  They set it to zero and the sum over the ranks is then
  !--- the solved value, unchanged.
  subroutine complete_cyclic_elements(array)
    real(real64), contiguous, intent(inout) :: array(:)
    integer(int64) :: i
    integer :: rank, nproc, ierr
    call MPI_COMM_SIZE(MPI_COMM_WORLD, nproc, ierr)
    if (nproc == 1) return
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    do i = 1_int64, size(array, kind=int64)
       if (modulo(i - 1_int64, int(nproc, int64)) /= int(rank, int64)) array(i) = 0.0_real64
    end do
    call sum_in_place(array, size(array, kind=int64))
  end subroutine complete_cyclic_elements

  !--- largest: the largest |change| among the leaves this rank solved, leaf:
  !--- the leaf that holds it (0 = no leaf changed), signed_change: the change
  !--- with its sign.  Returned on every rank: those of the whole grid; of
  !--- equal changes the one in the leaf of the lowest number, so that the
  !--- result does not depend on how the leaves are divided.
  subroutine largest_change_over_ranks(largest, leaf, signed_change)
    real(real64), intent(inout) :: largest, signed_change
    integer,      intent(inout) :: leaf
    real(real64) :: pair(2)
    integer :: nproc, ierr
    pair = [largest, real(leaf, real64)]
    if (leaf == 0) pair = [0.0_real64, huge(1.0_real64)]
    !--- of equal first values MPI_MAXLOC returns the smaller second one
    call MPI_ALLREDUCE(MPI_IN_PLACE, pair, 1, MPI_2DOUBLE_PRECISION, MPI_MAXLOC, &
                       MPI_COMM_WORLD, ierr)
    largest = pair(1)
    if (pair(2) >= huge(1.0_real64)) then
       leaf = 0;  signed_change = 0.0_real64
       return
    end if
    leaf = nint(pair(2))
    call MPI_COMM_SIZE(MPI_COMM_WORLD, nproc, ierr)
    call MPI_BCAST(signed_change, 1, MPI_REAL8, mod(leaf - 1, nproc), MPI_COMM_WORLD, ierr)
  end subroutine largest_change_over_ranks

end module rank_sum_mod
