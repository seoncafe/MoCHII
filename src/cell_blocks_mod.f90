!---------------------------------------------------------------------------
! MoCHII: blocks of cells for the threads of a process.
!
! A loop over the cells first, first+stride, ... <= last is cut into blocks
! of consecutive members.  A block is computed by one thread, which keeps the
! sums of the block apart; the sums of the blocks are then added in the order
! of the blocks.  The blocks depend on the number of cells only, so the
! result does not depend on the number of threads or on which thread took
! which block.
!---------------------------------------------------------------------------
module cell_blocks_mod
  implicit none
  private

  public :: cell_block_count, cell_block_limits

  !--- smallest block [cells], and the largest number of blocks: the sums of
  !--- all blocks are held at once.  A loop whose cells are expensive or whose
  !--- sums are long passes its own two numbers (the same in both routines).
  integer, parameter :: MIN_CELLS = 64, MAX_BLOCKS = 65536

contains

  !--- number of members of first, first+stride, ... <= last
  pure integer function member_count(first, last, stride) result(n)
    integer, intent(in) :: first, last, stride
    n = 0
    if (last >= first) n = (last - first)/stride + 1
  end function member_count

  pure integer function cells_in_block(n, smallest, most) result(m)
    integer, intent(in) :: n
    integer, intent(in), optional :: smallest, most
    integer :: least, nmax
    least = MIN_CELLS;  nmax = MAX_BLOCKS
    if (present(smallest)) least = smallest
    if (present(most)) nmax = most
    m = max(least, (n - 1)/nmax + 1)
  end function cells_in_block

  pure integer function cell_block_count(first, last, stride, smallest, most) result(nblock)
    integer, intent(in) :: first, last, stride
    integer, intent(in), optional :: smallest, most
    integer :: n
    n = member_count(first, last, stride)
    nblock = 0
    if (n > 0) nblock = (n - 1)/cells_in_block(n, smallest, most) + 1
  end function cell_block_count

  !--- first and last cell of block ib = 1 .. cell_block_count; the stride
  !--- inside a block is that of the whole loop
  pure subroutine cell_block_limits(first, last, stride, ib, block_first, block_last, &
                                    smallest, most)
    integer, intent(in)  :: first, last, stride, ib
    integer, intent(out) :: block_first, block_last
    integer, intent(in), optional :: smallest, most
    integer :: n, m
    n = member_count(first, last, stride)
    m = cells_in_block(n, smallest, most)
    block_first = first + (ib - 1)*m*stride
    block_last  = first + (min(ib*m, n) - 1)*stride
  end subroutine cell_block_limits

end module cell_blocks_mod
