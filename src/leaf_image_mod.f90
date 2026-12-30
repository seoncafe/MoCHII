!---------------------------------------------------------------------------
! MoCHII: arrays over the leaves written to an output file in parts.
!
! An array over the leaves can be as large as a tenth of the memory of the
! node, so no second copy of it is made: the values are gathered (and
! converted to 64-bit) for one part of the leaves at a time.
!   leaf_part_size(nrow)      leaves in a part of an array with nrow values
!                             for each leaf: at most PART_VALUES values (but
!                             at least 64 leaves), and a multiple of the 4096
!                             leaves or, with nrow > 1024, of the 64 leaves
!                             the chunks of an HDF5 file are made of
!                             (hdf5io_mod), so that a part is a set of whole
!                             chunks, which the threads compress
!   write_leaf_array(file, values, status, exact, leaf_axis)
!                             a complete array (leaf), (value, leaf) or, with
!                             leaf_axis = 1, (leaf, value), also one that is
!                             not contiguous in memory; the leaves are taken
!                             in parts.
!                             exact = .true. keeps all bits of the values
!                             also with par%round_output (leaf positions and
!                             sizes, by which restart_file finds the leaves)
! The files hold the leaves in the order of the input (raster order for the
! uniform grid, the order of the leaf file for an octree), which is not their
! order in memory: octree_mod::leaf_of_row(row) is the leaf of a row.
! Values that are computed for the file are written by their own routine with
! io_create_image, a loop over the parts, and io_write_image_part:
!   do first = 1, nleaf, leaf_part_size(nrow)
!      n = min(leaf_part_size(nrow), nleaf-first+1)
!      the leaves of this part are leaf_of_row(first), ..., leaf_of_row(first+n-1)
!---------------------------------------------------------------------------
module leaf_image_mod
  use iofile_mod, only : io_file_type, io_create_image, io_write_image_part
  use octree_mod, only : leaf_of_row
  use iso_fortran_env, only : real32, real64
  implicit none
  private
  public :: leaf_part_size, write_leaf_array

  integer, parameter :: PART_VALUES = 2**22, CHUNK_VECTOR = 4096, CHUNK_ROWS = 64

  interface write_leaf_array
     module procedure write_leaf_values, write_leaf_rows_real64, write_leaf_rows_real32
  end interface write_leaf_array

contains

  pure integer function leaf_part_size(nrow) result(n)
    integer, intent(in) :: nrow
    n = PART_VALUES/max(1, nrow)
    if (n >= CHUNK_VECTOR) then
       n = n - mod(n, CHUNK_VECTOR)
    else
       n = max(CHUNK_ROWS, n - mod(n, CHUNK_ROWS))
    end if
  end function leaf_part_size

  subroutine write_leaf_values(file, values, status, exact)
    type(io_file_type), intent(inout) :: file
    real(real64),       intent(in)    :: values(:)
    integer,            intent(inout) :: status
    logical, optional,  intent(in)    :: exact
    real(real64), allocatable :: part(:)
    integer :: nleaf, first, n, i
    nleaf = size(values)
    allocate(part(min(leaf_part_size(1), nleaf)))
    call io_create_image(file, [nleaf], status)
    do first = 1, nleaf, leaf_part_size(1)
       n = min(leaf_part_size(1), nleaf-first+1)
       !$omp parallel do schedule(static) private(i)
       do i = 1, n
          part(i) = values(leaf_of_row(first+i-1))
       end do
       !$omp end parallel do
       call io_write_image_part(file, [nleaf], [first], [n], part, status, exact)
    end do
  end subroutine write_leaf_values

  subroutine write_leaf_rows_real64(file, values, status, exact, leaf_axis)
    type(io_file_type), intent(inout) :: file
    real(real64),       intent(in)    :: values(:,:)
    integer,            intent(inout) :: status
    logical, optional,  intent(in)    :: exact
    integer, optional,  intent(in)    :: leaf_axis

    real(real64), allocatable :: part(:,:)
    integer :: axis, nleaf, nrow, first, n, i, il

    axis = 2
    if (present(leaf_axis)) axis = leaf_axis
    nleaf = size(values, axis)
    nrow  = size(values, 3-axis)

    call io_create_image(file, shape(values), status)
    do first = 1, nleaf, leaf_part_size(nrow)
       n = min(leaf_part_size(nrow), nleaf-first+1)
       if (axis == 2) then
          allocate(part(nrow, n))
          !$omp parallel do schedule(static) private(i)
          do i = 1, n
             part(:,i) = values(:,leaf_of_row(first+i-1))
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [1, first], [nrow, n], part, status, exact)
       else
          allocate(part(n, nrow))
          !$omp parallel do schedule(static) private(i, il)
          do i = 1, n
             il = leaf_of_row(first+i-1)
             part(i,:) = values(il,:)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [first, 1], [n, nrow], part, status, exact)
       end if
       deallocate(part)
    end do
  end subroutine write_leaf_rows_real64

  subroutine write_leaf_rows_real32(file, values, status, exact, leaf_axis)
    type(io_file_type), intent(inout) :: file
    real(real32),       intent(in)    :: values(:,:)
    integer,            intent(inout) :: status
    logical, optional,  intent(in)    :: exact
    integer, optional,  intent(in)    :: leaf_axis

    real(real64), allocatable :: part(:,:)
    integer :: axis, nleaf, nrow, first, n, i, il

    axis = 2
    if (present(leaf_axis)) axis = leaf_axis
    nleaf = size(values, axis)
    nrow  = size(values, 3-axis)

    call io_create_image(file, shape(values), status)
    do first = 1, nleaf, leaf_part_size(nrow)
       n = min(leaf_part_size(nrow), nleaf-first+1)
       if (axis == 2) then
          allocate(part(nrow, n))
          !$omp parallel do schedule(static) private(i)
          do i = 1, n
             part(:,i) = values(:,leaf_of_row(first+i-1))
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [1, first], [nrow, n], part, status, exact)
       else
          allocate(part(n, nrow))
          !$omp parallel do schedule(static) private(i, il)
          do i = 1, n
             il = leaf_of_row(first+i-1)
             part(i,:) = values(il,:)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [first, 1], [n, nrow], part, status, exact)
       end if
       deallocate(part)
    end do
  end subroutine write_leaf_rows_real32

end module leaf_image_mod
