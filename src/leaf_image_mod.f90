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
!   write_leaf_array(file, values, status, exact)
!                             a complete array (leaf), (row, leaf) or
!                             (leaf, row), also one that is not contiguous in
!                             memory; the longer axis is taken in parts.
!                             exact = .true. keeps all bits of the values
!                             also with par%round_output (leaf positions and
!                             sizes, by which restart_file finds the leaves)
! Values that are computed for the file are written by their own routine with
! io_create_image, a loop over the parts, and io_write_image_part:
!   do first = 1, nleaf, leaf_part_size(nrow)
!      n = min(leaf_part_size(nrow), nleaf-first+1)
!---------------------------------------------------------------------------
module leaf_image_mod
  use iofile_mod, only : io_file_type, io_create_image, io_write_image_part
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
          part(i) = values(first+i-1)
       end do
       !$omp end parallel do
       call io_write_image_part(file, [nleaf], [first], [n], part, status, exact)
    end do
  end subroutine write_leaf_values

  subroutine write_leaf_rows_real64(file, values, status, exact)
    type(io_file_type), intent(inout) :: file
    real(real64),       intent(in)    :: values(:,:)
    integer,            intent(inout) :: status
    logical, optional,  intent(in)    :: exact
    real(real64), allocatable :: part(:,:)
    integer :: long, nrow, first, n, i, j
    long = maxloc(shape(values), 1);  nrow = size(values, 3-long)
    call io_create_image(file, shape(values), status)
    do first = 1, size(values,long), leaf_part_size(nrow)
       n = min(leaf_part_size(nrow), size(values,long)-first+1)
       if (long == 2) then
          allocate(part(nrow, n))
          !$omp parallel do schedule(static) private(i)
          do i = 1, n
             part(:,i) = values(:,first+i-1)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [1, first], [nrow, n], part, status, exact)
       else
          allocate(part(n, nrow))
          !$omp parallel do schedule(static) private(j)
          do j = 1, nrow
             part(:,j) = values(first:first+n-1,j)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [first, 1], [n, nrow], part, status, exact)
       end if
       deallocate(part)
    end do
  end subroutine write_leaf_rows_real64

  subroutine write_leaf_rows_real32(file, values, status, exact)
    type(io_file_type), intent(inout) :: file
    real(real32),       intent(in)    :: values(:,:)
    integer,            intent(inout) :: status
    logical, optional,  intent(in)    :: exact
    real(real64), allocatable :: part(:,:)
    integer :: long, nrow, first, n, i, j
    long = maxloc(shape(values), 1);  nrow = size(values, 3-long)
    call io_create_image(file, shape(values), status)
    do first = 1, size(values,long), leaf_part_size(nrow)
       n = min(leaf_part_size(nrow), size(values,long)-first+1)
       if (long == 2) then
          allocate(part(nrow, n))
          !$omp parallel do schedule(static) private(i)
          do i = 1, n
             part(:,i) = values(:,first+i-1)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [1, first], [nrow, n], part, status, exact)
       else
          allocate(part(n, nrow))
          !$omp parallel do schedule(static) private(j)
          do j = 1, nrow
             part(:,j) = values(first:first+n-1,j)
          end do
          !$omp end parallel do
          call io_write_image_part(file, shape(values), [first, 1], [n, nrow], part, status, exact)
       end if
       deallocate(part)
    end do
  end subroutine write_leaf_rows_real32

end module leaf_image_mod
