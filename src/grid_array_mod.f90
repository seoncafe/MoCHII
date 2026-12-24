!---------------------------------------------------------------------------
! MoCHII: storage of the arrays over the cells and leaves of the grid.
!
! A process holds one copy of the grid, which its OpenMP threads share; the
! processes of a run hold separate copies (one process on each node is the
! intended use).  The arrays are ordinary memory:
!   - aligned to 2 MiB and offered to the kernel for huge pages (Linux,
!     madvise), when they are at least that large;
!   - set to zero by the threads in equal contiguous parts, so that the pages
!     of a large array are spread over the memory of the processor sockets
!     (a page is placed where the thread that first writes it runs).
! allocate_grid_array gives a contiguous pointer with lower bounds 1 and all
! elements zero.  Release it with free_grid_array only, through a pointer to
! the whole array (not to a section).  An array without elements is allowed.
!---------------------------------------------------------------------------
module grid_array_mod
  use utility, only : abort_run
  use iso_c_binding, only : c_ptr, c_null_ptr, c_loc, c_f_pointer, c_int, c_size_t
  use iso_fortran_env, only : real32, real64, int8, int32, int64
  implicit none
  private

  public :: allocate_grid_array, free_grid_array

  interface allocate_grid_array
    module procedure allocate_1d_real64, allocate_2d_real64, allocate_3d_real64
    module procedure allocate_1d_int32, allocate_2d_int32, allocate_1d_int8
    module procedure allocate_2d_real32
  end interface
  interface free_grid_array
    module procedure free_1d_real64, free_2d_real64, free_3d_real64
    module procedure free_1d_int32, free_2d_int32, free_1d_int8
    module procedure free_2d_real32
  end interface

  integer(int64), parameter :: HUGE_PAGE_BYTES = 2097152_int64
  integer(int64), parameter :: CACHE_LINE_BYTES = 64_int64
  integer(c_int), parameter :: MADV_HUGEPAGE = 14_c_int      ! Linux <sys/mman.h>

  interface
    integer(c_int) function c_posix_memalign(address, alignment, bytes) bind(c, name='posix_memalign')
      import :: c_ptr, c_int, c_size_t
      type(c_ptr), intent(out) :: address
      integer(c_size_t), value :: alignment, bytes
    end function c_posix_memalign
    integer(c_int) function c_madvise(address, bytes, advice) bind(c, name='madvise')
      import :: c_ptr, c_int, c_size_t
      type(c_ptr), value :: address
      integer(c_size_t), value :: bytes
      integer(c_int), value :: advice
    end function c_madvise
    subroutine c_free(address) bind(c, name='free')
      import :: c_ptr
      type(c_ptr), value :: address
    end subroutine c_free
  end interface

contains

  integer(int64) function element_count(shape) result(n)
    integer, intent(in) :: shape(:)
    integer :: k
    if (any(shape < 0)) call abort_run('allocate_grid_array: negative extent')
    n = 1_int64
    do k = 1, size(shape)
       if (shape(k) > 0) then
          if (n > huge(n)/int(shape(k), int64)) call abort_run('allocate_grid_array: element count overflow')
       end if
       n = n*int(shape(k), int64)
    end do
  end function element_count

  !--- n > 0 elements of item_bytes each, all bits zero (0.0 and 0)
  function zeroed_storage(n, item_bytes) result(base)
    integer(int64), intent(in) :: n, item_bytes
    type(c_ptr) :: base
    integer(int32), pointer, contiguous :: words(:)
    integer(int64) :: bytes, rounded, alignment, nwords, block_words, nblock, k
    integer(c_int) :: status
    character(len=80) :: message

    if (n > (huge(n) - HUGE_PAGE_BYTES)/item_bytes) call abort_run('allocate_grid_array: byte count overflow')
    bytes = n*item_bytes
    alignment = CACHE_LINE_BYTES
    if (bytes >= HUGE_PAGE_BYTES) alignment = HUGE_PAGE_BYTES
    rounded = ((bytes + alignment - 1_int64)/alignment)*alignment
    base = c_null_ptr
    status = c_posix_memalign(base, int(alignment, c_size_t), int(rounded, c_size_t))
    if (status /= 0) then
       write(message,'(a,f12.3,a)') 'cannot allocate a grid array of ', &
          real(rounded, real64)/1024.0_real64**3, ' GiB'
       call abort_run(trim(message))
    end if
#ifdef __linux__
    !--- advice only: a kernel without huge pages refuses it and the array
    !--- stays on ordinary pages
    if (alignment == HUGE_PAGE_BYTES) status = c_madvise(base, int(rounded, c_size_t), MADV_HUGEPAGE)
#endif
    nwords = rounded/4_int64
    block_words = alignment/4_int64
    nblock = rounded/alignment
    call c_f_pointer(base, words, [nwords])
    !$omp parallel do schedule(static) default(none) shared(words, nblock, block_words)
    do k = 1_int64, nblock
       words((k-1_int64)*block_words+1_int64 : k*block_words) = 0_int32
    end do
    !$omp end parallel do
  end function zeroed_storage

  subroutine allocate_1d_real64(array, shape)
    real(real64), pointer, contiguous, intent(inout) :: array(:)
    integer, intent(in) :: shape(1)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1)))
    else
       call c_f_pointer(zeroed_storage(n, 8_int64), array, shape)
    end if
  end subroutine allocate_1d_real64

  subroutine allocate_2d_real64(array, shape)
    real(real64), pointer, contiguous, intent(inout) :: array(:,:)
    integer, intent(in) :: shape(2)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1), shape(2)))
    else
       call c_f_pointer(zeroed_storage(n, 8_int64), array, shape)
    end if
  end subroutine allocate_2d_real64

  subroutine allocate_3d_real64(array, shape)
    real(real64), pointer, contiguous, intent(inout) :: array(:,:,:)
    integer, intent(in) :: shape(3)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1), shape(2), shape(3)))
    else
       call c_f_pointer(zeroed_storage(n, 8_int64), array, shape)
    end if
  end subroutine allocate_3d_real64

  subroutine allocate_2d_real32(array, shape)
    real(real32), pointer, contiguous, intent(inout) :: array(:,:)
    integer, intent(in) :: shape(2)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1), shape(2)))
    else
       call c_f_pointer(zeroed_storage(n, 4_int64), array, shape)
    end if
  end subroutine allocate_2d_real32

  subroutine allocate_1d_int32(array, shape)
    integer(int32), pointer, contiguous, intent(inout) :: array(:)
    integer, intent(in) :: shape(1)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1)))
    else
       call c_f_pointer(zeroed_storage(n, 4_int64), array, shape)
    end if
  end subroutine allocate_1d_int32

  subroutine allocate_2d_int32(array, shape)
    integer(int32), pointer, contiguous, intent(inout) :: array(:,:)
    integer, intent(in) :: shape(2)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1), shape(2)))
    else
       call c_f_pointer(zeroed_storage(n, 4_int64), array, shape)
    end if
  end subroutine allocate_2d_int32

  subroutine allocate_1d_int8(array, shape)
    integer(int8), pointer, contiguous, intent(inout) :: array(:)
    integer, intent(in) :: shape(1)
    integer(int64) :: n
    if (associated(array)) call abort_run('allocate_grid_array: pointer already associated')
    n = element_count(shape)
    if (n == 0_int64) then
       allocate(array(shape(1)))
    else
       call c_f_pointer(zeroed_storage(n, 1_int64), array, shape)
    end if
  end subroutine allocate_1d_int8

  !--- release and nullify; nothing to do for a pointer that is not associated
  subroutine free_1d_real64(array)
    real(real64), pointer, contiguous, intent(inout) :: array(:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1)))
    end if
    nullify(array)
  end subroutine free_1d_real64

  subroutine free_2d_real64(array)
    real(real64), pointer, contiguous, intent(inout) :: array(:,:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1,1)))
    end if
    nullify(array)
  end subroutine free_2d_real64

  subroutine free_3d_real64(array)
    real(real64), pointer, contiguous, intent(inout) :: array(:,:,:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1,1,1)))
    end if
    nullify(array)
  end subroutine free_3d_real64

  subroutine free_2d_real32(array)
    real(real32), pointer, contiguous, intent(inout) :: array(:,:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1,1)))
    end if
    nullify(array)
  end subroutine free_2d_real32

  subroutine free_1d_int32(array)
    integer(int32), pointer, contiguous, intent(inout) :: array(:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1)))
    end if
    nullify(array)
  end subroutine free_1d_int32

  subroutine free_2d_int32(array)
    integer(int32), pointer, contiguous, intent(inout) :: array(:,:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1,1)))
    end if
    nullify(array)
  end subroutine free_2d_int32

  subroutine free_1d_int8(array)
    integer(int8), pointer, contiguous, intent(inout) :: array(:)
    if (.not. associated(array)) return
    if (size(array, kind=int64) == 0_int64) then
       deallocate(array)
    else
       call c_free(c_loc(array(1)))
    end if
    nullify(array)
  end subroutine free_1d_int8

end module grid_array_mod
