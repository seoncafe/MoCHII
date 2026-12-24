! MoCHII: copied from MoCafe_v2.00/src/hdf5io_mod.f90 (2026-07-11)
module hdf5io_mod
!
! Serial HDF5 backend for the iofile_mod facade. Mirrors fitsio_mod's verb
! set: hdf5_open_new/old/close, hdf5_move_to_next_section,
! hdf5_put_keyword/get_keyword, hdf5_get_column_number,
! hdf5_read_image/append_image, hdf5_read_table_column/append_table_column.
!
! Schema:
!   /section_001/data           -- N-D image dataset (image-style HDU)
!   /section_002/<colname>      -- 1-D table columns (BinTable-style HDU)
!   /section_NNN/@<key>         -- attributes (FITS keywords)
!   /                           -- root attributes (DATE, etc.)
!
! EXTNAME keyword written to a section renames its group to /<EXTNAME>/.
!
! Current limitations:
!   - out_merge (read-old + sum + write-new) is not supported when both
!     ends are HDF5; io_open_old works for plain reads only.
!   - hsize_t / hid_t are assumed to be 8-byte integers (true of HDF5 2;
!     H5f90i_gen.h maps both to 8-byte kinds).
!   - HDF5 2 is needed (H5Dread_chunk2).
!
#ifdef HDF5
  use hdf5
#endif
  use, intrinsic :: iso_fortran_env, only: real32, real64, int8, int32, int64
  use, intrinsic :: iso_c_binding, only: c_int, c_int32_t, c_size_t, c_long
  implicit none
  private

  ! Initial capacity only; image observers and ion lists can exceed it.
  integer, parameter, public :: HDF5_MAX_SECTIONS = 128
  integer, parameter, public :: HDF5_MAX_COLS     = 32
  integer, parameter, public :: HDF5_NAME_LEN     = 64

  type, public :: hdf5_state_type
     integer(int64) :: file_id    = -1_int64
     integer(int64) :: cur_group  = -1_int64
     integer        :: nsections  = 0
     integer        :: cur_idx    = 0    ! 1-based active section
     character(len=HDF5_NAME_LEN), allocatable :: section_names(:)
     integer, allocatable :: ncols(:)
     character(len=HDF5_NAME_LEN), allocatable :: col_names(:,:)
     logical        :: writable   = .false.
  end type hdf5_state_type

  public :: hdf5_init, hdf5_finalize
  public :: hdf5_open_new, hdf5_open_old, hdf5_close, hdf5_move_to_next_section
  public :: hdf5_get_column_number
  public :: hdf5_put_key_logical, hdf5_put_key_real32, hdf5_put_key_real64
  public :: hdf5_put_key_int32,   hdf5_put_key_int64,  hdf5_put_key_string
  public :: hdf5_get_key_logical, hdf5_get_key_real32, hdf5_get_key_real64
  public :: hdf5_get_key_int32,   hdf5_get_key_int64,  hdf5_get_key_string
  public :: hdf5_read_1D_real32,  hdf5_read_2D_real32,  hdf5_read_3D_real32,  hdf5_read_4D_real32
  public :: hdf5_read_1D_real64,  hdf5_read_2D_real64,  hdf5_read_3D_real64,  hdf5_read_4D_real64
  public :: hdf5_append_1D_real32,hdf5_append_2D_real32,hdf5_append_3D_real32,hdf5_append_4D_real32
  public :: hdf5_append_1D_real64,hdf5_append_2D_real64,hdf5_append_3D_real64,hdf5_append_4D_real64
  public :: hdf5_append_5D_real64
  public :: hdf5_create_image, hdf5_write_image_part, hdf5_read_image_part
  public :: hdf5_append_1D_int32, hdf5_append_2D_int32, hdf5_append_3D_int32, hdf5_append_4D_int32
  public :: hdf5_read_table_column_real32, hdf5_read_table_column_real64
  public :: hdf5_read_table_column_int32,  hdf5_read_table_column_int64
  public :: hdf5_append_table_column_real32, hdf5_append_table_column_real64
  public :: hdf5_append_table_column_int32,  hdf5_append_table_column_int64

  integer, parameter, public :: HDF5_ERR_OK         = 0
  integer, parameter, public :: HDF5_ERR_NOT_BUILT  = -9001
  integer, parameter, public :: HDF5_ERR_TOO_MANY   = -9002
  integer, parameter, public :: HDF5_ERR_NOT_FOUND  = -9003
  integer, parameter, public :: HDF5_ERR_UNSUPPORTED= -9004
  integer, parameter, public :: HDF5_ERR_BACKEND    = -9005
  !--- the dataset's rank or extents differ from the destination array
  integer, parameter, public :: HDF5_ERR_SHAPE      = -9006

#ifdef HDF5
  !--- the C routines that write, measure and read one compressed chunk of a
  !--- dataset (HDF5) and that compress and expand it (zlib, thread-safe)
  interface
     integer(c_int) function H5Dwrite_chunk(dset, dxpl, filters, offset, nbyte, buf) bind(c, name='H5Dwrite_chunk')
       import :: c_int, c_int32_t, c_size_t, hid_t, hsize_t, int8
       integer(hid_t),     value      :: dset, dxpl
       integer(c_int32_t), value      :: filters
       integer(hsize_t),   intent(in) :: offset(*)
       integer(c_size_t),  value      :: nbyte
       integer(int8),      intent(in) :: buf(*)
     end function H5Dwrite_chunk
     integer(c_int) function H5Dget_chunk_storage_size(dset, offset, nbyte) bind(c, name='H5Dget_chunk_storage_size')
       import :: c_int, hid_t, hsize_t
       integer(hid_t),   value       :: dset
       integer(hsize_t), intent(in)  :: offset(*)
       integer(hsize_t), intent(out) :: nbyte
     end function H5Dget_chunk_storage_size
     integer(c_int) function H5Dread_chunk2(dset, dxpl, offset, filters, buf, nbyte) bind(c, name='H5Dread_chunk2')
       import :: c_int, c_int32_t, c_size_t, hid_t, hsize_t, int8
       integer(hid_t),     value         :: dset, dxpl
       integer(hsize_t),   intent(in)    :: offset(*)
       integer(c_int32_t), intent(out)   :: filters
       integer(int8),      intent(inout) :: buf(*)
       integer(c_size_t),  intent(inout) :: nbyte
     end function H5Dread_chunk2
     integer(c_long) function compressBound(nbyte) bind(c, name='compressBound')
       import :: c_long
       integer(c_long), value :: nbyte
     end function compressBound
     integer(c_int) function compress2(dest, ndest, source, nsource, level) bind(c, name='compress2')
       import :: c_int, c_long, int8
       integer(int8),   intent(inout) :: dest(*)
       integer(c_long), intent(inout) :: ndest
       integer(int8),   intent(in)    :: source(*)
       integer(c_long), value         :: nsource
       integer(c_int),  value         :: level
     end function compress2
     integer(c_int) function uncompress(dest, ndest, source, nsource) bind(c, name='uncompress')
       import :: c_int, c_long, int8
       integer(int8),   intent(inout) :: dest(*)
       integer(c_long), intent(inout) :: ndest
       integer(int8),   intent(in)    :: source(*)
       integer(c_long), value         :: nsource
     end function uncompress
  end interface

  logical :: hdf5_initialized = .false.

  !--- the most values in a chunk of an image_part dataset that is compressed or
  !--- expanded here (each thread holds one)
  integer, parameter :: CHUNK_VALUES = 16384
#endif

contains

#ifdef HDF5
  ! Preserve the first HDF5 error.  Cleanup calls use their own ierr and may
  ! add an error only when no earlier operation has failed.
  subroutine record_hdf5_error(status, ierr)
    integer, intent(inout) :: status
    integer, intent(in)    :: ierr
    if (ierr /= 0 .and. status == 0) status = HDF5_ERR_BACKEND
  end subroutine record_hdf5_error

!=============================================================================
!  Lifecycle
!=============================================================================
  subroutine hdf5_init(status)
    integer, intent(inout) :: status
    integer :: ierr
    if (status /= 0) return
    if (.not. hdf5_initialized) then
       call h5open_f(ierr)
       call record_hdf5_error(status, ierr)
       if (status /= 0) return
       !-- Silence HDF5's automatic stack-trace dumps on errors.  We check
       !   the Fortran ierr from every call ourselves and either recover
       !   (e.g. fall back from CRT_ORDER iteration to NAME iteration when
       !   the file wasn't written with creation-order tracking) or return
       !   HDF5_ERR_BACKEND to the caller.  Without this, every miss spews
       !   a 6-line H5E diagnostic to stderr.
       call h5eset_auto_f(0, ierr)
       call record_hdf5_error(status, ierr)
       if (status /= 0) then
          call h5close_f(ierr)
          return
       endif
       hdf5_initialized = .true.
    endif
  end subroutine hdf5_init

  subroutine hdf5_finalize(status)
    integer, intent(inout) :: status
    integer :: ierr
    if (hdf5_initialized) then
       call h5close_f(ierr)
       hdf5_initialized = .false.
       call record_hdf5_error(status, ierr)
    endif
  end subroutine hdf5_finalize

!=============================================================================
!  Internal helpers
!=============================================================================
  function next_section_name(state) result(nm)
    type(hdf5_state_type), intent(in) :: state
    character(len=HDF5_NAME_LEN) :: nm
    write(nm, '(a,i0.3)') 'section_', state%nsections + 1
  end function next_section_name

  subroutine create_group_tracked(parent_id, path, gid, ierr)
    !-------------------------------------------------------------------------
    ! Create a group whose link-table records the creation order of its
    ! children.  Without this, the alphabetical default index leaks out into
    ! Python (`h5py` iteration), and table-column readers see Jin/Jout/Xfreq
    ! in alphabetical order instead of the order LaRT wrote them.
    !-------------------------------------------------------------------------
    integer(hid_t),    intent(in)  :: parent_id
    character(len=*),  intent(in)  :: path
    integer(hid_t),    intent(out) :: gid
    integer,           intent(out) :: ierr
    integer(hid_t) :: gcpl
    integer :: ierr_close
    gid = -1_hid_t
    gcpl = -1_hid_t
    call h5pcreate_f(H5P_GROUP_CREATE_F, gcpl, ierr)
    if (ierr == 0) then
       call h5pset_link_creation_order_f(gcpl, &
            ior(H5P_CRT_ORDER_TRACKED_F, H5P_CRT_ORDER_INDEXED_F), ierr)
    endif
    if (ierr == 0) then
       call h5gcreate_f(parent_id, trim(path), gid, ierr, gcpl_id=gcpl)
    else
       ! Creation-order tracking is optional; retry with default properties.
       call h5gcreate_f(parent_id, trim(path), gid, ierr)
    endif
    if (gcpl >= 0_hid_t) then
       call h5pclose_f(gcpl, ierr_close)
       if (ierr == 0 .and. ierr_close /= 0) ierr = ierr_close
    endif
  end subroutine create_group_tracked

  subroutine reserve_sections(state, required)
    type(hdf5_state_type), intent(inout) :: state
    integer, intent(in) :: required
    integer :: old, capacity
    integer, allocatable :: counts(:)
    character(len=HDF5_NAME_LEN), allocatable :: names(:), columns(:,:)
    old = 0
    if (allocated(state%section_names)) old = size(state%section_names)
    if (required <= old) return
    capacity = max(required, HDF5_MAX_SECTIONS, 2*old)
    allocate(names(capacity), counts(capacity), columns(HDF5_MAX_COLS,capacity))
    names = ''; counts = 0; columns = ''
    if (old > 0) then
       names(1:old) = state%section_names
       counts(1:old) = state%ncols
       columns(:,1:old) = state%col_names
    end if
    call move_alloc(names, state%section_names)
    call move_alloc(counts, state%ncols)
    call move_alloc(columns, state%col_names)
  end subroutine reserve_sections

  subroutine begin_new_section(state, status, group_id_out, name_out)
    !-------------------------------------------------------------------------
    ! Create a new group at the file root with an auto-generated name,
    ! register it in the section list, and set it as the current group.
    !-------------------------------------------------------------------------
    type(hdf5_state_type), intent(inout) :: state
    integer, intent(inout) :: status
    integer(hid_t), intent(out), optional :: group_id_out
    character(len=*), intent(out), optional :: name_out
    integer :: ierr, ierr_close
    integer(hid_t) :: gid
    character(len=HDF5_NAME_LEN) :: nm

    if (status /= 0) return
    call reserve_sections(state, state%nsections + 1)

    nm = next_section_name(state)
    call create_group_tracked(int(state%file_id, hid_t), '/'//trim(nm), gid, ierr)
    if (ierr /= 0) then
       status = HDF5_ERR_BACKEND
       return
    endif

    ! Close prior current group if it was a section group (not the file root)
    if (state%cur_group > 0 .and. state%cur_group /= state%file_id) then
       call h5gclose_f(int(state%cur_group, hid_t), ierr_close)
       if (ierr_close /= 0) then
          status = HDF5_ERR_BACKEND
          call h5gclose_f(gid, ierr_close)
          return
       endif
    endif

    state%nsections = state%nsections + 1
    state%section_names(state%nsections) = trim(nm)
    state%ncols(state%nsections) = 0
    state%cur_idx   = state%nsections
    state%cur_group = int(gid, int64)

    if (present(group_id_out)) group_id_out = gid
    if (present(name_out))     name_out     = trim(nm)
    status = 0
  end subroutine begin_new_section

  subroutine ensure_table_section(state, status)
    !-------------------------------------------------------------------------
    ! For table-column appends: if the current section already has at least
    ! one column, reuse it; otherwise create a new section.
    !-------------------------------------------------------------------------
    type(hdf5_state_type), intent(inout) :: state
    integer, intent(inout) :: status
    integer(hid_t) :: gid
    integer :: ierr
    if (status /= 0) return
    if (state%cur_idx >= 1 .and. state%cur_idx <= state%nsections) then
       if (state%ncols(state%cur_idx) > 0) then
          status = 0
          return
       endif
       ! Current section exists but has no columns yet — reuse it.
       status = 0
       return
    endif
    call begin_new_section(state, status, gid)
  end subroutine ensure_table_section

  function tdims_to_hsize(s) result(h)
    integer, intent(in) :: s
    integer(hsize_t) :: h
    h = int(s, hsize_t)
  end function tdims_to_hsize

  !---------------------------------------------------------------------------
  ! pick_bitpix64: resolve a bitpix=0 (auto) request given the array's
  ! dynamic range AND absolute magnitude. Rules:
  !   max_abs <= 0                  → -32 (all-zero array, nothing to lose)
  !   max_abs < tiny_f32            → -64 (even max would underflow float32)
  !   max_abs > huge_f32            → -64 (max would overflow float32)
  !   min_nz  < tiny_f32            → -64 (smallest non-zero underflows)
  !   max_abs / min_nz >= 1e6       → -64 (dynamic range exceeds float32)
  !   otherwise                     → -32 (float32 storage is enough)
  ! Here tiny_f32 = 1.175e-38 (smallest normal float32) and huge_f32 = 3.40e+38.
  !---------------------------------------------------------------------------
  function pick_bitpix64(max_abs, min_nz) result(bp)
    real(real64), intent(in) :: max_abs, min_nz
    integer :: bp
    real(real64), parameter :: tiny_f32 = real(tiny(1.0_real32), real64)
    real(real64), parameter :: huge_f32 = real(huge(1.0_real32), real64)
    if (max_abs <= 0.0_real64) then
       bp = -32
    else if (max_abs < tiny_f32 .or. max_abs > huge_f32) then
       bp = -64
    else if (min_nz <= 0.0_real64) then
       bp = -32
    else if (min_nz < tiny_f32) then
       bp = -64
    else if (max_abs / min_nz >= 1.0e6_real64) then
       bp = -64
    else
       bp = -32
    endif
  end function pick_bitpix64

  function pick_bitpix32(max_abs, min_nz) result(bp)
    real(real32), intent(in) :: max_abs, min_nz
    integer :: bp
    real(real32), parameter :: tiny_f32 = tiny(1.0_real32)
    real(real32), parameter :: huge_f32 = huge(1.0_real32)
    if (max_abs <= 0.0_real32) then
       bp = -32
    else if (max_abs < tiny_f32 .or. max_abs > huge_f32) then
       bp = -64
    else if (min_nz <= 0.0_real32) then
       bp = -32
    else if (min_nz < tiny_f32) then
       bp = -64
    else if (max_abs / min_nz >= 1.0e6_real32) then
       bp = -64
    else
       bp = -32
    endif
  end function pick_bitpix32

  !---------------------------------------------------------------------------
  ! Build a dataset creation property list with chunking + gzip(level 4).
  ! Falls back to contiguous (no DCPL) when total elements <= 4096 — small
  ! datasets gain nothing from chunked storage and pay metadata overhead.
  ! Caller must close the returned dcpl with h5pclose_f when > 0.
  !---------------------------------------------------------------------------
  subroutine build_chunked_dcpl(ndim, dims, dcpl_id, use_chunked, ierr)
    integer,           intent(in)  :: ndim
    integer(hsize_t),  intent(in)  :: dims(:)
    integer(hid_t),    intent(out) :: dcpl_id
    logical,           intent(out) :: use_chunked
    integer,           intent(out) :: ierr
    integer(hsize_t) :: chunk_dims(ndim), total
    integer :: i
    integer, parameter :: CHUNK_MAX = 64
    integer, parameter :: SMALL_LIMIT = 4096

    ierr = 0
    dcpl_id = -1_hid_t
    use_chunked = .false.

    total = 1_hsize_t
    do i = 1, ndim
       total = total * dims(i)
    enddo
    if (total <= int(SMALL_LIMIT, hsize_t)) return     ! contiguous

    ! Pick chunk dims: min(dims(i), CHUNK_MAX) per axis.
    ! For 1-D large arrays, use a generous chunk (4096 elts).
    if (ndim == 1) then
       chunk_dims(1) = min(dims(1), int(SMALL_LIMIT, hsize_t))
    else
       do i = 1, ndim
          chunk_dims(i) = min(dims(i), int(CHUNK_MAX, hsize_t))
          if (chunk_dims(i) < 1_hsize_t) chunk_dims(i) = 1_hsize_t
       enddo
    endif

    call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
    if (ierr /= 0) return
    call h5pset_chunk_f(dcpl_id, ndim, chunk_dims, ierr)
    if (ierr /= 0) return
    call h5pset_deflate_f(dcpl_id, 4, ierr)   ! gzip level 4
    if (ierr /= 0) return
    use_chunked = .true.
  end subroutine build_chunked_dcpl

  subroutine write_dataset_real32_rank(group_id, name, array, dims, ndim, bitpix_out, status)
    !-------------------------------------------------------------------------
    ! Create an N-D dataset and write `array` to it.
    ! Datasets larger than 4096 elements are chunked + gzip(4); smaller ones
    ! are stored contiguous.  bitpix_out picks the on-disk type.
    !-------------------------------------------------------------------------
    integer(hid_t),    intent(in)    :: group_id
    character(len=*),  intent(in)    :: name
    real(real32),      intent(in)    :: array(*)
    integer(hsize_t),  intent(in)    :: dims(:)
    integer,           intent(in)    :: ndim
    integer,           intent(in)    :: bitpix_out
    integer,           intent(inout) :: status
    integer(hid_t) :: space_id, dset_id, dtype_id, dcpl_id
    integer :: ierr, ierr_dcpl, ierr_close
    logical :: chunked
    if (status /= 0) return
    space_id = -1_hid_t
    dset_id  = -1_hid_t
    dcpl_id  = -1_hid_t
    chunked  = .false.
    if (bitpix_out == -64) then
       dtype_id = H5T_NATIVE_DOUBLE
    else
       dtype_id = H5T_NATIVE_REAL
    endif
    call h5screate_simple_f(ndim, dims(1:ndim), space_id, ierr)
    if (ierr == 0) then
       call build_chunked_dcpl(ndim, dims, dcpl_id, chunked, ierr_dcpl)
       if (ierr_dcpl /= 0) ierr = ierr_dcpl
    endif
    if (ierr == 0) then
       if (chunked) then
          call h5dcreate_f(group_id, trim(name), dtype_id, space_id, dset_id, ierr, dcpl_id)
       else
          call h5dcreate_f(group_id, trim(name), dtype_id, space_id, dset_id, ierr)
       endif
    endif
    if (ierr == 0) call h5dwrite_f(dset_id, H5T_NATIVE_REAL, array, dims(1:ndim), ierr)
    call record_hdf5_error(status, ierr)
    if (dset_id >= 0_hid_t) then
       call h5dclose_f(dset_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (space_id >= 0_hid_t) then
       call h5sclose_f(space_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (dcpl_id >= 0_hid_t) then
       call h5pclose_f(dcpl_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine write_dataset_real32_rank

  subroutine write_dataset_real64_rank(group_id, name, array, dims, ndim, bitpix_out, status)
    integer(hid_t),    intent(in)    :: group_id
    character(len=*),  intent(in)    :: name
    real(real64),      intent(in)    :: array(*)
    integer(hsize_t),  intent(in)    :: dims(:)
    integer,           intent(in)    :: ndim
    integer,           intent(in)    :: bitpix_out
    integer,           intent(inout) :: status
    integer(hid_t) :: space_id, dset_id, dtype_id, dcpl_id
    integer :: ierr, ierr_dcpl, ierr_close
    logical :: chunked
    if (status /= 0) return
    space_id = -1_hid_t
    dset_id  = -1_hid_t
    dcpl_id  = -1_hid_t
    chunked  = .false.
    if (bitpix_out == -32) then
       dtype_id = H5T_NATIVE_REAL
    else
       dtype_id = H5T_NATIVE_DOUBLE
    endif
    call h5screate_simple_f(ndim, dims(1:ndim), space_id, ierr)
    if (ierr == 0) then
       call build_chunked_dcpl(ndim, dims, dcpl_id, chunked, ierr_dcpl)
       if (ierr_dcpl /= 0) ierr = ierr_dcpl
    endif
    if (ierr == 0) then
       if (chunked) then
          call h5dcreate_f(group_id, trim(name), dtype_id, space_id, dset_id, ierr, dcpl_id)
       else
          call h5dcreate_f(group_id, trim(name), dtype_id, space_id, dset_id, ierr)
       endif
    endif
    if (ierr == 0) call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array, dims(1:ndim), ierr)
    call record_hdf5_error(status, ierr)
    if (dset_id >= 0_hid_t) then
       call h5dclose_f(dset_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (space_id >= 0_hid_t) then
       call h5sclose_f(space_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (dcpl_id >= 0_hid_t) then
       call h5pclose_f(dcpl_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine write_dataset_real64_rank

  subroutine write_dataset_int32_rank(group_id, name, array, dims, ndim, status)
    integer(hid_t),    intent(in)    :: group_id
    character(len=*),  intent(in)    :: name
    integer(int32),    intent(in)    :: array(*)
    integer(hsize_t),  intent(in)    :: dims(:)
    integer,           intent(in)    :: ndim
    integer,           intent(inout) :: status
    integer(hid_t) :: space_id, dset_id, dcpl_id
    integer :: ierr, ierr_dcpl, ierr_close
    logical :: chunked
    if (status /= 0) return
    space_id = -1_hid_t
    dset_id  = -1_hid_t
    dcpl_id  = -1_hid_t
    chunked  = .false.
    call h5screate_simple_f(ndim, dims(1:ndim), space_id, ierr)
    if (ierr == 0) then
       call build_chunked_dcpl(ndim, dims, dcpl_id, chunked, ierr_dcpl)
       if (ierr_dcpl /= 0) ierr = ierr_dcpl
    endif
    if (ierr == 0) then
       if (chunked) then
          call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dset_id, ierr, dcpl_id)
       else
          call h5dcreate_f(group_id, trim(name), H5T_NATIVE_INTEGER, space_id, dset_id, ierr)
       endif
    endif
    if (ierr == 0) call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, array, dims(1:ndim), ierr)
    call record_hdf5_error(status, ierr)
    if (dset_id >= 0_hid_t) then
       call h5dclose_f(dset_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (space_id >= 0_hid_t) then
       call h5sclose_f(space_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (dcpl_id >= 0_hid_t) then
       call h5pclose_f(dcpl_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine write_dataset_int32_rank

!=============================================================================
!  Open / close
!=============================================================================
  subroutine hdf5_open_new(state, fname, status)
    type(hdf5_state_type), intent(out) :: state
    character(len=*),      intent(in)  :: fname
    integer,             intent(inout) :: status
    integer(hid_t) :: file_id, fcpl_id
    integer :: ierr, ierr_prop, ierr_close, ios, tmp_unit

    call hdf5_init(status)
    if (status /= 0) return

    ! Delete pre-existing file (matches fits_open_new semantics)
    open(newunit=tmp_unit, iostat=ios, file=trim(fname), status='old')
    if (ios == 0) then
       close(tmp_unit, status='delete', iostat=ios)
       if (ios /= 0) then
          status = HDF5_ERR_BACKEND
          return
       endif
    endif

    !-- Track link creation order on the root group so readers can iterate
    !   sections in the order they were written rather than alphabetically.
    fcpl_id = -1_hid_t
    file_id = -1_hid_t
    call h5pcreate_f(H5P_FILE_CREATE_F, fcpl_id, ierr_prop)
    if (ierr_prop == 0) then
       call h5pset_link_creation_order_f(fcpl_id, &
            ior(H5P_CRT_ORDER_TRACKED_F, H5P_CRT_ORDER_INDEXED_F), ierr_prop)
    endif
    if (ierr_prop == 0) then
       call h5fcreate_f(trim(fname), H5F_ACC_TRUNC_F, file_id, ierr, &
                        creation_prp=fcpl_id)
    else
       call h5fcreate_f(trim(fname), H5F_ACC_TRUNC_F, file_id, ierr)
    endif
    call record_hdf5_error(status, ierr)
    if (fcpl_id >= 0_hid_t) then
       call h5pclose_f(fcpl_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (status /= 0) then
       return
    endif
    state%file_id  = int(file_id, int64)
    state%cur_group= state%file_id     ! attributes go on root until first section
    state%cur_idx  = 0
    state%nsections= 0
    call reserve_sections(state, HDF5_MAX_SECTIONS)
    state%writable = .true.
    status = 0
  end subroutine hdf5_open_new

  subroutine hdf5_open_old(state, fname, status, writable)
    type(hdf5_state_type), intent(out) :: state
    character(len=*),      intent(in)  :: fname
    integer,             intent(inout) :: status
    logical, optional,     intent(in)  :: writable
    integer(hid_t) :: file_id
    integer :: ierr, ierr_close
    integer :: access_flag

    call hdf5_init(status)
    if (status /= 0) return

    access_flag = H5F_ACC_RDONLY_F
    if (present(writable)) then
       if (writable) access_flag = H5F_ACC_RDWR_F
    endif

    call h5fopen_f(trim(fname), access_flag, file_id, ierr)
    if (ierr /= 0) then
       status = HDF5_ERR_BACKEND
       return
    endif
    state%file_id = int(file_id, int64)

    ! Build the section list by iterating root group children in creation order.
    call collect_sections(state, status)
    if (status /= 0) then
       call h5fclose_f(file_id, ierr_close)
       state%file_id = -1_int64
       return
    endif

    state%writable  = (access_flag == H5F_ACC_RDWR_F)

    !--- Position the cursor to mirror FITS open_old semantics.
    !
    ! In FITS, after open, cur HDU = 1 (Primary). For image-primary writes
    ! (peel-off, sight-line), CFITSIO folds the first image into Primary, so
    ! HDU 1 already holds image data + keywords. For table-primary writes
    ! (spectrum), Primary stays empty and HDU 2 holds the BinTable+keywords;
    ! the caller does an explicit fits_move_to_next_hdu first.
    !
    ! To reproduce this in HDF5, auto-position cur_group at section 1 IFF
    ! section 1 looks image-primary (single dataset named 'data'); otherwise
    ! leave cur_group at root so the spectrum-style caller's first
    ! io_move_to_next_section call still lands on /Spectrum.
    if (state%nsections >= 1 .and. state%ncols(1) == 1 .and. &
        trim(state%col_names(1,1)) == 'data') then
       call h5gopen_f(int(state%file_id, hid_t), &
                      '/'//trim(state%section_names(1)), state%cur_group, ierr)
       if (ierr /= 0) then
          status = HDF5_ERR_BACKEND
          call h5fclose_f(file_id, ierr_close)
          state%file_id = -1_int64
          state%cur_group = -1_int64
          return
       endif
       state%cur_idx = 1
    else
       state%cur_idx   = 0
       state%cur_group = state%file_id
    endif
    status = 0
  end subroutine hdf5_open_old

  subroutine collect_sections(state, status)
    !-------------------------------------------------------------------------
    ! Walk the root group's children in creation order so the section list
    ! reflects the order they were written (matches FITS HDU sequence).
    !-------------------------------------------------------------------------
    type(hdf5_state_type), intent(inout) :: state
    integer, intent(inout) :: status
    integer(hsize_t) :: idx, nlinks_h
    integer :: ierr, ierr_close
    integer(size_t) :: name_size
    integer :: storage_type, nlinks, max_corder
    character(len=HDF5_NAME_LEN) :: nm
    integer(hid_t) :: gid, oid
    integer :: type_

    if (status /= 0) return
    call h5gget_info_f(int(state%file_id, hid_t), storage_type, nlinks, max_corder, ierr)
    call record_hdf5_error(status, ierr)
    if (status /= 0) return

    state%nsections = 0
    call reserve_sections(state, HDF5_MAX_SECTIONS)
    do idx = 0_hsize_t, int(nlinks - 1, hsize_t)
       name_size = HDF5_NAME_LEN
       nm = ''
       call h5lget_name_by_idx_f(int(state%file_id, hid_t), '/', &
                                 H5_INDEX_CRT_ORDER_F, H5_ITER_INC_F, &
                                 idx, nm, ierr, size=name_size)
       if (ierr /= 0) then
          ! Fall back: alphabetical index if creation order is unavailable.
          call h5lget_name_by_idx_f(int(state%file_id, hid_t), '/', &
                                    H5_INDEX_NAME_F, H5_ITER_INC_F, &
                                    idx, nm, ierr, size=name_size)
          call record_hdf5_error(status, ierr)
          if (status /= 0) return
       endif

       ! Skip non-group children at root (datasets, soft links, etc.)
       call h5oopen_f(int(state%file_id, hid_t), trim(nm), oid, ierr)
       call record_hdf5_error(status, ierr)
       if (status /= 0) return
       call h5iget_type_f(oid, type_, ierr)
       call record_hdf5_error(status, ierr)
       call h5oclose_f(oid, ierr_close)
       call record_hdf5_error(status, ierr_close)
       if (status /= 0) return
       if (type_ /= H5I_GROUP_F) cycle

       call reserve_sections(state, state%nsections + 1)
       state%nsections = state%nsections + 1
       state%section_names(state%nsections) = trim(nm)

       call h5gopen_f(int(state%file_id, hid_t), trim(nm), gid, ierr)
       call record_hdf5_error(status, ierr)
       if (status /= 0) return
       call list_datasets_in_group(gid, state, state%nsections, status)
       call h5gclose_f(gid, ierr_close)
       call record_hdf5_error(status, ierr_close)
       if (status /= 0) return
    enddo
  end subroutine collect_sections

  subroutine list_datasets_in_group(gid, state, sec_idx, status)
    integer(hid_t),        intent(in)    :: gid
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(in)    :: sec_idx
    integer,               intent(inout) :: status
    integer(hsize_t) :: k
    integer(size_t) :: name_size
    integer :: storage_type, nlinks, max_corder
    integer :: ierr, ierr_close, type_
    character(len=HDF5_NAME_LEN) :: dname
    integer(hid_t) :: oid

    if (status /= 0) return
    call h5gget_info_f(gid, storage_type, nlinks, max_corder, ierr)
    call record_hdf5_error(status, ierr)
    if (status /= 0) return

    state%ncols(sec_idx) = 0
    do k = 0_hsize_t, int(nlinks - 1, hsize_t)
       name_size = HDF5_NAME_LEN
       dname = ''
       call h5lget_name_by_idx_f(gid, '.', H5_INDEX_CRT_ORDER_F, H5_ITER_INC_F, &
                                 k, dname, ierr, size=name_size)
       if (ierr /= 0) then
          call h5lget_name_by_idx_f(gid, '.', H5_INDEX_NAME_F, H5_ITER_INC_F, &
                                    k, dname, ierr, size=name_size)
          call record_hdf5_error(status, ierr)
          if (status /= 0) return
       endif
       call h5oopen_f(gid, trim(dname), oid, ierr)
       call record_hdf5_error(status, ierr)
       if (status /= 0) return
       call h5iget_type_f(oid, type_, ierr)
       call record_hdf5_error(status, ierr)
       call h5oclose_f(oid, ierr_close)
       call record_hdf5_error(status, ierr_close)
       if (status /= 0) return
       if (type_ /= H5I_DATASET_F) cycle
       if (state%ncols(sec_idx) >= HDF5_MAX_COLS) then
          status = HDF5_ERR_TOO_MANY
          return
       endif
       state%ncols(sec_idx) = state%ncols(sec_idx) + 1
       state%col_names(state%ncols(sec_idx), sec_idx) = trim(dname)
    enddo
  end subroutine list_datasets_in_group

  subroutine hdf5_close(state, status)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(inout) :: status
    integer :: ierr
    if (state%cur_group > 0 .and. state%cur_group /= state%file_id) then
       call h5gclose_f(int(state%cur_group, hid_t), ierr)
       call record_hdf5_error(status, ierr)
    endif
    if (state%file_id > 0) then
       call h5fclose_f(int(state%file_id, hid_t), ierr)
       call record_hdf5_error(status, ierr)
    endif
    state%file_id   = -1_int64
    state%cur_group = -1_int64
    state%nsections = 0
    state%cur_idx   = 0
    state%writable  = .false.
  end subroutine hdf5_close

  subroutine hdf5_move_to_next_section(state, status, nstep)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: nstep
    integer :: step, target_idx, ierr
    integer(hid_t) :: gid
    if (status /= 0) return
    step = 1
    if (present(nstep)) then
       if (nstep >= 0) step = nstep
    endif
    target_idx = state%cur_idx + step
    if (target_idx < 1) target_idx = 1
    if (target_idx > state%nsections) then
       status = HDF5_ERR_NOT_FOUND
       return
    endif
    if (state%cur_group > 0 .and. state%cur_group /= state%file_id) then
       call h5gclose_f(int(state%cur_group, hid_t), ierr)
       if (ierr /= 0) then
          status = HDF5_ERR_BACKEND
          return
       endif
    endif
    call h5gopen_f(int(state%file_id, hid_t), &
                   '/'//trim(state%section_names(target_idx)), gid, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_BACKEND; return; endif
    state%cur_group = int(gid, int64)
    state%cur_idx   = target_idx
    status = 0
  end subroutine hdf5_move_to_next_section

!=============================================================================
!  Column lookup
!=============================================================================
  subroutine hdf5_get_column_number(state, colname, colnum, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: colname
    integer,               intent(out)   :: colnum
    integer,               intent(inout) :: status
    integer :: i
    colnum = 0
    if (status /= 0) return
    if (state%cur_idx < 1 .or. state%cur_idx > state%nsections) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    do i = 1, state%ncols(state%cur_idx)
       if (trim(state%col_names(i, state%cur_idx)) == trim(colname)) then
          colnum = i
          status = 0
          return
       endif
    enddo
    status = HDF5_ERR_NOT_FOUND
  end subroutine hdf5_get_column_number

!=============================================================================
!  Attribute write (= FITS put_keyword)
!=============================================================================
  subroutine attr_open_or_create(loc_id, name, dtype, attr_id, ierr)
    integer(hid_t),    intent(in)  :: loc_id
    character(len=*),  intent(in)  :: name
    integer(hid_t),    intent(in)  :: dtype
    integer(hid_t),    intent(out) :: attr_id
    integer,           intent(out) :: ierr
    integer(hid_t)   :: space_id
    integer(hsize_t) :: dims(1)
    logical :: exists
    integer :: ierr_close
    attr_id  = -1_hid_t
    space_id = -1_hid_t
    dims(1) = 1
    call h5aexists_f(loc_id, trim(name), exists, ierr)
    if (ierr == 0 .and. exists) then
       call h5adelete_f(loc_id, trim(name), ierr)
    endif
    if (ierr == 0) call h5screate_simple_f(1, dims, space_id, ierr)
    if (ierr == 0) call h5acreate_f(loc_id, trim(name), dtype, space_id, attr_id, ierr)
    if (space_id >= 0_hid_t) then
       call h5sclose_f(space_id, ierr_close)
       if (ierr == 0 .and. ierr_close /= 0) ierr = ierr_close
    endif
  end subroutine attr_open_or_create

  subroutine hdf5_put_key_logical(state, name, value, comment, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: name
    logical,               intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close, val_i
    if (status /= 0) return
    aid = -1_hid_t
    val_i = 0
    if (value) val_i = 1
    dims(1) = 1
    call attr_open_or_create(int(state%cur_group, hid_t), trim(name), H5T_NATIVE_INTEGER, aid, ierr)
    if (ierr == 0) call h5awrite_f(aid, H5T_NATIVE_INTEGER, val_i, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_logical

  subroutine hdf5_put_key_real32(state, name, value, comment, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: name
    real(real32),          intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    if (status /= 0) return
    aid = -1_hid_t
    dims(1) = 1
    call attr_open_or_create(int(state%cur_group, hid_t), trim(name), H5T_NATIVE_REAL, aid, ierr)
    if (ierr == 0) call h5awrite_f(aid, H5T_NATIVE_REAL, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_real32

  subroutine hdf5_put_key_real64(state, name, value, comment, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: name
    real(real64),          intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    if (status /= 0) return
    aid = -1_hid_t
    dims(1) = 1
    call attr_open_or_create(int(state%cur_group, hid_t), trim(name), H5T_NATIVE_DOUBLE, aid, ierr)
    if (ierr == 0) call h5awrite_f(aid, H5T_NATIVE_DOUBLE, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_real64

  subroutine hdf5_put_key_int32(state, name, value, comment, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: name
    integer(int32),        intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    if (status /= 0) return
    aid = -1_hid_t
    dims(1) = 1
    call attr_open_or_create(int(state%cur_group, hid_t), trim(name), H5T_NATIVE_INTEGER, aid, ierr)
    if (ierr == 0) call h5awrite_f(aid, H5T_NATIVE_INTEGER, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_int32

  subroutine hdf5_put_key_int64(state, name, value, comment, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: name
    integer(int64),        intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    if (status /= 0) return
    aid = -1_hid_t
    dims(1) = 1
    call attr_open_or_create(int(state%cur_group, hid_t), trim(name), H5T_STD_I64LE, aid, ierr)
    if (ierr == 0) call h5awrite_f(aid, H5T_STD_I64LE, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_int64

  subroutine hdf5_put_key_string(state, name, value, comment, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: name
    character(len=*),      intent(in)    :: value
    character(len=*),      intent(in)    :: comment
    integer,               intent(inout) :: status
    integer(hid_t) :: aid, tid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    integer(size_t) :: slen

    if (status /= 0) return
    aid = -1_hid_t
    tid = -1_hid_t

    ! Special-case EXTNAME: rename the current section group.
    if (trim(name) == 'EXTNAME' .or. trim(name) == 'extname') then
       call rename_current_section(state, trim(value), status)
       if (status /= 0) return
    endif

    slen = max(len_trim(value), 1)
    call h5tcopy_f(H5T_NATIVE_CHARACTER, tid, ierr)
    if (ierr == 0) call h5tset_size_f(tid, slen, ierr)
    dims(1) = 1
    if (ierr == 0) &
       call attr_open_or_create(int(state%cur_group, hid_t), trim(name), tid, aid, ierr)
    !--- an empty value would make h5awrite_f read 1 byte past a zero-length
    !--- string (garbage in the file); write a single space instead.
    if (ierr == 0 .and. len_trim(value) == 0) then
       call h5awrite_f(aid, tid, ' ', dims, ierr)
    else if (ierr == 0) then
       call h5awrite_f(aid, tid, trim(value), dims, ierr)
    endif
    call record_hdf5_error(status, ierr)
    if (aid >= 0_hid_t) then
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (tid >= 0_hid_t) then
       call h5tclose_f(tid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
  end subroutine hdf5_put_key_string

  subroutine rename_current_section(state, newname, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: newname
    integer,               intent(inout) :: status
    integer :: ierr, ierr_reopen
    character(len=HDF5_NAME_LEN) :: oldname
    if (status /= 0) return
    if (state%cur_idx < 1 .or. state%cur_idx > state%nsections) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    oldname = state%section_names(state%cur_idx)
    if (trim(oldname) == trim(newname)) return
    ! Close current group, rename via H5Lmove, reopen.
    if (state%cur_group > 0) then
       call h5gclose_f(int(state%cur_group, hid_t), ierr)
       if (ierr /= 0) then
          status = HDF5_ERR_BACKEND
          return
       endif
    endif
    call h5lmove_f(int(state%file_id, hid_t), '/'//trim(oldname), &
                   int(state%file_id, hid_t), '/'//trim(newname), ierr)
    if (ierr /= 0) then
       status = HDF5_ERR_BACKEND
       ! reopen the original to keep state consistent
       call h5gopen_f(int(state%file_id, hid_t), '/'//trim(oldname), &
                      state%cur_group, ierr_reopen)
       return
    endif
    state%section_names(state%cur_idx) = trim(newname)
    call h5gopen_f(int(state%file_id, hid_t), '/'//trim(newname), state%cur_group, ierr)
    call record_hdf5_error(status, ierr)
  end subroutine rename_current_section

!=============================================================================
!  Attribute read (= FITS get_keyword)
!=============================================================================
  subroutine attr_open(loc_id, name, attr_id, ierr)
    integer(hid_t),   intent(in)  :: loc_id
    character(len=*), intent(in)  :: name
    integer(hid_t),   intent(out) :: attr_id
    integer,          intent(out) :: ierr
    call h5aopen_f(loc_id, trim(name), attr_id, ierr)
  end subroutine attr_open

  !---------------------------------------------------------------------------
  ! naxis_from_dataset_shape: when a FITS keyword query asks for NAXIS / NAXIS1 /
  ! NAXIS2 / NAXIS3 / NAXIS4 and there is no such attribute on the current
  ! group, infer the answer from the 'data' dataset's shape.  This lets the
  ! existing read_fits_data code work unchanged when fed an HDF5 input file.
  ! Returns .true. if the name matched and dim_out was populated.
  !---------------------------------------------------------------------------
  function naxis_from_dataset_shape(state, name, dim_out) result(handled)
    type(hdf5_state_type), intent(in)  :: state
    character(len=*),      intent(in)  :: name
    integer(int64),        intent(out) :: dim_out
    logical :: handled
    integer(hid_t) :: dset_id, space_id
    integer(hsize_t) :: dims(7), maxdims(7)
    integer :: ndim, ierr, axis
    character(len=16) :: ukey
    integer :: i

    handled = .false.
    dim_out = 0_int64

    ! Uppercase the requested name for comparison.
    ukey = ''
    do i = 1, min(len_trim(name), 16)
       if (name(i:i) >= 'a' .and. name(i:i) <= 'z') then
          ukey(i:i) = char(ichar(name(i:i)) - 32)
       else
          ukey(i:i) = name(i:i)
       endif
    enddo

    if (trim(ukey) == 'NAXIS') then
       axis = 0   ! return rank
    else if (trim(ukey) == 'NAXIS1') then
       axis = 1
    else if (trim(ukey) == 'NAXIS2') then
       axis = 2
    else if (trim(ukey) == 'NAXIS3') then
       axis = 3
    else if (trim(ukey) == 'NAXIS4') then
       axis = 4
    else
       return   ! not a NAXIS query
    endif

    call h5dopen_f(int(state%cur_group, hid_t), 'data', dset_id, ierr)
    if (ierr /= 0) return   ! no fallback available; treat as NOT_FOUND
    call h5dget_space_f(dset_id, space_id, ierr)
    if (ierr /= 0) then
       call h5dclose_f(dset_id, ierr)
       return
    endif
    call h5sget_simple_extent_dims_f(space_id, dims, maxdims, ndim)
    call h5sclose_f(space_id, ierr)
    call h5dclose_f(dset_id, ierr)
    if (ndim < 0) return

    if (axis == 0) then
       dim_out = int(ndim, int64)
       handled = .true.
    else if (axis >= 1 .and. axis <= ndim) then
       dim_out = int(dims(axis), int64)
       handled = .true.
    endif
  end function naxis_from_dataset_shape

  subroutine hdf5_get_key_logical(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    logical,                    intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close, val_i
    value = .false.
    if (status /= 0) return
    dims(1) = 1
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    call h5aread_f(aid, H5T_NATIVE_INTEGER, val_i, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)
    if (status == 0) value = (val_i /= 0)
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_logical

  subroutine hdf5_get_key_real32(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    real(real32),               intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    value = 0.0_real32
    if (status /= 0) return
    dims(1) = 1
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    call h5aread_f(aid, H5T_NATIVE_REAL, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_real32

  subroutine hdf5_get_key_real64(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    real(real64),               intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    value = 0.0_real64
    if (status /= 0) return
    dims(1) = 1
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    call h5aread_f(aid, H5T_NATIVE_DOUBLE, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_real64

  subroutine hdf5_get_key_int32(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    integer(int32),             intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    integer(int64) :: naxis_val
    value = 0_int32
    if (status /= 0) return
    dims(1) = 1
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then
       ! NAXIS-style queries: the dataset shape answers them.
       if (naxis_from_dataset_shape(state, name, naxis_val)) then
          value  = int(naxis_val, int32)
          status = 0
          if (present(comment)) comment = ''
          return
       endif
       status = HDF5_ERR_NOT_FOUND
       return
    endif
    call h5aread_f(aid, H5T_NATIVE_INTEGER, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_int32

  subroutine hdf5_get_key_int64(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    integer(int64),             intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t) :: aid
    integer(hsize_t) :: dims(1)
    integer :: ierr, ierr_close
    integer(int64) :: naxis_val
    value = 0_int64
    if (status /= 0) return
    dims(1) = 1
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then
       if (naxis_from_dataset_shape(state, name, naxis_val)) then
          value  = naxis_val
          status = 0
          if (present(comment)) comment = ''
          return
       endif
       status = HDF5_ERR_NOT_FOUND
       return
    endif
    call h5aread_f(aid, H5T_STD_I64LE, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_int64

  subroutine hdf5_get_key_string(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    character(len=*),           intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    integer(hid_t)   :: aid, tid, atype
    integer(hsize_t) :: dims(1)
    integer          :: ierr, ierr_close, ii
    integer(size_t)  :: slen
    logical          :: is_vlen
    dims(1) = 1
    value = ''
    if (status /= 0) return
    call attr_open(int(state%cur_group, hid_t), trim(name), aid, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif

    !--- Detect variable-length string attributes (e.g. h5py's default
    !    string_dtype).  Reading vlen into a Fortran character buffer via
    !    h5aread_f returns garbage on most Fortran/HDF5 bindings, so we
    !    treat vlen as unreadable here and let the caller treat the value
    !    as missing.  External writers should write fixed-length strings
    !    (h5py: dtype=h5py.string_dtype(encoding='ascii', length=N) ).
    atype = -1_hid_t
    tid   = -1_hid_t
    call h5aget_type_f(aid, atype, ierr)
    if (ierr == 0) call h5tis_variable_str_f(atype, is_vlen, ierr)
    call record_hdf5_error(status, ierr)
    if (atype >= 0_hid_t) then
       call h5tclose_f(atype, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (status /= 0) then
       call h5aclose_f(aid, ierr_close)
       return
    endif
    if (is_vlen) then
       write(*,'(3a)') ' HDF5: WARNING -- string attribute ''', trim(name), &
            ''' is variable-length; LaRT requires fixed-length strings ' // &
            '(use h5py.string_dtype(length=N) when writing).  Skipping.'
       call h5aclose_f(aid, ierr_close)
       call record_hdf5_error(status, ierr_close)
       value = ''
       status = HDF5_ERR_NOT_FOUND
       if (present(comment)) comment = ''
       return
    end if

    !--- Fixed-length read: build a Fortran-buffer-sized fixed type.
    !    HDF5 NULL-pads strings shorter than the buffer; we strip those
    !    padding NULs below so callers can trim() normally.
    call h5tcopy_f(H5T_NATIVE_CHARACTER, tid, ierr)
    slen = int(len(value), size_t)
    if (slen < 1) slen = 1
    if (ierr == 0) call h5tset_size_f(tid, slen, ierr)
    if (ierr == 0) call h5aread_f(aid, tid, value, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (tid >= 0_hid_t) then
       call h5tclose_f(tid, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    call h5aclose_f(aid, ierr_close)
    call record_hdf5_error(status, ierr_close)

    do ii = 1, len(value)
       if (value(ii:ii) == char(0)) value(ii:ii) = ' '
    end do

    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_string

!=============================================================================
!  Image append (always goes into /section_NNN/data)
!=============================================================================
  subroutine hdf5_append_1D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32),          intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: gid
    integer :: bp
    real(real32) :: max_abs, min_nz
    bp = -32; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real32) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real32)
       else
          min_nz = 0.0_real32
       endif
       bp = pick_bitpix32(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array)
    call write_dataset_real32_rank(gid, 'data', array, dims, 1, bp, status)
  end subroutine hdf5_append_1D_real32

  subroutine hdf5_append_2D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32),          intent(in)    :: array(:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(2)
    integer(hid_t) :: gid
    integer :: bp
    real(real32) :: max_abs, min_nz
    bp = -32; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real32) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real32)
       else
          min_nz = 0.0_real32
       endif
       bp = pick_bitpix32(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    call write_dataset_real32_rank(gid, 'data', array, dims, 2, bp, status)
  end subroutine hdf5_append_2D_real32

  subroutine hdf5_append_3D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32),          intent(in)    :: array(:,:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(3)
    integer(hid_t) :: gid
    integer :: bp
    real(real32) :: max_abs, min_nz
    bp = -32; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real32) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real32)
       else
          min_nz = 0.0_real32
       endif
       bp = pick_bitpix32(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2); dims(3) = size(array,3)
    call write_dataset_real32_rank(gid, 'data', array, dims, 3, bp, status)
  end subroutine hdf5_append_3D_real32

  subroutine hdf5_append_4D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32),          intent(in)    :: array(:,:,:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(4)
    integer(hid_t) :: gid
    integer :: bp
    real(real32) :: max_abs, min_nz
    bp = -32; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real32) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real32)
       else
          min_nz = 0.0_real32
       endif
       bp = pick_bitpix32(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    call write_dataset_real32_rank(gid, 'data', array, dims, 4, bp, status)
  end subroutine hdf5_append_4D_real32

  subroutine hdf5_append_1D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64),          intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: gid
    integer :: bp
    real(real64) :: max_abs, min_nz
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array)
    call write_dataset_real64_rank(gid, 'data', array, dims, 1, bp, status)
  end subroutine hdf5_append_1D_real64

  subroutine hdf5_append_2D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64),          intent(in)    :: array(:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(2)
    integer(hid_t) :: gid
    integer :: bp
    real(real64) :: max_abs, min_nz
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    call write_dataset_real64_rank(gid, 'data', array, dims, 2, bp, status)
  end subroutine hdf5_append_2D_real64

  subroutine hdf5_append_3D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64),          intent(in)    :: array(:,:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(3)
    integer(hid_t) :: gid
    integer :: bp
    real(real64) :: max_abs, min_nz
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2); dims(3) = size(array,3)
    call write_dataset_real64_rank(gid, 'data', array, dims, 3, bp, status)
  end subroutine hdf5_append_3D_real64

  subroutine hdf5_append_4D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64),          intent(in)    :: array(:,:,:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(4)
    integer(hid_t) :: gid
    integer :: bp
    real(real64) :: max_abs, min_nz
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    call write_dataset_real64_rank(gid, 'data', array, dims, 4, bp, status)
  end subroutine hdf5_append_4D_real64

  subroutine hdf5_append_5D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64),          intent(in)    :: array(:,:,:,:,:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(5)
    integer(hid_t) :: gid
    integer :: bp
    real(real64) :: max_abs, min_nz
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    dims(5) = size(array,5)
    call write_dataset_real64_rank(gid, 'data', array, dims, 5, bp, status)
  end subroutine hdf5_append_5D_real64

  subroutine hdf5_append_1D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32),        intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: gid
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array)
    call write_dataset_int32_rank(gid, 'data', array, dims, 1, status)
  end subroutine hdf5_append_1D_int32

  subroutine hdf5_append_2D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32),        intent(in)    :: array(:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(2)
    integer(hid_t) :: gid
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    call write_dataset_int32_rank(gid, 'data', array, dims, 2, status)
  end subroutine hdf5_append_2D_int32

  subroutine hdf5_append_3D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32),        intent(in)    :: array(:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(3)
    integer(hid_t) :: gid
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2); dims(3) = size(array,3)
    call write_dataset_int32_rank(gid, 'data', array, dims, 3, status)
  end subroutine hdf5_append_3D_int32

  subroutine hdf5_append_4D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32),        intent(in)    :: array(:,:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(4)
    integer(hid_t) :: gid
    call begin_new_section(state, status, gid); if (status /= 0) return
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    call write_dataset_int32_rank(gid, 'data', array, dims, 4, status)
  end subroutine hdf5_append_4D_int32

!=============================================================================
!  An image of 64-bit reals too large to be held twice: hdf5_create_image makes
!  the section and its dataset, and each hdf5_write_image_part writes the block
!  of count(:) values that begins at start(:) (1-based) along each axis.
!  hdf5_read_image_part reads such a block of the current section.  An image
!  has one or two axes.
!
!  An image of more than 4096 values is stored in chunks (image_chunk), with the
!  bytes of the values of a chunk rearranged (HDF5's shuffle filter: the first
!  bytes of all values, then the second ones, ...) and gzip level 1.  Any HDF5
!  reader undoes both.  The library applies the filters on one thread.  A block
!  of whole chunks is therefore compressed here, by all OpenMP threads if the
!  code is compiled with OpenMP, and the chunks are handed to the library as
!  they are to be stored.  A block that is not made of whole chunks goes
!  through the library, as does a smaller image, which has neither chunks nor
!  filters.  Reading does the same, for every file whose chunks hold at most
!  CHUNK_VALUES values and are stored with gzip, with or without the
!  rearrangement.
!
!  With exact = .false. (par%round_output) values are stored with 24
!  significant bits (relative error <= 6e-8), which halves the file: the lower
!  bits of a Monte Carlo result are noise, and noise cannot be compressed.
!  They remain 64-bit reals, with their full range.  exact = .true. stores the
!  values as they are.
!=============================================================================
  subroutine hdf5_create_image(state, dims, status)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(in)    :: dims(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: extent(size(dims)), chunk(size(dims))
    integer(hid_t) :: gid, space_id, dset_id, dcpl_id
    integer :: ierr, ierr_close
    call begin_new_section(state, status, gid); if (status /= 0) return
    extent = dims
    dset_id = -1_hid_t
    call h5screate_simple_f(size(dims), extent, space_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_BACKEND; return; endif
    call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
    call record_hdf5_error(status, ierr)
    if (status == 0) then
       if (product(extent) > 4096_hsize_t) then
          chunk = image_chunk(dims)
          call h5pset_chunk_f(dcpl_id, size(dims), chunk, ierr);  call record_hdf5_error(status, ierr)
          call h5pset_shuffle_f(dcpl_id, ierr);                   call record_hdf5_error(status, ierr)
          call h5pset_deflate_f(dcpl_id, 1, ierr);                call record_hdf5_error(status, ierr)
       endif
       if (status == 0) then
          call h5dcreate_f(gid, 'data', H5T_NATIVE_DOUBLE, space_id, dset_id, ierr, dcpl_id)
          call record_hdf5_error(status, ierr)
       endif
       if (dset_id >= 0_hid_t) then
          call h5dclose_f(dset_id, ierr_close);  call record_hdf5_error(status, ierr_close)
       endif
       call h5pclose_f(dcpl_id, ierr_close);  call record_hdf5_error(status, ierr_close)
    endif
    call h5sclose_f(space_id, ierr_close);  call record_hdf5_error(status, ierr_close)
  end subroutine hdf5_create_image

  !--- The chunk of an image of shape dims.  The parts that leaf_image_mod
  !--- makes are multiples of 4096 leaves for up to 1024 values of a leaf, and
  !--- of 64 leaves beyond; the chunk divides them.  It holds at most
  !--- CHUNK_VALUES values, so that a part of 2^22 values keeps all threads busy.
  pure function image_chunk(dims) result(chunk)
    integer, intent(in) :: dims(:)
    integer :: chunk(size(dims)), long, nrow
    chunk = min(dims, 4096)
    if (size(dims) == 1) return
    long  = maxloc(dims, 1)
    nrow  = dims(3-long)
    chunk = min(dims, 64)
    if (nrow > 1024) return
    chunk(long) = 4096
    do while (chunk(long) > 64 .and. chunk(long)*chunk(3-long) > CHUNK_VALUES)
       chunk(long) = chunk(long)/2
    end do
    chunk(long) = min(dims(long), chunk(long))
  end function image_chunk

  !--- x with 24 significant bits
  elemental real(real64) function round_to_24_bits(x) result(y)
    real(real64), intent(in) :: x
    integer(int64), parameter :: DROPPED = 29_int64
    integer(int64) :: bits
    integer :: exponent_field
    !--- the test is on the bits: a comparison of a NaN is not reliable with
    !--- fast floating-point options.  0 and subnormal numbers have the field 0,
    !--- infinity and NaN 2047; the last binade (2046) could round to infinity
    bits = transfer(x, bits)
    exponent_field = int(ibits(bits, 52, 11))
    if (exponent_field > 0 .and. exponent_field < 2046) &
       bits = ishft(ishft(bits + ishft(1_int64, DROPPED-1), -DROPPED), DROPPED)
    y = transfer(bits, y)
  end function round_to_24_bits

  !--- How the image is stored: chunk(:) (1 for an absent second axis), gzip
  !--- level, and whether the bytes are rearranged.  whole: the block
  !--- (start, count) is made of complete chunks that the routines below can
  !--- compress or expand.  It is .false. for any other dataset, for chunks of
  !--- more than CHUNK_VALUES values (a file written by another program) and
  !--- where a query fails: the library then takes the block, and reports what
  !--- is wrong.
  subroutine chunks_of_block(dset_id, dims, start, count, chunk, level, shuffled, whole)
    integer(hid_t), intent(in)  :: dset_id
    integer,        intent(in)  :: dims(:), start(:), count(:)
    integer,        intent(out) :: chunk(2), level
    logical,        intent(out) :: shuffled, whole
    integer(hsize_t) :: chunk_dims(size(dims))
    integer(hid_t)   :: plist, dtype
    integer(size_t)  :: nvalue, name_length
    integer :: ierr, ierr_close, layout, nfilter, i, id(2), flags, cd(8)
    character(len=32) :: filter_name
    logical :: same_type
    chunk = 1;  level = 0;  shuffled = .false.;  whole = .false.
    if (size(dims) > 2) return
    call h5dget_type_f(dset_id, dtype, ierr);  if (ierr /= 0) return
    call h5tequal_f(dtype, H5T_NATIVE_DOUBLE, same_type, ierr)
    call h5tclose_f(dtype, ierr_close)
    if (ierr /= 0 .or. .not. same_type) return
    call h5dget_create_plist_f(dset_id, plist, ierr);  if (ierr /= 0) return
    query: block
      call h5pget_layout_f(plist, layout, ierr)
      if (ierr /= 0 .or. layout /= H5D_CHUNKED_F) exit query
      call h5pget_chunk_f(plist, size(dims), chunk_dims, ierr)      ! ierr: the rank, or -1
      if (ierr /= size(dims)) exit query
      if (any(chunk_dims > CHUNK_VALUES)) exit query
      if (product(chunk_dims) > CHUNK_VALUES) exit query
      call h5pget_nfilters_f(plist, nfilter, ierr)
      if (ierr /= 0 .or. nfilter < 1 .or. nfilter > 2) exit query
      do i = 1, nfilter
         nvalue = size(cd);  name_length = len(filter_name)
         call h5pget_filter_f(plist, i-1, flags, nvalue, cd, name_length, filter_name, id(i), ierr)
         if (ierr /= 0) exit query
      end do
      if (id(nfilter) /= H5Z_FILTER_DEFLATE_F .or. nvalue < 1) exit query
      if (nfilter == 2 .and. id(1) /= H5Z_FILTER_SHUFFLE_F) exit query
      level    = cd(1)
      shuffled = nfilter == 2
      chunk(1:size(dims)) = int(chunk_dims)
      whole = .true.
      do i = 1, size(dims)
         whole = whole .and. mod(start(i)-1, chunk(i)) == 0 .and. &
                 (mod(count(i), chunk(i)) == 0 .or. start(i)-1+count(i) == dims(i))
      end do
    end block query
    call h5pclose_f(plist, ierr_close)
  end subroutine chunks_of_block

  !--- chunk ic of the block: its first value (0-based) in the block along each
  !--- axis, the number of values of the block it holds, and its place in the
  !--- file in the order of the C interface
  pure subroutine chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
    integer,          intent(in)  :: ic, nchunk(2), chunk(2), start(:), count(2)
    integer,          intent(out) :: first(2), n(2)
    integer(hsize_t), intent(out) :: offset(2)
    integer :: i, rank
    first = [mod(ic-1, nchunk(1)), (ic-1)/nchunk(1)]*chunk
    n     = min(chunk, count-first)
    rank  = size(start)
    offset = 0_hsize_t
    do i = 1, rank
       offset(rank+1-i) = start(i)-1+first(i)
    end do
  end subroutine chunk_limits

  !--- the bytes of n values rearranged, and back
  pure subroutine shuffle_bytes(n, bytes, planes)
    integer,       intent(in)  :: n
    integer(int8), intent(in)  :: bytes(8,n)
    integer(int8), intent(out) :: planes(n,8)
    planes = transpose(bytes)
  end subroutine shuffle_bytes

  pure subroutine unshuffle_bytes(n, planes, bytes)
    integer,       intent(in)  :: n
    integer(int8), intent(in)  :: planes(n,8)
    integer(int8), intent(out) :: bytes(8,n)
    bytes = transpose(planes)
  end subroutine unshuffle_bytes

  !--- one chunk of nvalue values compressed to nbyte bytes of packed (on
  !--- entry nbyte is the length of packed), and back
  subroutine compress_chunk(nvalue, level, shuffled, values, packed, nbyte, ok)
    integer,         intent(in)    :: nvalue, level
    logical,         intent(in)    :: shuffled
    real(real64),    intent(in)    :: values(nvalue)
    integer(c_long), intent(inout) :: nbyte
    integer(int8),   intent(inout) :: packed(nbyte)
    logical,         intent(out)   :: ok
    integer(int8), allocatable :: bytes(:), planes(:)
    bytes = transfer(values, [0_int8])
    if (shuffled) then
       allocate(planes(size(bytes)))
       call shuffle_bytes(nvalue, bytes, planes)
       call move_alloc(planes, bytes)
    endif
    ok = compress2(packed, nbyte, bytes, 8_c_long*nvalue, int(level, c_int)) == 0
  end subroutine compress_chunk

  subroutine expand_chunk(nvalue, shuffled, packed, nbyte, values, ok)
    integer,         intent(in)  :: nvalue
    logical,         intent(in)  :: shuffled
    integer(c_long), intent(in)  :: nbyte
    integer(int8),   intent(in)  :: packed(nbyte)
    real(real64),    intent(out) :: values(nvalue)
    logical,         intent(out) :: ok
    integer(int8), allocatable :: bytes(:), planes(:)
    integer(c_long) :: expanded
    allocate(bytes(8*nvalue))
    expanded = size(bytes, kind=c_long)
    ok = uncompress(bytes, expanded, packed, nbyte) == 0
    ok = ok .and. expanded == size(bytes, kind=c_long)
    values = 0.0_real64
    if (.not. ok) return
    if (shuffled) then
       call move_alloc(bytes, planes)
       allocate(bytes(8*nvalue))
       call unshuffle_bytes(nvalue, planes, bytes)
    endif
    values = transfer(bytes, values)
  end subroutine expand_chunk

  subroutine write_whole_chunks(dset_id, start, count, chunk, level, shuffled, values, exact, status)
    integer(hid_t), intent(in)    :: dset_id
    integer,        intent(in)    :: start(:), count(2), chunk(2), level
    logical,        intent(in)    :: shuffled, exact
    real(real64),   intent(in)    :: values(count(1),count(2))
    integer,        intent(inout) :: status
    integer(int8),   allocatable :: packed(:,:)
    integer(c_long), allocatable :: nbyte(:)
    real(real64)     :: cell(chunk(1),chunk(2))
    integer(hsize_t) :: offset(2)
    integer :: nchunk(2), first(2), n(2), ic, failed
    logical :: ok
    nchunk = (count + chunk - 1)/chunk
    allocate(packed(compressBound(8_c_long*size(cell)), product(nchunk)), nbyte(product(nchunk)))
    nbyte = size(packed, 1, c_long)
    failed = 0
    !$omp parallel do schedule(dynamic, 1) private(ic, first, n, offset, cell, ok) reduction(+:failed)
    do ic = 1, product(nchunk)
       call chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
       cell = 0.0_real64
       cell(1:n(1),1:n(2)) = values(first(1)+1:first(1)+n(1), first(2)+1:first(2)+n(2))
       if (.not. exact) cell = round_to_24_bits(cell)
       call compress_chunk(size(cell), level, shuffled, cell, packed(:,ic), nbyte(ic), ok)
       if (.not. ok) failed = failed+1
    end do
    !$omp end parallel do
    if (failed > 0) then; status = HDF5_ERR_BACKEND; return; endif
    do ic = 1, product(nchunk)
       call chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
       if (H5Dwrite_chunk(dset_id, H5P_DEFAULT_F, 0_c_int32_t, offset, &
                          int(nbyte(ic), c_size_t), packed(:,ic)) < 0) then
          status = HDF5_ERR_BACKEND
          return
       endif
    end do
  end subroutine write_whole_chunks

  !--- done = .false.: a chunk is absent or was stored without a filter, and
  !--- the library must read the block
  subroutine read_whole_chunks(dset_id, start, count, chunk, shuffled, values, done, status)
    integer(hid_t), intent(in)    :: dset_id
    integer,        intent(in)    :: start(:), count(2), chunk(2)
    logical,        intent(in)    :: shuffled
    real(real64),   intent(inout) :: values(count(1),count(2))
    logical,        intent(out)   :: done
    integer,        intent(inout) :: status
    integer(int8),     allocatable :: packed(:,:)
    integer(hsize_t),  allocatable :: nbyte(:)
    real(real64)       :: cell(chunk(1),chunk(2))
    integer(hsize_t)   :: offset(2)
    integer(c_size_t)  :: buffer_bytes
    integer(c_int32_t) :: filters
    integer :: nchunk(2), first(2), n(2), ic, failed
    logical :: ok
    done = .false.
    nchunk = (count + chunk - 1)/chunk
    allocate(nbyte(product(nchunk)))
    do ic = 1, product(nchunk)
       call chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
       if (H5Dget_chunk_storage_size(dset_id, offset, nbyte(ic)) < 0) return
       if (nbyte(ic) == 0_hsize_t) return
    end do
    allocate(packed(maxval(nbyte), product(nchunk)))
    do ic = 1, product(nchunk)
       call chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
       buffer_bytes = size(packed, 1, c_size_t)
       if (H5Dread_chunk2(dset_id, H5P_DEFAULT_F, offset, filters, packed(:,ic), buffer_bytes) < 0) then
          status = HDF5_ERR_BACKEND
          return
       endif
       if (filters /= 0_c_int32_t) return
    end do
    failed = 0
    !$omp parallel do schedule(dynamic, 1) private(ic, first, n, offset, cell, ok) reduction(+:failed)
    do ic = 1, product(nchunk)
       call chunk_limits(ic, nchunk, chunk, start, count, first, n, offset)
       call expand_chunk(size(cell), shuffled, packed(:,ic), int(nbyte(ic), c_long), cell, ok)
       if (.not. ok) then
          failed = failed+1
          cycle
       endif
       values(first(1)+1:first(1)+n(1), first(2)+1:first(2)+n(2)) = cell(1:n(1),1:n(2))
    end do
    !$omp end parallel do
    if (failed > 0) then; status = HDF5_ERR_BACKEND; return; endif
    done = .true.
  end subroutine read_whole_chunks

  !--- the current section's dataset, of shape dims, with the block
  !--- (start, count) selected in its file space, and a memory space for it
  subroutine open_image_part(state, dims, start, count, dset_id, file_space, memory_space, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: dims(:), start(:), count(:)
    integer(hid_t),        intent(out)   :: dset_id, file_space, memory_space
    integer,               intent(inout) :: status
    integer(hsize_t) :: extent(size(dims)), offset(size(dims)), block(size(dims))
    integer :: ierr
    dset_id = -1_hid_t;  file_space = -1_hid_t;  memory_space = -1_hid_t
    if (status /= 0) return
    extent = dims
    offset = start - 1
    block  = count
    call h5dopen_f(int(state%cur_group, hid_t), 'data', dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, extent, size(dims))) then
       status = HDF5_ERR_SHAPE
       return
    endif
    call h5dget_space_f(dset_id, file_space, ierr)
    call record_hdf5_error(status, ierr)
    if (status /= 0) return
    call h5sselect_hyperslab_f(file_space, H5S_SELECT_SET_F, offset, block, ierr)
    call record_hdf5_error(status, ierr)
    call h5screate_simple_f(size(dims), block, memory_space, ierr)
    call record_hdf5_error(status, ierr)
  end subroutine open_image_part

  subroutine close_image_part(dset_id, file_space, memory_space, status)
    integer(hid_t), intent(in)    :: dset_id, file_space, memory_space
    integer,        intent(inout) :: status
    integer :: ierr
    if (memory_space >= 0_hid_t) then
       call h5sclose_f(memory_space, ierr);  call record_hdf5_error(status, ierr)
    endif
    if (file_space >= 0_hid_t) then
       call h5sclose_f(file_space, ierr);  call record_hdf5_error(status, ierr)
    endif
    if (dset_id >= 0_hid_t) then
       call h5dclose_f(dset_id, ierr);  call record_hdf5_error(status, ierr)
    endif
  end subroutine close_image_part

  subroutine hdf5_write_image_part(state, dims, start, count, values, status, exact)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: dims(:), start(:), count(:)
    real(real64),          intent(in)    :: values(*)
    integer,               intent(inout) :: status
    logical,               intent(in)    :: exact
    integer(hid_t) :: dset_id, file_space, memory_space
    integer(hsize_t) :: block(size(dims))
    integer :: ierr, chunk(2), count2(2), level
    logical :: shuffled, whole
    real(real64), allocatable :: rounded(:)
    call open_image_part(state, dims, start, count, dset_id, file_space, memory_space, status)
    if (status == 0) then
       call chunks_of_block(dset_id, dims, start, count, chunk, level, shuffled, whole)
       block = count
       if (whole) then
          count2 = 1;  count2(1:size(dims)) = count
          call write_whole_chunks(dset_id, start, count2, chunk, level, shuffled, values, exact, status)
       else if (exact) then
          call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, values, block, ierr, memory_space, file_space)
          call record_hdf5_error(status, ierr)
       else
          allocate(rounded(product(count)))
          rounded = round_to_24_bits(values(1:size(rounded)))
          call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rounded, block, ierr, memory_space, file_space)
          call record_hdf5_error(status, ierr)
       endif
    endif
    call close_image_part(dset_id, file_space, memory_space, status)
  end subroutine hdf5_write_image_part

  subroutine hdf5_read_image_part(state, dims, start, count, values, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: dims(:), start(:), count(:)
    real(real64),          intent(inout) :: values(*)
    integer,               intent(inout) :: status
    integer(hid_t) :: dset_id, file_space, memory_space
    integer(hsize_t) :: block(size(dims))
    integer :: ierr, chunk(2), count2(2), level
    logical :: shuffled, done
    call open_image_part(state, dims, start, count, dset_id, file_space, memory_space, status)
    if (status == 0) then
       call chunks_of_block(dset_id, dims, start, count, chunk, level, shuffled, done)
       if (done) then
          count2 = 1;  count2(1:size(dims)) = count
          call read_whole_chunks(dset_id, start, count2, chunk, shuffled, values, done, status)
       endif
       if (.not. done .and. status == 0) then
          block = count
          call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, values, block, ierr, memory_space, file_space)
          call record_hdf5_error(status, ierr)
       endif
    endif
    call close_image_part(dset_id, file_space, memory_space, status)
  end subroutine hdf5_read_image_part

!=============================================================================
!  Image read (reads /<cursection>/data)
!=============================================================================
  !--- .true. when the dataset has rank ndim and the extents dims(1:ndim)
  !--- (Fortran order).  A read into a destination of another shape would
  !--- leave part of it unwritten, or run past its end, without an error from
  !--- H5Dread, so the readers check the shape first.
  logical function dataset_has_shape(dset_id, dims, ndim) result(same)
    integer(hid_t),   intent(in) :: dset_id
    integer(hsize_t), intent(in) :: dims(:)
    integer,          intent(in) :: ndim
    integer(hid_t)   :: space_id
    integer(hsize_t) :: fdims(ndim), maxdims(ndim)
    integer :: ierr, frank, nret
    same = .false.
    call h5dget_space_f(dset_id, space_id, ierr)
    if (ierr /= 0) return
    call h5sget_simple_extent_ndims_f(space_id, frank, ierr)
    if (ierr == 0 .and. frank == ndim) then
       call h5sget_simple_extent_dims_f(space_id, fdims, maxdims, nret)
       same = nret == ndim .and. all(fdims == dims(1:ndim))
    endif
    call h5sclose_f(space_id, ierr)
  end function dataset_has_shape

  subroutine read_dataset_real32_rank(state, array, dims, ndim, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real32),          intent(out)   :: array(*)
    integer(hsize_t),      intent(in)    :: dims(:)
    integer,               intent(in)    :: ndim
    integer,               intent(inout) :: status
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    if (status /= 0) return
    dset_id = -1_hid_t
    call h5dopen_f(int(state%cur_group, hid_t), 'data', dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, ndim)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_REAL, array, dims(1:ndim), ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine read_dataset_real32_rank

  subroutine read_dataset_real64_rank(state, array, dims, ndim, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real64),          intent(out)   :: array(*)
    integer(hsize_t),      intent(in)    :: dims(:)
    integer,               intent(in)    :: ndim
    integer,               intent(inout) :: status
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    if (status /= 0) return
    dset_id = -1_hid_t
    call h5dopen_f(int(state%cur_group, hid_t), 'data', dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, ndim)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims(1:ndim), ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine read_dataset_real64_rank

  subroutine hdf5_read_1D_real32(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real32),          intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    dims(1) = size(array)
    call read_dataset_real32_rank(state, array, dims, 1, status)
  end subroutine hdf5_read_1D_real32

  subroutine hdf5_read_2D_real32(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real32),          intent(out)   :: array(:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(2)
    dims(1) = size(array,1); dims(2) = size(array,2)
    call read_dataset_real32_rank(state, array, dims, 2, status)
  end subroutine hdf5_read_2D_real32

  subroutine hdf5_read_3D_real32(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real32),          intent(out)   :: array(:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(3)
    dims(1) = size(array,1); dims(2) = size(array,2); dims(3) = size(array,3)
    call read_dataset_real32_rank(state, array, dims, 3, status)
  end subroutine hdf5_read_3D_real32

  subroutine hdf5_read_4D_real32(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real32),          intent(out)   :: array(:,:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(4)
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    call read_dataset_real32_rank(state, array, dims, 4, status)
  end subroutine hdf5_read_4D_real32

  subroutine hdf5_read_1D_real64(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real64),          intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    dims(1) = size(array)
    call read_dataset_real64_rank(state, array, dims, 1, status)
  end subroutine hdf5_read_1D_real64

  subroutine hdf5_read_2D_real64(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real64),          intent(out)   :: array(:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(2)
    dims(1) = size(array,1); dims(2) = size(array,2)
    call read_dataset_real64_rank(state, array, dims, 2, status)
  end subroutine hdf5_read_2D_real64

  subroutine hdf5_read_3D_real64(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real64),          intent(out)   :: array(:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(3)
    dims(1) = size(array,1); dims(2) = size(array,2); dims(3) = size(array,3)
    call read_dataset_real64_rank(state, array, dims, 3, status)
  end subroutine hdf5_read_3D_real64

  subroutine hdf5_read_4D_real64(state, array, status)
    type(hdf5_state_type), intent(in)    :: state
    real(real64),          intent(out)   :: array(:,:,:,:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(4)
    dims(1) = size(array,1); dims(2) = size(array,2)
    dims(3) = size(array,3); dims(4) = size(array,4)
    call read_dataset_real64_rank(state, array, dims, 4, status)
  end subroutine hdf5_read_4D_real64

!=============================================================================
!  Table column append (multiple 1-D datasets under one section group)
!=============================================================================
  subroutine register_column(state, colname)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    integer :: n
    if (state%cur_idx < 1) return
    n = state%ncols(state%cur_idx) + 1
    if (n > HDF5_MAX_COLS) return
    state%col_names(n, state%cur_idx) = trim(colname)
    state%ncols(state%cur_idx) = n
  end subroutine register_column

  subroutine hdf5_append_table_column_real32(state, colname, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    real(real32),          intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(1)
    integer :: bp
    real(real32) :: max_abs, min_nz
    call ensure_table_section(state, status); if (status /= 0) return
    bp = -32; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real32) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real32)
       else
          min_nz = 0.0_real32
       endif
       bp = pick_bitpix32(max_abs, min_nz)
    endif
    dims(1) = size(array)
    call write_dataset_real32_rank(int(state%cur_group, hid_t), trim(colname), &
                                   array, dims, 1, bp, status)
    if (status == 0) call register_column(state, colname)
  end subroutine hdf5_append_table_column_real32

  subroutine hdf5_append_table_column_real64(state, colname, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    real(real64),          intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: bitpix
    integer(hsize_t) :: dims(1)
    integer :: bp
    real(real64) :: max_abs, min_nz
    call ensure_table_section(state, status); if (status /= 0) return
    bp = -64; if (present(bitpix)) bp = bitpix
    if (bp == 0) then
       max_abs = maxval(abs(array))
       if (max_abs > 0.0_real64) then
          min_nz = minval(abs(array), mask=abs(array) > 0.0_real64)
       else
          min_nz = 0.0_real64
       endif
       bp = pick_bitpix64(max_abs, min_nz)
    endif
    dims(1) = size(array)
    call write_dataset_real64_rank(int(state%cur_group, hid_t), trim(colname), &
                                   array, dims, 1, bp, status)
    if (status == 0) call register_column(state, colname)
  end subroutine hdf5_append_table_column_real64

  subroutine hdf5_append_table_column_int32(state, colname, array, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    integer(int32),        intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    call ensure_table_section(state, status); if (status /= 0) return
    dims(1) = size(array)
    call write_dataset_int32_rank(int(state%cur_group, hid_t), trim(colname), &
                                  array, dims, 1, status)
    if (status == 0) call register_column(state, colname)
  end subroutine hdf5_append_table_column_int32

  subroutine hdf5_append_table_column_int64(state, colname, array, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    integer(int64),        intent(in)    :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: space_id, dset_id
    integer :: ierr, ierr_close
    call ensure_table_section(state, status); if (status /= 0) return
    space_id = -1_hid_t
    dset_id  = -1_hid_t
    dims(1) = size(array)
    call h5screate_simple_f(1, dims, space_id, ierr)
    if (ierr == 0) call h5dcreate_f(int(state%cur_group, hid_t), trim(colname), &
                                    H5T_STD_I64LE, space_id, dset_id, ierr)
    if (ierr == 0) call h5dwrite_f(dset_id, H5T_STD_I64LE, array, dims, ierr)
    call record_hdf5_error(status, ierr)
    if (dset_id >= 0_hid_t) then
       call h5dclose_f(dset_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (space_id >= 0_hid_t) then
       call h5sclose_f(space_id, ierr_close)
       call record_hdf5_error(status, ierr_close)
    endif
    if (status /= 0) return
    call register_column(state, colname)
  end subroutine hdf5_append_table_column_int64

!=============================================================================
!  Table column read (by 1-based column index in current section)
!=============================================================================
  subroutine hdf5_read_table_column_real32(state, colnum, array, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: colnum
    real(real32),          intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    character(len=HDF5_NAME_LEN) :: nm
    if (status /= 0) return
    if (colnum < 1 .or. colnum > state%ncols(state%cur_idx)) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    nm = state%col_names(colnum, state%cur_idx)
    dims(1) = size(array)
    call h5dopen_f(int(state%cur_group, hid_t), trim(nm), dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, 1)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_REAL, array, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine hdf5_read_table_column_real32

  subroutine hdf5_read_table_column_real64(state, colnum, array, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: colnum
    real(real64),          intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    character(len=HDF5_NAME_LEN) :: nm
    if (status /= 0) return
    if (colnum < 1 .or. colnum > state%ncols(state%cur_idx)) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    nm = state%col_names(colnum, state%cur_idx)
    dims(1) = size(array)
    call h5dopen_f(int(state%cur_group, hid_t), trim(nm), dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, 1)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine hdf5_read_table_column_real64

  subroutine hdf5_read_table_column_int32(state, colnum, array, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: colnum
    integer(int32),        intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    character(len=HDF5_NAME_LEN) :: nm
    if (status /= 0) return
    if (colnum < 1 .or. colnum > state%ncols(state%cur_idx)) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    nm = state%col_names(colnum, state%cur_idx)
    dims(1) = size(array)
    call h5dopen_f(int(state%cur_group, hid_t), trim(nm), dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, 1)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_NATIVE_INTEGER, array, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine hdf5_read_table_column_int32

  subroutine hdf5_read_table_column_int64(state, colnum, array, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: colnum
    integer(int64),        intent(out)   :: array(:)
    integer,               intent(inout) :: status
    integer(hsize_t) :: dims(1)
    integer(hid_t) :: dset_id
    integer :: ierr, ierr_close
    character(len=HDF5_NAME_LEN) :: nm
    if (status /= 0) return
    if (colnum < 1 .or. colnum > state%ncols(state%cur_idx)) then
       status = HDF5_ERR_NOT_FOUND; return
    endif
    nm = state%col_names(colnum, state%cur_idx)
    dims(1) = size(array)
    call h5dopen_f(int(state%cur_group, hid_t), trim(nm), dset_id, ierr)
    if (ierr /= 0) then; status = HDF5_ERR_NOT_FOUND; return; endif
    if (.not. dataset_has_shape(dset_id, dims, 1)) then
       status = HDF5_ERR_SHAPE
       call h5dclose_f(dset_id, ierr_close)
       return
    endif
    call h5dread_f(dset_id, H5T_STD_I64LE, array, dims, ierr)
    call record_hdf5_error(status, ierr)
    call h5dclose_f(dset_id, ierr_close)
    call record_hdf5_error(status, ierr_close)
  end subroutine hdf5_read_table_column_int64

#else
!=============================================================================
!  Stubs — compiled when HDF5 support is OFF.  All calls return NOT_BUILT.
!=============================================================================
  subroutine hdf5_init(status);     integer, intent(inout) :: status; status = HDF5_ERR_NOT_BUILT; end subroutine
  subroutine hdf5_create_image(state, dims, status)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(in)    :: dims(:)
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_write_image_part(state, dims, start, count, values, status, exact)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: dims(:), start(:), count(:)
    real(real64),          intent(in)    :: values(*)
    integer,               intent(inout) :: status
    logical,               intent(in)    :: exact
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_read_image_part(state, dims, start, count, values, status)
    type(hdf5_state_type), intent(in)    :: state
    integer,               intent(in)    :: dims(:), start(:), count(:)
    real(real64),          intent(inout) :: values(*)
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_finalize(status); integer, intent(inout) :: status; status = HDF5_ERR_NOT_BUILT; end subroutine

  subroutine hdf5_open_new(state, fname, status)
    type(hdf5_state_type), intent(out) :: state
    character(len=*),      intent(in)  :: fname
    integer,             intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_open_old(state, fname, status, writable)
    type(hdf5_state_type), intent(out) :: state
    character(len=*),      intent(in)  :: fname
    integer,             intent(inout) :: status
    logical, optional,     intent(in)  :: writable
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_close(state, status)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_move_to_next_section(state, status, nstep)
    type(hdf5_state_type), intent(inout) :: state
    integer,               intent(inout) :: status
    integer, optional,     intent(in)    :: nstep
    status = HDF5_ERR_NOT_BUILT
  end subroutine
  subroutine hdf5_get_column_number(state, colname, colnum, status)
    type(hdf5_state_type), intent(in)    :: state
    character(len=*),      intent(in)    :: colname
    integer,               intent(out)   :: colnum
    integer,               intent(inout) :: status
    colnum = 0; status = HDF5_ERR_NOT_BUILT
  end subroutine

  subroutine hdf5_put_key_logical(state, name, value, comment, status)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name, comment
    logical, intent(in) :: value
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_put_key_logical

  subroutine hdf5_put_key_real32(state, name, value, comment, status)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name, comment
    real(real32), intent(in) :: value
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_put_key_real32

  subroutine hdf5_put_key_real64(state, name, value, comment, status)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name, comment
    real(real64), intent(in) :: value
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_put_key_real64

  subroutine hdf5_put_key_int32(state, name, value, comment, status)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name, comment
    integer(int32), intent(in) :: value
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_put_key_int32

  subroutine hdf5_put_key_int64(state, name, value, comment, status)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name, comment
    integer(int64), intent(in) :: value
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_put_key_int64

  subroutine hdf5_put_key_string(state, name, value, comment, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: name, value, comment
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine

  subroutine hdf5_get_key_logical(state, name, value, status, comment)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name
    logical, intent(out) :: value
    integer, intent(inout) :: status
    character(len=*), optional, intent(out) :: comment
    value = .false.
    status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_logical

  subroutine hdf5_get_key_real32(state, name, value, status, comment)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name
    real(real32), intent(out) :: value
    integer, intent(inout) :: status
    character(len=*), optional, intent(out) :: comment
    value = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_real32

  subroutine hdf5_get_key_real64(state, name, value, status, comment)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name
    real(real64), intent(out) :: value
    integer, intent(inout) :: status
    character(len=*), optional, intent(out) :: comment
    value = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_real64

  subroutine hdf5_get_key_int32(state, name, value, status, comment)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name
    integer(int32), intent(out) :: value
    integer, intent(inout) :: status
    character(len=*), optional, intent(out) :: comment
    value = 0_int32
    status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_int32

  subroutine hdf5_get_key_int64(state, name, value, status, comment)
    type(hdf5_state_type), intent(in) :: state
    character(len=*), intent(in) :: name
    integer(int64), intent(out) :: value
    integer, intent(inout) :: status
    character(len=*), optional, intent(out) :: comment
    value = 0_int64
    status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine hdf5_get_key_int64

  subroutine hdf5_get_key_string(state, name, value, status, comment)
    type(hdf5_state_type),      intent(in)    :: state
    character(len=*),           intent(in)    :: name
    character(len=*),           intent(out)   :: value
    integer,                    intent(inout) :: status
    character(len=*), optional, intent(out)   :: comment
    value = ''; status = HDF5_ERR_NOT_BUILT
    if (present(comment)) comment = ''
  end subroutine

  subroutine hdf5_append_1D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32), intent(in) :: array(:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_1D_real32

  subroutine hdf5_append_2D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32), intent(in) :: array(:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_2D_real32

  subroutine hdf5_append_3D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32), intent(in) :: array(:,:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_3D_real32

  subroutine hdf5_append_4D_real32(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real32), intent(in) :: array(:,:,:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_4D_real32

  subroutine hdf5_append_1D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64), intent(in) :: array(:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_1D_real64

  subroutine hdf5_append_2D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64), intent(in) :: array(:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_2D_real64

  subroutine hdf5_append_3D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64), intent(in) :: array(:,:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_3D_real64

  subroutine hdf5_append_4D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64), intent(in) :: array(:,:,:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_4D_real64

  subroutine hdf5_append_5D_real64(state, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    real(real64), intent(in) :: array(:,:,:,:,:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_5D_real64

  subroutine hdf5_append_1D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32), intent(in) :: array(:)
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_1D_int32

  subroutine hdf5_append_2D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32), intent(in) :: array(:,:)
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_2D_int32

  subroutine hdf5_append_3D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32), intent(in) :: array(:,:,:)
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_3D_int32

  subroutine hdf5_append_4D_int32(state, array, status)
    type(hdf5_state_type), intent(inout) :: state
    integer(int32), intent(in) :: array(:,:,:,:)
    integer, intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_4D_int32

  subroutine hdf5_read_1D_real32(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real32), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_1D_real32

  subroutine hdf5_read_2D_real32(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real32), intent(out) :: array(:,:)
    integer, intent(inout) :: status
    array = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_2D_real32

  subroutine hdf5_read_3D_real32(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real32), intent(out) :: array(:,:,:)
    integer, intent(inout) :: status
    array = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_3D_real32

  subroutine hdf5_read_4D_real32(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real32), intent(out) :: array(:,:,:,:)
    integer, intent(inout) :: status
    array = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_4D_real32

  subroutine hdf5_read_1D_real64(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real64), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_1D_real64

  subroutine hdf5_read_2D_real64(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real64), intent(out) :: array(:,:)
    integer, intent(inout) :: status
    array = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_2D_real64

  subroutine hdf5_read_3D_real64(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real64), intent(out) :: array(:,:,:)
    integer, intent(inout) :: status
    array = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_3D_real64

  subroutine hdf5_read_4D_real64(state, array, status)
    type(hdf5_state_type), intent(in) :: state
    real(real64), intent(out) :: array(:,:,:,:)
    integer, intent(inout) :: status
    array = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_4D_real64

  subroutine hdf5_append_table_column_real32(state, colname, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*), intent(in) :: colname
    real(real32), intent(in) :: array(:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_table_column_real32

  subroutine hdf5_append_table_column_real64(state, colname, array, status, bitpix)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*), intent(in) :: colname
    real(real64), intent(in) :: array(:)
    integer, intent(inout) :: status
    integer, optional, intent(in) :: bitpix
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_append_table_column_real64

  subroutine hdf5_append_table_column_int32(state, colname, array, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    integer(int32),        intent(in)    :: array(:)
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine

  subroutine hdf5_append_table_column_int64(state, colname, array, status)
    type(hdf5_state_type), intent(inout) :: state
    character(len=*),      intent(in)    :: colname
    integer(int64),        intent(in)    :: array(:)
    integer,               intent(inout) :: status
    status = HDF5_ERR_NOT_BUILT
  end subroutine

  subroutine hdf5_read_table_column_real32(state, colnum, array, status)
    type(hdf5_state_type), intent(in) :: state
    integer, intent(in) :: colnum
    real(real32), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0.0_real32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_table_column_real32

  subroutine hdf5_read_table_column_real64(state, colnum, array, status)
    type(hdf5_state_type), intent(in) :: state
    integer, intent(in) :: colnum
    real(real64), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0.0_real64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_table_column_real64

  subroutine hdf5_read_table_column_int32(state, colnum, array, status)
    type(hdf5_state_type), intent(in) :: state
    integer, intent(in) :: colnum
    integer(int32), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0_int32
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_table_column_int32

  subroutine hdf5_read_table_column_int64(state, colnum, array, status)
    type(hdf5_state_type), intent(in) :: state
    integer, intent(in) :: colnum
    integer(int64), intent(out) :: array(:)
    integer, intent(inout) :: status
    array = 0_int64
    status = HDF5_ERR_NOT_BUILT
  end subroutine hdf5_read_table_column_int64
#endif

end module hdf5io_mod
