! MoCHII: copied from MoCafe_v2.00/src/utility.f90 (2026-07-11)
module utility
   use, intrinsic :: iso_fortran_env, only: real32, real64, real128, int32, int64
   use define, only : PATH_LEN
   implicit none
   private
   public :: strupcase, strlowcase
   public :: array_2D_indices, array_3D_indices
   public :: loop_divide
   public :: output_stem, directory_exists, get_base_input_name, get_extension
   public :: is_finite, finite
   public :: copy_file
   public :: time_stamp
   public :: get_date_time
   public :: abort_run, refuse_input
   character(*), private, parameter :: LOWER_CASE = 'abcdefghijklmnopqrstuvwxyz'
   character(*), private, parameter :: UPPER_CASE = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

   interface finite
      module procedure is_finite32,is_finite64
   end interface finite
   interface is_finite
      module procedure is_finite32,is_finite64
   end interface is_finite
   interface loop_divide
      module procedure loop_divide_int32, loop_divide_int64, &
                       loop_divide4_int32, loop_divide4_int64
   end interface loop_divide
   interface arctan
      module procedure arctan32, arctan64
   end interface arctan
contains

   elemental function arctan32(y,x) result(angle)
      real(kind=real32), intent(in) :: x,y
      real(kind=real32) :: angle
      real(kind=real32), parameter :: twopi   = 6.283185307179586476925286766559005768394_real32
      angle = atan2(y,x)
      if (angle < 0.0_real32) angle = angle + twopi
   end function arctan32
   elemental function arctan64(y,x) result(angle)
      real(kind=real64), intent(in) :: x,y
      real(kind=real64) :: angle
      real(kind=real64), parameter :: twopi   = 6.283185307179586476925286766559005768394_real64
      angle = atan2(y,x)
      if (angle < 0.0_real64) angle = angle + twopi
   end function arctan64
   elemental logical function is_finite32(x)
      use, intrinsic :: ieee_arithmetic
      real(real32),intent(in) :: x
      !is_finite32 = .not. (isnan(x) .or. abs(x) > huge(x))
      !--- in polaris machine, it is not allowed to compare NaN with huge(x).
      !is_finite32 = .not. isnan(x)
      !--- in PGI fortran, isnan is not defined. (2020.11.05)
      !is_finite32 = (x == x)
      !if (is_finite32) is_finite32 = .not. (abs(x) > huge(x))
      !--- the following is the easiest way to do (2020.11.05).
      !--- But, this does not work when gfortran is used with -Ofast option (2022.08.20).
      !is_finite32 = ieee_is_finite(x)
      !--- All the above does not work when gfortran is used with -Ofast option (2022.08.20).
      is_finite32 = (ieee_class(x) /= ieee_quiet_nan) .and.&
                    (ieee_class(x) /= ieee_negative_inf) .and. (ieee_class(x) /= ieee_positive_inf)
   end function is_finite32
   elemental logical function is_finite64(x)
      use, intrinsic :: ieee_arithmetic
      real(real64),intent(in) :: x
      !is_finite64 = .not. (isnan(x) .or. abs(x) > huge(x))
      !--- in polaris machine, it is not allowed to compare NaN with huge(x).
      !is_finite64 = .not. isnan(x)
      !--- in PGI fortran, isnan is not defined. (2020.11.05)
      !is_finite64 = (x == x)
      !if (is_finite64) is_finite64 = .not. (abs(x) > huge(x))
      !--- the following is the easiest way to do (2020.11.05).
      !is_finite64 = ieee_is_finite(x)
      !--- All the above does not work when gfortran is used with -Ofast option (2022.08.20).
      is_finite64 = (ieee_class(x) /= ieee_quiet_nan) .and.&
                    (ieee_class(x) /= ieee_negative_inf) .and. (ieee_class(x) /= ieee_positive_inf)
   end function is_finite64
 
   function strupcase(input_string) result(output_string)
      !--- Argument and result
      character(*), intent(in)     :: input_string
      character(len(input_string)) :: output_string
      !--- Local variables
      integer :: i, n
      !--- Copy input string
      output_string = input_string
      !--- Loop over string elements
      do i = 1, len(output_string)
         !--- Find location of letter in lower case constant string
         n = INDEX(LOWER_CASE, output_string(i:i))
         !--- If current substring is a lower case letter, make it upper case
         if (n /= 0) output_string(i:i) = UPPER_CASE(n:n)
      enddo
   end function strupcase
   function strlowcase(input_string) result(output_string)
      !--- Argument and result
      character(*), intent(in)     :: input_string
      character(len(input_string)) :: output_string
      !--- Local variables
      integer :: i, n
      !--- Copy input string
      output_string = input_string
      !--- Loop over string elements
      do i = 1, len(output_string)
         !--- Find location of letter in upper case constant string
         n = index(UPPER_CASE, output_string(i:i))
         !--- If current substring is an upper case letter, make it lower case
         if (n /= 0) output_string(i:i) = LOWER_CASE(n:n)
      enddo
   end function strlowcase
   !------------------------------------------------
   function get_extension(str) result(res)
   character(len=*)  :: str
   character(len=10) :: ext
   character(len=:), allocatable :: str_tmp, res
   integer :: ii, jj
   str_tmp = trim(str)
   jj  = len_trim(str_tmp)
   ii  = index(str_tmp,'.', back=.true.)+1
   ext = str_tmp(ii:jj)
   !if (ext /= 'fits' .and. ext /= 'txt') then
   if (ext /= 'fits' .and. ext /= 'txt' .and. ext /= 'dat') then
      jj = ii-2
      ii = index(str_tmp(:jj),'.',back=.true.)+1
      if (ii > 1) ext = str_tmp(ii:jj)
   endif
   res = trim(ext)
   end function get_extension
   !------------------------------------------------
   subroutine array_3D_indices(nx,ny,nz,loc,i,j,k)
   !  This converts one-dimensional subscript (loc) of an array into corresponding 3D subscripts (i,j,k).
   implicit none
   integer, intent(in)  :: nx,ny,nz
   integer, intent(in)  :: loc
   integer, intent(out) :: i,j,k
   integer :: nxy
   nxy = nx*ny
   k   = (loc-1)/nxy+1
   j   = (loc-(k-1)*nxy-1)/nx+1
   i   = loc-(j-1)*nx-(k-1)*nxy
   return
   end subroutine array_3D_indices
   !------------------------------------------------
   subroutine array_2D_indices(nx,ny,loc,i,j)
   !  This converts one-dimensional subscript (loc) of an array into corresponding 2D subscripts (i,j).
   implicit none
   integer, intent(in)  :: nx,ny
   integer, intent(in)  :: loc
   integer, intent(out) :: i,j
   j   = (loc-1)/nx+1
   i   = loc-(j-1)*nx
   return
   end subroutine array_2D_indices
   !------------------------------------------------
   subroutine loop_divide4_int64(nloop,nnodes,myid,my_nloop)
   implicit none
   integer(kind=int64), intent(in)  :: nloop
   integer,             intent(in)  :: nnodes, myid
   integer(kind=int64), intent(out) :: my_nloop
   integer(int64) :: remainder

   remainder = mod(nloop, int(nnodes, int64))
   if (remainder > myid) then
      my_nloop = (nloop/nnodes) - myid + 1
   else
      my_nloop = (nloop/nnodes) - remainder
   endif
   end subroutine loop_divide4_int64
   !------------------------------------------------
   subroutine loop_divide4_int32(nloop,nnodes,myid,my_nloop)
   implicit none
   integer, intent(in)  :: nloop
   integer, intent(in)  :: nnodes, myid
   integer, intent(out) :: my_nloop
   integer :: remainder

   remainder = mod(nloop, nnodes)
   if (remainder > myid) then
      my_nloop = (nloop/nnodes) - myid + 1
   else
      my_nloop = (nloop/nnodes) - remainder
   endif
   end subroutine loop_divide4_int32
   !------------------------------------------------
   subroutine loop_divide_int64(nloop,nthreads,myid,mystart,myend)
   implicit none
   integer(kind=int64), intent(in)  :: nloop
   integer,             intent(in)  :: nthreads, myid
   integer(kind=int64), intent(out) :: mystart, myend
   integer :: remainder

   remainder = mod(nloop, int(nthreads, int64))
   mystart   = myid * (nloop/nthreads) + 1
   if (remainder > myid) then
      mystart = mystart + myid
      myend   = mystart + (nloop/nthreads)
   else
      mystart = mystart + remainder
      myend   = mystart + (nloop/nthreads) - 1
   endif
   end subroutine loop_divide_int64
   !------------------------------------------------
   subroutine loop_divide_int32(nloop,nthreads,myid,mystart,myend)
   implicit none
   integer, intent(in)  :: nloop
   integer, intent(in)  :: nthreads, myid
   integer, intent(out) :: mystart, myend
   integer :: remainder

   remainder = mod(nloop, nthreads)
   mystart   = myid * (nloop/nthreads) + 1
   if (remainder > myid) then
      mystart = mystart + myid
      myend   = mystart + (nloop/nthreads)
   else
      mystart = mystart + remainder
      myend   = mystart + (nloop/nthreads) - 1
   endif
   end subroutine loop_divide_int32
   !------------------------------------------------
   function output_stem(filename) result(stem)
   !--- The stem every output file name is built on (<stem>_rates,
   !--- <stem>_lines.txt, ...): filename with a recognized output extension
   !--- ('.fits.gz', '.fits', '.hdf5', '.h5') stripped.  The directory part
   !--- is kept, so the outputs are written where filename points; a relative
   !--- directory is relative to the working directory, as for any OPEN.
   implicit none
   character(len=*), intent(in) :: filename
   character(len(filename))     :: stem
   character(len=8), parameter  :: extensions(4) = &
      [character(len=8) :: '.fits.gz', '.fits', '.hdf5', '.h5']
   integer :: n, k, m
   n    = len_trim(filename)
   stem = filename(1:n)
   do k = 1, size(extensions)
      m = len_trim(extensions(k))
      if (n >= m) then
         if (filename(n-m+1:n) == extensions(k)(1:m)) then
            stem = filename(1:n-m)
            exit
         endif
      endif
   enddo
   end function output_stem
   !------------------------------------------------
   function directory_exists(path) result(exists)
   !--- .true. when path names an existing directory.  POSIX access() on
   !--- path//'/.' through ISO_C_BINDING: the '/.' component resolves only
   !--- through a directory (ENOTDIR otherwise), and the call behaves the same
   !--- under every Fortran compiler, whereas INQUIRE has no standard form
   !--- for a directory (DIRECTORY= is an Intel extension).
   use, intrinsic :: iso_c_binding, only : c_char, c_int, c_null_char
   implicit none
   character(len=*), intent(in) :: path
   logical :: exists
   integer(c_int), parameter :: F_OK = 0_c_int
   interface
      function c_access(name, mode) bind(C, name='access') result(status)
         import :: c_char, c_int
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value              :: mode
         integer(c_int)                     :: status
      end function c_access
   end interface
   exists = c_access(trim(path)//'/.'//c_null_char, F_OK) == 0_c_int
   end function directory_exists
   !------------------------------------------------
   function get_base_input_name(filename) result(base_name)
   !--- The input file's name without its directory and without everything
   !--- from its last '.in' on (the whole name when it has none).
   character(len=*), intent(in) :: filename
   character(len=PATH_LEN) :: base_name
   integer :: i1,i2
   i1        = index(filename,'/', back=.true.)+1
   i2        = index(filename(i1:),'.in', back=.true.)
   if (i2 == 0) then
      base_name = trim(filename(i1:))
   else
      base_name = filename(i1:i1+i2-2)
   endif
   end function get_base_input_name
   !------------------------------------------------
   subroutine copy_file(infile, outfile, ierr)
   implicit none
   character(len=*),  intent(in)  :: infile
   character(len=*),  intent(in)  :: outfile
   integer, optional, intent(out) :: ierr
   integer :: u_in, u_out, ios
   integer(1), allocatable :: buf(:)
   integer(8) :: fsize

   open(newunit=u_in,  file=trim(infile),  access='stream', form='unformatted', &
        status='old',     action='read',  iostat=ios)
   if (ios /= 0) then
      if (present(ierr)) ierr = ios
      return
   end if
   open(newunit=u_out, file=trim(outfile), access='stream', form='unformatted', &
        status='replace', action='write', iostat=ios)
   if (ios /= 0) then
      close(u_in)
      if (present(ierr)) ierr = ios
      return
   end if
   inquire(unit=u_in, size=fsize)
   if (fsize > 0) then
      allocate(buf(fsize))
      read(u_in)  buf
      write(u_out) buf
   end if
   close(u_in)
   close(u_out)
   if (present(ierr)) ierr = 0
   end subroutine copy_file
   !------------------------------------------------
   subroutine time_stamp(dtime, reset)
#ifdef MPI
   use mpi
#elif _OPENMP
   use omp_lib
#endif
   implicit none
   real(kind=real64), intent(out) :: dtime
   logical, optional, intent(in)  :: reset
   !--- local variables
   real(kind=real64)  :: time2
   logical            :: time_stamp_reset
   real(real64), save :: time1
   logical,      save :: first_time_stamp__ = .true.

   if (present(reset)) then
      time_stamp_reset = reset
   else
      time_stamp_reset = .false.
   endif

   if (first_time_stamp__ .or. time_stamp_reset) then
#ifdef MPI
      time1 = MPI_WTIME()
#elif _OPENMP
      time1 = omp_get_wtime()
#else
      call cpu_time(time1)
#endif
      first_time_stamp__ = .false.
      dtime              = 0.0_real64
      return
   endif

#ifdef MPI
   time2 = MPI_WTIME()
#elif _OPENMP
   time2 = omp_get_wtime()
#else
   call cpu_time(time2)
#endif
   dtime = time2 - time1
   end subroutine time_stamp
   !------------------------------------------------
   function get_date_time() result(date_time)
   implicit none
   integer,dimension(8) :: values
   character(len=19)    :: date_time
   call date_and_time(VALUES=values)
   write(date_time,'(i4,a,i2.2,a,i2.2,1x,i2.2,a,i2.2,a,i2.2)') &
               values(1),'/',values(2),'/',values(3), values(5),':',values(6),':',values(7)
   return
   end function get_date_time
   !------------------------------------------------
   ! End the run with exit status 1 and its reason in the log, from whichever
   ! rank meets the failure, at any point of the run (before MPI_INIT, inside
   ! or outside a collective, after MPI_FINALIZE), whether one rank or every
   ! rank meets it.  The reason is written to standard output as
   !    ERROR [rank r]: <message>
   ! (a message of several lines joins them with new_line('a')), standard
   ! output and standard error are flushed, and the run is aborted:
   !   - rank 0 writes, flushes and calls MPI_ABORT at once;
   !   - any other rank first waits ABORT_GRACE_SECONDS.  When rank 0 meets
   !     the same failure (an input or file error that every rank sees), its
   !     MPI_ABORT ends the waiting ranks, so the log holds the reason once.
   !     When the failure is this rank's alone (a packet history, a leaf
   !     solve, a file only this node lacks), nothing ends the run during
   !     the wait, and this rank writes its own reason and aborts.  The wait
   !     is a clock loop with no MPI communication, so it cannot hang.
   ! Before this routine, a site wrote only on rank 0 and every rank called
   ! MPI_ABORT: a non-root rank that got there first ended rank 0 before its
   ! line was written or flushed, and the log held no reason at all.
   ! Failure modes (neither loses the reason): on a host so loaded that
   ! rank 0's abort takes longer than ABORT_GRACE_SECONDS to reach the other
   ! ranks, they print the same line as well; a failure met by non-root
   ! ranks only ends ABORT_GRACE_SECONDS later than an immediate abort.
   ! Without MPI (not yet initialized, or already finalized) the reason is
   ! written as "ERROR: <message>" and the process stops with status 1.
   ! The same is done inside an OpenMP parallel region (a cell solve): only
   ! the main thread may call MPI there (MPI_THREAD_FUNNELED), so the first
   ! thread that gets here writes the reason and ends its process, and mpirun
   ! ends the other ranks when it sees that status.
   subroutine abort_run(message)
   use mpi
!$ use omp_lib, only : omp_in_parallel
   use, intrinsic :: iso_fortran_env, only : output_unit, error_unit
   implicit none
   character(len=*), intent(in) :: message
   real(kind=real64), parameter :: ABORT_GRACE_SECONDS = 2.0_real64
   logical :: initialized, finalized
   integer :: rank, ierr
   real(kind=real64) :: t0
!$ if (omp_in_parallel()) then
!$omp critical (abort_message)
!$    write(output_unit,'(2a)') ' ERROR: ', trim(message)
!$    flush(output_unit)
!$    flush(error_unit)
!$    error stop 1, quiet=.true.
!$omp end critical (abort_message)
!$ end if
   call MPI_INITIALIZED(initialized, ierr)
   call MPI_FINALIZED(finalized, ierr)
   if (.not. initialized .or. finalized) then
      write(output_unit,'(2a)') ' ERROR: ', trim(message)
      flush(output_unit)
      flush(error_unit)
      error stop 1, quiet=.true.
   end if
   call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
   if (rank /= 0) then
      t0 = MPI_WTIME()
      do while (MPI_WTIME() - t0 < ABORT_GRACE_SECONDS)
      end do
   end if
   write(output_unit,'(a,i0,2a)') ' ERROR [rank ', rank, ']: ', trim(message)
   flush(output_unit)
   flush(error_unit)
   call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
   end subroutine abort_run
   !------------------------------------------------
   ! End the run on a rejected input, with exit status 1 so that mpirun and
   ! any script that runs it see the failure (MPI_FINALIZE followed by a
   ! bare STOP exits 0).  Only for checks that every rank evaluates on the
   ! same data -- the namelist and what follows from it -- so every rank
   ! arrives here together: rank 0 prints the message once, all ranks
   ! finalize MPI and stop.  An error that one rank can meet alone (a file
   ! read, a failed allocation) takes abort_run instead, since a rank
   ! waiting here for the others would wait forever.
   subroutine refuse_input(message)
   use mpi
   implicit none
   character(len=*), intent(in) :: message
   integer :: rank, ierr
   call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
   if (rank == 0) then
      write(*,'(2a)') 'ERROR: ', message
      flush(6)
   end if
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   call MPI_FINALIZE(ierr)
   error stop 1, quiet=.true.
   end subroutine refuse_input
   !------------------------------------------------
end module utility
