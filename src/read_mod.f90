! MoCHII: copied from MoCafe_v2.00/src/read_mod.f90 (2026-07-11)
module read_mod
  use utility, only : abort_run
  use define
  use iofile_mod
contains
  !=================================================================
  ! get 3D dimeisions from density file (FITS or HDF5).
  subroutine get_dimension(fname,nx,ny,nz,status,reduce_factor)
  implicit none
  character(len=*), intent(in)  :: fname
  integer,          intent(out) :: nx,ny,nz
  integer,           intent(inout) :: status
  integer, optional, intent(inout) :: reduce_factor

  !--- local variables
  type(io_file_type) :: file

  status = 0
  call io_open_old(file,trim(fname),status)
  if (status == 0) then
     call io_get_keyword(file,'NAXIS1',nx,status)
     call io_get_keyword(file,'NAXIS2',ny,status)
     call io_get_keyword(file,'NAXIS3',nz,status)
     if (present(reduce_factor)) then
        if (reduce_factor > 1) then
           if ((nx/reduce_factor) > 0 .and. (ny/reduce_factor) > 0 .and. (nz/reduce_factor) > 0) then
              nx = nx/reduce_factor
              ny = ny/reduce_factor
              nz = nz/reduce_factor
           else
              reduce_factor = 1
              write(*,*) 'Oops, Using the original size...'
           endif
        endif
     endif
  else
     write(*,*) 'Error in reading the data file :', trim(fname),' status = ',status
  endif
  call io_close(file,status)
  end subroutine
  !=================================================================
  ! Read the 3D image of fname into array.  Without a reduction (no
  ! reduce_factor, or reduce_factor <= 1) the image is read straight into
  ! array, whose shape must be that of the image; with reduce_factor > 1 the
  ! full-resolution image is read into a scratch cube and averaged over
  ! reduce_factor^3 blocks (incomplete blocks at the high ends dropped).
  subroutine read_3D(fname,array,reduce_factor,centering)
  implicit none
  character(len=*),    intent(in) :: fname
  real(kind=wp),    intent(inout) :: array(:,:,:)
  integer, optional,   intent(in) :: reduce_factor, centering

  !--- local variables
  type(io_file_type) :: file
  integer :: status
  integer :: n1,n2,n3,nreduce
  integer :: loc(3),n1cen,n2cen,n3cen
  integer :: i,j,k,i1,i2,j1,j2,k1,k2
  real(kind=wp), allocatable :: arr(:,:,:)
  character(len=160) :: reason
  real(kind=wp) :: extreme

  nreduce = 1
  if (present(reduce_factor)) nreduce = max(reduce_factor, 1)
  status = 0
  call io_open_old(file,trim(fname),status)
  if (status == 0) then
     call io_get_keyword(file,'NAXIS1',n1,status)
     call io_get_keyword(file,'NAXIS2',n2,status)
     call io_get_keyword(file,'NAXIS3',n3,status)
  endif
  if (status == 0) then
     if (any(shape(array) /= [n1,n2,n3]/nreduce)) then
        write(reason,'(a,3(i0,1x),a,i0,a,3(i0,1x),a)') 'image ', n1, n2, n3, &
             'reduced by ', nreduce, ' does not fill an array of ', shape(array), '.'
        call abort_run('read_3D: '//trim(fname)//': '//trim(reason))
     endif
     if (nreduce == 1) then
        call io_read_image(file,array,status)
     else
        allocate(arr(n1,n2,n3))
        call io_read_image(file,arr,status)
     endif
     call io_close(file,status)
  endif
  !--- abort on open/read failure: falling through would use an unread
  !--- array and undefined n1/n2/n3 below.
  if (status /= 0) then
     write(*,*) 'Error in reading the data file :', trim(fname),' status = ',status
     write(reason,'(a,i0,a)') ' (status = ', status, ') - aborting.'
     call abort_run('read_3D: cannot read '//trim(fname)//trim(reason))
  endif

  if (nreduce > 1) then
     n1 = n1/nreduce
     n2 = n2/nreduce
     n3 = n3/nreduce
     do k=1,n3
     do j=1,n2
     do i=1,n1
        i2 = nreduce*i
        i1 = i2 - (nreduce-1)
        j2 = nreduce*j
        j1 = j2 - (nreduce-1)
        k2 = nreduce*k
        k1 = k2 - (nreduce-1)
        array(i,j,k) = sum(arr(i1:i2,j1:j2,k1:k2))/nreduce**3
     enddo
     enddo
     enddo
     deallocate(arr)
  endif

  if (present(centering)) then
     if (centering == 1 .or. centering == 2) then
        !--- move the density minimum (centering = 1) or maximum (2) to the
        !--- center cell by a circular shift of the cube: the middle cell for
        !--- an odd length, the lower of the two middle ones for an even length.
        n1cen = (n1+1)/2
        n2cen = (n2+1)/2
        n3cen = (n3+1)/2
        if (centering == 1) then
           loc = minloc(array)
        else
           loc = maxloc(array)
        endif
        call circular_shift_3d(array, loc(1)-n1cen, loc(2)-n2cen, loc(3)-n3cen)
        !--- check by value: several cells may share the extremum (zero-density
        !--- cells, a reduced clumpy cube), and minloc/maxloc then return the
        !--- first of them, which need not be the cell moved to the center.
        if (centering == 1) then
           extreme = minval(array)
        else
           extreme = maxval(array)
        endif
        if (array(n1cen,n2cen,n3cen) /= extreme) then
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
           write(6,*) 'Something wrong. Please check the centering algorithm.'
           write(6,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        endif
     endif
  endif

  end subroutine read_3D
!--------------------------------------------------------------
  subroutine circular_shift_3d(array, s1, s2, s3)
  !--- array(i,j,k) <- array(i+s1, j+s2, k+s3) with the indices taken
  !--- cyclically (the result of cshift along each dimension), made one plane
  !--- at a time with explicit index arithmetic: the extra memory is the one
  !--- plane allocated here, with no compiler temporary on the stack.
  real(kind=wp), intent(inout) :: array(:,:,:)
  integer,       intent(in)    :: s1, s2, s3
  real(kind=wp), allocatable   :: plane(:,:)
  integer :: n1, n2, n3, i, j, k, t1, t2, t3
  n1 = size(array,1);  n2 = size(array,2);  n3 = size(array,3)
  t1 = modulo(s1,n1);  t2 = modulo(s2,n2);  t3 = modulo(s3,n3)
  if (t1 /= 0 .or. t2 /= 0) then
     allocate(plane(n1,n2))
     do k = 1, n3
        plane(:,:) = array(:,:,k)
        do j = 1, n2
           do i = 1, n1
              array(i,j,k) = plane(modulo(i-1+t1,n1)+1, modulo(j-1+t2,n2)+1)
           enddo
        enddo
     enddo
     deallocate(plane)
  endif
  if (t3 /= 0) then
     allocate(plane(n1,n3))
     do j = 1, n2
        plane(:,:) = array(:,j,:)
        do k = 1, n3
           array(:,j,k) = plane(:, modulo(k-1+t3,n3)+1)
        enddo
     enddo
     deallocate(plane)
  endif
  end subroutine circular_shift_3d
!--------------------------------------------------------------
end module read_mod
