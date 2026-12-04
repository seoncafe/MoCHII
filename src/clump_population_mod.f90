module clump_population_mod
! Population geometry adapted from MoCafe v2.00/src/clump_mod.f90.
! This is a modified port: hydrogen density replaces grey dust opacity,
! every sphere is contained, overlaps are errors, and tables use binary64.
! Profile definitions and the five-column ASCII format follow that source.
  use define, only: wp, par, mpar, PATH_LEN
  use mpi
#ifdef HDF5
  use hdf5, only: hid_t, hsize_t, h5dopen_f, h5dget_space_f, h5sget_simple_extent_ndims_f, &
       h5sget_simple_extent_dims_f, h5sclose_f, h5dclose_f
#endif
  use utility, only: abort_run, is_finite
  use iofile_mod
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  public :: clump_population, clump_proposal_initialize, clump_radial_proposal
  public :: clump_filling_factors, put_clump_keywords
  integer(int64), parameter :: MAX_STALL = 5000000_int64
  real(wp), parameter :: pi_clump = acos(-1.0_wp)
  integer(int64) :: placement_state(4)
  real(wp), allocatable :: profile_radius(:), profile_factor(:,:)
  real(wp) :: proposal_envelope
contains

  subroutine clump_population(x,y,z,r,nh,xhi,te,ndust)
    real(wp), allocatable, intent(out) :: x(:),y(:),z(:),r(:),nh(:),xhi(:),te(:),ndust(:)
    integer :: n, flags(3), ierr
    if (mpar%p_rank == 0) then
       if (.not.is_finite(par%rmax) .or. par%rmax <= 0.0_wp) &
            call abort_run('Clumps require finite rmax > 0')
       if (.not.is_finite(par%rmin) .or. max(0.0_wp,par%rmin) >= par%rmax) &
            call abort_run('Clumps require rmin < rmax')
       if (len_trim(par%clump_input_file) > 0) then
          call read_population(x,y,z,r,nh,xhi,te,ndust)
       else
          call generate_population(x,y,z,r,nh)
       endif
       call validate_population(x,y,z,r,nh,xhi,te,ndust)
       if (par%save_clump_info) call write_population(x,y,z,r,nh,xhi,te,ndust)
       n = size(x)
       flags = [merge(1,0,allocated(xhi)),merge(1,0,allocated(te)),merge(1,0,allocated(ndust))]
    endif
    call MPI_BCAST(n,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call population_mpi_check(ierr)
    call MPI_BCAST(flags,3,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call population_mpi_check(ierr)
    if (mpar%p_rank /= 0) then
       allocate(x(n),y(n),z(n),r(n),nh(n))
       if (flags(1)==1) allocate(xhi(n))
       if (flags(2)==1) allocate(te(n))
       if (flags(3)==1) allocate(ndust(n))
    endif
    call broadcast_values(x)
    call broadcast_values(y)
    call broadcast_values(z)
    call broadcast_values(r)
    call broadcast_values(nh)
    if (flags(1)==1) call broadcast_values(xhi)
    if (flags(2)==1) call broadcast_values(te)
    if (flags(3)==1) call broadcast_values(ndust)
    if (allocated(profile_radius)) deallocate(profile_radius,profile_factor)
  end subroutine clump_population

  subroutine population_mpi_check(status)
    integer, intent(in) :: status
    if (status /= MPI_SUCCESS) call abort_run('MPI failure communicating clump population')
  end subroutine population_mpi_check

  subroutine broadcast_values(a)
    real(wp), intent(inout) :: a(:)
    integer :: ierr
    call MPI_BCAST(a,size(a),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call population_mpi_check(ierr)
  end subroutine broadcast_values

  ! Addition modulo 2^64 with a carry between two unsigned 32-bit halves.
  pure integer(int64) function word_sum(x,y) result(word)
    integer(int64), intent(in) :: x,y
    integer(int64) :: low,high
    low=ibits(x,0,32)+ibits(y,0,32)
    high=shiftr(x,32)+shiftr(y,32)+shiftr(low,32)
    word=ior(shiftl(high,32),ibits(low,0,32))
  end function word_sum

  ! Seeding uses the low four base-65536 digits of the exact product.
  pure integer(int64) function word_product(x,y) result(word)
    integer(int64), intent(in) :: x,y
    integer(int64) :: carry
    integer :: i,j
    word=0_int64
    carry=0_int64
    do i=0,3
       do j=0,i
          carry=carry+ibits(x,16*j,16)*ibits(y,16*(i-j),16)
       enddo
       word=ior(word,shiftl(ibits(carry,0,16),16*i))
       carry=shiftr(carry,16)
    enddo
  end function word_product

  subroutine placement_seed(seed)
    integer, intent(in) :: seed
    integer(int64) :: state, z
    integer :: i
    ! SplitMix64 by Steele, Lea and Flood, using Vigna's reference constants.
    state=int(seed,int64)
    do i=1,4
       state=word_sum(state,int(z'9E3779B97F4A7C15',int64))
       z=ieor(state,shiftr(state,30))
       z=word_product(z,int(z'BF58476D1CE4E5B9',int64))
       z=ieor(z,shiftr(z,27))
       z=word_product(z,int(z'94D049BB133111EB',int64))
       placement_state(i)=ieor(z,shiftr(z,31))
    enddo
  end subroutine placement_seed

  real(wp) function placement_uniform() result(u)
    integer(int64) :: bits, shifted
    ! xoshiro256** 1.0 by Blackman and Vigna. Only rank zero advances
    ! these four private state words. The upper 53 result bits give [0,1).
    bits=word_sum(shiftl(placement_state(2),2),placement_state(2))
    bits=ishftc(bits,7)
    bits=word_sum(shiftl(bits,3),bits)
    shifted=shiftl(placement_state(2),17)
    placement_state(3)=ieor(placement_state(3),placement_state(1))
    placement_state(4)=ieor(placement_state(4),placement_state(2))
    placement_state(2)=ieor(placement_state(2),placement_state(3))
    placement_state(1)=ieor(placement_state(1),placement_state(4))
    placement_state(3)=ieor(placement_state(3),shifted)
    placement_state(4)=ishftc(placement_state(4),45)
    u=real(shiftr(bits,11),wp)*2.0_wp**(-53)
  end function placement_uniform

  real(wp) function radial_shape(axis,d) result(f)
    integer, intent(in) :: axis
    real(wp), intent(in) :: d
    character(len=32) :: law
    real(wp) :: alpha, scale, t
    integer :: lo,hi,mid
    select case(axis)
    case(1)
       law=par%clump_radius_profile; alpha=par%clump_radius_alpha; scale=par%clump_radius_r0
    case(2)
       law=par%clump_density_profile; alpha=par%clump_density_alpha; scale=par%clump_density_r0
    case(3)
       law=par%clump_number_profile; alpha=par%clump_number_alpha; scale=par%clump_number_r0
    end select
    if (.not.is_finite(alpha) .or. .not.is_finite(scale)) &
         call abort_run('Clump profile alpha and r0 must be finite')
    if (scale<=0.0_wp) scale=par%rmax
    select case(trim(law))
    case('constant')
       f=1.0_wp
    case('powerlaw')
       ! MoCafe central flattening: r >= 0.05 r0.
       f=(max(d,0.05_wp*scale)/scale)**(-alpha)
    case('gaussian')
       f=exp(-(d/scale)**2)
    case('exponential')
       f=exp(-d/scale)
    case('file')
       if (.not.allocated(profile_radius)) call abort_run('file profile requires clump_profile_file')
       lo=1; hi=size(profile_radius)
       do while(hi-lo>1)
          mid=(lo+hi)/2
          if(d>=profile_radius(mid)) then
             lo=mid
          else
             hi=mid
          endif
       enddo
       t=max(0.0_wp,min(1.0_wp,(d-profile_radius(lo))/(profile_radius(hi)-profile_radius(lo))))
       f=(1.0_wp-t)*profile_factor(axis,lo)+t*profile_factor(axis,hi)
    case default
       call abort_run('Unknown clump radial profile: '//trim(law))
    end select
    if (.not.is_finite(f) .or. f<0.0_wp) call abort_run('Invalid clump radial profile value')
    if(axis==1 .and. f<=0.0_wp) call abort_run('Clump radius profile must be strictly positive')
  end function radial_shape

  subroutine read_profiles()
    integer :: u, ios, n, i, mark
    character(len=2048) :: line
    real(wp) :: values(5)
    if (allocated(profile_radius)) deallocate(profile_radius,profile_factor)
    if (trim(par%clump_radius_profile)/='file' .and. trim(par%clump_density_profile)/='file' .and. &
         trim(par%clump_number_profile)/='file') return
    if(len_trim(par%clump_profile_file)==0) call abort_run('file profile requires clump_profile_file')
    open(newunit=u,file=trim(par%clump_profile_file),status='old',action='read',iostat=ios)
    if(ios/=0) call abort_run('Cannot open clump_profile_file: '//trim(par%clump_profile_file))
    n=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios<0) exit
       if(ios/=0) call abort_run('Cannot read clump_profile_file')
       line=adjustl(line)
       if(len_trim(line)==0 .or. line(1:1)=='#') cycle
       n=n+1
    enddo
    if(n<2) call abort_run('clump_profile_file requires at least two rows')
    allocate(profile_radius(n),profile_factor(3,n))
    rewind(u)
    i=0
    do
       read(u,'(a)',iostat=ios) line
       if(ios<0) exit
       if(ios/=0) call abort_run('Cannot read clump_profile_file')
       line=adjustl(line)
       if(len_trim(line)==0 .or. line(1:1)=='#') cycle
       mark=index(line,'#')
       if(mark>0) line=line(:mark-1)
       read(line,*,iostat=ios) values
       if(ios/=0) call abort_run('Malformed clump_profile_file row; expected r, radius, nH, T, number')
       if(any(.not.is_finite(values))) call abort_run('Nonfinite clump_profile_file value')
       if(values(1)<0.0_wp .or. values(2)<=0.0_wp .or. values(3)<0.0_wp .or. values(5)<0.0_wp) &
            call abort_run('Invalid radius or profile factor in clump_profile_file')
       i=i+1
       profile_radius(i)=values(1)
       profile_factor(:,i)=values([2,3,5])
       if(i>1) then
          if(profile_radius(i)<=profile_radius(i-1)) call abort_run('Clump profile radii must increase strictly')
       endif
    enddo
    close(u)
    ! Column 4 is retained for compatibility with MoCafe/LaRT and ignored.
  end subroutine read_profiles

  real(wp) function shape_maximum(axis) result(f)
    integer, intent(in) :: axis
    integer :: i
    ! Analytic laws are monotone; a piecewise linear table has extrema at
    ! its knots. Thus this is a rejection envelope without grid bias.
    f=max(radial_shape(axis,0.0_wp),radial_shape(axis,par%rmax))
    if(allocated(profile_radius)) then
       do i=1,size(profile_radius)
          if(profile_radius(i)<=par%rmax) f=max(f,radial_shape(axis,profile_radius(i)))
       enddo
    endif
  end function shape_maximum

  integer function population_count() result(n)
    integer, parameter :: nq=16384
    integer :: i
    real(wp) :: d,dr,w,number_integral,volume_integral,area_integral,rc,number_shape,count_real,rinner
    if(par%clump_N_clumps>0) then
       n=par%clump_N_clumps
       return
    endif
    ! MoCafe count normalization integrates the specified number density in
    ! the shell before hard-sphere placement rejection. Radii are in code
    ! length units; 4pi factors cancel in these ratios. Composite Simpson.
    rinner=max(0.0_wp,par%rmin)
    dr=(par%rmax-rinner)/real(nq,wp)
    number_integral=0.0_wp; volume_integral=0.0_wp; area_integral=0.0_wp
    do i=0,nq
       d=rinner+real(i,wp)*dr
       w=2.0_wp
       if(mod(i,2)==1) w=4.0_wp
       if(i==0 .or. i==nq) w=1.0_wp
       rc=par%clump_radius*radial_shape(1,d)
       number_shape=radial_shape(3,d)
       number_integral=number_integral+w*number_shape*d*d
       volume_integral=volume_integral+w*number_shape*d*d*rc**3
       area_integral=area_integral+w*number_shape*rc**2
    enddo
    if(number_integral<=0.0_wp) call abort_run('Clump number profile has zero integral')
    if(par%clump_f_vol>0.0_wp) then
       if(volume_integral<=0.0_wp) call abort_run('Clump volume profile has zero integral')
       count_real=par%clump_f_vol*par%rmax**3*shell_volume_ratio()*number_integral/volume_integral
    else if(par%clump_f_cov>0.0_wp) then
       if(area_integral<=0.0_wp) call abort_run('Clump projected area profile has zero integral')
       count_real=4.0_wp*par%clump_f_cov*number_integral/area_integral
    else
       call abort_run('Specify clump_N_clumps, clump_f_vol, or clump_f_cov')
    endif
    if(.not.is_finite(count_real)) call abort_run('Nonfinite requested clump count')
    if(count_real>real(huge(n)-1,wp)) call abort_run('Clump count exceeds supported integer range')
    n=max(1,nint(count_real))
  end function population_count

  subroutine clump_proposal_initialize()
    ! Called on the sampling rank only. The proposal test uses these same
    ! definitions and this independent stream as the production population.
    call read_profiles()
    proposal_envelope=shape_maximum(3)
    if(proposal_envelope<=0.0_wp) call abort_run('Clump number profile is zero throughout the sphere')
    call placement_seed(par%clump_seed)
  end subroutine clump_proposal_initialize

  subroutine clump_radial_proposal(d,rc,admissible)
    real(wp), intent(out) :: d,rc
    logical, intent(out) :: admissible
    real(wp) :: rinner
    rinner=max(0.0_wp,par%rmin)
    d=(rinner**3+placement_uniform()*(par%rmax**3-rinner**3))**(1.0_wp/3.0_wp)
    rc=par%clump_radius*radial_shape(1,d)
    admissible=.false.
    if(placement_uniform()*proposal_envelope>=radial_shape(3,d)) return
    if(d+rc>par%rmax) return
    if(rinner>0.0_wp .and. d-rc<rinner) return
    admissible=.true.
  end subroutine clump_radial_proposal

  subroutine generate_population(x,y,z,r,nh)
    real(wp), allocatable, intent(out) :: x(:),y(:),z(:),r(:),nh(:)
    integer :: n,i,g,ix,iy,iz,cell
    integer, allocatable :: head(:),next(:)
    integer(int64) :: stall
    real(wp) :: d,rc,mu,phi,s,cx,cy,cz,max_radius,width,half_angle,cos_limit
    logical :: admissible
    character(len=160) :: message
    if(.not.is_finite(par%clump_radius) .or. par%clump_radius<=0.0_wp) &
         call abort_run('Generated population requires clump_radius > 0')
    if(.not.is_finite(par%clump_nH) .or. par%clump_nH<0.0_wp) &
         call abort_run('Generated population requires clump_nH >= 0')
    if(trim(par%dust_density_law)=='from_file') &
         call abort_run('Clump dust_density_law=from_file requires a population with NDUST')
    call clump_proposal_initialize()
    n=population_count()
    allocate(x(n),y(n),z(n),r(n),nh(n))
    max_radius=par%clump_radius*shape_maximum(1)
    if(.not.is_finite(max_radius)) call abort_run('Nonfinite maximum clump radius')
    ! Grid cell width >= twice the maximum radius, so 27 cells suffice.
    g=max(1,min(128,int(min(128.0_wp,par%rmax/max_radius))))
    width=2.0_wp*par%rmax/real(g,wp)
    allocate(head(g**3),next(n)); head=0; next=0
    cos_limit=-1.0_wp; half_angle=0.0_wp
    if(par%cone_opening>0.0_wp .and. par%cone_opening<90.0_wp) then
       half_angle=par%cone_opening*pi_clump/180.0_wp
       cos_limit=cos(half_angle)
    endif
    i=0; stall=0_int64
    do while(i<n)
       stall=stall+1_int64
       if(stall>MAX_STALL) then
          write(message,'(a,i0,a,i0,a)') 'Clump placement stalled: requested ',n,', reached ',i, &
               ' after 5000000 consecutive rejected trials'
          call abort_run(trim(message))
       endif
       ! Exact radial proposal: uniform shell volume, then rejection by the
       ! number-density law. Containment rejection does not discretize r.
       call clump_radial_proposal(d,rc,admissible)
       if(.not.admissible) cycle
       if(cos_limit>0.0_wp) then
          mu=cos_limit+(1.0_wp-cos_limit)*placement_uniform()
          if(placement_uniform()<0.5_wp) mu=-mu
       else
          mu=2.0_wp*placement_uniform()-1.0_wp
       endif
       s=sqrt(max(0.0_wp,1.0_wp-mu*mu))
       ! The whole clump must lie within either cone, not only its center.
       if(cos_limit>0.0_wp) then
          if(d*(abs(mu)*sin(half_angle)-s*cos_limit)<rc) cycle
       endif
       phi=2.0_wp*pi_clump*placement_uniform()
       cx=d*s*cos(phi); cy=d*s*sin(phi); cz=d*mu
       ix=grid_coordinate(cx,width,g); iy=grid_coordinate(cy,width,g); iz=grid_coordinate(cz,width,g)
       if(sphere_overlap(cx,cy,cz,rc,x,y,z,r,head,next,g,width)) cycle
       i=i+1; stall=0_int64
       x(i)=cx; y(i)=cy; z(i)=cz; r(i)=rc; nh(i)=par%clump_nH*radial_shape(2,d)
       cell=1+ix+g*iy+g*g*iz
       next(i)=head(cell); head(cell)=i
    enddo
  end subroutine generate_population

  integer function grid_coordinate(x,width,g) result(i)
    real(wp), intent(in) :: x,width
    integer, intent(in) :: g
    i=max(0,min(g-1,int((x+par%rmax)/width)))
  end function grid_coordinate

  logical function sphere_overlap(cx,cy,cz,rc,x,y,z,r,head,next,g,width) result(overlap)
    real(wp), intent(in) :: cx,cy,cz,rc,x(:),y(:),z(:),r(:),width
    integer, intent(in) :: head(:),next(:),g
    integer :: ix,iy,iz,jx,jy,jz,j,cell
    real(wp) :: separation
    ix=grid_coordinate(cx,width,g); iy=grid_coordinate(cy,width,g); iz=grid_coordinate(cz,width,g)
    overlap=.false.
    do jz=max(0,iz-1),min(g-1,iz+1)
       do jy=max(0,iy-1),min(g-1,iy+1)
          do jx=max(0,ix-1),min(g-1,ix+1)
             cell=1+jx+g*jy+g*g*jz; j=head(cell)
             do while(j>0)
                separation=(rc+r(j))*(1.0_wp-1.0e-12_wp)
                if((cx-x(j))**2+(cy-y(j))**2+(cz-z(j))**2<separation**2) then
                   overlap=.true.
                   return
                endif
                j=next(j)
             enddo
          enddo
       enddo
    enddo
  end function sphere_overlap

  subroutine validate_population(x,y,z,r,nh,xhi,te,ndust)
    real(wp), intent(in) :: x(:),y(:),z(:),r(:),nh(:)
    real(wp), allocatable, intent(in) :: xhi(:),te(:),ndust(:)
    integer :: n,i,g,cell,ix,iy,iz
    integer, allocatable :: head(:),next(:)
    real(wp) :: d,width
    character(len=100) :: message
    n=size(x)
    if(n<1) call abort_run('Clump population must contain at least one clump')
    if(any(.not.is_finite(x)) .or. any(.not.is_finite(y)) .or. &
         any(.not.is_finite(z)) .or. any(.not.is_finite(r)) .or. &
         any(.not.is_finite(nh))) call abort_run('Nonfinite clump population value')
    if(any(r<=0.0_wp) .or. any(nh<0.0_wp)) call abort_run('Clumps require R_CLUMP > 0 and NH >= 0')
    if(allocated(xhi)) then
       if(any(.not.is_finite(xhi)) .or. any(xhi<0.0_wp) .or. any(xhi>1.0_wp)) &
            call abort_run('Clump XHI must be finite and in [0,1]')
    endif
    if(allocated(te)) then
       if(.not.par%solve_te) call abort_run('Clump TE column requires solve_te = true')
       if(any(.not.is_finite(te)) .or. any(te<=0.0_wp)) call abort_run('Clump TE must be finite and > 0')
    endif
    if(allocated(ndust)) then
       if(any(.not.is_finite(ndust)) .or. any(ndust<0.0_wp)) &
            call abort_run('Clump NDUST must be finite and >= 0')
    else
       if(trim(par%dust_density_law)=='from_file') call abort_run('Clump dust law from_file requires NDUST')
    endif
    g=max(1,min(128,int(min(128.0_wp,par%rmax/maxval(r)))))
    width=2.0_wp*par%rmax/real(g,wp)
    allocate(head(g**3),next(n)); head=0; next=0
    do i=1,n
       d=sqrt(x(i)**2+y(i)**2+z(i)**2)
       if(d+r(i)>par%rmax) then
          write(message,'(a,i0)') 'Clump outside outer shell boundary, row ',i
          call abort_run(trim(message))
       endif
       if(par%rmin>0.0_wp) then
          if(d-r(i)<par%rmin) then
             write(message,'(a,i0)') 'Clump crosses inner shell boundary, row ',i
             call abort_run(trim(message))
          endif
       endif
       if(sphere_overlap(x(i),y(i),z(i),r(i),x,y,z,r,head,next,g,width)) then
          write(message,'(a,i0)') 'Overlapping clumps in population, row ',i
          call abort_run(trim(message))
       endif
       ix=grid_coordinate(x(i),width,g); iy=grid_coordinate(y(i),width,g); iz=grid_coordinate(z(i),width,g)
       cell=1+ix+g*iy+g*g*iz; next(i)=head(cell); head(cell)=i
    enddo
  end subroutine validate_population

  subroutine read_population(x,y,z,r,nh,xhi,te,ndust)
    real(wp), allocatable, intent(out) :: x(:),y(:),z(:),r(:),nh(:),xhi(:),te(:),ndust(:)
    type(io_file_type) :: file
    integer :: status,n,column,table_rows
    real(wp) :: distance_cm
    character(len=80) :: comment
    character(len=PATH_LEN) :: filename
    filename=io_resolve_filename(trim(par%clump_input_file))
    status=0
    call io_open_old(file,trim(filename),status)
    call io_status(status,'opening '//trim(filename))
    call io_move_to_next_section(file,status)
    call io_status(status,'locating population table')
    call io_get_column_number(file,'X',column,status)
    call io_status(status,'locating required X coordinate column')
    n=column_rows(file,'X',column)
    if(n<=0) call abort_run('Clump population table is empty')
    call io_get_keyword(file,'N_CLUMPS',table_rows,status,comment)
    if(status==0) then
       if(n/=table_rows) call abort_run('N_CLUMPS disagrees with clump table row count')
    endif
    status=0
    call io_get_keyword(file,'DIST_CM',distance_cm,status,comment)
    if(status==0) then
       if(.not.is_finite(distance_cm) .or. distance_cm<=0.0_wp) &
            call abort_run('Clump population DIST_CM must be finite and positive')
       if(abs(distance_cm-par%distance2cm)>1.0e-12_wp*max(distance_cm,par%distance2cm)) &
            call abort_run('Clump population DIST_CM differs from current distance_unit')
    endif
    status=0
    call io_get_column_number(file,'METALLICITY',column,status)
    if(status==0 .and. column>0) call abort_run('Clump metallicity column is forbidden; abundances are global')
    status=0
    call io_get_column_number(file,'Z_GLOBAL',column,status)
    if(status==0 .and. column>0) call abort_run('Clump Z_GLOBAL column is forbidden; abundances are global')
    call read_column(file,'X',n,x,.true.)
    call read_column(file,'Y',n,y,.true.)
    call read_column(file,'Z',n,z,.true.)
    call read_column(file,'R_CLUMP',n,r,.true.)
    call read_column(file,'NH',n,nh,.true.)
    call read_column(file,'XHI',n,xhi,.false.)
    call read_column(file,'TE',n,te,.false.)
    call read_column(file,'NDUST',n,ndust,.false.)
    status=0
    call io_close(file,status)
    call io_status(status,'closing population table')
  end subroutine read_population

  subroutine read_column(file,name,n,a,required)
    type(io_file_type), intent(in) :: file
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(wp), allocatable, intent(out) :: a(:)
    logical, intent(in) :: required
    integer :: column,status
    status=0
    call io_get_column_number(file,name,column,status)
    if(status/=0 .or. column<=0) then
       if(required) call abort_run('Missing clump population column '//name)
       return
    endif
    if(column_rows(file,name,column)/=n) call abort_run('Clump column length disagrees with X: '//name)
    allocate(a(n))
    call io_read_table_column(file,column,a,status)
    call io_status(status,'reading clump column '//name)
  end subroutine read_column

  integer function column_rows(file,name,column) result(rows)
    type(io_file_type), intent(in) :: file
    character(len=*), intent(in) :: name
    integer, intent(in) :: column
    integer :: status,typecode,repeat,width
#ifdef HDF5
    integer(hid_t) :: dataset,space
    integer(hsize_t) :: dims(1),maxdims(1)
    integer :: rank,close_status
#endif
    status=0
    if(file%format==IO_FMT_FITS) then
       call ftgnrw(file%unit,rows,status)
       call ftgtcl(file%unit,column,typecode,repeat,width,status)
       call io_status(status,'checking FITS clump column '//name)
       if(repeat/=1) call abort_run('Invalid clump column length or rank: '//name)
    else
#ifdef HDF5
       call h5dopen_f(int(file%hdf5%cur_group,hid_t),name,dataset,status)
       call io_status(status,'opening HDF5 clump column '//name)
       call h5dget_space_f(dataset,space,status)
       call io_status(status,'reading HDF5 clump column shape '//name)
       call h5sget_simple_extent_ndims_f(space,rank,status)
       call io_status(status,'reading HDF5 clump column rank '//name)
       if(rank/=1) call abort_run('Invalid clump column rank: '//name)
       call h5sget_simple_extent_dims_f(space,dims,maxdims,status)
       if(status<0) call io_status(status,'reading HDF5 clump column length '//name)
       call h5sclose_f(space,close_status)
       call io_status(close_status,'closing HDF5 clump column space '//name)
       call h5dclose_f(dataset,close_status)
       call io_status(close_status,'closing HDF5 clump column '//name)
       if(dims(1)>int(huge(rows),hsize_t)) call abort_run('Clump column length exceeds integer range')
       rows=int(dims(1))
#else
       call abort_run('HDF5 population requested without HDF5 support')
#endif
    endif
  end function column_rows

  subroutine write_population(x,y,z,r,nh,xhi,te,ndust)
    real(wp), intent(in) :: x(:),y(:),z(:),r(:),nh(:)
    real(wp), allocatable, intent(in) :: xhi(:),te(:),ndust(:)
    type(io_file_type) :: file
    integer :: status
    character(len=PATH_LEN) :: filename
    filename=trim(par%base_name)//'_clumps'//trim(io_file_extension(par%file_format))
    status=0
    call io_open_new(file,trim(filename),status)
    call io_status(status,'creating '//trim(filename))
    call io_write_table_column(file,'X',x,status,bitpix=-64)
    call io_write_table_column(file,'Y',y,status,bitpix=-64)
    call io_write_table_column(file,'Z',z,status,bitpix=-64)
    call io_write_table_column(file,'R_CLUMP',r,status,bitpix=-64)
    call io_write_table_column(file,'NH',nh,status,bitpix=-64)
    if(allocated(xhi)) call io_write_table_column(file,'XHI',xhi,status,bitpix=-64)
    if(allocated(te)) call io_write_table_column(file,'TE',te,status,bitpix=-64)
    if(allocated(ndust)) call io_write_table_column(file,'NDUST',ndust,status,bitpix=-64)
    call io_status(status,'writing binary64 clump columns')
    call io_put_keyword(file,'EXTNAME','CLUMPS','Clump population',status)
    call io_put_keyword(file,'GRIDTYPE','clump','Spherical clumps in vacuum',status)
    call put_clump_keywords(file,r,status)
    call io_put_keyword(file,'DISTUNIT',par%distance_unit,'Distance unit',status)
    call io_put_keyword(file,'DIST_CM',par%distance2cm,'Code length in cm',status)
    call io_status(status,'writing clump population metadata')
    call io_close(file,status)
    call io_status(status,'closing '//trim(filename))
    write(*,'(2a)') ' Clump population saved to ',trim(filename)
  end subroutine write_population

  ! Realized filling factors of clumps of radii r [code length] in the shell
  ! rmin <= d <= rmax:
  !   fvol  = sum V_i / V_shell = sum r_i^3 / (rmax^3 - rmin^3);
  !   farea = 0.75 sum r_i^2 / (rmax^2 + rmax rmin + rmin^2).
  ! farea is a projected-area statistic: for clumps spread uniformly in the
  ! shell it is the expected number of clumps on a radial line of sight, the
  ! quantity clump_f_cov sets. A finite sample realizes a directional
  ! average that depends on the actual center distances, and with a radial
  ! number profile the realized number of interceptions differs from farea.
  ! It is never the covered fraction of the sky when projections overlap.
  ! The population table and the leaf output files both take these values
  ! from here.
  ! Both are evaluated in units of rmax with q = rmin/rmax:
  !   fvol  = sum (r_i/rmax)^3 / [(1 - rmin/rmax)(1 + q + q^2)],
  !   farea = 0.75 sum (r_i/rmax)^2 / (1 + q + q^2),
  ! so a thin shell keeps its volume to rounding (shell_volume_ratio).
  pure subroutine clump_filling_factors(r,fvol,farea)
    real(wp), intent(in) :: r(:)
    real(wp), intent(out) :: fvol,farea
    real(wp) :: q
    q=max(0.0_wp,par%rmin)/par%rmax
    fvol=sum((r/par%rmax)**3)/shell_volume_ratio()
    farea=0.75_wp*sum((r/par%rmax)**2)/(1.0_wp+q+q*q)
  end subroutine clump_filling_factors

  ! (rmax^3 - rmin^3)/rmax^3 of the clump shell, factored as
  ! [(rmax - rmin)/rmax](1 + q + q^2) with q = rmin/rmax: the thickness is
  ! formed directly, so the result is accurate to rounding however thin the
  ! shell (the difference of the cubes loses digits as rmin -> rmax).
  pure real(wp) function shell_volume_ratio() result(ratio)
    real(wp) :: rinner,q
    rinner=max(0.0_wp,par%rmin)
    q=rinner/par%rmax
    ratio=((par%rmax-rinner)/par%rmax)*(1.0_wp+q+q*q)
  end function shell_volume_ratio

  ! The clump-medium header keywords of the population table and of the four
  ! leaf output files (rates, emis, dustemis, heimeta), for clumps of radii r
  ! [code length]. A FITS card leaves at least 43 characters for the
  ! comment of a binary64 value written with 17 digits; HDF5 stores no
  ! keyword comments. clump_filling_factors gives the full definitions of
  ! F_VOL and F_AREA.
  subroutine put_clump_keywords(file,r,status)
    type(io_file_type), intent(inout) :: file
    real(wp), intent(in) :: r(:)
    integer, intent(inout) :: status
    real(wp) :: fvol,farea
    call clump_filling_factors(r,fvol,farea)
    call io_put_keyword(file,'N_CLUMPS',size(r),'number of clumps (leaves)',status)
    call io_put_keyword(file,'SPHERE_R',par%rmax,'outer sphere radius rmax [code length]',status)
    call io_put_keyword(file,'RMIN',max(0.0_wp,par%rmin),'inner shell radius [code length]',status)
    call io_put_keyword(file,'F_VOL',fvol,'sum of clump volumes / shell volume',status)
    call io_put_keyword(file,'F_AREA',farea,'projected-area statistic, not sky coverage',status)
  end subroutine put_clump_keywords

  subroutine io_status(status,operation)
    integer, intent(in) :: status
    character(len=*), intent(in) :: operation
    character(len=32) :: code
    if(status==0) return
    write(code,'(i0)') status
    call abort_run('Clump population I/O error '//trim(code)//' while '//operation)
  end subroutine io_status
end module clump_population_mod
