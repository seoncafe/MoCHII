! MoCHII: began as a copy of MoCafe_v2.00/src/cellinfo_mod.f90 (2026-07-11);
! none of the MoCafe routines remain.
module cellinfo_mod
!--- Shape of a state holder.
!---
!--- The leaf-shape routines leaf_volume, leaf_extent, leaf_random_position,
!--- leaf_at_point, write_leaf_size, write_leaf_centers and write_medium_keywords are the only
!--- place in MoCHII that knows the shape of the region a leaf index
!--- il = 1..nleaf stands for.  Every estimator normalization, emission
!--- table, volume weight, launch position, characteristic length and writer
!--- asks them; only the cube walks and the octree construction and
!--- re-refinement use the cell half-width directly. For cube media ch is the
!--- half-width. For clumps it is the sphere radius.
  use define
  use clump_mod, only : clump_at_point
  use octree_mod, only : amr_grid, leaf_half, leaf_cx, leaf_cy, leaf_cz, leaf_of_row, &
                         amr_find_leaf
  implicit none
  public

contains
  !=========================================================================
  ! Volume of leaf il [code length^3]; multiply by par%distance2cm**3 for
  ! cm^3.  Cube leaf: (2 h)^3.  Spherical clump: (4 pi/3) r_c^3.
  !=========================================================================
  pure real(wp) function leaf_volume(il)
  integer, intent(in) :: il
  if (amr_grid%clump) then
     leaf_volume = (fourpi/3.0_wp)*amr_grid%ch(il)**3
  else
     leaf_volume = (2.0_wp*leaf_half(il))**3
  end if
  end function leaf_volume

  !=========================================================================
  ! Characteristic length of leaf il [code length]: the length across the
  ! zone that the optical-depth tests (He I 584 A trapping, the He II
  ! on-the-spot thin-gas flag) and the 'LeafSize' outputs use.  Cube leaf:
  ! the edge 2 h.  Spherical clump: diameter 2 r_c.
  !=========================================================================
  pure real(wp) function leaf_extent(il)
  integer, intent(in) :: il
  leaf_extent = 2.0_wp*leaf_half(il)
  end function leaf_extent

  !=========================================================================
  ! Append the 'LeafSize' section (leaf_extent of every leaf, code length)
  ! to an output file, with the comment that states the shape. The four
  ! leaf writers (rates, emis, dustemis, heimeta) call this one routine, so
  ! the dataset and its comment cannot differ between them.  The comment
  ! fits the 47 characters a FITS card leaves after a string value.
  ! Cube leaf: edge length [code length], V = (size*DIST_CM)^3 cm^3.
  ! Spherical clump: diameter 2 r_c [code length],
  ! V = (pi/6)(size*DIST_CM)^3 cm^3.
  !=========================================================================
  subroutine write_leaf_size(file, status)
  use iofile_mod, only : io_file_type, io_put_keyword, io_create_image, io_write_image_part
  use leaf_image_mod, only : leaf_part_size
  type(io_file_type), intent(inout) :: file
  integer,            intent(inout) :: status
  real(kind=wp), allocatable :: size_code(:)
  integer :: first, n, i
  allocate(size_code(min(leaf_part_size(1), amr_grid%nleaf)))
  call io_create_image(file, [amr_grid%nleaf], status)
  do first = 1, amr_grid%nleaf, leaf_part_size(1)
     n = min(leaf_part_size(1), amr_grid%nleaf-first+1)
     !$omp parallel do schedule(static) private(i)
     do i = 1, n
        size_code(i) = leaf_extent(leaf_of_row(first+i-1))
     end do
     !$omp end parallel do
     call io_write_image_part(file, [amr_grid%nleaf], [first], [n], size_code, status, exact=.true.)
  end do
  if (amr_grid%clump) then
     call io_put_keyword(file, 'EXTNAME', 'LeafSize', &
          'sphere diameter; V = (pi/6)(size*DIST_CM)^3', status)
  else
     call io_put_keyword(file, 'EXTNAME', 'LeafSize', &
          'cube edge; V = (size*DIST_CM)^3', status)
  end if
  deallocate(size_code)
  end subroutine write_leaf_size

  !=========================================================================
  ! Append the 'LeafXYZ' section, the leaf centers (leaf, axis) in code
  ! length, to an output file (the same four leaf writers).
  !=========================================================================
  subroutine write_leaf_centers(file, status)
  use iofile_mod, only : io_file_type, io_put_keyword, io_create_image, io_write_image_part
  use leaf_image_mod, only : leaf_part_size
  type(io_file_type), intent(inout) :: file
  integer,            intent(inout) :: status
  real(kind=wp), allocatable :: center(:,:)
  integer :: first, n, i, il
  call io_create_image(file, [amr_grid%nleaf, 3], status)
  do first = 1, amr_grid%nleaf, leaf_part_size(3)
     n = min(leaf_part_size(3), amr_grid%nleaf-first+1)
     allocate(center(n,3))
     !$omp parallel do schedule(static) private(i, il)
     do i = 1, n
        il = leaf_of_row(first+i-1)
        center(i,1) = leaf_cx(il)
        center(i,2) = leaf_cy(il)
        center(i,3) = leaf_cz(il)
     end do
     !$omp end parallel do
     call io_write_image_part(file, [amr_grid%nleaf, 3], [first, 1], [n, 3], center, status, exact=.true.)
     deallocate(center)
  end do
  call io_put_keyword(file, 'EXTNAME', 'LeafXYZ', 'leaf center x,y,z (code units)', status)
  end subroutine write_leaf_centers

  !=========================================================================
  ! Header keywords of the medium, written on the section of each leaf
  ! output file that carries DIST_CM: GRIDTYPE (par%grid_type) and DIST_CM
  ! in every medium; in a clump medium also N_CLUMPS, SPHERE_R, RMIN, F_VOL
  ! and F_AREA from the clump radii (clump_population_mod, the same values
  ! as the population table).
  !=========================================================================
  subroutine write_medium_keywords(file, status)
  use iofile_mod, only : io_file_type, io_put_keyword
  use clump_population_mod, only : put_clump_keywords
  type(io_file_type), intent(inout) :: file
  integer,            intent(inout) :: status
  real(kind=wp), allocatable :: radius(:)
  integer :: il
  call io_put_keyword(file, 'GRIDTYPE', trim(par%grid_type), &
       'spatial medium: car, amr or clump', status)
  call io_put_keyword(file, 'DIST_CM', par%distance2cm, 'distance unit (cm)', status)
  if (amr_grid%clump) then
     allocate(radius(amr_grid%nleaf))
     do il = 1, amr_grid%nleaf
        radius(il) = 0.5_wp*leaf_extent(il)
     end do
     call put_clump_keywords(file, radius, status)
     deallocate(radius)
  end if
  end subroutine write_medium_keywords

  !=========================================================================
  ! A point (x, y, z) [code length] uniformly distributed in leaf il, from
  ! three uniforms u(1:3) in [0,1).  Cube leaf: u(1), u(2), u(3) set x, y,
  ! z in turn, each as center + (2u - 1) h, the order and arithmetic every
  ! launch had, so a Mersenne Twister stream and the Sobol dimensions keep
  ! their meaning.  Spherical clumps map the same three uniforms (radius, polar cosine, azimuth).
  !=========================================================================
  pure subroutine leaf_random_position(il, u, x, y, z)
  integer,       intent(in)  :: il
  real(kind=wp), intent(in)  :: u(3)
  real(kind=wp), intent(out) :: x, y, z
  real(kind=wp) :: h
  real(wp) :: r, mu, transverse, phi
  if (amr_grid%clump) then
     r = amr_grid%ch(il)*u(1)**(1.0_wp/3.0_wp)
     mu = 2.0_wp*u(2) - 1.0_wp
     transverse = r*sqrt(max(0.0_wp,1.0_wp-mu*mu))
     phi = twopi*u(3)
     x = amr_grid%cx(il) + transverse*cos(phi)
     y = amr_grid%cy(il) + transverse*sin(phi)
     z = amr_grid%cz(il) + r*mu
     return
  end if
  h = leaf_half(il)
  x = leaf_cx(il) + (2.0_wp*u(1) - 1.0_wp)*h
  y = leaf_cy(il) + (2.0_wp*u(2) - 1.0_wp)*h
  z = leaf_cz(il) + (2.0_wp*u(3) - 1.0_wp)*h
  end subroutine leaf_random_position

  !=========================================================================
  ! Index of the leaf containing the point (x, y, z) [code length]; 0 when
  ! the point lies outside every leaf.  Cube media: the octree / raster
  ! locator amr_find_leaf.  Clumps: return the
  ! sphere containing the point, else 0.  The cube walks of
  ! raytrace_amr and amr_pole_tau call amr_find_leaf themselves: they are
  ! cube geometry.
  !=========================================================================
  integer function leaf_at_point(x, y, z) result(il)
  real(kind=wp), intent(in) :: x, y, z
  if (amr_grid%clump) then
     il = clump_at_point(x,y,z)
  else
     il = amr_find_leaf(x, y, z)
  end if
  end function leaf_at_point

end module cellinfo_mod
