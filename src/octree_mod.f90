! MoCHII: copied from MoCafe_v2.00/src/octree_mod.f90 (2026-07-11)
module octree_mod
!---------------------------------------------------------------------------
! AMR octree (and the single-level Cartesian grid, grid_type='car').
!
! Tree storage is a flat array of cells (internal + leaf), 1-indexed.
! Root = cell 1.  Octant ordering: child index = 1 + ix + 2*iy + 4*iz with
! ix=1 if x >= cell_center_x else 0 (similarly iy, iz).  Tree-structure and
! the dust opacity of each leaf are MPI-3 shared memory (one copy per node).
!
! In a run with dust (define::dust_opacity_used) each leaf carries a single
! grey dust opacity rhokap(il) (extinction per unit code length); without
! dust the array is not allocated.  A ray goes from leaf to leaf with
! ray_walk_start, ray_walk_segment and ray_walk_cross.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use define
  use memory_mod
  implicit none
  public

  type amr_grid_type
    type(shared_owner) :: storage(9)
    ! ------ domain geometry ------
    real(wp) :: xmin = 0.0_wp, xmax = 1.0_wp, xrange = 1.0_wp
    real(wp) :: ymin = 0.0_wp, ymax = 1.0_wp, yrange = 1.0_wp
    real(wp) :: zmin = 0.0_wp, zmax = 1.0_wp, zrange = 1.0_wp
    real(wp) :: L_box = 1.0_wp

    ! ------ octree structure ------
    integer  :: ncells   = 0
    integer  :: nleaf    = 0
    integer  :: levelmax = 0

    ! Arrays of size ncells (tree topology) -- shared memory
    integer,  pointer :: children(:,:) => null()  ! (8, ncells); 0 = no child
    real(wp), pointer :: cx(:)         => null()  ! cell center x
    real(wp), pointer :: cy(:)         => null()  ! cell center y
    real(wp), pointer :: cz(:)         => null()  ! cell center z
    real(wp), pointer :: ch(:)         => null()  ! cell half-width

    ! Leaf-index mapping -- shared memory
    integer,  pointer :: ileaf(:)         => null()  ! ncells: >0 leaf index; 0 internal
    integer,  pointer :: icell_of_leaf(:) => null()  ! nleaf -> cell index

    ! ------ table of the leaves (8 x nleaf) -- shared memory ------
    !   rows 1-6: what lies behind the face +x, -x, +y, -y, +z, -z:
    !      > 0  the leaf there, as large as this leaf or larger;
    !      < 0  minus the tree cell of the size of this leaf there, which is
    !           divided further;
    !        0  the outside of the box;
    !   ROW_LEVEL: level of the leaf (0 = root);
    !   ROW_CUBE: exponent m of the largest cell of the tree that holds this
    !      leaf and consists of 8**m leaves of its size (0: the leaf alone).
    integer, pointer :: leaf_table(:,:) => null()

    ! ------ the leaf in each row of the leaf file, for the output (rank 0 only);
    !        not allocated if the file is in Morton order, the order of the leaves
    !        here
    integer, allocatable :: leaf_of_file_row(:)

    ! ------ dust opacity of each leaf (size nleaf) -- shared memory ------
    real(wp), pointer :: rhokap(:) => null()  ! grey dust opacity [1/code length]; dust runs only

    ! ------ single-level Cartesian mode (grid_type='car') ------
    ! A uniform grid in blocks of Morton order (car_leaf): no tree and no
    ! table of the leaves are built; the leaf finder, the cell centers and the
    ! step to the next leaf are integer arithmetic.
    logical  :: clump = .false.
    logical  :: car = .false.
    integer  :: nx = 0, ny = 0, nz = 0
    integer  :: car_cube  = 0      ! a block has 2**car_cube cells a side
    integer  :: nblock(3) = 1      ! blocks on each axis
    real(wp) :: dcell = 0.0_wp
  end type amr_grid_type

  ! Global AMR grid instance.
  type(amr_grid_type) :: amr_grid

  integer, parameter :: ROW_LEVEL = 7, ROW_CUBE = 8    ! rows of leaf_table
  integer, parameter :: MORTON_LEVELS = 21             ! deepest level of a 64-bit Morton number

  !--- the bits of a Morton number that belong to x, y and z, and the lowest of them
  integer(int64), parameter :: AXIS_BITS(3) = [int(z'1249249249249249', int64), &
                                               int(z'2492492492492492', int64), &
                                               int(z'4924924924924924', int64)]
  integer(int64), parameter :: AXIS_UNIT(3) = [1_int64, 2_int64, 4_int64]

  !--- State of the walk of a straight ray (ray_walk_start).
  type ray_walk_type
    integer        :: il             ! leaf the ray is in; 0 after it left the grid
    integer        :: axis           ! axis normal to the face crossed next (1-3)
    integer        :: face(3)        ! face of a cell met on each axis (row of leaf_table)
    integer        :: near_octant    ! child of a cell (0-7) at the corner the ray comes from
    integer(int64) :: morton         ! Morton number of the leaf among the cells of its level
    integer(int64) :: cube_leaves    ! leaves in the cube around it (8**ROW_CUBE)
    integer(int64) :: bit_step(3)    ! +/- the lowest bit of an axis: one cell further
    integer(int64) :: bit_carry(3)   ! bits set so that a carry passes the other axes
    integer        :: blocks_left(3) ! uniform grid: blocks up to the face of the box
    integer        :: block_step(3)  ! uniform grid: change of il into the next block
    real(wp)       :: t              ! path length from x0 to the present point
    real(wp)       :: t_face(3)      ! path length from x0 to the next face on each axis
    real(wp)       :: dt_cell(3)     ! path length across a cell on each axis
    real(wp)       :: x0(3), k(3)    ! origin and direction cosines
  end type ray_walk_type

contains

  !=========================================================================
  integer function amr_find_leaf(x, y, z) result(ileaf)
    real(wp), intent(in) :: x, y, z
    integer :: icell, ioct
    ileaf = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    if (amr_grid%car) then
      ileaf = car_index(x, y, z)
      return
    end if
    icell = 1
    do
      if (amr_grid%ileaf(icell) > 0) then
        ileaf = amr_grid%ileaf(icell)
        return
      end if
      ioct = 1
      if (x >= amr_grid%cx(icell)) ioct = ioct + 1
      if (y >= amr_grid%cy(icell)) ioct = ioct + 2
      if (z >= amr_grid%cz(icell)) ioct = ioct + 4
      icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_leaf

  !=========================================================================
  ! Numbering of the leaves of the uniform grid.  The grid is divided into
  ! blocks of 2**car_cube cells a side, the largest ones that fill it; the
  ! blocks follow one another with x fastest, and the cells of a block are in
  ! Morton order.  A grid of 2**n cells a side is one block; one with an odd
  ! number of cells on an axis has blocks of one cell (raster order).
  ! ix, iy, iz count from 0, the leaves from 1.
  !=========================================================================
  pure integer function car_leaf(ix, iy, iz) result(il)
    integer, intent(in) :: ix, iy, iz
    integer :: m, iblock

    m      = amr_grid%car_cube
    iblock = shiftr(ix, m) + amr_grid%nblock(1)*(shiftr(iy, m) + amr_grid%nblock(2)*shiftr(iz, m))
    il     = 1 + shiftl(iblock, 3*m) &
           + int(morton_number(iand([ix, iy, iz], shiftl(1, m) - 1)))
  end function car_leaf

  pure subroutine car_ixyz(il, ix, iy, iz)
    integer, intent(in)  :: il
    integer, intent(out) :: ix, iy, iz
    integer :: m, iblock, ixyz(3)

    m      = amr_grid%car_cube
    iblock = shiftr(il - 1, 3*m)
    ixyz   = morton_cell(int(iand(il - 1, shiftl(1, 3*m) - 1), int64))
    iz     = iblock/(amr_grid%nblock(1)*amr_grid%nblock(2))
    iblock = iblock - iz*amr_grid%nblock(1)*amr_grid%nblock(2)
    iy     = iblock/amr_grid%nblock(1)
    ix     = iblock - iy*amr_grid%nblock(1)
    ix     = ixyz(1) + shiftl(ix, m)
    iy     = ixyz(2) + shiftl(iy, m)
    iz     = ixyz(3) + shiftl(iz, m)
  end subroutine car_ixyz

  !=========================================================================
  ! Geometry of a cell: computed from its number on the uniform grid, where
  ! no geometry array is allocated, and read from the arrays on the octree.
  !=========================================================================
  pure real(wp) function cell_cx(icell)
    integer, intent(in) :: icell
    integer :: ix, iy, iz
    if (amr_grid%car) then
       call car_ixyz(icell, ix, iy, iz)
       cell_cx = amr_grid%xmin + (real(ix,wp) + 0.5_wp)*amr_grid%dcell
    else
       cell_cx = amr_grid%cx(icell)
    end if
  end function cell_cx

  pure real(wp) function cell_cy(icell)
    integer, intent(in) :: icell
    integer :: ix, iy, iz
    if (amr_grid%car) then
       call car_ixyz(icell, ix, iy, iz)
       cell_cy = amr_grid%ymin + (real(iy,wp) + 0.5_wp)*amr_grid%dcell
    else
       cell_cy = amr_grid%cy(icell)
    end if
  end function cell_cy

  pure real(wp) function cell_cz(icell)
    integer, intent(in) :: icell
    integer :: ix, iy, iz
    if (amr_grid%car) then
       call car_ixyz(icell, ix, iy, iz)
       cell_cz = amr_grid%zmin + (real(iz,wp) + 0.5_wp)*amr_grid%dcell
    else
       cell_cz = amr_grid%cz(icell)
    end if
  end function cell_cz

  pure real(wp) function cell_ch(icell)
    integer, intent(in) :: icell
    if (amr_grid%car) then
       cell_ch = 0.5_wp*amr_grid%dcell
    else
       cell_ch = amr_grid%ch(icell)
    end if
  end function cell_ch

  pure integer function leaf_cell(il)      ! leaf index -> cell index
    integer, intent(in) :: il
    if (amr_grid%car .or. amr_grid%clump) then
       leaf_cell = il
    else
       leaf_cell = amr_grid%icell_of_leaf(il)
    end if
  end function leaf_cell

  !--- leaf-level conveniences (the idioms the gas modules use)
  pure real(wp) function leaf_cx(il)
    integer, intent(in) :: il
    leaf_cx = cell_cx(leaf_cell(il))
  end function leaf_cx
  pure real(wp) function leaf_cy(il)
    integer, intent(in) :: il
    leaf_cy = cell_cy(leaf_cell(il))
  end function leaf_cy
  pure real(wp) function leaf_cz(il)
    integer, intent(in) :: il
    leaf_cz = cell_cz(leaf_cell(il))
  end function leaf_cz
  pure real(wp) function leaf_half(il)     ! cell half-width of a leaf
    integer, intent(in) :: il
    leaf_half = cell_ch(leaf_cell(il))
  end function leaf_half

  !=========================================================================
  ! Leaf of the uniform grid that holds the point (x,y,z) of the box.
  !=========================================================================
  integer function car_index(x, y, z) result(il)
    real(wp), intent(in) :: x, y, z
    integer :: ix, iy, iz
    ix = int((x - amr_grid%xmin)/amr_grid%dcell)
    iy = int((y - amr_grid%ymin)/amr_grid%dcell)
    iz = int((z - amr_grid%zmin)/amr_grid%dcell)
    ix = min(max(ix, 0), amr_grid%nx-1)
    iy = min(max(iy, 0), amr_grid%ny-1)
    iz = min(max(iz, 0), amr_grid%nz-1)
    il = car_leaf(ix, iy, iz)
  end function car_index

  !=========================================================================
  ! Leaf written in a row of an output file.  The files hold the leaves of the
  ! uniform grid in raster order, 1 + ix + nx*(iy + ny*iz), and those of an
  ! octree in the order of its leaf file.  On rank 0 only.
  !=========================================================================
  pure integer function leaf_of_row(row) result(il)
    integer, intent(in) :: row
    integer :: ix, iy, iz

    if (amr_grid%car) then
      iz = (row - 1)/(amr_grid%nx*amr_grid%ny)
      iy = (row - 1)/amr_grid%nx - amr_grid%ny*iz
      ix = row - 1 - amr_grid%nx*(iy + amr_grid%ny*iz)
      il = car_leaf(ix, iy, iz)
    else if (allocated(amr_grid%leaf_of_file_row)) then
      il = amr_grid%leaf_of_file_row(row)
    else
      il = row
    end if
  end function leaf_of_row

  !=========================================================================
  ! Walk of a straight ray through the leaves.
  !
  !   call ray_walk_start(ray, il, x, y, z, kx, ky, kz)   ! ray in leaf il
  !   do
  !      call ray_walk_segment(ray, seg)      ! path length in leaf ray%il
  !      ...
  !      call ray_walk_cross(ray)             ! to the next leaf
  !      if (ray%il <= 0) exit                ! the ray left the grid
  !   end do
  !
  ! The path lengths t_face, at which the ray meets the next cell face normal
  ! to x, y and z, advance by dt_cell, the path length across a cell on that
  ! axis, at a crossing (Amanatides & Woo 1987).
  !
  ! The next leaf follows from the Morton number of the cell, whose bits are
  ! those of the three cell coordinates in turn (x lowest).  A step along one
  ! axis adds 1 to every third bit.  The leaves are numbered in Morton order:
  ! inside a cube of leaves of one size (ROW_CUBE of leaf_table; a block of the
  ! uniform grid) the leaf number changes by the same amount as the Morton
  ! number, and no table is read.  Elsewhere the next leaf of the octree is
  ! read from leaf_table; where the cell size changes, t_face, dt_cell and the
  ! Morton number go to the parent cell or to a child cell, level by level.
  !=========================================================================
  subroutine ray_walk_start(ray, il, x, y, z, kx, ky, kz)
    type(ray_walk_type), intent(out) :: ray
    integer,             intent(in)  :: il
    real(wp),            intent(in)  :: x, y, z       ! a point of leaf il
    real(wp),            intent(in)  :: kx, ky, kz    ! direction cosines
    !--- a direction cosine below K_MIN counts as 0.  Along such an axis the ray
    !--- does not move and meets no face (t_face = T_NEVER, dt_cell = 0).
    real(wp), parameter :: K_MIN = 1.0e-200_wp, T_NEVER = 1.0e300_wp
    real(wp) :: box_center(3), box_cells(3)         ! center of the box; its width in cells
    real(wp) :: width, face
    integer  :: axis, cube, ic, ixyz(3), nface

    ray%il = il
    ray%t  = 0.0_wp
    ray%x0 = [x, y, z]
    ray%k  = [kx, ky, kz]
    where (abs(ray%k) < K_MIN) ray%k = 0.0_wp

    !--- the cell of the leaf: its width and its coordinates, counted from 0
    if (amr_grid%car) then
       call car_ixyz(il, ixyz(1), ixyz(2), ixyz(3))
       box_center = 0.5_wp*[amr_grid%xmin + amr_grid%xmax, amr_grid%ymin + amr_grid%ymax, &
                            amr_grid%zmin + amr_grid%zmax]
       box_cells  = [amr_grid%nx, amr_grid%ny, amr_grid%nz]
       width      = amr_grid%dcell
       cube       = amr_grid%car_cube
    else
       ic         = amr_grid%icell_of_leaf(il)
       box_center = [amr_grid%cx(1), amr_grid%cy(1), amr_grid%cz(1)]
       box_cells  = amr_grid%ch(1)/amr_grid%ch(ic)
       width      = 2.0_wp*amr_grid%ch(ic)
       ixyz       = int(([amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)] - box_center)/width &
                        + 0.5_wp*box_cells)
       cube       = amr_grid%leaf_table(ROW_CUBE,il)
    end if
    ray%morton      = morton_number(ixyz)
    ray%cube_leaves = shiftl(1_int64, 3*cube)

    ray%near_octant = 0
    do axis = 1, 3
       if (ray%k(axis) >= 0.0_wp) then
          ray%face(axis)      = 2*axis - 1
          ray%bit_step(axis)  = AXIS_UNIT(axis)
          ray%bit_carry(axis) = not(AXIS_BITS(axis))
       else
          ray%face(axis)      = 2*axis
          ray%bit_step(axis)  = -AXIS_UNIT(axis)
          ray%bit_carry(axis) = 0_int64
          ray%near_octant     = ray%near_octant + int(AXIS_UNIT(axis))
       end if

       !--- a face is the same number for the cells on both sides of it, and the
       !--- face through the center of the box is exact.  A path length below 0 is
       !--- a rounding error, for a point on the face itself.
       if (ray%k(axis) == 0.0_wp) then
          ray%dt_cell(axis) = 0.0_wp
          ray%t_face(axis)  = T_NEVER
       else
          nface = ixyz(axis)
          if (ray%k(axis) > 0.0_wp) nface = nface + 1
          ray%dt_cell(axis) = width/abs(ray%k(axis))
          face  = box_center(axis) + (nface - 0.5_wp*box_cells(axis))*width
          ray%t_face(axis)  = max((face - ray%x0(axis))/ray%k(axis), 0.0_wp)
       end if
    end do

    if (amr_grid%car) call ray_walk_find_blocks(ray, ixyz)
  end subroutine ray_walk_start

  !-------------------------------------------------------------------------
  ! Path length from the present point to the face of leaf ray%il where the
  ! ray leaves it.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_segment(ray, seg)
    type(ray_walk_type), intent(inout) :: ray
    real(wp),            intent(out)   :: seg
    integer :: axis

    axis = 1
    if (ray%t_face(2) < ray%t_face(1)) axis = 2
    if (ray%t_face(3) < ray%t_face(axis)) axis = 3
    ray%axis = axis
    seg      = ray%t_face(axis) - ray%t
  end subroutine ray_walk_segment

  !-------------------------------------------------------------------------
  ! Cross the face found by ray_walk_segment into the next leaf.  ray%il = 0
  ! when the ray left the grid; ray%axis is then the axis normal to the face
  ! it left through.
  !-------------------------------------------------------------------------
  subroutine ray_walk_cross(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer(int64) :: morton_next
    integer        :: axis

    axis  = ray%axis
    ray%t = ray%t_face(axis)
    ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
    morton_next = iand(ior(iand(ray%morton, AXIS_BITS(axis)), ray%bit_carry(axis)) &
                       + ray%bit_step(axis), AXIS_BITS(axis))
    morton_next = ior(morton_next, iand(ray%morton, not(AXIS_BITS(axis))))
    if (ieor(morton_next, ray%morton) < ray%cube_leaves) then
       ray%il     = ray%il + int(morton_next - ray%morton)
       ray%morton = morton_next
    else
       ray%morton = morton_next
       call ray_walk_leave_cube(ray)
    end if
  end subroutine ray_walk_cross

  !-------------------------------------------------------------------------
  ! ray_walk_cross where the ray leaves a cube of leaves of one size.
  ! ray%morton holds the cell of the present size behind the crossed face.
  !-------------------------------------------------------------------------
  subroutine ray_walk_leave_cube(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: next, ic, octant, level

    if (amr_grid%car) then
       call ray_walk_next_block(ray)
       return
    end if

    next = amr_grid%leaf_table(ray%face(ray%axis),ray%il)
    if (next > 0) then
       !--- a leaf of the present size or a larger one
       do level = amr_grid%leaf_table(ROW_LEVEL,ray%il), &
                  amr_grid%leaf_table(ROW_LEVEL,next) + 1, -1
          call ray_walk_to_parent(ray)
       end do
       ray%il = next
    else if (next < 0) then
       !--- a cell that is divided further
       ic = -next
       do while (amr_grid%ileaf(ic) == 0)
          call ray_walk_to_child(ray, ic, octant)
          ic = amr_grid%children(octant+1,ic)
       end do
       ray%il = amr_grid%ileaf(ic)
    else
       !--- a face of the box
       if (par%xy_periodic .and. ray%axis <= 2) then
          call ray_walk_reenter(ray)
       else
          ray%il = 0
       end if
       return
    end if
    ray%cube_leaves = shiftl(1_int64, 3*amr_grid%leaf_table(ROW_CUBE,ray%il))
  end subroutine ray_walk_leave_cube

  !-------------------------------------------------------------------------
  ! Uniform grid: the number of blocks between the ray and the face of the box
  ! on each axis, and the change of the leaf number from the last cell of a
  ! block to the first cell of the next one.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_find_blocks(ray, ixyz)
    type(ray_walk_type), intent(inout) :: ray
    integer,             intent(in)    :: ixyz(3)
    integer :: axis, stride, iblock

    stride = int(ray%cube_leaves)          ! leaves between two blocks next to each other
    do axis = 1, 3
       iblock = shiftr(ixyz(axis), amr_grid%car_cube)
       ray%block_step(axis) = stride - int(iand(AXIS_BITS(axis), ray%cube_leaves - 1_int64))
       if (ray%bit_step(axis) > 0) then
          ray%blocks_left(axis) = amr_grid%nblock(axis) - 1 - iblock
       else
          ray%blocks_left(axis) = iblock
          ray%block_step(axis)  = -ray%block_step(axis)
       end if
       stride = stride*amr_grid%nblock(axis)
    end do
  end subroutine ray_walk_find_blocks

  !-------------------------------------------------------------------------
  ! Uniform grid: the leaf in the next block.  In the xy-periodic slab the last
  ! block is followed by the first one, and the origin of the ray moves back by
  ! the width of the box.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_next_block(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: axis, row

    axis = ray%axis
    if (ray%blocks_left(axis) > 0) then
       ray%blocks_left(axis) = ray%blocks_left(axis) - 1
       ray%il = ray%il + ray%block_step(axis)
    else if (par%xy_periodic .and. axis <= 2) then
       row = int(ray%cube_leaves)*amr_grid%nblock(1)     ! leaves in a row of blocks along x
       if (axis == 2) row = row*amr_grid%nblock(2)       ! in a layer of blocks
       ray%blocks_left(axis) = amr_grid%nblock(axis) - 1
       if (ray%bit_step(axis) > 0) then
          ray%il       = ray%il + ray%block_step(axis) - row
          ray%x0(axis) = ray%x0(axis) - merge(amr_grid%xrange, amr_grid%yrange, axis == 1)
       else
          ray%il       = ray%il + ray%block_step(axis) + row
          ray%x0(axis) = ray%x0(axis) + merge(amr_grid%xrange, amr_grid%yrange, axis == 1)
       end if
    else
       ray%il = 0
    end if
  end subroutine ray_walk_next_block

  !-------------------------------------------------------------------------
  ! From a cell to its parent.  On an axis where the cell is the half of the
  ! parent that the ray meets first, the face of the parent is one cell further.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_parent(ray)
    type(ray_walk_type), intent(inout) :: ray
    integer :: axis, far

    far = ieor(int(iand(ray%morton, 7_int64)), ray%near_octant)
    do axis = 1, 3
       if (.not. btest(far, axis - 1)) &
          ray%t_face(axis) = ray%t_face(axis) + ray%dt_cell(axis)
       ray%dt_cell(axis) = 2.0_wp*ray%dt_cell(axis)
    end do
    ray%morton = shiftr(ray%morton, 3)
  end subroutine ray_walk_to_parent

  !-------------------------------------------------------------------------
  ! From cell ic to the child the ray is in (octant, 0-7).  The ray is in the
  ! half of the cell that it meets first until it meets the middle plane; on an
  ! axis along which it does not move its position decides, as in amr_find_leaf.
  !-------------------------------------------------------------------------
  pure subroutine ray_walk_to_child(ray, ic, octant)
    type(ray_walk_type), intent(inout) :: ray
    integer,             intent(in)    :: ic
    integer,             intent(out)   :: octant
    real(wp) :: t_middle, center(3)
    integer  :: axis

    octant = ray%near_octant
    do axis = 1, 3
       if (ray%dt_cell(axis) > 0.0_wp) then
          ray%dt_cell(axis) = 0.5_wp*ray%dt_cell(axis)
          t_middle = ray%t_face(axis) - ray%dt_cell(axis)
          if (ray%t < t_middle) then
             ray%t_face(axis) = t_middle
          else
             octant = ieor(octant, int(AXIS_UNIT(axis)))
          end if
       else
          center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
          if (ray%x0(axis) >= center(axis)) octant = octant + int(AXIS_UNIT(axis))
       end if
    end do
    ray%morton = 8_int64*ray%morton + octant
  end subroutine ray_walk_to_child

  !-------------------------------------------------------------------------
  ! xy-periodic slab on the octree: a ray that leaves an x or y face enters
  ! again at the opposite face.  The crossed coordinate is set to the boundary
  ! value itself, and the others are kept within the box: a rounding error can
  ! put them outside where the ray meets an edge of the box, and the leaf would
  ! then not be found.  A ray through an edge or a corner crosses the faces that
  ! meet there one after the other.
  !-------------------------------------------------------------------------
  subroutine ray_walk_reenter(ray)
    type(ray_walk_type), intent(inout) :: ray
    real(wp) :: x(3), k(3)
    integer  :: il

    k = ray%k
    x = ray%x0 + ray%t*k
    x = min(max(x, [amr_grid%xmin, amr_grid%ymin, amr_grid%zmin]), &
            [amr_grid%xmax, amr_grid%ymax, amr_grid%zmax])
    select case (ray%face(ray%axis))
    case (1)
       x(1) = amr_grid%xmin
    case (2)
       x(1) = amr_grid%xmax
    case (3)
       x(2) = amr_grid%ymin
    case (4)
       x(2) = amr_grid%ymax
    end select
    il = amr_find_leaf(x(1), x(2), x(3))
    if (il > 0) then
       call ray_walk_start(ray, il, x(1), x(2), x(3), k(1), k(2), k(3))
    else
       ray%il = 0
    end if
  end subroutine ray_walk_reenter

  !-------------------------------------------------------------------------
  ! Morton number of a cell with 0-based coordinates ixyz (up to 21 bits each):
  ! bit n of ix, iy and iz becomes bit 3n, 3n+1 and 3n+2.
  !-------------------------------------------------------------------------
  pure integer(int64) function morton_number(ixyz) result(number)
    integer, intent(in) :: ixyz(3)
    integer(int64) :: b(3)

    b = ixyz
    b = iand(ior(b, shiftl(b, 32)), int(z'001F00000000FFFF', int64))
    b = iand(ior(b, shiftl(b, 16)), int(z'001F0000FF0000FF', int64))
    b = iand(ior(b, shiftl(b,  8)), int(z'100F00F00F00F00F', int64))
    b = iand(ior(b, shiftl(b,  4)), int(z'10C30C30C30C30C3', int64))
    b = iand(ior(b, shiftl(b,  2)), int(z'1249249249249249', int64))
    number = b(1) + 2_int64*b(2) + 4_int64*b(3)
  end function morton_number

  !-------------------------------------------------------------------------
  ! Coordinates of the cell with a Morton number: the inverse of morton_number.
  !-------------------------------------------------------------------------
  pure function morton_cell(number) result(ixyz)
    integer(int64), intent(in) :: number
    integer :: ixyz(3)
    integer(int64) :: b(3)

    b = iand([number, shiftr(number, 1), shiftr(number, 2)], int(z'1249249249249249', int64))
    b = iand(ior(b, shiftr(b,  2)), int(z'10C30C30C30C30C3', int64))
    b = iand(ior(b, shiftr(b,  4)), int(z'100F00F00F00F00F', int64))
    b = iand(ior(b, shiftr(b,  8)), int(z'001F0000FF0000FF', int64))
    b = iand(ior(b, shiftr(b, 16)), int(z'001F00000000FFFF', int64))
    b = iand(ior(b, shiftr(b, 32)), int(z'00000000001FFFFF', int64))
    ixyz = int(b)
  end function morton_cell

  !=========================================================================
  ! Build an octree from flat arrays of leaf positions and AMR levels.
  ! Built locally on every rank (identical broadcast data), then transferred
  ! to MPI-3 shared memory (one physical copy per node; h_rank==0 writes).
  !=========================================================================
  subroutine amr_build_tree(xleaf, yleaf, zleaf, leaf_level, nleaf, &
                             box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax, &
                             row_of_leaf)
    use mpi
    integer,  intent(in) :: nleaf
    real(wp), intent(in) :: xleaf(nleaf), yleaf(nleaf), zleaf(nleaf)
    integer,  intent(in) :: leaf_level(nleaf)
    real(wp), intent(in) :: box_xmin, box_xmax, box_ymin, box_ymax, box_zmin, box_zmax
    !--- row of the leaf list each leaf comes from; the caller puts its arrays
    !--- over the leaves in this order.  Not allocated if the list is in Morton
    !--- order, the order of the leaves in the tree.
    integer,  allocatable, intent(out) :: row_of_leaf(:)

    integer,  allocatable :: t_children(:,:), t_ileaf(:)
    real(wp), allocatable :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)
    integer,  allocatable :: t_cell(:)          ! place in the t_ arrays of a cell of the grid
    integer,  allocatable :: t_number(:)        ! the inverse
    integer,  allocatable :: level_of_leaf(:)
    integer  :: nstack, stack(8*MORTON_LEVELS)
    logical  :: in_order
    integer  :: ncells
    ! A doubled capacity can exceed the largest cell index.
    integer(int64) :: ncells_max
    integer  :: nfaulty            ! cells that are not one leaf or eight cells
    character(len=256) :: message
    integer  :: il, icell, lev, ioct, nc, ix, iy, iz, ierr

    if (minval(leaf_level) < 0 .or. maxval(leaf_level) > MORTON_LEVELS) then
      write(message,'(a,i0,a,i0,a,i0,a)') 'The levels of the leaves of an octree must lie between 0 and ', &
        MORTON_LEVELS, '; the leaf list has levels ', minval(leaf_level), ' to ', maxval(leaf_level), '.'
      call abort_run(trim(message))
    end if

    ncells_max = max(2_int64*nleaf, 16_int64)
    allocate(t_children(8,ncells_max), source=0)
    allocate(t_ileaf(ncells_max),      source=0)
    allocate(t_cx(ncells_max), source=0.0_wp)
    allocate(t_cy(ncells_max), source=0.0_wp)
    allocate(t_cz(ncells_max), source=0.0_wp)
    allocate(t_ch(ncells_max), source=0.0_wp)

    amr_grid%xmin = box_xmin;  amr_grid%xmax = box_xmax;  amr_grid%xrange = box_xmax - box_xmin
    amr_grid%ymin = box_ymin;  amr_grid%ymax = box_ymax;  amr_grid%yrange = box_ymax - box_ymin
    amr_grid%zmin = box_zmin;  amr_grid%zmax = box_zmax;  amr_grid%zrange = box_zmax - box_zmin
    amr_grid%L_box = box_xmax - box_xmin

    ncells          = 1
    t_children(:,1) = 0
    t_ileaf(1)      = 0
    t_cx(1) = (box_xmin + box_xmax) * 0.5_wp
    t_cy(1) = (box_ymin + box_ymax) * 0.5_wp
    t_cz(1) = (box_zmin + box_zmax) * 0.5_wp
    t_ch(1) = amr_grid%L_box * 0.5_wp

    do il = 1, nleaf
      icell = 1
      do lev = 0, leaf_level(il) - 1
        ioct = 1
        if (xleaf(il) >= t_cx(icell)) ioct = ioct + 1
        if (yleaf(il) >= t_cy(icell)) ioct = ioct + 2
        if (zleaf(il) >= t_cz(icell)) ioct = ioct + 4
        if (t_children(ioct, icell) == 0) then
          ncells = ncells + 1
          if (ncells > ncells_max) then
            call grow_local_arrays(2_int64*ncells_max, ncells_max, &
                t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch)
            ncells_max = size(t_ileaf, kind=int64)
          end if
          nc = ncells
          t_children(:, nc) = 0
          t_ileaf(nc)       = 0
          t_ch(nc)          = t_ch(icell) * 0.5_wp
          ix = mod(ioct - 1, 2)
          iy = mod((ioct - 1) / 2, 2)
          iz = (ioct - 1) / 4
          t_cx(nc) = t_cx(icell) + real(2*ix - 1, wp) * t_ch(nc)
          t_cy(nc) = t_cy(icell) + real(2*iy - 1, wp) * t_ch(nc)
          t_cz(nc) = t_cz(icell) + real(2*iz - 1, wp) * t_ch(nc)
          t_children(ioct, icell) = nc
        end if
        icell = t_children(ioct, icell)
      end do
      t_ileaf(icell) = il
    end do

    !--- the leaves must fill the box and not overlap: every cell is one leaf
    !--- or is divided into eight cells
    nfaulty = nleaf - count(t_ileaf(1:ncells) > 0)
    do icell = 1, ncells
      if (t_ileaf(icell) > 0) then
        if (any(t_children(:,icell) /= 0)) nfaulty = nfaulty + 1
      else
        if (any(t_children(:,icell) == 0)) nfaulty = nfaulty + 1
      end if
    end do
    if (nfaulty > 0) then
      write(message,'(a,i0,a)') 'The leaves of the octree must fill the box and must not '// &
        'overlap: ', nfaulty, ' cells of the tree are empty in part or hold more than one leaf.'
      call abort_run(trim(message))
    end if

    !--- number the cells from the root down, the children of a cell in the order
    !--- of their octants, each one followed by all cells within it.  The leaves
    !--- are then in Morton order.
    allocate(t_cell(ncells), t_number(ncells), row_of_leaf(nleaf), level_of_leaf(nleaf))
    nstack   = 1
    stack(1) = 1
    nc = 0
    il = 0
    do while (nstack > 0)
      icell  = stack(nstack)
      nstack = nstack - 1
      nc     = nc + 1
      t_cell(nc)      = icell
      t_number(icell) = nc
      if (t_ileaf(icell) > 0) then
        il = il + 1
        row_of_leaf(il)   = t_ileaf(icell)
        level_of_leaf(il) = leaf_level(t_ileaf(icell))
      else
        do ioct = 8, 1, -1
          nstack = nstack + 1
          stack(nstack) = t_children(ioct,icell)
        end do
      end if
    end do

    amr_grid%ncells   = ncells
    amr_grid%nleaf    = nleaf
    amr_grid%levelmax = maxval(leaf_level)

    call allocate_shared(amr_grid%storage(1), amr_grid%children, [8, ncells])
    call allocate_shared(amr_grid%storage(2), amr_grid%ileaf, [ncells])
    call allocate_shared(amr_grid%storage(3), amr_grid%cx, [ncells])
    call allocate_shared(amr_grid%storage(4), amr_grid%cy, [ncells])
    call allocate_shared(amr_grid%storage(5), amr_grid%cz, [ncells])
    call allocate_shared(amr_grid%storage(6), amr_grid%ch, [ncells])
    call allocate_shared(amr_grid%storage(7), amr_grid%icell_of_leaf, [nleaf])
    call allocate_shared(amr_grid%storage(8), amr_grid%leaf_table, [8, nleaf])

    if (mpar%h_rank == 0) then
      il = 0
      do nc = 1, ncells
        icell = t_cell(nc)
        amr_grid%cx(nc) = t_cx(icell)
        amr_grid%cy(nc) = t_cy(icell)
        amr_grid%cz(nc) = t_cz(icell)
        amr_grid%ch(nc) = t_ch(icell)
        if (t_ileaf(icell) > 0) then
          il = il + 1
          amr_grid%icell_of_leaf(il) = nc
          amr_grid%ileaf(nc)         = il
          amr_grid%children(:,nc)    = 0
        else
          amr_grid%ileaf(nc)         = 0
          amr_grid%children(:,nc)    = t_number(t_children(:,icell))
        end if
      end do
      call amr_build_leaf_table(level_of_leaf)
    end if
    call publish_shared(amr_grid%storage(1:8))

    deallocate(t_children, t_ileaf, t_cx, t_cy, t_cz, t_ch, t_cell, t_number, level_of_leaf)

    !--- a leaf list in Morton order needs no exchange of rows
    in_order = .true.
    do il = 1, nleaf
      if (row_of_leaf(il) /= il) in_order = .false.
    end do
    if (in_order) then
      deallocate(row_of_leaf)
    else if (mpar%p_rank == 0) then
      allocate(amr_grid%leaf_of_file_row(nleaf))
      do il = 1, nleaf
        amr_grid%leaf_of_file_row(row_of_leaf(il)) = il
      end do
    end if
  end subroutine amr_build_tree

  !=========================================================================
  ! Allocate the dust opacity of each leaf as shared memory when the run
  ! reads it (define::dust_opacity_used); otherwise amr_grid%rhokap stays
  ! unassociated.  h_rank==0 fills it and calls amr_opacity_sync after this
  ! returns.
  !=========================================================================
  subroutine amr_alloc_phys()
    if (.not. dust_opacity_used()) return
    call allocate_shared(amr_grid%storage(9), amr_grid%rhokap, [amr_grid%nleaf])
  end subroutine amr_alloc_phys

  !=========================================================================
  ! Fill leaf_table (see amr_grid_type) from the tree.  leaf_level holds the
  ! level of each leaf.
  !=========================================================================
  subroutine amr_build_leaf_table(leaf_level)
    integer, intent(in) :: leaf_level(:)

    integer, allocatable :: cube(:)     ! levels below a cell if all its leaves have one size; else -1
    real(wp) :: center(3), other(3), width
    integer  :: il, ic, jc, axis, iface

    !--- the neighbors, in the order +x, -x, +y, -y, +z, -z
    do il = 1, amr_grid%nleaf
      ic     = amr_grid%icell_of_leaf(il)
      center = [amr_grid%cx(ic), amr_grid%cy(ic), amr_grid%cz(ic)]
      width  = 2.0_wp*amr_grid%ch(ic)
      do iface = 1, 6
        axis        = (iface + 1)/2
        other       = center
        other(axis) = center(axis) + merge(width, -width, mod(iface, 2) == 1)
        jc = amr_find_cell_at_level(other(1), other(2), other(3), leaf_level(il))
        if (jc == 0) then
          amr_grid%leaf_table(iface,il) = 0
        else if (amr_grid%ileaf(jc) > 0) then
          amr_grid%leaf_table(iface,il) = amr_grid%ileaf(jc)
        else
          amr_grid%leaf_table(iface,il) = -jc
        end if
      end do
      amr_grid%leaf_table(ROW_LEVEL,il) = leaf_level(il)
    end do

    !--- the cells whose leaves all have one size.  A child has a larger number
    !--- than its parent.
    allocate(cube(amr_grid%ncells))
    do ic = amr_grid%ncells, 1, -1
      if (amr_grid%ileaf(ic) > 0) then
        cube(ic) = 0
      else if (all(cube(amr_grid%children(:,ic)) == cube(amr_grid%children(1,ic))) .and. &
               cube(amr_grid%children(1,ic)) >= 0) then
        cube(ic) = cube(amr_grid%children(1,ic)) + 1
      else
        cube(ic) = -1
      end if
    end do

    !--- a leaf takes the value of the largest such cell it lies in
    do ic = 1, amr_grid%ncells
      if (amr_grid%ileaf(ic) > 0) then
        amr_grid%leaf_table(ROW_CUBE,amr_grid%ileaf(ic)) = cube(ic)
      else if (cube(ic) > 0) then
        cube(amr_grid%children(:,ic)) = cube(ic)
      end if
    end do
    deallocate(cube)
  end subroutine amr_build_leaf_table

  !=========================================================================
  ! Set up the uniform grid (grid_type='car').  The arrays over its leaves are
  ! in the order of car_leaf.
  !=========================================================================
  subroutine amr_build_car(nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax)
    use mpi
    implicit none
    integer,  intent(in) :: nx, ny, nz
    real(wp), intent(in) :: xmin, xmax, ymin, ymax, zmin, zmax
    integer :: ierr

    amr_grid%car = .true.
    amr_grid%nx = nx;  amr_grid%ny = ny;  amr_grid%nz = nz
    amr_grid%xmin = xmin;  amr_grid%xmax = xmax;  amr_grid%xrange = xmax - xmin
    amr_grid%ymin = ymin;  amr_grid%ymax = ymax;  amr_grid%yrange = ymax - ymin
    amr_grid%zmin = zmin;  amr_grid%zmax = zmax;  amr_grid%zrange = zmax - zmin
    amr_grid%L_box = xmax - xmin
    amr_grid%dcell = (xmax - xmin)/real(nx, wp)
    amr_grid%car_cube = trailz(ior(ior(nx, ny), nz))
    amr_grid%nblock   = [nx, ny, nz]/2**amr_grid%car_cube
    amr_grid%ncells = nx*ny*nz
    amr_grid%nleaf  = nx*ny*nz
    amr_grid%levelmax = nint(log(real(nx,wp))/log(2.0_wp))

    !--- no arrays: the centers and half widths of the cells follow from their
    !--- numbers (car_ixyz)
    call MPI_BARRIER(mpar%hostcomm, ierr)
    if (mpar%p_rank == 0) write(*,'(a,3i5,a,i0,a)') &
       ' CAR: Cartesian grid ', nx, ny, nz, &
       ', cells in Morton order in blocks of ', 2**amr_grid%car_cube, ' cells a side'
  end subroutine amr_build_car

  ! ---- private helpers ----

  ! Cell of level target_level that holds the point, or the larger leaf
  ! there; 0 outside the box.
  integer function amr_find_cell_at_level(x, y, z, target_level) result(icell)
    real(wp), intent(in) :: x, y, z
    integer,  intent(in) :: target_level
    integer :: ioct, level
    icell = 0
    if (x < amr_grid%xmin .or. x > amr_grid%xmax .or. &
        y < amr_grid%ymin .or. y > amr_grid%ymax .or. &
        z < amr_grid%zmin .or. z > amr_grid%zmax) return
    icell = 1
    do level = 1, target_level
      if (amr_grid%ileaf(icell) > 0) return
      ioct = 1
      if (x >= amr_grid%cx(icell)) ioct = ioct + 1
      if (y >= amr_grid%cy(icell)) ioct = ioct + 2
      if (z >= amr_grid%cz(icell)) ioct = ioct + 4
      icell = amr_grid%children(ioct, icell)
    end do
  end function amr_find_cell_at_level

  subroutine grow_local_arrays(new_max, old_max, &
      t_chi, t_ile, t_cx, t_cy, t_cz, t_ch)
    integer(int64), intent(in) :: new_max, old_max
    integer,  allocatable, intent(inout) :: t_chi(:,:), t_ile(:)
    real(wp), allocatable, intent(inout) :: t_cx(:), t_cy(:), t_cz(:), t_ch(:)
    integer,  allocatable :: tmp_i1(:), tmp_i2(:,:)
    real(wp), allocatable :: tmp_r(:)

    allocate(tmp_i2(8, new_max));  tmp_i2(:, 1:old_max) = t_chi;  tmp_i2(:, old_max+1:) = 0
    call move_alloc(tmp_i2, t_chi)
    allocate(tmp_i1(new_max));  tmp_i1(1:old_max) = t_ile;  tmp_i1(old_max+1:) = 0
    call move_alloc(tmp_i1, t_ile)
    allocate(tmp_r(new_max));  tmp_r(1:old_max) = t_cx;  tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cx)
    allocate(tmp_r(new_max));  tmp_r(1:old_max) = t_cy;  tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cy)
    allocate(tmp_r(new_max));  tmp_r(1:old_max) = t_cz;  tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_cz)
    allocate(tmp_r(new_max));  tmp_r(1:old_max) = t_ch;  tmp_r(old_max+1:) = 0.0_wp
    call move_alloc(tmp_r, t_ch)
  end subroutine grow_local_arrays

  ! Each sphere owns a geometric zone and an opacity slot with the same index.
  subroutine amr_build_clump(n, x, y, z, r)
    integer, intent(in) :: n
    real(wp), intent(in) :: x(n), y(n), z(n), r(n)
    amr_grid%car = .false.
    amr_grid%clump = .true.
    amr_grid%nleaf = n
    amr_grid%ncells = n
    amr_grid%levelmax = 0
    amr_grid%L_box = 2*par%rmax
    amr_grid%xmin = -par%rmax
    amr_grid%xmax = par%rmax
    amr_grid%xrange = amr_grid%L_box
    amr_grid%ymin = -par%rmax
    amr_grid%ymax = par%rmax
    amr_grid%yrange = amr_grid%L_box
    amr_grid%zmin = -par%rmax
    amr_grid%zmax = par%rmax
    amr_grid%zrange = amr_grid%L_box
    call allocate_shared(amr_grid%storage(3), amr_grid%cx, [n])
    call allocate_shared(amr_grid%storage(4), amr_grid%cy, [n])
    call allocate_shared(amr_grid%storage(5), amr_grid%cz, [n])
    call allocate_shared(amr_grid%storage(6), amr_grid%ch, [n])
    if (mpar%h_rank == 0) then
       amr_grid%cx(:) = x
       amr_grid%cy(:) = y
       amr_grid%cz(:) = z
       amr_grid%ch(:) = r
    end if
    call publish_shared(amr_grid%storage(3:6))
    call amr_alloc_phys()
  end subroutine amr_build_clump

  subroutine amr_release()
    call free_shared(amr_grid%storage(1), amr_grid%children)
    call free_shared(amr_grid%storage(2), amr_grid%ileaf)
    call free_shared(amr_grid%storage(3), amr_grid%cx)
    call free_shared(amr_grid%storage(4), amr_grid%cy)
    call free_shared(amr_grid%storage(5), amr_grid%cz)
    call free_shared(amr_grid%storage(6), amr_grid%ch)
    call free_shared(amr_grid%storage(7), amr_grid%icell_of_leaf)
    call free_shared(amr_grid%storage(8), amr_grid%leaf_table)
    call free_shared(amr_grid%storage(9), amr_grid%rhokap)
    if (allocated(amr_grid%leaf_of_file_row)) deallocate(amr_grid%leaf_of_file_row)
    amr_grid%ncells=0
    amr_grid%nleaf=0
    amr_grid%clump=.false.
  end subroutine amr_release

  subroutine amr_opacity_sync()
    call publish_shared(amr_grid%storage(9:9))
  end subroutine amr_opacity_sync

end module octree_mod
