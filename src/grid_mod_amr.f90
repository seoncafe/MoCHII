! MoCHII: copied from MoCafe_v2.00/src/grid_mod_amr.f90 (2026-07-11)
module grid_mod_amr
!---------------------------------------------------------------------------
! Build the leaf geometry, gas state and reference dust extinction for
! Cartesian, octree and spherical clump media. Normalize the dust using the
! polar column or the optical depth of the homogenized medium.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use octree_mod
  use cellinfo_mod, only : leaf_volume
  use read_generic_amr_mod
  use physics_amr_mod
  use clump_mod, only : clump_search_build, clump_release, ray_sphere_isect
  use clump_population_mod, only : clump_population
  use gas_state_mod, only : gas_density_allocate, gas_state_setup, gas_state_sync, &
                            gas_nH, gas_xHI, gas_xHII   ! MoCHII
  implicit none

  public :: grid_create_amr, grid_destroy_amr

contains

  !=========================================================================
  subroutine grid_create_amr()
  use define
  use read_mod, only : get_dimension, read_3D
  use mpi
  implicit none

  real(wp), allocatable :: xleaf(:), yleaf(:), zleaf(:)
  real(wp), allocatable :: radius(:), Te(:)
  integer,  allocatable :: lev(:)
  real(wp), allocatable :: nH(:)
  real(wp), allocatable :: Zarr(:), xHIarr(:), ndustarr(:)
  logical  :: have_Z, have_xHI, have_ndust, raster
  integer  :: nleaf, il, ierr, ix, iy, iz
  real(wp) :: boxlen, ox, oy, oz, cxb, cyb, czb, half
  real(wp) :: rho, taupole, tauhomo_real, vol, volsum, kapsum, opac_norm
  real(wp) :: dcx, dcy, dcz, xc, yc, zc

  !--- par%amr_type is 'generic' here: setup_mod::read_input refuses the rest.
  !--- raster: the single-level Cartesian grid of the namelist or of a density
  !--- cube, whose leaf centers follow from the leaf index (no coordinate list).
  raster = .false.
  if (par%grid_type == 'clump') then
     call clump_population(xleaf,yleaf,zleaf,radius,nH,xHIarr,Te,ndustarr)
     nleaf = size(nH)
     half = par%rmax
     boxlen = 2*half
     par%xmax = half
     par%ymax = half
     par%zmax = half
  else if (len_trim(par%amr_file) > 0) then
     !--- read leaf data from a file (every rank; identical read-only data).
     call generic_amr_read(trim(par%amr_file), xleaf, yleaf, zleaf, lev, &
          nH, nleaf, boxlen, &
          metallicity=Zarr, xHI=xHIarr, ndust=ndustarr, &
          origin_x=ox, origin_y=oy, origin_z=oz)
     !--- recenter the box on the origin: shift leaf coords by the box center.
     cxb = ox + 0.5_wp*boxlen;  cyb = oy + 0.5_wp*boxlen;  czb = oz + 0.5_wp*boxlen
     xleaf = xleaf - cxb;  yleaf = yleaf - cyb;  zleaf = zleaf - czb
     half  = 0.5_wp * boxlen
     par%xmax = half;  par%ymax = half;  par%zmax = half
  else
     !--- MoCHII: build a single-level Cartesian ('car') grid.  With
     !--- par%density_file set, nx/ny/nz and the leaf nH come from a 3D
     !--- density cube (FITS/HDF5, NAXIS1/2/3 = nx/ny/nz, values = nH [cm^-3]);
     !--- otherwise nx/ny/nz are from the namelist and nH is uniform (set by
     !--- the density model below).  The box is par%xmax/ymax/zmax; the car
     !--- traversal uses one cell size, so the cells must be cubic.  The
     !--- leaves are in raster order, il = 1 + ix + nx*(iy + ny*iz) (x
     !--- fastest), so a leaf center follows from il and no coordinate list
     !--- is kept.  World rank 0 reads the cube dimensions and broadcasts
     !--- them; h_rank 0 of each node reads the cube straight into the
     !--- node-shared gas_nH, whose leaf order is the array order of the cube.
     raster = .true.
     if (len_trim(par%density_file) > 0) then
        block
          integer :: dims(5)    ! status, nx, ny, nz, reduce_factor
          dims = 0
          if (mpar%p_rank == 0) then
             call get_dimension(trim(par%density_file), dims(2), dims(3), &
                                dims(4), dims(1), &
                                reduce_factor=par%reduce_factor)
             dims(5) = par%reduce_factor
          end if
          call MPI_BCAST(dims, 5, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
          if (dims(1) /= 0) then
             call abort_run( &
                'cannot read cube dimensions from par%density_file (' // &
                trim(par%density_file) // ').')
          end if
          par%nx = dims(2);  par%ny = dims(3);  par%nz = dims(4)
          par%reduce_factor = dims(5)
        end block
     end if
     dcx = 2.0_wp*par%xmax/real(par%nx, wp)
     dcy = 2.0_wp*par%ymax/real(par%ny, wp)
     dcz = 2.0_wp*par%zmax/real(par%nz, wp)
     if (abs(dcy-dcx) > 1.0e-9_wp*dcx .or. abs(dcz-dcx) > 1.0e-9_wp*dcx) then
        call abort_run( &
           'car grid needs cubic cells: 2*xmax/nx = 2*ymax/ny = 2*zmax/nz.')
     end if
     nleaf  = par%nx*par%ny*par%nz
     boxlen = 2.0_wp*par%xmax
     half   = par%xmax
     call gas_density_allocate(nleaf)
     if (mpar%h_rank == 0) then
        if (len_trim(par%density_file) > 0) then
           block
             real(wp), pointer :: cube(:,:,:)
             cube(1:par%nx, 1:par%ny, 1:par%nz) => gas_nH
             call read_3D(trim(par%density_file), cube, &
                          reduce_factor=par%reduce_factor, centering=par%centering)
             nullify(cube)
           end block
        else
           gas_nH(:) = 1.0_wp
        end if
     end if
     call gas_state_sync()
     if (len_trim(par%density_file) > 0 .and. mpar%p_rank == 0) &
        write(*,'(3a,3(i0,a),es10.3,a,es10.3)') &
        ' GRID: nH from density cube ', trim(par%density_file), &
        ' [', par%nx, 'x', par%ny, 'x', par%nz, '], nH min/max = ', &
        minval(gas_nH), ' /', maxval(gas_nH)
  end if
  have_Z     = allocated(Zarr)
  have_xHI   = allocated(xHIarr)
  have_ndust = allocated(ndustarr)
  !--- the laursen09 laws take par%Z_global alone: with a metallicity that
  !--- varies from leaf to leaf, rhokap could not be split back into its
  !--- PAH and non-PAH grains (physics_amr_mod), so such a file is refused.
  if (have_Z .and. (trim(par%dust_density_law) == 'laursen09' .or. &
                    trim(par%dust_density_law) == 'laursen09_live')) then
     call abort_run('dust_density_law = '''//trim(par%dust_density_law)// &
        ''' uses par%Z_global only; the input file has a metallicity column.')
  end if
  !--- honor the namelist par%xy_periodic (the slab boundary condition); the
  !--- reflecting symmetries are not used by MoCHII grids and stay off.
  par%xyz_symmetry = .false.;  par%z_symmetry = .false.

  if (mpar%p_rank == 0) then
     write(*,'(a,a)')     ' GRID: type       = ', trim(par%grid_type)
     write(*,'(a,i12)')   ' GRID: nleaf      = ', nleaf
     write(*,'(a,f12.5)') ' GRID: boxlen     = ', boxlen
     if (dust_opacity_used()) then
        write(*,'(a,a)')  ' GRID: dust_density_law = ', trim(par%dust_density_law)
     else
        write(*,'(a)')    ' GRID: dust opacity     = none (ion_add_dust off)'
     end if
     if (par%nH_const >= 0.0_wp) write(*,'(a,es12.4)') ' GRID: nH_const   = ', par%nH_const
     if (par%rmax > 0.0_wp)      write(*,'(a,f12.5)')  ' GRID: rmax       = ', par%rmax
     if (par%rmin > 0.0_wp)      write(*,'(a,f12.5)')  ' GRID: rmin       = ', par%rmin
  end if

  !--- build the octree + neighbor table (shared memory), or — for
  !--- grid_type='car' — the raster-ordered Cartesian grid with DDA
  !--- traversal (no tree, no neighbor table).
  if (par%grid_type == 'clump') then
     call amr_build_clump(nleaf,xleaf,yleaf,zleaf,radius)
     call clump_search_build()
  else if (trim(par%grid_type) == 'car') then
     if (len_trim(par%amr_file) > 0) then
        !--- file 'car' grid: a single-level octree-style leaf list, permuted
        !--- from file row to raster slot so that leaf index = raster index.
        block
          integer,  allocatable :: perm(:)
          real(wp), allocatable :: tmp(:)
          real(wp) :: dc
          integer :: nxu, ix, iy, iz, idx
          if (any(lev /= lev(1))) then
             call abort_run( &
                'grid_type=''car'' from a file needs a single-level leaf list.')
          end if
          nxu = 2**lev(1)
          if (nleaf /= nxu**3) then
             block
               character(len=1024) :: reason
               write(reason,'(a,i0,a,i0)') &
                   'car grid from a file expects nleaf = (2^level)^3 = ', &
                   nxu**3, ', got ', nleaf
               call abort_run(trim(reason))
             end block
          end if
          dc = boxlen/real(nxu, wp)
          allocate(perm(nleaf), tmp(nleaf))
          perm = 0
          do il = 1, nleaf
             ix = min(max(int((xleaf(il) + half)/dc), 0), nxu-1)
             iy = min(max(int((yleaf(il) + half)/dc), 0), nxu-1)
             iz = min(max(int((zleaf(il) + half)/dc), 0), nxu-1)
             idx = 1 + ix + nxu*(iy + nxu*iz)
             if (perm(idx) /= 0) then
                call abort_run( &
                   'car grid: two leaves map to one raster cell.')
             end if
             perm(idx) = il
          end do
          tmp = xleaf;  xleaf = tmp(perm)
          tmp = yleaf;  yleaf = tmp(perm)
          tmp = zleaf;  zleaf = tmp(perm)
          tmp = nH;     nH    = tmp(perm)
          if (have_Z)     then;  tmp = Zarr;     Zarr     = tmp(perm);  end if
          if (have_xHI)   then;  tmp = xHIarr;   xHIarr   = tmp(perm);  end if
          if (have_ndust) then;  tmp = ndustarr; ndustarr = tmp(perm);  end if
          deallocate(perm, tmp)
          call amr_build_car(nxu, nxu, nxu, -half, half, -half, half, &
                             -half, half)
        end block
     else
        !--- namelist 'car' grid: already in raster order.
        call amr_build_car(par%nx, par%ny, par%nz, &
                           -par%xmax, par%xmax, -par%ymax, par%ymax, &
                           -par%zmax, par%zmax)
     end if
  else
     call amr_build_tree(xleaf, yleaf, zleaf, lev, nleaf, &
                         -half, half, -half, half, -half, half)
     call amr_build_neighbors
  end if
  if (.not.amr_grid%clump) call amr_alloc_phys()

  !--- MoCHII: the node-shared density of the leaves.  The raster grid
  !--- filled gas_nH above; the leaf file and the clump table hand their
  !--- density over here (after the raster permutation of a file 'car'
  !--- grid) and drop the private copy.
  if (.not. raster) then
     call gas_density_allocate(nleaf)
     if (mpar%h_rank == 0) then
        do il = 1, nleaf
           gas_nH(il) = nH(il)
        end do
     end if
     deallocate(nH)
  end if
  !--- MoCHII gas-density model (every grid type): a uniform density
  !--- (par%nH_const) and/or a spherical sphere/shell cut (par%rmax/rmin) let
  !--- a sharp geometry be resolved by the octree while the density stays
  !--- uniform.  Applied by h_rank 0 on the leaf centers.
  if (mpar%h_rank == 0) then
     if (par%nH_const >= 0.0_wp .and. len_trim(par%density_file) == 0) &
        gas_nH(:) = par%nH_const
     if (par%rmax > 0.0_wp .or. par%rmin > 0.0_wp) then
        do il = 1, nleaf
           if (raster) then
              ix = mod(il-1, par%nx)
              iy = mod((il-1)/par%nx, par%ny)
              iz = (il-1)/(par%nx*par%ny)
              xc = -par%xmax + (real(ix,wp)+0.5_wp)*dcx
              yc = -par%ymax + (real(iy,wp)+0.5_wp)*dcy
              zc = -par%zmax + (real(iz,wp)+0.5_wp)*dcz
           else
              xc = xleaf(il);  yc = yleaf(il);  zc = zleaf(il)
           end if
           rho = sqrt(xc**2 + yc**2 + zc**2)
           if (par%rmax > 0.0_wp .and. rho > par%rmax) gas_nH(il) = 0.0_wp
           if (par%rmin > 0.0_wp .and. rho < par%rmin) gas_nH(il) = 0.0_wp
        end do
     end if
  end if
  call gas_state_sync()

  !--- the rest of the gas leaf state (ion fractions, n_e, T_e) from gas_nH.
  call gas_state_setup(xHI=xHIarr, Te=Te)

  !--- grey dust opacity of each leaf (h_rank=0 fills the shared array), in
  !--- a run with dust (define::dust_opacity_used).
  if (trim(par%dust_density_law) == 'from_file' .and. .not. have_ndust) then
     call abort_run( &
        'dust_density_law=''from_file'' requires an ndust column.')
  end if
  if (trim(par%dust_density_law) == 'laursen09' .and. .not. have_xHI .and. .not.amr_grid%clump) then
     call abort_run( &
        'dust_density_law=''laursen09'' requires an xHI column '// &
        '(T->xHI CIE is deferred with temperature).')
  end if
  if (dust_opacity_used() .and. mpar%h_rank == 0) then
     do il = 1, nleaf
        select case (trim(par%dust_density_law))
        case ('none')   ! MoCHII: gas-only run; no dust opacity
           rho = 0.0_wp
        case ('laursen09_live')
           !--- MoCHII: dust tied to the COMPUTED ionization state; initial
           !--- value from the initial state (gas_state_setup ran above),
           !--- refreshed each iteration in gas_opacity_fill.
           rho = (par%Z_global/max(par%Z_ref,1.0e-30_wp))*gas_nH(il) &
                 * dust_survival(gas_xHI(il), gas_xHII(il)) &
                 * par%cext_dust * par%relative_DGR * par%distance2cm
        case ('from_file')
           rho = ndustarr(il) * par%cext_dust * par%distance2cm
        case ('laursen09')
           rho = (par%Z_global/max(par%Z_ref,1.0e-30_wp))*gas_nH(il) &
                 * dust_survival(gas_xHI(il), gas_xHII(il)) &
                 * par%cext_dust * par%relative_DGR * par%distance2cm
        case default   ! 'global_dgr'
           rho = gas_nH(il) * par%cext_dust * par%relative_DGR * par%distance2cm
        end select
        amr_grid%rhokap(il) = rho
     end do
  end if
  call amr_opacity_sync()

  !--- normalize to the system target (rank 0 computes the factor; broadcast).
  !--- Without dust opacity there is nothing to normalize: par%taumax and
  !--- par%tauhomo are then ignored, as they were when the unused opacity
  !--- array was still filled.
  opac_norm = 1.0_wp
  if (mpar%p_rank == 0 .and. dust_opacity_used()) then
     if (amr_grid%clump) then
        call clump_dust_depths(taupole, tauhomo_real)
        if (par%taumax > 0.0_wp) then
           if (taupole <= 0.0_wp) call abort_run('Clump pole has zero optical depth. Use tauhomo for shell normalization.')
           opac_norm = par%taumax/taupole
        else if (par%tauhomo > 0.0_wp) then
           if (tauhomo_real <= 0.0_wp) call abort_run('Positive tauhomo requires nonzero clump dust opacity.')
           opac_norm = par%tauhomo/tauhomo_real
        end if
     else if (par%taumax > 0.0_wp) then
        taupole = amr_pole_tau()
        if (taupole > 0.0_wp) opac_norm = par%taumax / taupole
     else if (par%tauhomo > 0.0_wp) then
        volsum = 0.0_wp;  kapsum = 0.0_wp
        if (dust_opacity_used()) then
           do il = 1, nleaf
              vol = leaf_volume(il)
              if (amr_grid%rhokap(il) > 0.0_wp) then
                 volsum = volsum + vol
                 kapsum = kapsum + amr_grid%rhokap(il) * vol
              end if
           end do
        end if
        if (kapsum > 0.0_wp .and. volsum > 0.0_wp) &
           opac_norm = par%tauhomo / (kapsum / volsum * half)
     end if
  end if
  call MPI_BCAST(opac_norm, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  !--- keep the factor: gas_opacity_fill rebuilds the 'laursen09_live'
  !--- opacity from scratch every iteration and has to reapply it, or the
  !--- requested target would survive only until the first refill.
  dust_opac_norm = opac_norm
  if (opac_norm /= 1.0_wp .and. dust_opacity_used() .and. mpar%h_rank == 0) then
     do il = 1, nleaf
        amr_grid%rhokap(il) = amr_grid%rhokap(il) * opac_norm
     end do
  end if
  call amr_opacity_sync()

  !--- realized system scalars (after normalization), reported to par.
  if (mpar%p_rank == 0 .and. amr_grid%clump) then
     call clump_dust_depths(par%taumax, par%tauhomo)
     write(*,'(a,es24.16)') ' Clump derived: taumax (pole) = ', par%taumax
     write(*,'(a,es24.16)') ' Clump derived: tauhomo (shell) = ', par%tauhomo
  else if (mpar%p_rank == 0) then
     taupole      = amr_pole_tau()
     volsum = 0.0_wp;  kapsum = 0.0_wp
     if (dust_opacity_used()) then
        do il = 1, nleaf
           vol = leaf_volume(il)
           if (amr_grid%rhokap(il) > 0.0_wp) then
              volsum = volsum + vol
              kapsum = kapsum + amr_grid%rhokap(il) * vol
           end if
        end do
     end if
     tauhomo_real = 0.0_wp
     if (volsum > 0.0_wp) tauhomo_real = kapsum / volsum * half
     par%taumax  = taupole
     par%tauhomo = tauhomo_real
     write(*,'(a,es14.5)') ' AMR derived: taumax (pole)   = ', par%taumax
     write(*,'(a,es14.5)') ' AMR derived: tauhomo (volavg)= ', par%tauhomo
  end if
  call MPI_BCAST(par%taumax,  1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  call MPI_BCAST(par%tauhomo, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

  end subroutine grid_create_amr

  ! Forward chords on the central +z ray. Containment places every exit
  ! within rmax. The shell depth is its mean extinction times rmax-rmin.
  subroutine clump_dust_depths(pole, shell)
    use define, only : par, wp, dust_opacity_used
    real(wp), intent(out) :: pole, shell
    integer :: il
    logical :: hit
    real(wp) :: entry, exit, chord, inner_fraction
    pole = 0.0_wp
    shell = 0.0_wp
    if (.not. dust_opacity_used()) return   ! no dust: zero optical depths
    inner_fraction = par%rmin/par%rmax
    do il = 1, amr_grid%nleaf
       call ray_sphere_isect(0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp, &
            amr_grid%cx(il),amr_grid%cy(il),amr_grid%cz(il),il,entry,exit,hit,chord)
       if (hit) pole = pole + amr_grid%rhokap(il)*chord
       shell = shell + amr_grid%rhokap(il)*amr_grid%ch(il)*(amr_grid%ch(il)/par%rmax)**2
    end do
    shell = shell/(1.0_wp + inner_fraction + inner_fraction**2)
  end subroutine clump_dust_depths

  !=========================================================================
  ! Radial dust optical depth from the box center to the +z edge (the AMR
  ! analog of the Cartesian "taupole").  A small transverse offset keeps the
  ! ray off the axis-aligned cell faces.  Called on rank 0 only.
  !=========================================================================
  real(wp) function amr_pole_tau() result(tau)
  implicit none
  integer  :: il, il_new, icell, iface
  real(wp) :: x, y, z, kx, ky, kz, t_exit, off
  tau = 0.0_wp
  if (.not. dust_opacity_used()) return   ! no dust: zero optical depth
  off = amr_grid%L_box / real(2**(amr_grid%levelmax+3), wp)   ! << smallest leaf
  x = off;  y = off;  z = 0.0_wp
  kx = 0.0_wp;  ky = 0.0_wp;  kz = 1.0_wp
  il = amr_find_leaf(x, y, z)
  do while (il > 0)
     icell = leaf_cell(il)
     call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
     tau = tau + amr_grid%rhokap(il) * t_exit
     x = x + t_exit*kx;  y = y + t_exit*ky;  z = z + t_exit*kz
     if (z >= amr_grid%zmax) exit
     il_new = amr_next_leaf(icell, iface, x, y, z)
     if (il_new <= 0) exit
     il = il_new
  end do
  end function amr_pole_tau

  !=========================================================================
  subroutine grid_destroy_amr()
  use define
  implicit none
  if (amr_grid%clump) call clump_release()
  call amr_release()
  end subroutine grid_destroy_amr

end module grid_mod_amr
