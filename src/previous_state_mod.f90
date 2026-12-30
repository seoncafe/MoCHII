module previous_state_mod
!---------------------------------------------------------------------------
! MoCHII: start the gas iteration from the state a previous run wrote
! (par%restart_file = that run's <base>_rates file, HDF5 or FITS).
!
! What a transport pass depends on, beyond the grid and the sources, is
!   x_HI, x_HII, x_HeI, x_HeII
!                         the H and He opacity, and the start of the next
!                         solve; x_HII is read where the file carries it
!                         (written since 2026-09-26), else taken as
!                         1 - x_HI with a printed note -- beyond the
!                         ionization front that has lost x_HII's digits, so
!                         the first transport pass (metal stages, n_HII)
!                         sees that state until the first cell solve
!                         recovers x_HII; likewise x_HeIII (written since
!                         2026-09-26), else max(0, 1 - x_HeI - x_HeII);
!   T_e, n_e              the diffuse-field emission (recombination spectra,
!                         alpha(T_e), n_e n_ion) of the first diffuse pass;
!                         T_e is the start of the thermal solve with
!                         solve_te, and is replaced by te_fixed without it;
!   Gamma_<el>_stages     the metal photoionization rates: the stage-fraction
!                         cache behind the metal opacity is built from them
!                         (species_stage_cache_refresh), and a fresh run
!                         starts them at zero, i.e. with metals in their low
!                         stages -- where x_HI ~ 1e-3 that metal absorption is
!                         as large as hydrogen's.
!   Phi_HeI_23S           the He I 2^3S photoionization rate of the last
!                         pass (with par%hei_metastable_coupling): the 2^3S
!                         population that splits the He I diffuse channel of
!                         the first pass is solved with it.  Without it (a
!                         file written before 2026-10-12, or a run without
!                         the coupling) the first pass takes Phi_3 = 0, as a
!                         fresh run does, and a restart is not the
!                         continuation of the run that wrote the file.
! Everything else is rebuilt every pass from these: the H/He rates and heat,
! the diffuse emission, the metal stage fractions, the PAH survival factor.
! All of them are written to the rates file already.
!
! Cube leaves are matched by position: each new leaf takes the values of
! the previous leaf that contains its center, so the new grid may differ from the
! old one (refined, coarsened, extended).  A new leaf with no previous
! counterpart -- outside the old domain, or gas where the old leaf was
! vacuum -- keeps the par%*_init values.  A file that carries n_H (written
! since 2026-11-13) decides it directly: a stored leaf is vacuum if and only
! if its n_H is 0.  A file without n_H decides it by charge neutrality: a
! stored leaf is vacuum when its n_e is 0 while its stored ionized fractions
! are not (x_HII > 0, or x_HeII + x_HeIII > 0 with helium), since the writer
! leaves a vacuum leaf at the *_init fractions with n_e = 0, which gas cannot
! have.  The log names the rule used.  Either way, a stored gas leaf with
! n_e <= 0 (an unsolved neutral state, e.g. a gas_niter = 0 run from
! x_HI_init = 1) is neutral gas and is restored with n_e = NE_FLOOR_PER_H
! n_H (the new leaf's n_H), the floor of the ion balance.  What a file
! without n_H cannot tell apart: a vacuum leaf of a run whose *_init
! fractions were fully neutral looks like neutral gas; on the same grid it
! stays vacuum, on a grid that put gas there it starts from that neutral
! state.  New vacuum leaves take the matched stored values whatever they
! are (they carry no gas and enter no rate).  The lookup is a hash on
! the integer position of the containing cell, one table per distinct leaf
! size, so a deep octree costs no dense lattice. Clump states instead require
! the same ordered population, checked by count, physical centers, and radii;
! a cube state and a clump state cannot be interchanged. GRIDTYPE absent from
! an older rates file identifies a cube state.
!
! The convergence history (fixed_point_distance_mod) starts empty, and the
! stopping test needs NWIN = 8 iterations of the new run before it can pass,
! unless par%restart_iteration_history takes the histories the file carries
! (ConvHist_*; written since 2026-10-13), for a resume of the same physics.
! In absorption_reemission these histories are always reset. No previous
! H/He radiation field is restored; the first pass emits all state emission
! explicitly, even when the checkpoint contains absorption diagnostics.
!---------------------------------------------------------------------------
  use define
  use iso_fortran_env, only : int8
  use mpi
  implicit none
  private

  public :: load_previous_state

  integer, parameter :: MAX_SIZES = 32
  integer(kind=int64), parameter :: EMPTY = -1_int64

contains

  !=========================================================================
  ! World rank 0 reads the file in parts (leaf_part_size), twice: the first
  ! time for what decides which previous leaf fills a new one (geometry and
  ! vacuum), the second time to put the values of the matched leaves into the
  ! arrays of this run.  The other ranks then receive those arrays.  Only one
  ! byte of vacuum marks is held for each leaf, and where the two grids differ
  ! the index and the geometry of the previous leaves.
  !=========================================================================
  subroutine load_previous_state(fname)
    use iofile_mod
    use leaf_image_mod, only : leaf_part_size
    use rank_sum_mod,  only : copy_from_root
    use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                              gas_xHeIII, gas_ne, gas_Te, gas_nleaf
    use species_mod,   only : n_elements, elem_name, elem_nstage, highest_gas_temperature, stages_left_out, &
                              species_photoionization_rates, species_set_photoionization_rates, &
                              species_set_leaf_photoionization_rates
    use utility,       only : abort_run
    use ion_balance_mod, only : NE_FLOOR_PER_H
    use hei_metastable_mod, only : hei_phi3_rates
    character(len=*), intent(in) :: fname

    real(kind=wp) :: saved_distance_cm
    real(kind=wp), allocatable :: g(:,:), hx(:,:), hhe1(:,:), hhe3(:,:)
    real(kind=wp), pointer, contiguous :: phi3(:)
    !--- the previous leaf (row of the file) that contains the center of each
    !--- new one, 0 = none; not allocated for the same grid, whose leaves are
    !--- taken in the order of the rows (new_leaf)
    integer, allocatable :: match(:)
    !--- what the vacuum rule reads from the previous leaves, one bit each
    integer(kind=int8), allocatable :: marks(:)
    integer, parameter :: ZERO_NH = 0, ZERO_NE = 1, POSITIVE_XHII = 2, XHI_BELOW_1 = 3, &
                          POSITIVE_XHEII = 4, POSITIVE_XHEIII = 5, XHEI_BELOW_1 = 6
    integer :: nte_replaced, first, n
    integer :: nold, i, il, j, ie, nmatched, &
               nunmatched_gas, ierr, nst, nneutral
    logical :: have(8), have_xhii, have_xheiii, have_phi3, have_nh, same_grid
    logical :: restored_rates(n_elements)
    integer :: n_restored(n_elements)     ! transitions taken from the file, -1 = none there

    nold = 0;  have = .false.;  have_xhii = .false.
    have_xheiii = .false.;  have_phi3 = .false.;  have_nh = .false.
    n_restored = -1

    if (par%hei_metastable_coupling) phi3 => hei_phi3_rates()
    if (mpar%p_rank == 0) then
       call survey_previous_state()
       if (.not. all(have(1:7))) call abort_run('restart_file: '//trim(fname)// &
          ' lacks one of LeafXYZ, LeafSize, x_HI, x_HeI, x_HeII, n_e, T_e')
       if (.not. have_xhii) &
          !--- a file written before x_HII was stored (2026-09-26)
          write(*,'(a)') ' RESTART: NOTE: '//trim(fname)//' carries no x_HII'// &
             ' (written before 2026-09-26); x_HII = 1 - x_HI, which beyond'// &
             ' the ionization front has lost its digits: the first transport'// &
             ' pass sees that state, the first cell solve recovers x_HII'
       if (.not. have_xheiii) &
          !--- a file written before x_HeIII was stored (2026-09-26)
          write(*,'(a)') ' RESTART: NOTE: '//trim(fname)//' carries no x_HeIII'// &
             ' (written before 2026-09-26); x_HeIII = max(0, 1 - x_HeI - x_HeII),'// &
             ' which where He2+ is scarce is rounding: the first transport'// &
             ' pass sees that state, the first cell solve recovers x_HeIII'
       !--- the previous leaf containing the center of each new leaf
       same_grid = same_grid .and. trim(par%grid_type) /= 'clump'
       if (.not. same_grid) then
          allocate(match(gas_nleaf))
          call match_geometry()
       end if
       nmatched = 0;  nunmatched_gas = 0
       !$omp parallel do schedule(static) private(i, il, j) reduction(+:nmatched,nunmatched_gas)
       do i = 1, gas_nleaf
          il = new_leaf(i)
          j  = previous_leaf(i)
          if (j > 0) then
             nmatched = nmatched + 1
          else if (gas_nH(il) > 0.0_wp) then
             nunmatched_gas = nunmatched_gas + 1
          end if
       end do
       !$omp end parallel do
       !--- unmatched leaves keep the values they have
       call read_previous_state()
       nneutral = 0
       !$omp parallel do schedule(static) private(i, il) reduction(+:nneutral)
       do i = 1, gas_nleaf
          if (previous_leaf(i) <= 0) cycle
          il = new_leaf(i)
          if (.not. have_xhii)   gas_xHII(il)   = 1.0_wp - gas_xHI(il)
          if (.not. have_xheiii) gas_xHeIII(il) = max(0.0_wp, 1.0_wp - (gas_xHeI(il) + gas_xHeII(il)))
          !--- neutral gas stored with n_e <= 0: the ion balance's floor
          if (gas_ne(il) <= 0.0_wp .and. gas_nH(il) > 0.0_wp) then
             gas_ne(il) = NE_FLOOR_PER_H*gas_nH(il)
             nneutral = nneutral + 1
          end if
       end do
       !$omp end parallel do
       deallocate(marks)
       if (allocated(match)) deallocate(match)
       write(*,'(a,a)')  ' RESTART: gas state from ', trim(fname)
       if (have_nh) then
          write(*,'(a)') ' RESTART: vacuum test: stored n_H = 0'
       else
          write(*,'(a)') ' RESTART: vacuum test: no n_H in the file (written before'// &
             ' 2026-11-13); vacuum = stored n_e <= 0 with ionized fractions'
       end if
       write(*,'(a,i10,a,i10,a,i10,a)') ' RESTART: ', nold, ' previous leaves; ', &
          nmatched, ' new leaves matched; ', nunmatched_gas, &
          ' gas leaves unmatched (kept at the *_init values)'
       if (nneutral > 0) write(*,'(a,i10,a)') ' RESTART: ', nneutral, &
          ' neutral gas leaves stored with n_e <= 0 restored (n_e = NE_FLOOR_PER_H n_H)'
    end if

    call copy_from_root(gas_xHI);   call copy_from_root(gas_xHII)
    call copy_from_root(gas_xHeI);  call copy_from_root(gas_xHeII);  call copy_from_root(gas_xHeIII)
    call copy_from_root(gas_ne);    call copy_from_root(gas_Te)
    !--- solve_te = .false. holds every leaf at te_fixed for the whole run, a
    !--- restart included: the restored temperatures are replaced, so the ion
    !--- solve (which takes par%te_fixed) and every reader of gas_Te (the
    !--- metal stage cache, the diffuse emission) see one temperature.  With
    !--- solve_te = .true. the restored T_e is the start of the thermal solve.
    if (.not. par%solve_te) then
       nte_replaced = 0
       !$omp parallel do schedule(static) private(il) reduction(+:nte_replaced)
       do il = 1, gas_nleaf
          if (gas_nH(il) > 0.0_wp .and. gas_Te(il) /= par%te_fixed) nte_replaced = nte_replaced + 1
          gas_Te(il) = par%te_fixed
       end do
       !$omp end parallel do
       if (mpar%p_rank == 0 .and. nte_replaced > 0) write(*,'(a,i12,a,f10.1,a)') &
          ' RESTART: T_e of ', nte_replaced, ' gas leaves replaced by te_fixed = ', &
          par%te_fixed, ' K (solve_te = F holds every leaf at te_fixed)'
    end if

    !--- the He I 2^3S photoionization rate (0 on unmatched leaves)
    if (par%hei_metastable_coupling) then
       call copy_from_root(phi3)
       if (mpar%p_rank == 0 .and. have_phi3) then
          write(*,'(a)') ' RESTART: He I 2^3S photoionization rate Phi_3'
       else if (mpar%p_rank == 0) then
          write(*,'(a)') ' RESTART: NOTE: '//trim(fname)//' carries no'// &
             ' Phi_HeI_23S; the first pass takes Phi_3 = 0, as a fresh run'// &
             ' does, so the 2^3S split of the He I diffuse channel differs'// &
             ' from the run that wrote the file for that pass'
       end if
    end if

    !--- the stopping-test histories (par%restart_iteration_history)
    if (trim(par%diffuse_launch) == 'absorption_reemission') then
       block
         use fixed_point_distance_mod, only : history_reset, hist_dx, hist_dhe1, hist_dhe3
         call history_reset(hist_dx)
         call history_reset(hist_dhe1)
         call history_reset(hist_dhe3)
       end block
       if (mpar%p_rank == 0) write(*,'(a)') &
          ' RESTART: absorption_reemission starts with explicit leaf emission; histories reset'
    else
       if (par%restart_iteration_history) call restore_histories()
    end if

    !--- without a gas solve the temperature of the file stays (te_fixed has
    !--- replaced it above without solve_te), and stages can be left out only up
    !--- to the temperature they were chosen for (the file can hold it rounded,
    !--- by up to 6e-8 of it: par%round_output)
    if (mpar%p_rank == 0 .and. par%gas_niter < 1 .and. stages_left_out) then
       if (maxval(gas_Te, mask=gas_nH > 0.0_wp) > highest_gas_temperature*(1.0_wp+1.0e-7_wp)) &
          call abort_run('restart_file: gas of '//trim(fname)//' is hotter than'// &
             ' par%te_max, up to which the metal stages were chosen; with'// &
             ' par%gas_niter = 0 set par%te_max not below its highest temperature')
    end if

    !--- metal photoionization rates, element by element (matched by name)
    call MPI_BCAST(n_restored, n_elements, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    do ie = 1, n_elements
       nst = elem_nstage(ie) - 1
       restored_rates(ie) = n_restored(ie) >= nst
       if (n_restored(ie) < 0) cycle          ! element not in the file
       allocate(g(nst, min(leaf_part_size(nst), gas_nleaf)))
       do first = 1, gas_nleaf, leaf_part_size(nst)
          n = min(leaf_part_size(nst), gas_nleaf-first+1)
          if (mpar%p_rank == 0) call species_photoionization_rates(ie, g(:,1:n), first)
          call MPI_BCAST(g, nst*n, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
          if (mpar%p_rank /= 0) call species_set_photoionization_rates(ie, g(:,1:n), first)
       end do
       deallocate(g)
       if (mpar%p_rank == 0) write(*,'(a,a,a,i0,a)') ' RESTART: ', &
          trim(elem_name(ie)), ' photoionization rates, ', n_restored(ie), ' transitions'
    end do
    if (any(.not. restored_rates) .and. mpar%p_rank == 0) then
       write(*,'(a)') ' RESTART: incomplete metal transition rates; added rates start at zero.'
       write(*,'(a)') ' RESTART: fresh transport and gas reconvergence are required before output.'
       if (par%gas_niter < 1) &
          call abort_run('restart with missing metal rates requires gas_niter >= 1')
       ! The ordinary main-loop convergence check now refuses an output
       ! whose warm start has not reconverged after the stage change.
       par%require_convergence = .true.
    end if
  contains

    subroutine open_previous_file(file)
      type(io_file_type), intent(out) :: file
      integer :: status
      status = 0
      call io_open_old(file, trim(fname), status)
      if (status /= 0) call abort_run('restart_file: cannot open '//trim(fname))
    end subroutine open_previous_file

    !--- name of the current section and the lengths of its two axes; .false.
    !--- where no section is left
    logical function section_of_file(file, extname, n1, n2) result(found)
      type(io_file_type), intent(inout) :: file
      character(len=*),   intent(out)   :: extname
      integer,            intent(out)   :: n1, n2
      integer :: status
      status = 0;  extname = '';  n1 = 0;  n2 = 1
      call io_get_keyword(file, 'EXTNAME', extname, status)
      found = status == 0
      if (.not. found) return
      call io_get_keyword(file, 'NAXIS1', n1, status)
      if (index(extname, '_stages') > 0 .or. trim(extname) == 'LeafXYZ' &
          .or. index(extname, 'ConvHist_') == 1) &
         call io_get_keyword(file, 'NAXIS2', n2, status)
      call check_read(status, extname)
      if (index(extname, 'ConvHist_') == 1 .and. n2 /= 2) &
         call abort_run('restart_file: '//trim(extname)//' in '//trim(fname)//' must have two columns')
      !--- the leaves run along the last axis of the metal rates, along the
      !--- first of every other array
      select case (trim(extname))
      case ('LeafXYZ', 'LeafSize', 'x_HI', 'x_HII', 'x_HeI', 'x_HeII', 'x_HeIII', &
            'n_H', 'n_e', 'T_e', 'Phi_HeI_23S')
         if (nold == 0) nold = n1
         if (n1 /= nold) call abort_run('restart_file: the arrays of '//trim(fname)// &
            ' differ in their number of leaves ('//trim(extname)//')')
      end select
    end function section_of_file

    subroutine check_read(status, extname)
      integer,          intent(in) :: status
      character(len=*), intent(in) :: extname
      if (status /= 0) call abort_run('restart_file: cannot read '// &
                                      trim(extname)//' in '//trim(fname))
    end subroutine check_read

    logical function next_section(file)
      type(io_file_type), intent(inout) :: file
      integer :: status
      status = 0
      call io_move_to_next_section(file, status)
      next_section = status == 0
    end function next_section

    !--- First reading: the sections present, the medium, whether the leaves of
    !--- the file are those of this run, the vacuum marks, the histories.
    subroutine survey_previous_state()
      type(io_file_type) :: file
      character(len=64)  :: extname, saved_grid_type
      integer :: status, n1, n2
      call open_previous_file(file)
      ! GRIDTYPE is on the first image, together with DIST_CM. Older
      ! rates files describe cubes and retain position-based matching.
      status = 0
      saved_grid_type = ''
      call io_get_keyword(file, 'GRIDTYPE', saved_grid_type, status)
      if (status /= 0) saved_grid_type = ''
      status = 0
      if ((trim(par%grid_type) == 'clump') .neqv. &
          (trim(saved_grid_type) == 'clump')) call abort_run( &
         'restart_file: cube and clump states cannot be interchanged')
      saved_distance_cm = par%distance2cm
      if (trim(par%grid_type) == 'clump') then
         call io_get_keyword(file, 'DIST_CM', saved_distance_cm, status)
         if (status /= 0 .or. .not. (saved_distance_cm > 0.0_wp)) &
            call abort_run('restart_file: clump state requires positive DIST_CM')
      end if
      same_grid = .true.
      do while (section_of_file(file, extname, n1, n2))
         if (nold > 0 .and. .not. allocated(marks)) then
            allocate(marks(nold));  marks = 0_int8
         end if
         status = 0
         select case (trim(extname))
         case ('LeafXYZ')
            have(1) = .true.
            call compare_geometry(file, 3)
         case ('LeafSize')
            have(2) = .true.
            call compare_geometry(file, 1)
         case ('x_HI')
            have(3) = .true.
            call mark_leaves(file, extname, XHI_BELOW_1)
         case ('x_HII')
            have_xhii = .true.
            call mark_leaves(file, extname, POSITIVE_XHII)
         case ('x_HeI')
            have(4) = .true.
            call mark_leaves(file, extname, XHEI_BELOW_1)
         case ('x_HeII')
            have(5) = .true.
            call mark_leaves(file, extname, POSITIVE_XHEII)
         case ('x_HeIII')
            have_xheiii = .true.
            call mark_leaves(file, extname, POSITIVE_XHEIII)
         case ('n_H')
            have_nh = .true.
            call mark_leaves(file, extname, ZERO_NH)
         case ('n_e')
            have(6) = .true.
            call mark_leaves(file, extname, ZERO_NE)
         case ('T_e')
            have(7) = .true.
         case ('Phi_HeI_23S')
            have_phi3 = .true.
         case ('ConvHist_x_HII')
            allocate(hx(n1, n2));  call io_read_image(file, hx, status)
         case ('ConvHist_HeI_HeII')
            allocate(hhe1(n1, n2));  call io_read_image(file, hhe1, status)
         case ('ConvHist_HeII_HeIII')
            allocate(hhe3(n1, n2));  call io_read_image(file, hhe3, status)
         end select
         call check_read(status, extname)
         if (.not. next_section(file)) exit
      end do
      status = 0
      call io_close(file, status)
    end subroutine survey_previous_state

    !--- same_grid: every row of the file has the center (naxis = 3) or the
    !--- size (naxis = 1) of the leaf that this run writes in the same row, to
    !--- 1e-6 of the size
    subroutine compare_geometry(file, naxis)
      use octree_mod,   only : leaf_cx, leaf_cy, leaf_cz, leaf_of_row
      use cellinfo_mod, only : leaf_extent
      type(io_file_type), intent(in) :: file
      integer,            intent(in) :: naxis
      real(kind=wp), allocatable :: part(:,:)
      real(kind=wp) :: here(3)
      integer :: start, m, i, il
      logical :: same
      if (nold /= gas_nleaf) same_grid = .false.
      if (.not. same_grid) return
      do start = 1, nold, leaf_part_size(naxis)
         m = min(leaf_part_size(naxis), nold-start+1)
         call read_geometry(file, naxis, start, m, part)
         same = .true.
         !$omp parallel do schedule(static) private(i, il, here) reduction(.and.:same)
         do i = 1, m
            il = leaf_of_row(start+i-1)
            if (naxis == 3) then
               here = [leaf_cx(il), leaf_cy(il), leaf_cz(il)]
            else
               here = leaf_extent(il)
            end if
            same = same .and. all(abs(part(i,:) - here(1:naxis)) <= 1.0e-6_wp*leaf_extent(il))
         end do
         !$omp end parallel do
         same_grid = same
         if (.not. same_grid) return
      end do
    end subroutine compare_geometry

    !--- the values of m leaves from start on, part(leaf, axis)
    subroutine read_geometry(file, naxis, start, m, part)
      type(io_file_type),         intent(in)    :: file
      integer,                    intent(in)    :: naxis, start, m
      real(kind=wp), allocatable, intent(inout) :: part(:,:)
      integer :: status
      if (allocated(part)) deallocate(part)
      allocate(part(m, naxis))
      status = 0
      if (naxis == 1) then
         call io_read_image_part(file, [nold], [start], [m], part, status)
      else
         call io_read_image_part(file, [nold, naxis], [start, 1], [m, naxis], part, status)
      end if
      call check_read(status, 'the leaf geometry')
    end subroutine read_geometry

    !--- set one bit of the marks of the leaves that fulfil its condition
    subroutine mark_leaves(file, extname, bit)
      type(io_file_type), intent(in) :: file
      character(len=*),   intent(in) :: extname
      integer,            intent(in) :: bit
      real(kind=wp), allocatable :: part(:)
      integer :: start, m, i, status
      logical :: fulfilled
      allocate(part(min(leaf_part_size(1), nold)))
      do start = 1, nold, leaf_part_size(1)
         m = min(leaf_part_size(1), nold-start+1)
         status = 0
         call io_read_image_part(file, [nold], [start], [m], part, status)
         call check_read(status, extname)
         !$omp parallel do schedule(static) private(i, fulfilled)
         do i = 1, m
            select case (bit)
            case (ZERO_NH, ZERO_NE);          fulfilled = part(i) <= 0.0_wp
            case (XHI_BELOW_1, XHEI_BELOW_1); fulfilled = part(i) < 1.0_wp
            case default;                     fulfilled = part(i) > 0.0_wp
            end select
            if (fulfilled) marks(start+i-1) = ibset(marks(start+i-1), bit)
         end do
         !$omp end parallel do
      end do
    end subroutine mark_leaves

    !--- the new leaf i, counted for the same grid in the order of the rows of
    !--- the file
    integer function new_leaf(i) result(il)
      use octree_mod, only : leaf_of_row
      integer, intent(in) :: i
      il = i
      if (same_grid) il = leaf_of_row(i)
    end function new_leaf

    !--- the previous leaf whose state new leaf i (counted as in new_leaf)
    !--- takes, or 0.  A previous vacuum leaf carries no state for new gas (see
    !--- the header: stored n_H = 0, or without n_H, n_e <= 0 with ionized
    !--- fractions)
    integer function previous_leaf(i) result(j)
      integer, intent(in) :: i
      if (same_grid) then
         j = i
      else
         j = match(i)
      end if
      if (j > 0 .and. gas_nH(new_leaf(i)) > 0.0_wp) then
         if (previous_vacuum(marks(j))) j = 0
      end if
    end function previous_leaf

    !--- Is the previous leaf vacuum?  See the header.  Without x_HII or
    !--- x_HeIII in the file they are 1 - x_HI and 1 - x_HeI - x_HeII.
    pure logical function previous_vacuum(mark) result(vacuum)
      integer(kind=int8), intent(in) :: mark
      if (have_nh) then
         vacuum = btest(mark, ZERO_NH)
      else
         vacuum = btest(mark, ZERO_NE) .and. &
            (btest(mark, merge(POSITIVE_XHII, XHI_BELOW_1, have_xhii)) .or. &
             (par%abund_He > 0.0_wp .and. (btest(mark, POSITIVE_XHEII) .or. &
              btest(mark, merge(POSITIVE_XHEIII, XHEI_BELOW_1, have_xheiii)))))
      end if
    end function previous_vacuum

    !--- match for a clump medium, or for a grid that is not the previous one:
    !--- these need the geometry of all previous leaves at once
    subroutine match_geometry()
      type(io_file_type) :: file
      character(len=64)  :: extname
      real(kind=wp), allocatable :: oxyz(:,:), osize(:), part(:,:)
      integer :: status, n1, n2, start, m, naxis
      allocate(oxyz(nold, 3), osize(nold))
      call open_previous_file(file)
      do while (section_of_file(file, extname, n1, n2))
         naxis = 0
         if (trim(extname) == 'LeafXYZ')  naxis = 3
         if (trim(extname) == 'LeafSize') naxis = 1
         if (naxis > 0) then
            do start = 1, nold, leaf_part_size(naxis)
               m = min(leaf_part_size(naxis), nold-start+1)
               call read_geometry(file, naxis, start, m, part)
               if (naxis == 3) oxyz(start:start+m-1,:) = part
               if (naxis == 1) osize(start:start+m-1)  = part(:,1)
            end do
         end if
         if (.not. next_section(file)) exit
      end do
      status = 0
      call io_close(file, status)
      if (trim(par%grid_type) == 'clump') then
         call match_clumps(oxyz, osize, saved_distance_cm, match)
      else
         call match_leaves(oxyz, osize, match)
      end if
    end subroutine match_geometry

    !--- Second reading: the state of the matched leaves.
    subroutine read_previous_state()
      type(io_file_type) :: file
      character(len=64)  :: extname
      integer :: status, n1, n2, k
      call open_previous_file(file)
      do while (section_of_file(file, extname, n1, n2))
         select case (trim(extname))
         case ('x_HI');    call restore_leaves(file, extname, gas_xHI)
         case ('x_HII');   call restore_leaves(file, extname, gas_xHII)
         case ('x_HeI');   call restore_leaves(file, extname, gas_xHeI)
         case ('x_HeII');  call restore_leaves(file, extname, gas_xHeII)
         case ('x_HeIII'); call restore_leaves(file, extname, gas_xHeIII)
         case ('n_e');     call restore_leaves(file, extname, gas_ne)
         case ('T_e');     call restore_leaves(file, extname, gas_Te)
         case ('Phi_HeI_23S')
            if (par%hei_metastable_coupling) call restore_leaves(file, extname, phi3)
         case default
            ! Every other section is not part of the restored state; the
            ! clump diagnostic Tau_LyEdge, for one, is recomputed on output.
            ! The file can hold elements that this run does not have.
            if (extname(1:6) == 'Gamma_' .and. index(extname, '_stages') > 0) then
               do k = 1, n_elements
                  if (extname(7:index(extname, '_stages')-1) == trim(elem_name(k))) &
                     call restore_metal_rates(file, extname, k, n1, n2)
               end do
            end if
         end select
         if (.not. next_section(file)) exit
      end do
      status = 0
      call io_close(file, status)
    end subroutine read_previous_state

    !--- the new leaves (counted as in new_leaf) that a part of the previous
    !--- ones (start, m leaves) can fill: the same ones for the same grid,
    !--- else any
    pure subroutine leaves_to_fill(start, m, il1, il2)
      integer, intent(in)  :: start, m
      integer, intent(out) :: il1, il2
      il1 = 1;  il2 = gas_nleaf
      if (same_grid) then
         il1 = start;  il2 = start+m-1
      end if
    end subroutine leaves_to_fill

    subroutine restore_leaves(file, extname, values)
      type(io_file_type), intent(in)    :: file
      character(len=*),   intent(in)    :: extname
      real(kind=wp),      intent(inout) :: values(:)
      real(kind=wp), allocatable :: part(:)
      integer :: start, m, i, k, il1, il2, status
      allocate(part(min(leaf_part_size(1), nold)))
      do start = 1, nold, leaf_part_size(1)
         m = min(leaf_part_size(1), nold-start+1)
         status = 0
         call io_read_image_part(file, [nold], [start], [m], part, status)
         call check_read(status, extname)
         call leaves_to_fill(start, m, il1, il2)
         !$omp parallel do schedule(static) private(i, k)
         do i = il1, il2
            k = previous_leaf(i) - start + 1
            if (k >= 1 .and. k <= m) values(new_leaf(i)) = part(k)
         end do
         !$omp end parallel do
      end do
    end subroutine restore_leaves

    !--- the rates of element ke, n1 transitions in the file
    subroutine restore_metal_rates(file, extname, ke, n1, n2)
      type(io_file_type), intent(in) :: file
      character(len=*),   intent(in) :: extname
      integer,            intent(in) :: ke, n1, n2
      real(kind=wp), allocatable :: part(:,:)
      integer :: start, m, i, il, k, il1, il2, status
      logical :: left_out
      if (n2 /= nold) call abort_run('restart_file: the arrays of '//trim(fname)// &
         ' differ in their number of leaves ('//trim(extname)//')')
      n_restored(ke) = min(n1, elem_nstage(ke) - 1)
      allocate(part(n1, min(leaf_part_size(n1), nold)))
      left_out = .false.
      do start = 1, nold, leaf_part_size(n1)
         m = min(leaf_part_size(n1), nold-start+1)
         status = 0
         call io_read_image_part(file, [n1, nold], [1, start], [n1, m], part, status)
         call check_read(status, extname)
         call leaves_to_fill(start, m, il1, il2)
         !$omp parallel do schedule(static) private(i, il, k) reduction(.or.:left_out)
         do i = il1, il2
            k = previous_leaf(i) - start + 1
            if (k < 1 .or. k > m) cycle
            il = new_leaf(i)
            call species_set_leaf_photoionization_rates(ke, il, part(:,k))
            if (gas_nH(il) > 0.0_wp) left_out = left_out .or. any(part(elem_nstage(ke):n1,k) > 0.0_wp)
         end do
         !$omp end parallel do
      end do
      !--- without a gas solve a stage that the rates of the file fill cannot
      !--- be left out
      if (left_out .and. par%gas_niter < 1) &
         call abort_run('restart_file: '//trim(fname)//' has ionization of '// &
            trim(elem_name(ke))//' into stages that this run leaves out; with'// &
            ' par%gas_niter = 0 set par%eion_max not below that of the file')
    end subroutine restore_metal_rates

    subroutine restore_histories()
      use fixed_point_distance_mod, only : history_set, hist_dx, hist_dhe1, hist_dhe3
      if (mpar%p_rank == 0) then
         if (.not. (allocated(hx) .and. allocated(hhe1))) call abort_run( &
            'restart_file: '//trim(fname)//' carries no stopping-test history'// &
            ' (ConvHist_x_HII, ConvHist_HeI_HeII; written since 2026-10-13);'// &
            ' set par%restart_iteration_history = .false. to refill the window')
      end if
      call bcast_history(hx, hist_dx)
      call bcast_history(hhe1, hist_dhe1)
      call bcast_history(hhe3, hist_dhe3)
      if (mpar%p_rank == 0) write(*,'(a,3(i0,a))') &
         ' RESTART: stopping-test histories of ', hist_dx%n, ' / ', hist_dhe1%n, &
         ' / ', hist_dhe3%n, ' iterations (x_HII / He0-He+ / He+-He2+)'
    end subroutine restore_histories

    subroutine bcast_history(tab, h)
      use fixed_point_distance_mod, only : iteration_history, history_set
      real(kind=wp), allocatable, intent(inout) :: tab(:,:)
      type(iteration_history),    intent(inout) :: h
      integer :: n
      n = 0
      if (mpar%p_rank == 0 .and. allocated(tab)) n = size(tab, 1)
      call MPI_BCAST(n, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      if (n < 1) return
      if (.not. allocated(tab)) allocate(tab(n, 2))
      call MPI_BCAST(tab, 2*n, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
      call history_set(h, tab(:,1), tab(:,2))
    end subroutine bcast_history

  end subroutine load_previous_state

  ! A clump state belongs to the indexed population, not to containing
  ! volumes. Compare the saved diameter and centers in physical units;
  ! division by the current DIST_CM expresses the prescribed tolerance in
  ! current code length without changing that physical comparison.
  subroutine match_clumps(oxyz, osize, saved_distance_cm, match)
    use octree_mod, only : leaf_cx, leaf_cy, leaf_cz
    use cellinfo_mod, only : leaf_extent
    use gas_state_mod, only : gas_nleaf
    use utility, only : abort_run
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    real(kind=wp), intent(in) :: oxyz(:,:), osize(:), saved_distance_cm
    integer, intent(out) :: match(:)
    real(kind=wp) :: scale, tolerance, center(3), radius
    integer :: il
    if (size(osize) /= gas_nleaf .or. size(oxyz,1) /= gas_nleaf .or. &
        size(oxyz,2) /= 3) call abort_run('restart_file: clump population count differs')
    scale = saved_distance_cm/par%distance2cm
    tolerance = 1.0e-10_wp*par%rmax
    do il = 1, gas_nleaf
       center = oxyz(il,:)*scale
       radius = 0.5_wp*osize(il)*scale
       if (.not. all(ieee_is_finite(center)) .or. .not. ieee_is_finite(radius)) &
          call abort_run('restart_file: nonfinite clump population geometry')
       if (norm2(center - [leaf_cx(il), leaf_cy(il), leaf_cz(il)]) > tolerance .or. &
           abs(radius - 0.5_wp*leaf_extent(il)) > tolerance) &
          call abort_run('restart_file: clump population centers or radii differ at the saved index')
       match(il) = il
    end do
  end subroutine match_clumps

  !=========================================================================
  ! match(il) = the previous leaf whose cube contains the center of new leaf
  ! il, or 0.  Previous leaves are grouped by size; within a size class a
  ! leaf is keyed by the integer position floor((x - xmin)/s) of its cube,
  ! and a new center is looked up class by class.
  !=========================================================================
  subroutine match_leaves(oxyz, osize, match)
    use octree_mod,    only : leaf_cx, leaf_cy, leaf_cz
    use gas_state_mod, only : gas_nleaf
    use utility,       only : abort_run
    real(kind=wp), intent(in)  :: oxyz(:,:), osize(:)
    integer,       intent(out) :: match(:)
    real(kind=wp) :: sizes(MAX_SIZES), org(3), p(3)
    integer :: nsize, nold, j, c, il, ijk(3)
    integer(kind=int64) :: slot, nslot
    integer(kind=int64), allocatable :: keys(:)
    integer, allocatable :: vals(:)
    integer(kind=int64) :: key

    nold = size(osize)
    nsize = 0
    do j = 1, nold
       if (any(abs(sizes(1:nsize) - osize(j)) <= 1.0e-6_wp*osize(j))) cycle
       if (nsize == MAX_SIZES) call abort_run('restart_file: more than 32 distinct leaf sizes')
       nsize = nsize + 1;  sizes(nsize) = osize(j)
    end do
    org = [minval(oxyz(:,1) - 0.5_wp*osize), minval(oxyz(:,2) - 0.5_wp*osize), &
           minval(oxyz(:,3) - 0.5_wp*osize)]

    !--- open-addressing hash table, load factor <= 1/2
    nslot = 1_int64
    do while (nslot < 2_int64*nold)
       nslot = 2*nslot
    end do
    allocate(keys(0:nslot-1), vals(0:nslot-1));  keys = EMPTY;  vals = 0
    do j = 1, nold
       c = size_class(osize(j))
       ijk = floor((oxyz(j,:) - org)/osize(j))
       key = pack_key(c, ijk)
       slot = modulo(hash(key), nslot)
       do while (keys(slot) /= EMPTY)
          slot = modulo(slot + 1_int64, nslot)
       end do
       keys(slot) = key;  vals(slot) = j
    end do

    match = 0
    do il = 1, gas_nleaf
       p = [leaf_cx(il), leaf_cy(il), leaf_cz(il)]
       do c = 1, nsize
          if (any(p < org)) exit
          ijk = floor((p - org)/sizes(c))
          if (any(ijk >= 2**19)) cycle
          key = pack_key(c, ijk)
          slot = modulo(hash(key), nslot)
          do while (keys(slot) /= EMPTY)
             if (keys(slot) == key) then
                match(il) = vals(slot);  exit
             end if
             slot = modulo(slot + 1_int64, nslot)
          end do
          if (match(il) > 0) exit
       end do
    end do
    deallocate(keys, vals)

  contains

    integer function size_class(s)
      real(kind=wp), intent(in) :: s
      integer :: m
      size_class = 0
      do m = 1, nsize
         if (abs(sizes(m) - s) <= 1.0e-6_wp*s) size_class = m
      end do
    end function size_class

  end subroutine match_leaves

  !--- class (5 bits) and three 19-bit cell indices in one 62-bit key
  pure integer(kind=int64) function pack_key(c, ijk) result(key)
    integer, intent(in) :: c, ijk(3)
    key = ishft(int(c, int64), 57) + ishft(int(ijk(1), int64), 38) &
        + ishft(int(ijk(2), int64), 19) + int(ijk(3), int64)
  end function pack_key

  pure integer(kind=int64) function hash(key) result(h)
    integer(kind=int64), intent(in) :: key
    !--- multiplicative mixing (Knuth); the modulo by the table size follows
    h = ieor(key, ishft(key, -29))*2654435761_int64
    h = ieor(h, ishft(h, -32))
    if (h < 0_int64) h = -(h + 1_int64)
  end function hash

end module previous_state_mod
