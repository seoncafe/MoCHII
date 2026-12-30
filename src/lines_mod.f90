module lines_mod
! Line luminosities and optically thin emissivities on the written gas state.
! The selected radiative branches use populations from the complete atom:
! solved in each cell, or interpolated in a table of such solutions when the
! cells outnumber its points (metal_lines_write).
  use define
  use cellinfo_mod, only : leaf_volume, write_leaf_size, write_leaf_centers, write_medium_keywords
  use leaf_image_mod, only : leaf_part_size, write_leaf_array
  use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                            gas_xHeIII, gas_ne, gas_Te, gas_nleaf, &
                            gas_leaf_owner_first, gas_leaf_owner_stride
  use mpi
  use species_mod, only : n_elements, elem_name, elem_nstage, elem_abund, &
                          species_stage_fraction, species_write
  use nlevel_mod
  use level_population_table_mod, only : level_population_table_type, level_population_table_points, &
                                         level_population_table_build, level_populations_from_table
  use sh95_mod
  use octree_mod, only : leaf_of_row
  use hydrogenic_recombination_mod, only : lyman_line_case
  use utility, only : abort_run
  use cell_blocks_mod, only : cell_block_count, cell_block_limits
  use iofile_mod
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only : iostat_end
  implicit none
  private
  public :: lines_write, line_selection_read, line_selection_setup
  public :: highest_line_stage

  type line_request
     character(len=8) :: ion
     integer :: lower, upper
     real(kind=wp) :: wavelength
     integer :: index = 0
     integer :: row = 0
  end type line_request

  real(kind=wp), parameter :: WAVELENGTH_TOL = 0.0051_wp  ! vacuum A, enough for two decimals
  character(len=4), parameter :: RECOMB_ION(3) = ['h_1 ', 'he_2', 'he_1']
  character(len=4), parameter :: RECOMB_BLOCK(3) = ['h   ', 'heii', 'hei ']
  real(kind=wp), parameter :: BALMER_WL(3) = [6564.60_wp, 4862.65_wp, 4341.66_wp]
  character(len=8), parameter :: BALMER_LABEL(3) = ['Halpha_c', 'Hbeta_c ', 'Hgamma_c']
  type(line_request), allocatable :: requested(:)
  logical :: all_lines, file_lines

contains

  !=========================================================================
  ! The lines named by par%line_selection.  They are read before the elements
  ! (species_mod::species_setup keeps every stage that has a requested line)
  ! and found in the atoms of the run after them (line_selection_setup).
  !=========================================================================
  subroutine line_selection_read()
    all_lines = par%line_selection == 'all'
    file_lines = index(par%line_selection, 'file:') == 1
    if (all_lines) return
    if (file_lines) then
       call line_list_read(trim(par%line_selection(6:)))
    else
       call diagnostic_transitions()
    end if
  end subroutine line_selection_read

  !--- the highest stage of an element with a requested line; 0 without one,
  !--- and with line_selection = 'all', which takes the stages of the run
  integer function highest_line_stage(element) result(highest)
    character(len=*), intent(in) :: element
    integer :: k, bar, stage, ios
    highest = 0
    if (all_lines) return
    do k = 1, size(requested)
       bar = index(requested(k)%ion, '_')
       if (bar < 2) cycle
       if (requested(k)%ion(:bar-1) /= element) cycle
       read(requested(k)%ion(bar+1:),*,iostat=ios) stage
       if (ios == 0) highest = max(highest, stage)
    end do
  end function highest_line_stage

  subroutine line_selection_setup()
    type(nlevel_atom_type) :: atom
    character(len=8) :: ion
    character(len=16) :: absent
    real(kind=wp), allocatable :: wavelengths(:)
    real(kind=wp) :: energy
    integer, allocatable :: lower(:), upper(:)
    integer :: ie, stage, k, series
    logical :: ok

    if (all_lines) return

    if (file_lines) then
       if (any(requested%ion == 'h_1' .or. requested%ion == 'he_1' .or. requested%ion == 'he_2')) then
          call sh95_setup()
          do series = 1, size(RECOMB_ION)
             ion = RECOMB_ION(series)
             if (.not. any(requested%ion == ion)) cycle
             allocate(lower(sh95_nlines(series)), upper(sh95_nlines(series)), wavelengths(sh95_nlines(series)))
             do k = 1, size(lower)
                call sh95_levels(k, series, lower(k), upper(k))
                wavelengths(k) = sh95_wl(k, series)
             end do
             call resolve_transitions(ion, lower, upper, wavelengths)
             deallocate(lower, upper, wavelengths)
          end do
       end if
       if (par%h_coll_effects .and. any(requested%ion == 'hc_1')) then
          call nlevel_load(trim(par%atomic_dir)//'/nlevel_h_1.txt', atom, ok)
          if (ok) call resolve_transitions('hc_1', [2, 2, 2], [3, 4, 5], BALMER_WL)
       end if
    else
       absent = ''
       if (par%abund_He <= 0.0_wp) absent = ' he'
       do k = 1, size(requested)
          ion = requested(k)%ion
          if (any([(elem_name(ie) == ion(:index(ion, '_')-1), ie = 1, n_elements)])) cycle
          if (index(absent, ' '//ion(:index(ion, '_')-1)) == 0) &
             absent = trim(absent)//' '//ion(:index(ion, '_')-1)
          requested(k)%index = -1
       end do
       if (mpar%p_rank == 0 .and. len_trim(absent) > 0) &
          write(*,'(a)') ' LINE: diagnostic elements absent from model:'//trim(absent)
    end if

    do ie = 1, n_elements
       do stage = 1, elem_nstage(ie)
          write(ion,'(a,"_",i0)') trim(elem_name(ie)), stage
          if (.not. any(requested%ion == ion)) cycle
          call nlevel_load(metal_excitation_data_file('nlevel', trim(elem_name(ie)), stage), atom, ok)
          if (.not. ok) cycle
          allocate(lower(atom%nrad), upper(atom%nrad), wavelengths(atom%nrad))
          do k = 1, atom%nrad
             call nlevel_transition(atom, k, lower(k), upper(k), energy)
             wavelengths(k) = nlevel_line_ident(atom, k)
          end do
          call resolve_transitions(ion, lower, upper, wavelengths)
          deallocate(lower, upper, wavelengths)
       end do
    end do

    do k = 1, size(requested)
       if (requested(k)%index == 0) call line_request_error(requested(k), 'ion or transition unavailable')
    end do
  end subroutine line_selection_setup

  subroutine diagnostic_transitions()
    ! These are vacuum wavelengths of the same transitions in the two models.
    ! The O II upper-level identifiers are reversed in the MOCASSIN atom.
    requested = [line_request('n_2', 2, 4, 6549.86_wp), line_request('n_2', 3, 4, 6585.27_wp), &
                 line_request('o_1', 1, 4, 6302.05_wp), line_request('o_2', 1, 3, 3729.84_wp), &
                 line_request('o_2', 1, 2, 3727.09_wp), line_request('o_3', 2, 4, 4960.29_wp), &
                 line_request('o_3', 3, 4, 5008.24_wp), line_request('s_2', 1, 2, 6732.67_wp), &
                 line_request('s_2', 1, 3, 6718.29_wp), line_request('s_3', 2, 4, 9070.05_wp), &
                 line_request('s_3', 3, 4, 9532.25_wp)]
    if (par%metal_excitation_model == 'mocassin_v2') then
       requested(3)%wavelength = 6302.03_wp
       requested(4)%upper = 2
       requested(4)%wavelength = 3729.88_wp
       requested(5)%upper = 3
       requested(8:11)%wavelength = [6732.69_wp, 6718.31_wp, 9072.11_wp, 9535.16_wp]
    end if
  end subroutine diagnostic_transitions

  subroutine line_list_read(path)
    character(len=*), intent(in) :: path
    character(len=1024) :: line
    character(len=64) :: ion, wavelength, extra
    character(len=32) :: row_text
    integer :: unit, ios, rows, row, n, comment

    open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) call abort_run('par%line_selection: cannot open '//path)
    rows = 0
    do
       read(unit,'(a)',iostat=ios) line
       if (ios == iostat_end) exit
       if (ios /= 0) call abort_run('par%line_selection: cannot read '//path)
       rows = rows + 1
    end do
    rewind(unit)
    allocate(requested(rows))
    n = 0
    do row = 1, rows
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) call abort_run('par%line_selection: cannot reread '//path)
       comment = index(line, '#')
       if (comment > 0) line(comment:) = ''
       if (verify(line, ' '//achar(9)) == 0) cycle
       n = n + 1
       requested(n)%lower = 0
       requested(n)%upper = 0
       wavelength = ''
       ion = ''
       read(line,*,iostat=ios) ion, requested(n)%lower, requested(n)%upper, wavelength, extra
       if (ios /= iostat_end .or. len_trim(line) == len(line) .or. &
           scan(line, ',/*!''"') /= 0 .or. len_trim(ion) > len(requested(n)%ion) .or. &
           len_trim(ion) == 0 .or. requested(n)%lower < 1 .or. requested(n)%upper < 1 .or. &
           len_trim(wavelength) == 0 .or. verify(trim(wavelength), '0123456789.+-eEdD') /= 0) then
          write(row_text,'(i0)') row
          call abort_run('par%line_selection: expected ion lower upper vacuum_A in '//path//':'//trim(row_text))
       end if
       requested(n)%ion = ion
       requested(n)%row = row
       read(wavelength,*,iostat=ios) requested(n)%wavelength
       if (ios /= 0) call line_request_error(requested(n), 'invalid reference wavelength')
       if (requested(n)%wavelength <= 0.0_wp) call line_request_error(requested(n), 'nonpositive reference wavelength')
    end do
    close(unit)
    if (n == 0) call abort_run('par%line_selection: no transitions in '//path)
    requested = requested(:n)
  end subroutine line_list_read

  subroutine resolve_transitions(ion, lower, upper, wavelength)
    character(len=*), intent(in) :: ion
    integer, intent(in) :: lower(:), upper(:)
    real(kind=wp), intent(in) :: wavelength(:)
    integer :: i, k, match
    logical :: taken(size(lower))
    taken = .false.
    do i = 1, size(requested)
       if (requested(i)%ion /= ion) cycle
       match = 0
       do k = 1, size(lower)
          if (requested(i)%lower /= lower(k) .or. requested(i)%upper /= upper(k)) cycle
          if (abs(requested(i)%wavelength - wavelength(k)) > WAVELENGTH_TOL) cycle
          if (match /= 0) call line_request_error(requested(i), 'ambiguous transition')
          match = k
       end do
       if (match == 0) call line_request_error(requested(i), 'no matching levels and vacuum wavelength')
       if (taken(match)) call line_request_error(requested(i), 'duplicate transition request')
       requested(i)%index = match
       taken(match) = .true.
    end do
  end subroutine resolve_transitions

  subroutine line_request_error(line, reason)
    type(line_request), intent(in) :: line
    character(len=*), intent(in) :: reason
    character(len=PATH_LEN+32) :: location
    character(len=100) :: transition
    location = par%line_selection
    if (line%row > 0) write(location,'(a,":",i0)') trim(par%line_selection), line%row
    write(transition,'(a,2(1x,i0),1x,g0,1x,a)') trim(line%ion), line%lower, line%upper, &
         line%wavelength, 'vacuum A'
    call abort_run('par%line_selection: '//trim(location)//': '//trim(transition)//': '//reason)
  end subroutine line_request_error

  function selected_transitions(ion, n, hydrogen_helium) result(indices)
    character(len=*), intent(in) :: ion
    integer, intent(in) :: n
    logical, intent(in) :: hydrogen_helium
    integer, allocatable :: indices(:)
    integer :: j
    logical :: chosen(n)
    chosen = all_lines .or. (hydrogen_helium .and. .not. file_lines)
    if (.not. all_lines .and. (.not. hydrogen_helium .or. file_lines)) then
       do j = 1, size(requested)
          if (requested(j)%ion == ion .and. requested(j)%index > 0) chosen(requested(j)%index) = .true.
       end do
    end if
    indices = pack([(j, j = 1, n)], chosen)
  end function selected_transitions

  subroutine lines_write()
    use gas_rates_mod, only : run_stop_reason
    type(io_file_type) :: efile
    character(len=PATH_LEN) :: outname, emisname
    real(kind=wp) :: LHb
    integer :: unit, status, ierr, ie, ist

    status = 0
    LHb = 0.0_wp
    unit = 0
    if (mpar%p_rank == 0) then
       call sh95_setup()
       outname = trim(par%base_name)//'_lines.txt'
       open(newunit=unit, file=trim(outname), status='replace', iostat=status)
       if (status /= 0) call abort_run('cannot open '//trim(outname))
       if (par%emis_output) then
          emisname = trim(par%base_name)//'_emis'//trim(io_file_extension(par%file_format))
          call io_open_new(efile, emisname, status)
          call emis_write_state(efile, status)
       end if
       write(unit,'(a)') '# MoCHII line luminosities ('//trim(run_stop_reason)//')'
       write(unit,'(a)') '# H I recombination lines: Storey & Hummer (1995) '// &
            'case '//trim(lyman_line_case())//', bilinear (log T, log ne) interpolation'
       write(unit,'(a)') '# (SH95 H I/He II lines use case '// &
            trim(lyman_line_case())//'; He I Porter lines are case B)'
       write(unit,'(a)') '# metals: n-level solve leaf by leaf'
       call recombination_lines_write(efile, status, unit, LHb)
       if (par%h_coll_effects) call collisional_balmer_write(efile, status, unit, LHb)
       if (par%emis_output .and. all_lines .and. LHb <= 0.0_wp) &
          write(*,'(a)') ' LINE: zero Hbeta luminosity; no metal maps for line_selection=all.'
    end if
    call MPI_BCAST(LHb, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

    do ie = 1, n_elements
       do ist = 1, elem_nstage(ie)
          call metal_lines_write(ie, ist, efile, status, unit, LHb)
       end do
    end do

    if (mpar%p_rank /= 0) return
    close(unit)
    write(*,'(2a)') ' LINE: line luminosities written to: ', trim(outname)
    if (par%emis_output) then
       call io_close(efile, status)
       if (status /= 0) call abort_run('failed to write emissivity file: '//trim(emisname))
       write(*,'(2a)') ' LINE: leaf emissivities + state written to: ', trim(emisname)
    end if
  end subroutine lines_write

  real(kind=wp) function hbeta_ratio(luminosity, LHb) result(ratio)
    real(kind=wp), intent(in) :: luminosity, LHb
    if (LHb > 0.0_wp) then
       ratio = luminosity / LHb
    else
       ratio = ieee_value(0.0_wp, ieee_quiet_nan)
    end if
  end function hbeta_ratio

  subroutine recombination_lines_write(efile, status, unit, LHb)
    type(io_file_type), intent(inout) :: efile
    integer, intent(inout) :: status
    integer, intent(in) :: unit
    real(kind=wp), intent(inout) :: LHb
    integer :: series, n, row, il, j, k, hb, stage, ib, nblock, block_first, block_last
    integer :: first, last, nmap
    integer, allocatable :: chosen(:), evaluate(:)
    real(kind=wp), allocatable :: maps(:,:), luminosity(:), part(:), wavelengths(:)
    real(kind=wp) :: ne, nH, T, density, volume, em
    character(len=2) :: el

    do series = 1, size(RECOMB_ION)
       if (series > 1 .and. .not. all_lines .and. .not. file_lines .and. par%abund_He <= 0.0_wp) cycle
       n = sh95_nlines(series)
       chosen = selected_transitions(RECOMB_ION(series), n, .true.)
       evaluate = chosen
       hb = 0
       if (series == 1) then
          do k = 1, n
             if (sh95_label(k) == 'Hbeta') hb = k
          end do
          if (hb == 0) call abort_run('Hbeta is missing from the H I recombination table')
          if (.not. any(chosen == hb)) evaluate = [chosen, hb]
       end if
       if (size(evaluate) == 0) cycle
       allocate(luminosity(n), part(n), source=0.0_wp)
       nmap = 0
       if (par%emis_output) nmap = size(chosen)
       if (nmap > 0) then
          allocate(maps(nmap, min(leaf_part_size(nmap), gas_nleaf)))
          call io_create_image(efile, [nmap, gas_nleaf], status)
       end if
       do first = 1, gas_nleaf, leaf_part_size(nmap)
       last = min(first+leaf_part_size(nmap)-1, gas_nleaf)
       if (nmap > 0) maps = 0.0_wp
       nblock = cell_block_count(first, last, 1)
       !$omp parallel do ordered schedule(dynamic, 1) &
       !$omp private(ib, block_first, block_last, part, row, il, j, k, nH, ne, T, volume, density, em)
       do ib = 1, nblock
          call cell_block_limits(first, last, 1, ib, block_first, block_last)
          part = 0.0_wp
          do row = block_first, block_last
             il = leaf_of_row(row)
             nH = gas_nH(il)
             if (nH <= 0.0_wp) cycle
             ne = gas_ne(il)
             T = gas_Te(il)
             volume = leaf_volume(il)*par%distance2cm**3
             select case (series)
             case (1)
                density = ne*nH*gas_xHII(il)
             case (2)
                if (gas_xHeIII(il) <= 1.0e-30_wp) cycle
                density = ne*nH*par%abund_He*gas_xHeIII(il)
             case (3)
                if (gas_xHeII(il) <= 1.0e-30_wp) cycle
                density = ne*nH*par%abund_He*gas_xHeII(il)
             end select
             do j = 1, size(evaluate)
                k = evaluate(j)
                em = density*sh95_emis(k, T, ne, series)
                part(k) = part(k) + em*volume
                if (j <= nmap) maps(j, row-first+1) = em
             end do
          end do
          !--- the blocks are added in their order, whatever thread formed them
          !$omp ordered
          luminosity = luminosity + part
          !$omp end ordered
       end do
       !$omp end parallel do
       if (nmap > 0) call io_write_image_part(efile, [nmap, gas_nleaf], [1, first], &
                                              [nmap, last-first+1], maps, status)
       end do
       if (series == 1) then
          LHb = luminosity(hb)
          write(unit,'(a,es14.6,a)') '# L(Hbeta) = ', LHb, ' erg/s'
          write(unit,'(a)') '# elem stage  lambda[A]      L[erg/s]     L/L(Hbeta)'
       end if
       el = 'he'
       if (series == 1) el = 'h'
       stage = 1
       if (series == 2) stage = 2
       wavelengths = [(sh95_wl(chosen(j), series), j = 1, size(chosen))]
       do j = 1, size(chosen)
          k = chosen(j)
          write(unit,'(a4,i4,f12.2,2es15.5e3,2x,a)') trim(el), stage, wavelengths(j), &
               luminosity(k), hbeta_ratio(luminosity(k), LHb), trim(sh95_label(k, series))
       end do
       if (nmap > 0) then
          call emissivity_image_close(efile, status, trim(RECOMB_BLOCK(series)), wavelengths)
          deallocate(maps)
       end if
       deallocate(luminosity, part)
    end do
  end subroutine recombination_lines_write

  subroutine collisional_balmer_write(efile, status, unit, LHb)
    type(io_file_type), intent(inout) :: efile
    integer, intent(inout) :: status
    integer, intent(in) :: unit
    real(kind=wp), intent(in) :: LHb
    type(nlevel_atom_type), allocatable :: atom       ! on the heap, as in metal_lines_write
    real(kind=wp), allocatable :: emc(:,:), emis(:)
    real(kind=wp) :: Lc(3), Lc_block(3), gemis(3), wlk, nHI, volume
    integer, allocatable :: chosen(:), blend(:)
    integer :: row, il, k, j, ib, nblock, block_first, block_last, first, last, nmap
    logical :: ok

    chosen = selected_transitions('hc_1', size(BALMER_WL), .true.)
    if (size(chosen) == 0) return
    allocate(atom)
    call nlevel_load(trim(par%atomic_dir)//'/nlevel_h_1.txt', atom, ok)
    if (.not. ok) then
       write(*,'(a)') ' LINE: nlevel_h_1.txt unavailable; skipping collisional Balmer lines.'
       return
    end if
    allocate(emis(atom%nrad), blend(atom%nrad))
    blend = 0
    do k = 1, atom%nrad
       wlk = nlevel_line_ident(atom, k)
       if (wlk >= 6520.0_wp .and. wlk <= 6600.0_wp) blend(k) = 1
       if (wlk >= 4840.0_wp .and. wlk <= 4880.0_wp) blend(k) = 2
       if (wlk >= 4320.0_wp .and. wlk <= 4360.0_wp) blend(k) = 3
    end do
    Lc = 0.0_wp
    nmap = 0
    if (par%emis_output) then
       nmap = size(chosen)
       allocate(emc(nmap, min(leaf_part_size(nmap), gas_nleaf)))
       call io_create_image(efile, [nmap, gas_nleaf], status)
    end if
    do first = 1, gas_nleaf, leaf_part_size(nmap)
    last = min(first+leaf_part_size(nmap)-1, gas_nleaf)
    if (nmap > 0) emc = 0.0_wp
    nblock = cell_block_count(first, last, 1)
    !$omp parallel do ordered schedule(dynamic, 1) &
    !$omp private(ib, block_first, block_last, Lc_block, row, il, j, k, nHI, volume, emis, gemis)
    do ib = 1, nblock
       call cell_block_limits(first, last, 1, ib, block_first, block_last)
       Lc_block = 0.0_wp
       do row = block_first, block_last
          il = leaf_of_row(row)
          nHI = gas_nH(il)*gas_xHI(il)
          if (nHI <= 1.0e-30_wp) cycle
          volume = leaf_volume(il)*par%distance2cm**3
          ! The optically thin atomic cascade supplies the existing blend groups.
          call nlevel_emissivities(atom, gas_Te(il), gas_ne(il), emis)
          gemis = 0.0_wp
          do k = 1, atom%nrad
             j = blend(k)
             if (j > 0) gemis(j) = gemis(j) + emis(k)
          end do
          Lc_block = Lc_block + nHI*gemis*volume
          if (nmap > 0) emc(:, row-first+1) = nHI*gemis(chosen)
       end do
       !--- the blocks are added in their order, whatever thread formed them
       !$omp ordered
       Lc = Lc + Lc_block
       !$omp end ordered
    end do
    !$omp end parallel do
    if (nmap > 0) call io_write_image_part(efile, [nmap, gas_nleaf], [1, first], &
                                           [nmap, last-first+1], emc, status)
    end do
    write(unit,'(a)') '# hc: collisional H I Balmer component'// &
         ' (excitation of neutral H from the ground level; separate from H I recombination)'
    do j = 1, size(chosen)
       k = chosen(j)
       write(unit,'(a4,i4,f12.2,2es15.5e3,2x,a)') 'hc', 1, BALMER_WL(k), Lc(k), &
            hbeta_ratio(Lc(k), LHb), trim(BALMER_LABEL(k))
    end do
    if (nmap > 0) call emissivity_image_close(efile, status, 'hc', BALMER_WL(chosen))
  end subroutine collisional_balmer_write

  !=========================================================================
  ! Luminosities of the selected lines of one ion and, with par%emis_output,
  ! their emissivities in every leaf, (line, leaf).  The leaves are taken in
  ! parts, in the order of the rows of the file (leaf_of_row): a part is solved
  ! by all ranks, collected on rank 0 and written, so that no array of all
  ! leaves is kept.  Only line_selection = 'all' keeps
  ! the populations of the emitting levels and the ion density of the whole
  ! grid: the luminosities decide there which lines have a map.
  !=========================================================================
  subroutine metal_lines_write(ie, ist, efile, status, unit, LHb)
    integer, intent(in) :: ie, ist, unit
    type(io_file_type), intent(inout) :: efile
    integer, intent(inout) :: status
    real(kind=wp), intent(in) :: LHb
    ! All threads read the atom together, so it is kept on the heap.  On the stack
    ! of the first thread the time of these reads changed with the address, which
    ! differs from run to run: O I in 128^3 cells took 0.2 to 26 s with 72 threads.
    type(nlevel_atom_type), allocatable :: atom
    character(len=8) :: ion
    real(kind=wp), allocatable :: luminosity(:), part(:), wavelength(:), einstein(:), energy(:), pop(:), emis(:)
    real(kind=wp), allocatable :: used_pop(:), upper_pop(:,:), ion_density(:), packed(:,:)
    real(kind=wp), allocatable :: electron_rates(:,:), radiative_rates(:,:)
    real(kind=wp) :: nH, nHI, nion, T, ne, volume, rates_T
    integer, allocatable :: chosen(:), mapped(:), upper(:), slot(:), used_levels(:), level_slot(:)
    integer :: n, i, k, lower, row, il, rank_first, stride, owned, ierr
    integer :: first, last, first_row, nowned, part_size, ib, nblock, block_first, block_last
    logical :: ok, save_maps, keep_populations, tabulated
    type(level_population_table_type), allocatable :: population_table
    real(kind=wp) :: T_low, T_high, ne_low, ne_high
    integer :: ncell

    write(ion,'(a,"_",i0)') trim(elem_name(ie)), ist
    if (.not. all_lines) then
       if (.not. any(requested%ion == ion)) return
    end if
    allocate(atom, population_table)
    call nlevel_load(metal_excitation_data_file('nlevel', trim(elem_name(ie)), ist), atom, ok)
    if (.not. ok) return
    chosen = selected_transitions(ion, atom%nrad, .false.)
    n = size(chosen)
    if (n == 0) return

    allocate(luminosity(n), wavelength(n), einstein(n), energy(n), upper(n), pop(atom%nlev), emis(n))
    luminosity = 0.0_wp
    einstein = atom%A(chosen)
    do i = 1, n
       k = chosen(i)
       call nlevel_transition(atom, k, lower, upper(i), energy(i))
       wavelength(i) = nlevel_line_ident(atom, k)
    end do

    rank_first = gas_leaf_owner_first()
    stride = gas_leaf_owner_stride()
    save_maps = par%emis_output .and. (.not. all_lines .or. LHb > 0.0_wp)
    keep_populations = save_maps .and. all_lines
    !--- the distinct upper levels of the lines, and the one of each line
    allocate(level_slot(atom%nlev), source=0)
    do i = 1, n
       level_slot(upper(i)) = 1
    end do
    used_levels = pack([(i, i = 1, atom%nlev)], level_slot /= 0)
    do i = 1, size(used_levels)
       level_slot(used_levels(i)) = i
    end do
    slot = level_slot(upper)
    allocate(used_pop(size(used_levels)))
    if (keep_populations) then
       nowned = (gas_nleaf + stride - rank_first)/stride
       allocate(upper_pop(size(used_levels), nowned))
       allocate(ion_density(nowned), source=0.0_wp)
    end if
    allocate(electron_rates(atom%nlev,atom%nlev), radiative_rates(atom%nlev,atom%nlev))
    allocate(part(n))
    !--- Electrons alone excite this atom (no hydrogen impact): its populations
    !--- are functions of T and n_e.  When the cells outnumber the points of a
    !--- table over their range of T and n_e, the atom is solved at the points
    !--- and interpolated (level_population_table_mod), otherwise in every cell.
    tabulated = .false.
    if (atom%nhc == 0 .or. .not. par%neutral_hydrogen_excitation) then
       call gas_range(ncell, T_low, T_high, ne_low, ne_high)
       if (ncell > 0) tabulated = level_population_table_points(T_low, T_high, ne_low, ne_high) < ncell
       if (tabulated) call level_population_table_build(population_table, atom, used_levels, &
                                                        T_low, T_high, ne_low, ne_high)
    end if
    part_size = leaf_part_size(n)
    if (save_maps .and. .not. keep_populations) then
       allocate(packed(n, 1+(min(part_size, gas_nleaf)-1)/stride))
       if (mpar%p_rank == 0) call io_create_image(efile, [n, gas_nleaf], status)
    end if
    do first = 1, gas_nleaf, part_size
       last = min(first+part_size-1, gas_nleaf)
       call owned_rows(rank_first, first_row, nowned)
       if (allocated(packed)) packed = 0.0_wp
       rates_T = -1.0_wp
       nblock = cell_block_count(1, nowned, 1)
       !$omp parallel do ordered schedule(dynamic, 1) firstprivate(rates_T) &
       !$omp private(ib, block_first, block_last, part, owned, row, il, nH, T, ne, nHI, nion, &
       !$omp         volume, electron_rates, radiative_rates, pop, used_pop, emis)
       do ib = 1, nblock
          call cell_block_limits(1, nowned, 1, ib, block_first, block_last)
          part = 0.0_wp
          do owned = block_first, block_last
             row = first_row + (owned-1)*stride
             il = leaf_of_row(row)
             nH = gas_nH(il)
             if (nH <= 0.0_wp) cycle
             T = gas_Te(il)
             ne = gas_ne(il)
             nHI = 0.0_wp
             if (par%neutral_hydrogen_excitation) nHI = nH*gas_xHI(il)
             nion = elem_abund(ie)*nH*species_stage_fraction(ie, ist, il)
             if (nion <= 1.0e-30_wp) cycle
             volume = leaf_volume(il)*par%distance2cm**3
             ! The electron-collision and radiative rate matrices depend on T
             ! alone: rebuild them only when T differs from the last leaf's.  Runs
             ! of equal T are common (most neutral leaves sit exactly at te_min; a
             ! fixed-temperature model has one T), and filling the matrix is most
             ! of the cost of a solution.
             if (tabulated) then
                call level_populations_from_table(population_table, T, ne, used_pop)
             else
                if (T /= rates_T) then
                   call nlevel_cooling_prepT(atom, T, electron_rates, radiative_rates)
                   rates_T = T
                end if
                call nlevel_line_populations(atom, T, ne, pop, nHI, electron_rates, radiative_rates)
                used_pop = pop(used_levels)
             end if
             emis = used_pop(slot)*einstein*energy*nion
             part = part + emis*volume
             if (keep_populations) then
                upper_pop(:,(row-rank_first)/stride+1) = used_pop
                ion_density((row-rank_first)/stride+1) = nion
             else if (save_maps) then
                packed(:,owned) = emis
             end if
          end do
          !--- the blocks are added in their order, whatever thread formed them
          !$omp ordered
          luminosity = luminosity + part
          !$omp end ordered
       end do
       !$omp end parallel do
       if (save_maps .and. .not. keep_populations) call collect_and_write_part()
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, luminosity, n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (mpar%p_rank == 0) then
       do i = 1, n
          write(unit,'(a4,i4,f12.2,2es15.5e3)') trim(elem_name(ie)), ist, wavelength(i), &
               luminosity(i), hbeta_ratio(luminosity(i), LHb)
       end do
    end if

    if (.not. save_maps) return
    mapped = [(i, i = 1, n)]
    if (keep_populations) then
       mapped = pack(mapped, luminosity >= par%emis_line_floor*LHb .and. luminosity > 0.0_wp)
       n = size(mapped)
       if (n == 0) return
       part_size = leaf_part_size(n)
       allocate(packed(n, 1+(min(part_size, gas_nleaf)-1)/stride))
       if (mpar%p_rank == 0) call io_create_image(efile, [n, gas_nleaf], status)
       do first = 1, gas_nleaf, part_size
          last = min(first+part_size-1, gas_nleaf)
          call owned_rows(rank_first, first_row, nowned)
          packed = 0.0_wp
          !$omp parallel do schedule(static) private(i, owned)
          do i = 1, nowned
             owned = (first_row-rank_first)/stride + i
             if (ion_density(owned) <= 0.0_wp) cycle
             packed(:,i) = upper_pop(slot(mapped),owned)*einstein(mapped)*energy(mapped)*ion_density(owned)
          end do
          !$omp end parallel do
          call collect_and_write_part()
       end do
    end if
    if (mpar%p_rank == 0) call emissivity_image_close(efile, status, trim(ion), wavelength(mapped))

  contains

    !--- number of leaves with gas and electrons, and the range of their T and
    !--- n_e (every process holds the whole grid)
    subroutine gas_range(number, T_min, T_max, ne_min, ne_max)
      integer, intent(out) :: number
      real(kind=wp), intent(out) :: T_min, T_max, ne_min, ne_max
      integer :: leaf
      number = 0
      T_min = huge(1.0_wp);  T_max = 0.0_wp;  ne_min = huge(1.0_wp);  ne_max = 0.0_wp
      !$omp parallel do schedule(static) reduction(+:number) reduction(min:T_min, ne_min) &
      !$omp reduction(max:T_max, ne_max)
      do leaf = 1, gas_nleaf
         if (gas_nH(leaf) <= 0.0_wp .or. gas_ne(leaf) <= 0.0_wp) cycle
         number = number + 1
         T_min = min(T_min, gas_Te(leaf));   T_max = max(T_max, gas_Te(leaf))
         ne_min = min(ne_min, gas_ne(leaf)); ne_max = max(ne_max, gas_ne(leaf))
      end do
      !$omp end parallel do
    end subroutine gas_range

    !--- the rows of the part first..last that the rank whose first row is
    !--- owner solves: its first one there, and their number
    subroutine owned_rows(owner, row, number)
      integer, intent(in)  :: owner
      integer, intent(out) :: row, number
      row = first + modulo(owner - first, stride)
      number = (last - row + stride)/stride
    end subroutine owned_rows

    !--- packed(line, owned row) of every rank, put in the order of the rows
    !--- on rank 0 and written
    subroutine collect_and_write_part()
      real(kind=wp), allocatable :: maps(:,:), received(:,:)
      real(kind=wp) :: ignored(1)
      integer :: counts(stride), offsets(stride), rank, row, number, j
      if (mpar%p_rank /= 0) then
         call MPI_GATHERV(packed, n*nowned, MPI_DOUBLE_PRECISION, ignored, counts, offsets, &
                          MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
         return
      end if
      if (stride == 1) then
         call io_write_image_part(efile, [n, gas_nleaf], [1, first], [n, last-first+1], packed, status)
         return
      end if
      do rank = 1, stride
         call owned_rows(rank, row, number)
         counts(rank) = n*number
         offsets(rank) = 0
         if (rank > 1) offsets(rank) = offsets(rank-1) + counts(rank-1)
      end do
      allocate(maps(n, last-first+1), received(n, last-first+1))
      call MPI_GATHERV(packed, n*nowned, MPI_DOUBLE_PRECISION, received, counts, offsets, &
                       MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
      do rank = 1, stride
         call owned_rows(rank, row, number)
         do j = 1, number
            maps(:,row-first+1+(j-1)*stride) = received(:,offsets(rank)/n+j)
         end do
      end do
      call io_write_image_part(efile, [n, gas_nleaf], [1, first], [n, last-first+1], maps, status)
    end subroutine collect_and_write_part

  end subroutine metal_lines_write

  !--- name and wavelengths of an emissivity image whose values are written
  subroutine emissivity_image_close(efile, status, ion, wavelengths)
    type(io_file_type), intent(inout) :: efile
    integer, intent(inout) :: status
    character(len=*), intent(in) :: ion
    real(kind=wp), intent(in) :: wavelengths(:)
    call io_put_keyword(efile,'EXTNAME','emis_'//ion, 'emissivities [erg/s/cm^3]; sum(emis*V)=L',status)
    call io_append_image(efile, wavelengths, status, bitpix=-64)
    call io_put_keyword(efile,'EXTNAME','wl_'//ion, 'vacuum wavelengths [A]',status)
  end subroutine emissivity_image_close

  subroutine emis_write_state(efile, status)
    use iofile_mod
    implicit none
    type(io_file_type), intent(inout) :: efile
    integer, intent(inout) :: status

    if (status /= 0) return
    call write_leaf_centers(efile, status)
    call write_medium_keywords(efile, status)
    call write_leaf_size(efile, status)
    call write_leaf_array(efile, gas_nH(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','n_H','H density [cm^-3]',status)
    call write_leaf_array(efile, gas_ne(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','n_e','electron density [cm^-3]',status)
    call write_leaf_array(efile, gas_Te(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','T_e','electron temperature [K]',status)
    call write_leaf_array(efile, gas_xHI(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','x_HI','n_HI/n_H',status)
    call write_leaf_array(efile, gas_xHII(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','x_HII','n_HII/n_H',status)
    call write_leaf_array(efile, gas_xHeI(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','x_HeI','n_HeI/n_He',status)
    call write_leaf_array(efile, gas_xHeII(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','x_HeII','n_HeII/n_He',status)
    call write_leaf_array(efile, gas_xHeIII(1:gas_nleaf), status)
    call io_put_keyword(efile,'EXTNAME','x_HeIII','n_HeIII/n_He',status)

    !--- metal stage fractions (same blocks as the rates file).
    if (par%use_metals) call species_write(efile, status, include_rates=.false.)
  end subroutine emis_write_state

end module lines_mod
