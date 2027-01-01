module sedust_mod
!---------------------------------------------------------------------------
! MoCHII: stochastic dust emission via the SEDust dust_lib layer, built from
! source under SEDust/sed (build_lib.sh); a self-contained copy of the
! MoCafe v2.00 SEDust tree.  Adapted from MoCafe_v2.00/src/dustemis_mod.f90.
!
! Per leaf, the local mean intensity built from the transported band tally
! is handed to SEDust (equilibrium + stochastically heated grains + PAHs;
! astrodust / DL07 / Zubko models) for the emission SPECTRAL SHAPE; the
! absolute luminosity is the locally absorbed power Heat_dust*V
! (radiative equilibrium — exact by construction, sidestepping the
! SEDust normalization convention, as in MoCafe).  The grid-integrated
! SED is accumulated directly from those leaf emissions; the infrared the
! grains reabsorb enters through Heat_dust when par%dust_emis_transport
! carries it (dust_emis_transport_mod), and is otherwise neglected, which
! holds while the nebula is optically thin to its own infrared.
!
! Field mapping: the band covers lambda = 1.24/E_max ... 1.24/E_min um.
! J_nu is constant within each band bin, which is what the tally gives, and a
! SEDust wavelength takes the mean of J_lambda over the interval it stands for
! in SEDust's trapezoid sum in ln lambda (band_shares_of_sed_grid).  The energy
! of each bin is conserved, whatever its width, and no photon crosses the edge
! of a bin by more than half a step of the SEDust grid.
! The shared grain model (grain_model_mod) is always built with its extreme
! ultraviolet part (include_euv), so the whole band falls on the model grid
! and the grains absorb it with their own cross sections.
!
! par%sed_data_dir names the one SEDust data directory the model is built
! from -- its optics product, the size distribution, the dielectric functions
! and the ZDA config all resolve inside it (grain_model_mod).
!
! Each leaf's spectrum is solved once and reused.  The spectrum shape is a
! function of the leaf's ionizing-band tally jt_ion_sum, its volume, the grain
! model and (laursen09 laws) its PAH share; it does not depend on
! Heat_dust, which only scales it afterwards.  After the final ionizing pass
! and the final gas solve none of these changes, so the infrared transport
! passes (dust_emis_transport_mod, at most max(par%dust_niter, 1)) and the
! SED written here ask for the same spectrum of the same leaf up to
! max(dust_niter, 1) + 1 times (three with the default dust_niter = 2).  Between
! sedust_spectrum_reuse_open and sedust_spectrum_reuse_close (main.f90) a
! rank keeps the full, uncut pdf and esum of every leaf it owns and has
! solved, in double precision, and returns them on the next request; the
! returned values are those a new solve would give, bit for bit: the SEDust
! solve carries nothing from one call to the next (the calc_P workspace of
! p_sub.f90 is zeroed on entry), and runs with and without reuse were
! checked to write identical outputs (2026-10-21, the tests/d_dusty smoke
! inputs on a 4096-leaf grid).  Outside that window every request is solved.
!---------------------------------------------------------------------------
  use define
  use dust_lib,        only : dust_model_t, dust_emission, dust_nlam, dust_lambda, &
                              emission_bin_power_cutoff
  use sed_astrodust_mod, only : stoch_method, sed_verbose
  !--- the grain population model is shared with gas_opacity_mod / dust_temp_mod
  !--- (grain_model_mod): the absorbed power and the reemitted spectrum then
  !--- refer to the SAME grains.  gas_opacity_setup builds it first when the
  !--- ionizing band carries dust, so build_grain_model here is a no-op reuse.
  use grain_model_mod, only : dmodel, build_grain_model
  use physics_amr_mod, only : dust_law_is_laursen
  implicit none
  private

  public :: sedust_setup, sedust_compute_write
  public :: sedust_leaf_spectrum, sedust_lambda_grid
  public :: sedust_spectrum_reuse_open, sedust_spectrum_reuse_close
  public :: sedust_spectrum_solve_report

  integer                    :: nl_sed = 0
  real(kind=wp), allocatable :: lam_sed(:)
  !--- index of the model's 'PAH' output channel (0 = a model without PAHs),
  !--- which a leaf weights by its own PAH share.
  integer                    :: ipah_chan = 0
  !--- overlaps of the band bins with the intervals of the SEDust wavelengths
  !--- (band_shares_of_sed_grid): wavelength, bin, and the share of the bin's
  !--- energy, divided by the width of the interval [1/m, cgs -> SI included]
  integer,       allocatable :: share_wave(:), share_bin(:)
  real(kind=wp), allocatable :: share_weight(:)

  !--- Stored leaf spectra (see the module header).  Leaves are divided
  !--- cyclically by world rank, il = p_rank+1, p_rank+1+nproc, ..., in both
  !--- the infrared transport passes and the SED write, so a rank stores only
  !--- its own leaves, leaf il in column (il-1)/nproc + 1.  Columns are
  !--- allocated for all of them at the first store and filled as leaves are
  !--- solved; stored_leaf marks the filled ones.
  logical                    :: spectrum_reuse_on = .false.
  integer                    :: nleaf_reuse = 0
  real(kind=wp), allocatable :: stored_pdf(:,:), stored_esum(:)
  logical,       allocatable :: stored_leaf(:)
  !--- spectra solved and spectra returned from storage since the last
  !--- sedust_spectrum_solve_report, on this rank.
  integer                    :: nsolved_leaf = 0, nreused_leaf = 0

contains

  !=========================================================================
  subroutine sedust_setup()
    implicit none

    !--- idempotent: the emission transport builds the model before the
    !--- output pass asks for it again.
    if (nl_sed > 0) return

    !--- build (or reuse) the shared SEDust grain model.
    call build_grain_model()

    nl_sed  = dust_nlam(dmodel)
    lam_sed = dust_lambda(dmodel)

    call band_shares_of_sed_grid()

    !--- the model's 'PAH' output channel (SEDust pah_channel).
    ipah_chan = dmodel%pah_channel

    !--- In the emission sum of a stochastically heated grain, leave out the
    !--- temperature bins whose P(T) kappa_B(T) is below 1e-8 of the grain's
    !--- largest bin power (SEDust emission_bin_power_cutoff; P(T) itself is
    !--- solved in full, and grains at equilibrium are not affected).  The
    !--- sum is 73-85% of a leaf's solve time; measured on astrodust with
    !--- NT = 200 and diluted 40 kK fields over 4.78-100 eV (2026-12-18,
    !--- scratch_v1.20_claude/sedust_profile), the leaf spectrum is 1.4-1.9
    !--- times faster and changes by at most 9e-9 (band values, each
    !--- spectrum normalized to its power) and 8e-10 (whole spectrum above
    !--- 1 um).  Valid for the heuristic solver, the one MoCHII uses (SEDust
    !--- stops with any other).
    emission_bin_power_cutoff = 1.0e-8_wp

    !--- dust_emission sets these two from the model when they differ; set
    !--- here, outside parallel regions, they are only read by the threads that
    !--- solve different leaves at once (dmodel is the last model built).
    stoch_method = dmodel%stoch_method
    sed_verbose  = dmodel%verbose

    if (mpar%p_rank == 0) then
       write(*,'(a)')    ' SEDU: SEDust dust-emission model ready'
       write(*,'(2a)')   ' SEDU: model  = ', trim(dmodel%name)
       write(*,'(a,i6,a,2es11.3)') ' SEDU: grid   = ', nl_sed, &
          ' points, lambda range [um] = ', lam_sed(1), lam_sed(nl_sed)
       write(*,'(a,es9.2,a)') ' SEDU: emission bins below ', emission_bin_power_cutoff, &
          ' of a grain''s largest P(T) kappa_B are left out of its emission sum'
       if (ipah_chan > 0 .and. dust_law_is_laursen) write(*,'(a,i2,a)') &
          ' SEDU: leaf PAH weighting on channel', ipah_chan, ' (''PAH'')'
    end if
  end subroutine sedust_setup

  !=========================================================================
  ! The SEDust model's wavelength grid [um].
  !=========================================================================
  function sedust_lambda_grid() result(lam)
    implicit none
    real(kind=wp), allocatable :: lam(:)
    lam = lam_sed
  end function sedust_lambda_grid

  !=========================================================================
  ! Emission spectrum of ONE leaf: the local mean intensity built from the
  ! transported band tally is handed to SEDust, which returns lambda
  ! I_lambda; pdf(k) = lamI(k)/lam_sed(k) is then proportional to L_lambda
  ! and esum = Int pdf dlambda is its trapezoid integral, so the leaf's
  ! absolutely normalized emission is L_lambda(k) = Labs*pdf(k)/esum with
  ! Labs = Heat_dust*V.  esum <= 0 means this leaf emits nothing.
  !
  ! Single source of the SEDust leaf spectrum: the grid-integrated SED output
  ! and the emitted-photon launch both come through here.  While the reuse
  ! window is open a leaf this rank owns is solved on its first request and
  ! returned from storage on the later ones; pdf(1:nl_sed) and esum are the
  ! full spectrum either way (a caller that cuts it cuts its own copy).
  ! Several threads may call this at once, each for a different leaf.
  !=========================================================================
  subroutine sedust_leaf_spectrum(il, pdf, esum)
    use octree_mod, only : amr_grid
    use utility,    only : abort_run
    implicit none
    integer,       intent(in)  :: il
    real(kind=wp), intent(out) :: pdf(:), esum
    integer :: icol

    icol = 0
    if (spectrum_reuse_on) then
       !--- the leaf set the stored spectra belong to must still be the grid.
       if (amr_grid%nleaf /= nleaf_reuse) call abort_run( &
          'sedust_leaf_spectrum: the grid changed while leaf spectra are stored')
       if (mod(il-1, mpar%nproc) == mpar%p_rank) icol = (il-1)/mpar%nproc + 1
    end if
    if (icol > 0) then
       !$omp critical (stored_spectra_allocate)
       if (.not. allocated(stored_leaf)) then
          allocate(stored_pdf(nl_sed, (nleaf_reuse - 1)/mpar%nproc + 1))
          allocate(stored_esum(size(stored_pdf, 2)), stored_leaf(size(stored_pdf, 2)))
          stored_leaf = .false.
       end if
       !$omp end critical (stored_spectra_allocate)
       if (stored_leaf(icol)) then
          pdf(1:nl_sed) = stored_pdf(:, icol)
          if (size(pdf) > nl_sed) pdf(nl_sed+1:) = 0.0_wp
          esum = stored_esum(icol)
          !$omp atomic update
          nreused_leaf = nreused_leaf + 1
          return
       end if
    end if
    call solve_leaf_spectrum(il, pdf, esum)
    !$omp atomic update
    nsolved_leaf = nsolved_leaf + 1
    if (icol > 0) then
       stored_pdf(:, icol) = pdf(1:nl_sed)
       stored_esum(icol)   = esum
       stored_leaf(icol)   = .true.
    end if
  end subroutine sedust_leaf_spectrum

  !=========================================================================
  ! Open the window in which leaf spectra are stored and reused.  Call it
  ! only once every input of the spectrum is final: after the last
  ! ionizing-band transport (the final or imaging pass of main.f90, or the
  ! single pass of gas_niter < 1: the last writer of jt_ion_sum; the infrared
  ! passes score into their own band estimator and never touch it,
  ! ion_score_mod::score_ion_path) and after the final gas solve (the last
  ! writer of gas_xHI/gas_xHII).  AMR
  ! re-refinement (amr_refine_front) runs only inside the gas iteration and
  ! a restart (previous_state_mod) only before it, so neither can fall in
  ! the window; a change of the leaf count inside it stops the run.
  !=========================================================================
  subroutine sedust_spectrum_reuse_open()
    use octree_mod, only : amr_grid
    implicit none
    call sedust_spectrum_reuse_close()
    spectrum_reuse_on = .true.
    nleaf_reuse       = amr_grid%nleaf
    nsolved_leaf      = 0
    nreused_leaf      = 0
  end subroutine sedust_spectrum_reuse_open

  !=========================================================================
  ! Close the window and release the stored spectra; later requests solve.
  !=========================================================================
  subroutine sedust_spectrum_reuse_close()
    implicit none
    spectrum_reuse_on = .false.
    nleaf_reuse       = 0
    if (allocated(stored_pdf))  deallocate(stored_pdf)
    if (allocated(stored_esum)) deallocate(stored_esum)
    if (allocated(stored_leaf)) deallocate(stored_leaf)
  end subroutine sedust_spectrum_reuse_close

  !=========================================================================
  ! One line on rank 0: leaf spectra solved and returned from storage, over
  ! all ranks, since the previous report; the counts then restart.  Called
  ! by every rank after a leaf loop (it reduces).
  !=========================================================================
  subroutine sedust_spectrum_solve_report(label)
    use mpi
    implicit none
    character(len=*), intent(in) :: label
    integer :: counts(2), total(2), ierr

    counts = [nsolved_leaf, nreused_leaf]
    total  = 0
    call MPI_REDUCE(counts, total, 2, MPI_INTEGER, MPI_SUM, 0, &
                    MPI_COMM_WORLD, ierr)
    if (mpar%p_rank == 0) write(*,'(3a,i0,a,i0,a)') ' SEDU: ', trim(label), &
       ': leaf spectra solved ', total(1), ', reused ', total(2), ' (all ranks)'
    nsolved_leaf = 0
    nreused_leaf = 0
  end subroutine sedust_spectrum_solve_report

  !=========================================================================
  ! The SEDust solve of one leaf's spectrum (see sedust_leaf_spectrum).
  !=========================================================================
  subroutine solve_leaf_spectrum(il, pdf, esum)
    use cellinfo_mod,    only : leaf_volume
    use jtally_mod,      only : jt_ion_sum
    use physics_amr_mod, only : dust_leaf_grain_mix
    implicit none
    integer,       intent(in)  :: il
    real(kind=wp), intent(out) :: pdf(:), esum
    !--- the field on the SEDust grid, the emitted lambda I_lambda and its
    !--- split into channels
    real(kind=wp) :: Jsed(nl_sed), lamI(nl_sed)
    real(kind=wp) :: lamI_ch(nl_sed, dmodel%n_channel)
    real(kind=wp) :: s_np, s_pah
    integer :: j, k

    pdf  = 0.0_wp
    esum = 0.0_wp
    !--- J_lambda [SI, W/m^2/sr/m] of this leaf on the SEDust grid
    Jsed = 0.0_wp
    do j = 1, size(share_wave)
       Jsed(share_wave(j)) = Jsed(share_wave(j)) &
                             + share_weight(j)*jt_ion_sum(share_bin(j), il)
    end do
    Jsed = Jsed/(fourpi*leaf_volume(il)*par%distance2cm**2)
    !--- SEDust emission shape, normalized to the absorbed power.  Under the
    !--- laursen09 laws the leaf's non-PAH and PAH grains enter in its own
    !--- proportion (physics_amr_mod::dust_leaf_grain_mix):
    !---   lamI = s_np lamI_np + s_pah lamI_PAH
    !---        = s_np lamI + (s_pah - s_np) lamI_PAH,
    !--- the overall scale dropping out with the normalization below; the
    !--- other laws keep the model's mixture.
    if (ipah_chan > 0 .and. dust_law_is_laursen) then
       call dust_emission(dmodel, Jsed, lamI, lamI_ch)
       call dust_leaf_grain_mix(il, s_np, s_pah)
       lamI = s_np*lamI + (s_pah - s_np)*lamI_ch(:, ipah_chan)
    else
       call dust_emission(dmodel, Jsed, lamI)
    end if
    do k = 1, nl_sed
       pdf(k) = max(lamI(k), 0.0_wp)/lam_sed(k)
    end do
    esum = 0.0_wp
    do k = 1, nl_sed-1
       esum = esum + 0.5_wp*(pdf(k) + pdf(k+1))*(lam_sed(k+1) - lam_sed(k))
    end do
  end subroutine solve_leaf_spectrum

  !=========================================================================
  ! Grid-integrated stochastic dust SED.  heat_dust [erg/s/cm^3] sets each
  ! leaf's absolute emission; SEDust sets the shape from the local field.
  !=========================================================================
  subroutine sedust_compute_write(heat_dust)
    use mpi
    use rank_sum_mod, only : sum_to_root
    use octree_mod, only : amr_grid
    use cellinfo_mod, only : leaf_volume
    use utility,         only : is_finite
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    implicit none
    real(kind=wp), intent(in) :: heat_dust(:)
    !--- a leaf's solve takes up to ~0.6 s and its spectrum has thousands of
    !--- wavelengths: blocks from one leaf up, and at most this many
    integer, parameter :: SMALLEST_BLOCK = 1, MOST_BLOCKS = 4096
    real(kind=wp), allocatable :: Ltot(:), pdf(:)
    real(kind=wp) :: band_wl(8), vol, Labs, esum
    real(kind=wp), allocatable :: em_band(:,:), Ltot_block(:,:)
    character(len=PATH_LEN) :: outname
    integer :: il, k, unit, ierr, ndone, nmine, nband, ib, nstep, ncount, nshown
    integer :: iblock, nblock, block_first, block_last
    integer(kind=int64) :: t_start, t_now, t_rate

    allocate(Ltot(nl_sed), pdf(nl_sed))
    Ltot = 0.0_wp
    !--- dust-band leaf emissivities (par%dust_emis_bands, um).
    nband = count(is_finite(par%dust_emis_bands))
    if (nband > 0) then
       band_wl(1:nband) = pack(par%dust_emis_bands, &
                               is_finite(par%dust_emis_bands))
       allocate(em_band(nband, amr_grid%nleaf))
       em_band = 0.0_wp
    end if

    nmine = (amr_grid%nleaf - mpar%p_rank + mpar%nproc - 1)/mpar%nproc
    nstep = max(nmine/10, 1)
    ndone = 0;  nshown = 0
    if (mpar%p_rank == 0) write(*,'(a,i0,a)') &
       ' SEDU: solving stochastic emission for ~', nmine, ' leaves each rank'
    call system_clock(t_start, t_rate)

    !--- rank 0 reports its own share of the leaf loop every 10%.
    nblock = cell_block_count(mpar%p_rank+1, amr_grid%nleaf, mpar%nproc, &
                              SMALLEST_BLOCK, MOST_BLOCKS)
    allocate(Ltot_block(nl_sed, nblock))
    !$omp parallel do schedule(dynamic, 1) &
    !$omp private(iblock, block_first, block_last, il, k, ib, vol, Labs, pdf, esum, &
    !$omp         ncount, t_now)
    do iblock = 1, nblock
       call cell_block_limits(mpar%p_rank+1, amr_grid%nleaf, mpar%nproc, iblock, &
                              block_first, block_last, SMALLEST_BLOCK, MOST_BLOCKS)
       Ltot_block(:, iblock) = 0.0_wp
       do il = block_first, block_last, mpar%nproc
          esum = 0.0_wp
          if (heat_dust(il) > 0.0_wp) call sedust_leaf_spectrum(il, pdf, esum)
          if (esum > 0.0_wp) then
             vol = leaf_volume(il)*par%distance2cm**3
             Labs = heat_dust(il)*vol
             do k = 1, nl_sed
                Ltot_block(k, iblock) = Ltot_block(k, iblock) + Labs*pdf(k)/esum   ! L_lambda [erg/s/um]
             end do
             !--- band emissivities of this leaf [erg/s/cm^3/um].
             do ib = 1, nband
                em_band(ib, il) = Labs*pdf_interp(pdf, band_wl(ib))/esum/vol
             end do
          end if
          if (mpar%p_rank == 0) then
             !$omp atomic capture
             ndone = ndone + 1
             ncount = ndone
             !$omp end atomic
             if (mod(ncount, nstep) == 0 .or. ncount == nmine) then
                call system_clock(t_now)
                !$omp critical (sedust_progress)
                !--- a thread that comes here late does not print its older count
                if (ncount > nshown) then
                   nshown = ncount
                   write(*,'(a,i0,a,i0,a,i3,a,f10.1,a)') ' SEDU: rank0 leaves ', ncount, &
                      '/', nmine, ' (', (100_int64*ncount)/nmine, '%), ', &
                      real(t_now - t_start, wp)/real(t_rate, wp), ' s'
                end if
                !$omp end critical (sedust_progress)
             end if
          end if
       end do
    end do
    !$omp end parallel do
    do iblock = 1, nblock
       Ltot = Ltot + Ltot_block(:, iblock)
    end do
    deallocate(Ltot_block)
    call sedust_spectrum_solve_report('SED write')

    call MPI_ALLREDUCE(MPI_IN_PLACE, Ltot, nl_sed, MPI_DOUBLE_PRECISION, &
                       MPI_SUM, MPI_COMM_WORLD, ierr)
    if (nband > 0) then
       call sum_to_root(em_band)
       call dustemis_write(em_band, band_wl, nband)
       deallocate(em_band)
    end if

    if (mpar%p_rank == 0) then
       esum = 0.0_wp
       do k = 1, nl_sed-1
          esum = esum + 0.5_wp*(Ltot(k) + Ltot(k+1))*(lam_sed(k+1) - lam_sed(k))
       end do
       outname = trim(par%base_name)//'_dustsed.txt'
       open(newunit=unit, file=trim(outname), status='replace')
       write(unit,'(a)') '# MoCHII stochastic dust emission (SEDust '// &
          'shape x locally absorbed power; optically thin in the IR)'
       write(unit,'(2a)') '# model: ', trim(dmodel%name)
       write(unit,'(a,es14.6,a)') '# integral L_lambda dlambda = ', esum, &
          ' erg/s (equals sum Heat_dust V by construction)'
       write(unit,'(a)') '# lambda[um]   L_lambda[erg/s/um]'
       !--- e3 on the luminosity: this spectrum runs over the model's whole
       !--- wavelength axis, which reaches 1.0e-4 um (12.4 keV), and L_lambda
       !--- underflows to ~1e-250 there.  Without an explicit exponent width
       !--- Fortran omits the 'E' once the exponent needs three digits
       !--- ('8.490906-249'), which is standard-conforming output that no
       !--- ordinary reader parses -- tests/d_dusty/check_sedust.py among them.
       do k = 1, nl_sed
          write(unit,'(es13.5,es16.6e3)') lam_sed(k), Ltot(k)
       end do
       close(unit)
       write(*,'(2a)') ' SEDU: dust SED written to: ', trim(outname)
       write(*,'(a,es12.4,a)') ' SEDU: total dust luminosity = ', esum, ' erg/s'
    end if
    deallocate(Ltot, pdf)

  contains

    !--- linear interpolation of a leaf's emission pdf at
    !--- wavelength w [um] (0 outside the SEDust grid).
    real(kind=wp) function pdf_interp(pdf, w) result(p)
      real(kind=wp), intent(in) :: pdf(:), w
      real(kind=wp) :: f
      integer :: j
      p = 0.0_wp
      if (w <= lam_sed(1) .or. w >= lam_sed(nl_sed)) return
      do j = 1, nl_sed-1
         if (w < lam_sed(j+1)) exit
      end do
      f = (w - lam_sed(j))/(lam_sed(j+1) - lam_sed(j))
      p = pdf(j)*(1.0_wp - f) + pdf(j+1)*f
    end function pdf_interp
  end subroutine sedust_compute_write

  !=========================================================================
  ! Dust-band leaf emissivities -> '<base>_dustemis' (HDF5/FITS): the
  ! same block layout the Python EmisData reader consumes (emis_dust +
  ! wl_dust + LeafXYZ + LeafSize).  The IR is optically thin, so a
  ! flux-conserving column map of these blocks IS the dust-band image.
  !=========================================================================
  subroutine dustemis_write(em_band, band_wl, nband)
    use cellinfo_mod, only : write_leaf_size, write_leaf_centers, write_medium_keywords
    use leaf_image_mod, only : write_leaf_array
    use iofile_mod
    use utility,    only : abort_run
    implicit none
    real(kind=wp), intent(in) :: em_band(:,:), band_wl(:)
    integer,       intent(in) :: nband
    type(io_file_type) :: file
    character(len=PATH_LEN) :: outname
    real(kind=wp) :: wl_A(nband)
    integer :: status

    if (mpar%p_rank /= 0) return
    status = 0
    outname = trim(par%base_name)//'_dustemis'// &
              trim(io_file_extension(par%file_format))
    call io_open_new(file, trim(outname), status)

    call write_leaf_centers(file, status)
    call write_medium_keywords(file, status)
    call write_leaf_size(file, status)
    call write_leaf_array(file, em_band(1:nband,:), status)
    call io_put_keyword(file,'EXTNAME','emis_dust', &
         'dust band emissivity [erg/s/cm^3/um]',status)
    wl_A = band_wl(1:nband)*1.0e4_wp
    call io_append_image(file, wl_A, status, bitpix=-64)
    call io_put_keyword(file,'EXTNAME','wl_dust', &
         'band wavelengths [A]',status)
    call io_close(file, status)
    if (status /= 0) call abort_run('failed to write dust-emissivity file: '//trim(outname))
    write(*,'(2a)') ' SEDU: dust band emissivities written to: ', trim(outname)
  end subroutine dustemis_write

  !=========================================================================
  ! Shares of the band bins in the SEDust wavelengths.
  !
  ! SEDust sums a field over its wavelengths lambda_k by the trapezoid rule in
  ! ln lambda, so lambda_k stands for the interval between the geometric means
  ! with its two neighbors, of width
  !    w_k = lambda_k ln(lambda_(k+1)/lambda_(k-1))/2.
  ! J_nu is constant within band bin b, so the part of the bin's energy in that
  ! interval is the part of its frequency range there, f_kb, and
  !    J_lambda(lambda_k) = sum_b f_kb (J_nu dnu)_b / w_k.
  ! The sum of J_lambda(lambda_k) w_k is then the energy of the band.  The
  ! first and last intervals are open: what the band has beyond the SEDust grid
  ! goes to its end points.
  !=========================================================================
  subroutine band_shares_of_sed_grid()
    use ion_band_mod, only : ion_eedge, nnu_band
    implicit none
    real(kind=wp) :: e_low, e_high, width, overlap
    integer :: b, k, pass, n

    do pass = 1, 2                             ! count the overlaps, then store them
       n = 0
       do k = 1, nl_sed
          !--- photon energies [eV] at the two ends of the interval of lambda_k
          e_low  = 0.0_wp
          e_high = huge(1.0_wp)
          if (k < nl_sed) e_low  = hc_eVum/sqrt(lam_sed(k)*lam_sed(k+1))
          if (k > 1)      e_high = hc_eVum/sqrt(lam_sed(k)*lam_sed(k-1))
          width = 0.5_wp*lam_sed(k)*log(lam_sed(min(k+1, nl_sed))/lam_sed(max(k-1, 1)))
          do b = 1, nnu_band
             overlap = min(e_high, ion_eedge(b+1)) - max(e_low, ion_eedge(b))
             if (overlap <= 0.0_wp) cycle
             n = n + 1
             if (pass == 1) cycle
             share_wave(n) = k
             share_bin(n)  = b
             !--- 1e-3: erg/s/cm^2 -> W/m^2;  1e-6: um -> m
             share_weight(n) = overlap/(ion_eedge(b+1) - ion_eedge(b)) &
                               *1.0e-3_wp/(width*1.0e-6_wp)
          end do
       end do
       if (pass == 1) allocate(share_wave(n), share_bin(n), share_weight(n))
    end do
  end subroutine band_shares_of_sed_grid

end module sedust_mod
