program main
!---------------------------------------------------------------------------
! MoCHII — MOnte Carlo for H II regions (driver).
!
! Each source packet is transported by the analytic edge walk (the packet's
! zero-variance direct contribution to J_nu in every leaf it crosses); when
! there is no ionizing-band scattering that walk is the complete tally.
! The rate integrals Gamma/H then follow from the J tally, feeding the
! ionization equilibrium and thermal balance.
!---------------------------------------------------------------------------
  use define
  use setup_mod
  use grid_mod_amr
  use octree_mod,      only : amr_grid
  use ion_band_mod,    only : ion_setup, ion_Ltot, ion_eedge, ion_lum
  use gas_opacity_mod, only : gas_opacity_setup, gas_opacity_fill, &
                              dust_reference_extinction
  use jtally_mod,      only : jtally_ion_setup, jtally_ion_release, &
                              slab_tally_setup, slab_tally_reduce, &
                              slab_write_Imu, slab_tally_on
  use ion_score_mod,   only : ion_score_setup
  use raytrace_amr_mod,only : slab_walk_report
  use ionizing_field_mod, only : ionizing_field_setup, ionizing_field_and_rates
  use gas_rates_mod,   only : gas_rates_write, &
                              run_converged, run_iters, run_final_dx, &
                              run_final_dte, run_state_solved_in_field, run_stop_reason
  use ion_balance_mod, only : gas_equilibrium_update, &
                              hydrogen_balance_residual_grid
  use thermal_mod,     only : gas_thermal_update
  use fixed_point_distance_mod, only : iteration_history, history_push, &
                                       history_reset, fixed_point_distance, &
                                       fixed_point_converged, net_drift, NWIN, &
                                       hist_dx, hist_dhe1, hist_dhe3, &
                                       floor_statistics, FLOOR_WINDOWS, FLOOR_CAP_FACTOR
  use cooling_mod,     only : cooling_setup
  use heii_cascade_mod, only : heii_cascade_transported
  use nlevel_cooling_mod, only : nlevel_cooling_report
  use species_mod,     only : species_setup, species_terminal_photoionization_check, &
                              species_stage_start_as_hydrogen, &
                              n_elements, elem_nstage, elem_abund, elem_eth
  use gas_state_mod,   only : gas_state_release
  use species_mod,     only : species_release
  use diffuse_mod,     only : diffuse_release
  use hei_metastable_mod, only : hei_metastable_release
  use ion_score_mod, only : ion_score_release
  use utility
  use mpi
  !$ use omp_lib, only : omp_get_num_threads, omp_set_dynamic
  implicit none

  real(kind=wp)       :: dtime, max_dx, max_dte, dx_vol, dte_vol, dhe_vol(2)
  real(kind=wp)       :: drift_vol(3), dte_signed
  type(iteration_history) :: hist_te
  !--- with conv_crit = 'cell' and stop_on_noise_floor: the histories of the
  !--- cell maxima max|delta x_HII| and max|delta Te|/Te, each with the
  !--- signed change of the cell that holds the maximum
  type(iteration_history) :: hist_cell_x, hist_cell_te
  real(kind=wp) :: cell_signed(2) = 0.0_wp
  logical :: stopped_by_cell_history = .false.
  logical :: stopped_on_floor = .false.
  real(kind=wp)       :: thermal_t0, thermal_dt
  real(kind=wp)       :: eps_hmax, eps_hvol
  !--- MOCASSIN's measure (ion_balance_mod::neutral_hydrogen_convergence_count):
  !--- leaves with gas, leaves whose x_HI changed by at most
  !--- par%conv_xHI_tol, leaves no packet of any transported band crossed
  integer             :: xhi_counts(3)
  logical             :: converged, refined_this_iteration
  integer             :: ierr, iter, niter, thread_support, nthread
  character(len=32)   :: pass_label
  !--- active metal photoionization thresholds gathered for the
  !--- threshold-aligned band (par%ion_align_edges).
  real(kind=wp), allocatable :: metal_eth(:)
  integer             :: nmetal, ie, it

  !--- only the first thread of a process calls MPI: outside parallel regions,
  !--- and inside them for the time of the progress lines (MPI_Wtime)
  call MPI_INIT_THREAD(MPI_THREAD_FUNNELED, thread_support, ierr)
  if (thread_support < MPI_THREAD_FUNNELED) &
     call abort_run('the MPI library does not support MPI_THREAD_FUNNELED')
  !--- the same number of threads in every parallel region: a thread keeps its
  !--- caches (species_mod, grain_photoelectric_mod) from one to the next
  nthread = 1
  !$ call omp_set_dynamic(.false.)
  !$omp parallel
  !$omp master
  !$ nthread = omp_get_num_threads()
  !$omp end master
  !$omp end parallel
  call time_stamp(dtime)

  !--- setup
  call read_input()
  call setup_procedure()
  !--- the run's grain optics BEFORE the grid: grid_create_amr multiplies
  !--- par%cext_dust into every leaf's grey rhokap, and par%cext_dust is the
  !--- reference extinction of those very grains (gas_opacity_mod).  Loading
  !--- the table needs nothing but par% and the files it names.
  call dust_reference_extinction()
  call grid_create_amr()
  !--- species BEFORE ion_setup: with par%ion_align_edges the band setup
  !--- queries the active metal photoionization thresholds.  species_setup
  !--- does not depend on the band (that use is inside the loops over leaves).
  !--- species also BEFORE opacity: with par%ion_metal_abs the opacity fill
  !--- consumes the registry stage fractions.
  block
    use lines_mod, only : line_selection_read, highest_line_stage, line_selection_setup
    call line_selection_read()
    if (par%use_metals) call species_setup(amr_grid%nleaf, highest_line_stage)
    call line_selection_setup()
  end block
  !--- gather active metal photoionization thresholds for the aligned band.
  nmetal = 0
  if (par%use_metals) then
     do ie = 1, n_elements
        if (elem_abund(ie) > 0.0_wp) nmetal = nmetal + max(0, elem_nstage(ie)-1)
     end do
  end if
  allocate(metal_eth(max(nmetal,1)));  metal_eth = 0.0_wp
  if (nmetal > 0) then
     nmetal = 0
     do ie = 1, n_elements
        if (elem_abund(ie) <= 0.0_wp) cycle
        do it = 1, elem_nstage(ie) - 1
           nmetal = nmetal + 1
           metal_eth(nmetal) = elem_eth(ie, it)
        end do
     end do
  end if
  call ion_setup(metal_eth, nmetal)
  deallocate(metal_eth)
  if (par%use_metals) call species_terminal_photoionization_check(par%eion_max, &
                                                                  ion_eedge, ion_lum)
  !--- the rates of the leaves, all zero, before a restart fills those of the
  !--- metals.  There is no previous field for absorption_reemission, also not
  !--- after a restart: its first pass launches the full leaf emission.
  call ion_score_setup(amr_grid%nleaf)
  !--- a previous run's state, before the first opacity fill reads it
  if (len_trim(par%restart_file) > 0) then
     block
       use previous_state_mod, only : load_previous_state
       call load_previous_state(trim(par%restart_file))
     end block
  end if
  call gas_opacity_setup()
  !--- MOCASSIN's metal start, on a fresh namelist start only: with conv_crit
  !--- = 'cell_fraction' and no restart_file the first transport pass sees
  !--- every metal at stage I = the leaf's x_HI, higher stages 0, until the
  !--- first solve refreshes the cache (species_stage_start_as_hydrogen).
  !--- A re-refinement calls gas_opacity_setup again and keeps the refreshed
  !--- cache.
  if (par%use_metals .and. trim(par%conv_crit) == 'cell_fraction' .and. &
      len_trim(par%restart_file) == 0) call species_stage_start_as_hydrogen()
  call jtally_ion_setup(amr_grid%nleaf)
  if (trim(par%source_geometry) == 'slab') then
     block
       logical :: ltop, lbot
       ltop = trim(par%slab_faces) == 'top'    .or. trim(par%slab_faces) == 'both'
       lbot = trim(par%slab_faces) == 'bottom' .or. trim(par%slab_faces) == 'both'
       call slab_tally_setup(par%slab_nmu, ion_Ltot, [ltop, lbot])
     end block
  end if
  !--- Milne ground-continuum tables (H, He and, with metals, every metal
  !--- transition: diffuse channels 1-3 and 6) and the band free-free tables
  !--- (channel 7): built once, after ion_setup has fixed the band (the
  !--- tables are truncated at its edges) and after the atomic data are
  !--- loaded.  Read-only during transport.  The metal and free-free channels
  !--- need them whatever par%diffuse_energy_model says about H and He.
  if (trim(par%recombination_continuum) == 'transported') then
     block
       use milne_recomb_spectrum_mod, only : milne_setup
       use recomb_continuum_mod,      only : freefree_band_setup
       call milne_setup()
       call freefree_band_setup()
     end block
  end if
  !--- He I 2^1S two-photon shape: needed whenever the excited-cascade
  !--- channel emits, independently of the ground-continuum model.
  !--- The same two tables serve the on-the-spot He I photons
  !--- (par%hei_on_the_spot).
  if ((trim(par%recombination_continuum) == 'transported' .and. par%hei_diffuse) .or. &
      (trim(par%recombination_continuum) == 'on_the_spot' .and. par%hei_on_the_spot)) then
     block
       use hei_twophoton_mod, only : hei_2ph_setup
       use hei_cascade_mod,   only : hei_cascade_setup
       call hei_2ph_setup()
       call hei_cascade_setup()
     end block
  end if
  !--- He III cascade through He II: the free-bound integral is built over
  !--- the transported band when channel 5 carries it
  !--- (heii_cascade_transported), so it needs par%eion_max fixed too.  The
  !--- on-the-spot He II photons (par%heii_on_the_spot) count the cascade
  !--- from the same tables, built then over the whole spectrum the gas
  !--- emits, whatever the band (heii_cascade_setup).
  if (heii_cascade_transported() .or. &
      (trim(par%recombination_continuum) == 'on_the_spot' .and. par%heii_on_the_spot)) then
     block
       use heii_cascade_mod, only : heii_cascade_setup
       call heii_cascade_setup()
     end block
  end if
  if (par%solve_te) call cooling_setup()
  !--- report the (T, n_e) cooling tables built by species_setup/cooling_setup
  !--- (par%cooling_model = 'local_ne'); a no-op otherwise.
  if (trim(par%cooling_model) == 'local_ne') call nlevel_cooling_report()

  !--- iteration: transport -> rates -> equilibrium -> opacity feedback,
  !--- until the stopping test of par%conv_crit passes (stopping_test_passed:
  !--- 'vol': the drift still to come in x_HII and helium below
  !--- par%gas_tol, see composition_converged; 'cell': the largest leaf
  !--- step below par%gas_tol; 'cell_fraction': the share of leaves whose
  !--- x_HI changed by at most par%conv_xHI_tol reaches
  !--- par%conv_cell_fraction).  gas_niter = 0 = single
  !--- pass (no equilibrium solve, fixed state).  The stellar tally is
  !--- recomputed from zero each iteration (opacity changed).
  !--- the grains of the gas-grain physics (par%grain_pe,
  !--- par%gas_grain_energy_exchange): size bins on the band's energy grid,
  !--- their charge ranges, and the T_dust table they read each iteration
  if (par%solve_te .and. (par%grain_pe .or. par%gas_grain_energy_exchange)) then
     block
       use grain_size_bins_mod,     only : grain_size_bins_setup
       use grain_photoelectric_mod, only : grain_photoelectric_setup
       use dust_temp_mod,           only : dust_temp_setup
       call grain_size_bins_setup()
       call grain_photoelectric_setup()
       call dust_temp_setup()
     end block
  end if
  niter = max(par%gas_niter, 1)
  call ionizing_field_setup()
  converged = .false.
  ! No temperature dataset is added. Even with restored H/He histories,
  ! restart begins with an empty T_e history (8 extrapolation / 24 floor steps).
  call history_reset(hist_te)
  call history_reset(hist_cell_x)
  call history_reset(hist_cell_te)
  if (par%stop_on_noise_floor .and. par%solve_te .and. mpar%p_rank == 0) &
     write(*,'(a)') ' FLOOR: T_e history starts empty; it is not saved in restart files.'
  max_dx = 0.0_wp;  max_dte = 0.0_wp;  dx_vol = 0.0_wp;  dte_vol = 0.0_wp
  do iter = 1, niter
     refined_this_iteration = .false.
     write(pass_label,'(a,i4)') 'iteration ', iter
     call ionizing_field_and_rates(pass_label)
     if (par%gas_niter < 1) exit          ! rates only, no solve
     if (par%solve_te) then
        thermal_t0 = MPI_WTIME()
        call gas_thermal_update(max_dx, max_dte, dx_vol, dte_vol, dhe_vol, &
                                drift_vol, xhi_counts, dte_signed, cell_signed)
        thermal_dt = MPI_WTIME() - thermal_t0
        call record_change_history()
        if (mpar%p_rank == 0) then
           write(6,'(a,i4,2(a,es12.4))') &
              '     iteration ', iter, ': max |delta x_HII| = ', max_dx, &
              ',  max |delta Te|/Te = ', max_dte
           write(6,'(a,2(a,es12.4))') &
              '                 ', ' vol |delta x_HII| = ', dx_vol, &
              ',  vol |delta Te|/Te = ', dte_vol
           write(6,'(a,3es12.4)') &
              '                  signed vol delta (x_HII, He0-He+, He+-He2+) =', &
              drift_vol
           write(6,'(a,f12.3,2(a,i0),a)') &
              '                  thermal solve = ', thermal_dt, &
              ' s (', mpar%nproc, ' MPI ranks on all nodes, ', nthread, ' threads on rank 0)'
        end if
     else
        call gas_equilibrium_update(max_dx, dx_vol, dhe_vol, drift_vol, &
                                    xhi_counts, cell_signed(1))
        call record_change_history()
        if (mpar%p_rank == 0) then
           write(6,'(a,i4,2(a,es12.4))') &
              '     iteration ', iter, ': max |delta x_HII| = ', max_dx, &
              ',  vol = ', dx_vol
           write(6,'(a,3es12.4)') &
              '                  signed vol delta (x_HII, He0-He+, He+-He2+) =', &
              drift_vol
        end if
     end if
     if (mpar%p_rank == 0) write(6,'(a,f6.2,a,f8.2,a,f7.2,a)') &
        '                  x_HI within', 100.0_wp*par%conv_xHI_tol, '%:', &
        100.0_wp*leaf_share(xhi_counts(2)), ' % of leaves,  no packet:', &
        100.0_wp*leaf_share(xhi_counts(3)), ' %'
     if (par%stop_on_noise_floor .and. par%solve_te .and. mpar%p_rank == 0) &
        write(*,'(a,es14.6)') '                  signed vol delta T_e = ', dte_signed
     converged = stopping_test_passed()
     !--- distance from the fixed point, H and He (fixed_point_distance_mod):
     !--- the step d, the decay ratio rho fitted over the last NWIN steps,
     !--- the drift still to come e = d rho/(1 - rho), and the mean signed
     !--- step s with its Student statistic t (the floor needs t < 2.365
     !--- with par%conv_drift_test).
     if (mpar%p_rank == 0 .and. par%gas_niter >= 1) then
        call report_fixed_point_distance(' x_HII ', hist_dx)
        call report_fixed_point_distance(' He0-He+', hist_dhe1)
        if (dhe_vol(2) >= 0.0_wp) &
           call report_fixed_point_distance(' He+-He2+', hist_dhe3)
        if (par%stop_on_noise_floor .and. par%solve_te) &
           call report_fixed_point_distance(' T_e ', hist_te)
        if (trim(par%conv_crit) == 'cell' .and. par%stop_on_noise_floor) then
           call report_fixed_point_distance(' max xHII', hist_cell_x)
           if (par%solve_te) call report_fixed_point_distance(' max T_e', hist_cell_te)
        end if
        if ((trim(par%conv_crit) == 'vol' .or. par%stop_on_noise_floor) .and. &
            hist_dx%n < NWIN) write(6,'(a,i0,a)') &
           '                  (the stopping test needs ', NWIN, ' iterations)'
     end if
     !--- residual of hydrogen's ionization balance on the written state,
     !--- including both charge-exchange terms: a reported diagnostic, it
     !--- does not gate convergence.
     call hydrogen_balance_residual_grid(eps_hmax, eps_hvol)
     if (mpar%p_rank == 0) write(6,'(a,2(a,es12.4))') &
        '                 ', ' max H balance residual = ', eps_hmax, &
        ',  vol = ', eps_hvol
     call gas_opacity_fill()
     !--- solution-driven I-front re-refinement (one event).
     if (par%refine_front .and. iter == par%refine_iter) then
        block
          use amr_refine_mod, only : amr_refine_front
          call amr_refine_front()
          ! Rebuilding invalidates estimators even if the leaf count agrees.
          refined_this_iteration = .true.
        end block
        converged = .false.        ! keep iterating on the new grid
        call history_reset(hist_dx)      ! the old grid's steps say nothing
        call history_reset(hist_dhe1)    ! about the new one
        call history_reset(hist_dhe3)
        call history_reset(hist_te)
        call history_reset(hist_cell_x)
        call history_reset(hist_cell_te)
        stopped_on_floor = .false.
     end if
     if (converged) then
        if (mpar%p_rank == 0) then
           if (stopped_on_floor) then
              write(*,'(a,i0,a)') '     stopped on the Monte Carlo floor after ', iter, ' iterations'
              if (trim(par%conv_crit) == 'cell') then
                 call report_floor_stop('max x_HII', hist_cell_x, par%gas_tol)
                 if (par%solve_te) &
                    call report_floor_stop('max T_e', hist_cell_te, par%gas_tol_te)
              else
                 call report_floor_stop('x_HII', hist_dx, par%gas_tol)
                 call report_floor_stop('He0-He+', hist_dhe1, par%gas_tol)
                 if (dhe_vol(2) >= 0.0_wp) call report_floor_stop('He+-He2+', hist_dhe3, par%gas_tol)
                 if (par%solve_te) call report_floor_stop('T_e', hist_te, par%gas_tol_te)
              end if
           else if (stopped_by_cell_history) then
              write(6,'(a,i4,a)') '     stopped by the extrapolation test on the cell maxima after ', &
                 iter, ' iterations'
           else
              write(6,'(a,i4,a)') '     converged after ', iter, ' iterations'
           end if
        end if
        exit
     end if
     !--- the iterate, for a resume with par%restart_file (rank 0 writes;
     !--- the header says it is neither converged nor solved in its field)
     ! A changed grid has no transported field yet. Its old Gamma arrays
     ! and frozen diffuse tables cannot form a coherent checkpoint.
     if (refined_this_iteration .and. par%rates_write_interval > 0 .and. mpar%p_rank == 0) &
        write(*,'(a)') ' CHECKPOINT: deferred after refinement until transport on the new grid'
     if (par%rates_write_interval > 0 .and. iter < niter .and. .not. refined_this_iteration) then
        if (mod(iter, par%rates_write_interval) == 0) then
           run_converged = .false.
           run_stop_reason = 'not converged (iteration checkpoint)'
           run_iters     = iter
           run_final_dx  = max_dx
           run_final_dte = max_dte
           run_state_solved_in_field = .false.
           call gas_rates_write(iterate=.true.)
        end if
     end if
  end do

  !--- record the convergence state (written to the rates header) and warn
  !--- when the iteration hit the cap without converging.
  run_converged = converged .and. .not. stopped_on_floor
  run_stop_reason = 'not converged at the iteration limit'
  if (par%gas_niter < 1) run_stop_reason = 'not converged (input state; no gas iteration)'
  if (converged) then
     if (stopped_on_floor) then
        run_stop_reason = 'stopped on the Monte Carlo floor'
     else if (stopped_by_cell_history) then
        run_stop_reason = 'converged by the extrapolation test on the cell maxima'
     else if (trim(par%conv_crit) == 'vol' .and. par%stop_on_noise_floor) then
        run_stop_reason = 'converged by the extrapolation test'
     else if (trim(par%conv_crit) == 'vol') then
        run_stop_reason = 'converged by the requested volume tolerance test'
     else if (trim(par%conv_crit) == 'cell') then
        run_stop_reason = 'converged by the cell step test'
     else
        run_stop_reason = 'converged by the leaf fraction test'
     end if
  end if
  run_iters     = min(iter, niter)
  run_final_dx  = max_dx
  run_final_dte = max_dte
  !--- Only rank 0 evaluates the (namelist-set) require_convergence flag and
  !--- ends the run (abort_run); its MPI_ABORT tears down the whole
  !--- communicator.  This avoids letting any other rank act on its own copy
  !--- of the flag.
  if (par%gas_niter >= 1 .and. .not. converged .and. mpar%p_rank == 0) then
     if (trim(par%conv_crit) == 'cell_fraction') then
        write(6,'(a,i0,7a)') &
           ' WARNING: gas iteration did NOT converge in ', niter, &
           ' iterations (x_HI within ', percent_text(par%conv_xHI_tol), '% in ', &
           percent_text(leaf_share(xhi_counts(2))), ' % of the leaves, below '// &
           'conv_cell_fraction = ', percent_text(par%conv_cell_fraction), &
           ' %); the written state is not at equilibrium.'
     else
        write(6,'(a,i0,2(a,es10.3),a)') &
           ' WARNING: gas iteration did NOT converge in ', niter, &
           ' iterations (max|dx_HII| = ', max_dx, ', max|dTe|/Te = ', max_dte, &
           '); the written state is not at equilibrium.'
     end if
     if (par%require_convergence) then
        call abort_run('par%require_convergence is set; stopping before output.')
     end if
  end if

  !--- Final pass and final solve.  The loop above ends on a gas solve, so
  !--- the state it leaves has never been transported through.  One more
  !--- transport of that state (the imaging pass when par%ion_peel is set,
  !--- which rebuilds the same tally with observer peeling) gives the field
  !--- that is written; the gas is then solved once more in that field, so
  !--- H, He, T_e, n_e and the metal stage fractions are consistent with
  !--- the written rates. The opacity refresh publishes the metal stages
  !--- for output. Without the final solve the written H/He
  !--- state and n_e belonged to the iterate before the written field while
  !--- the written metal stages belonged to the written field, and before
  !--- convergence the two disagreed (2026-10-12: channel 6 from the written
  !--- state 1.354e36 against 2.017e36 transported, after 2 iterations).
  !--- The field written is then the transport of the state one solve
  !--- earlier; FINALDX/FINALDTE record that final solve's step, i.e. how
  !--- far apart the two are.  Skipped when par%gas_niter < 1 (rates only:
  !--- the written state is the input state, never solved).
  if (par%ion_peel) then
     call ionizing_field_and_rates('imaging pass (peel-off)', with_peel=.true.)
  else if (par%gas_niter >= 1) then
     call ionizing_field_and_rates('final pass')
  end if
  if (par%gas_niter >= 1) then
     if (par%solve_te) then
        call gas_thermal_update(max_dx, max_dte, dx_vol, dte_vol, dhe_vol, &
                                drift_vol, xhi_counts, dte_signed)
     else
        call gas_equilibrium_update(max_dx, dx_vol, dhe_vol, drift_vol, &
                                    xhi_counts)
        max_dte = 0.0_wp
     end if
     call hydrogen_balance_residual_grid(eps_hmax, eps_hvol)
     call gas_opacity_fill()
     run_final_dx  = max_dx
     run_final_dte = max_dte
     run_state_solved_in_field = .true.
     if (mpar%p_rank == 0) then
        write(6,'(a,2(a,es12.4))') '     final solve in the written field:', &
           ' max |delta x_HII| = ', max_dx, ',  max |delta Te|/Te = ', max_dte
        write(6,'(a,2(a,es12.4))') '                 ', &
           ' vol |delta x_HII| = ', dx_vol, ',  max H balance residual = ', eps_hmax
     end if
  end if

  !--- output
  !--- The SEDust leaf spectra are final from here on: jt_ion_sum was last
  !--- written by the last transport pass above (final, imaging, or the
  !--- single pass of gas_niter < 1) and x_HI/x_HII by the last solve, and
  !--- nothing below transports the ionizing band, solves the gas or changes
  !--- the grid (re-refinement and restart happen only in or before the gas
  !--- iteration).  Each leaf's spectrum is then solved once and reused by
  !--- the infrared transport passes and the SED write (sedust_mod).
  if (par%ion_add_dust .and. par%dust_sed) then
     block
       use sedust_mod, only : sedust_spectrum_reuse_open
       call sedust_spectrum_reuse_open()
     end block
  end if
  if (par%ion_add_dust) then
     block
       use dust_temp_mod, only : dust_temp_setup, dust_temp_compute
       use gas_rates_mod, only : heat_dust
       call dust_temp_setup()
       call dust_temp_compute(heat_dust)
     end block
     !--- transport the reradiated thermal infrared and close the dust
     !--- self-heating loop, so Heat_dust and T_dust carry the infrared the
     !--- grains reabsorb from each other before anything is written.
     if (par%dust_emis_transport) then
        block
          use dust_emis_transport_mod, only : dust_emis_transport_setup, &
                                              transport_dust_emission
          use gas_rates_mod, only : heat_dust
          call dust_emis_transport_setup()
          call transport_dust_emission(heat_dust)
        end block
     end if
  end if
  call gas_rates_write()
  if (amr_grid%clump) then
     block
       use raytrace_clump_mod, only : clump_walk_report
       call clump_walk_report()
     end block
  end if
  if (slab_tally_on) then
     call slab_walk_report()
     call slab_tally_reduce()
     if (mpar%p_rank == 0) &
        call slab_write_Imu(trim(par%base_name)//'_slab_Imu.txt')
     if (mpar%p_rank == 0) write(*,'(2a)') ' ION: slab emergent I(mu) written to: ', &
        trim(par%base_name)//'_slab_Imu.txt'
  end if
  if (par%ion_add_dust) then
     block
       use dust_temp_mod, only : dust_ir_write
       use gas_rates_mod, only : heat_dust
       call dust_ir_write(heat_dust)
     end block
  end if
  if (par%ion_add_dust .and. par%dust_sed) then
     block
       use sedust_mod,    only : sedust_setup, sedust_compute_write, &
                                 sedust_spectrum_reuse_close
       use gas_rates_mod, only : heat_dust
       call sedust_setup()
       call sedust_compute_write(heat_dust)
       call sedust_spectrum_reuse_close()
     end block
  end if
  if (par%ion_peel) then
     block
       use ion_peel_mod, only : ion_peel_write
       call ion_peel_write()
     end block
  end if
  !--- The H I / He II (SH95) and He I (Porter) recombination lines need only
  !--- n_e, T_e and the He ionization state, so they are defined without the
  !--- metal registry and with a fixed temperature; lines_write loads its own
  !--- tables and its metal loop is empty when no element is active.  Gating
  !--- this on use_metals + solve_te made par%emis_output silently produce
  !--- nothing for an H/He run.
  block
    use lines_mod, only : lines_write
    call lines_write()
  end block
  if (par%hei_metastable) then
     block
       use hei_metastable_mod, only : hei_metastable_run
       call hei_metastable_run()
     end block
  end if
  if (par%solve_te .and. par%nebcont_output) then
     block
       use nebcont_mod, only : nebcont_setup, nebcont_write
       call nebcont_setup()
       call nebcont_write()
     end block
  end if

  call time_stamp(dtime)
  if (mpar%p_rank == 0) then
     par%exetime = dtime/60.0_wp
     write(6,'(a,f12.3,a)') 'Total Execution Time         : ', par%exetime, ' mins'
     write(6,'(2a)')       ' >>> STOP  @ ', get_date_time()
  endif

  !--- the modules that view rows of ion_score_mod's rates let go first
  call hei_metastable_release()
  call species_release()
  call ion_score_release()
  call jtally_ion_release()
  call diffuse_release()
  call gas_state_release()
  call grid_destroy_amr()
  call MPI_FINALIZE(ierr)
  stop

contains

  subroutine record_change_history()
    if (par%stop_on_noise_floor .and. par%solve_te) &
       call history_push(hist_te, dte_vol, dte_signed)
    call history_push(hist_dx, dx_vol, drift_vol(1))
    if (trim(par%conv_crit) == 'cell' .and. par%stop_on_noise_floor) then
       call history_push(hist_cell_x, max_dx, cell_signed(1))
       if (par%solve_te) call history_push(hist_cell_te, max_dte, cell_signed(2))
    end if
    call history_push(hist_dhe1, dhe_vol(1), drift_vol(2))
    if (dhe_vol(2) >= 0.0_wp) then
       call history_push(hist_dhe3, dhe_vol(2), drift_vol(3))
    else
       call history_reset(hist_dhe3)
    end if
  end subroutine record_change_history

  !--- the stopping test of the gas iteration, chosen by par%conv_crit
  !--- (validated by setup_mod::read_input):
  !---   'cell'          max |delta x_HII| < gas_tol and, with solve_te,
  !---                   max |delta Te|/Te < gas_tol_te; with
  !---                   stop_on_noise_floor, or the test of 'vol'
  !---                   (fixed_point_converged: extrapolation or floor) on
  !---                   the cell maxima, each with the signed change of the
  !---                   cell that holds it, in place of the volume measures;
  !---   'vol'           volume_test_passed: composition_converged and, with
  !---                   solve_te, the n_e-weighted vol |delta Te|/Te <
  !---                   gas_tol_te by default, or the same history test with
  !---                   floor stopping;
  !---   'cell_fraction' MOCASSIN's test (iteration_mod.f90, minConvergence):
  !---                   the share of leaves with gas whose x_HI changed by at
  !---                   most conv_xHI_tol (relative) is >= conv_cell_fraction;
  !---                   a count, not a volume weight, also on an AMR grid; a
  !---                   leaf no packet of any band crossed counts as not
  !---                   converged; T_e, gas_tol, gas_tol_te and
  !---                   conv_drift_test do not enter it.
  logical function stopping_test_passed() result(done)
    logical :: x_floor, te_floor
    stopped_on_floor = .false.
    select case (trim(par%conv_crit))
    case ('cell')
       done = max_dx < par%gas_tol
       if (par%solve_te) done = done .and. max_dte < par%gas_tol_te
       !--- with stop_on_noise_floor, also the test of 'vol' (extrapolation or
       !--- floor, fixed_point_converged) on the cell values in place of the
       !--- volume ones: max|delta x_HII| with the signed change of its cell,
       !--- and with solve_te max|delta Te|/Te likewise.
       stopped_by_cell_history = .false.
       if (.not. done .and. par%stop_on_noise_floor) then
          done = fixed_point_converged(hist_cell_x, par%gas_tol, &
                    par%conv_drift_test, .true., x_floor)
          stopped_on_floor = x_floor
          if (par%solve_te) then
             done = fixed_point_converged(hist_cell_te, par%gas_tol_te, &
                       par%conv_drift_test, .true., te_floor) .and. done
             stopped_on_floor = stopped_on_floor .or. te_floor
          end if
          if (.not. done) stopped_on_floor = .false.
          stopped_by_cell_history = done
       end if
    case ('vol')
       done = volume_test_passed()
    case ('cell_fraction')
       done = leaf_share(xhi_counts(2)) >= par%conv_cell_fraction
    case default
       call abort_run('stopping_test_passed: par%conv_crit = '''// &
                      trim(par%conv_crit)//''' has no stopping test.')
    end select
  end function stopping_test_passed

  !--- the 'vol' test: composition_converged and, with solve_te, the
  !--- n_e-weighted T_e step (or its history test with stop_on_noise_floor);
  !--- sets stopped_on_floor when a measure passed on its floor.
  logical function volume_test_passed() result(done)
    logical :: te_floor
    done = composition_converged()
    if (par%solve_te) then
       if (par%stop_on_noise_floor) then
          te_floor = .false.
          done = fixed_point_converged(hist_te, par%gas_tol_te, &
                    par%conv_drift_test, .true., te_floor) .and. done
          stopped_on_floor = stopped_on_floor .or. te_floor
       else
          done = done .and. dte_vol < par%gas_tol_te
       end if
    end if
  end function volume_test_passed

  !--- a count of leaves over the leaves with gas, xhi_counts(1) (0 when
  !--- the grid has no gas, as MOCASSIN's percentage of an empty grid)
  real(kind=wp) function leaf_share(n) result(f)
    integer, intent(in) :: n
    if (xhi_counts(1) > 0) then
       f = real(n, wp)/real(xhi_counts(1), wp)
    else
       f = 0.0_wp
    end if
  end function leaf_share

  !--- a fraction as a percentage with two decimals, without blanks
  function percent_text(f) result(text)
    real(kind=wp), intent(in) :: f
    character(len=:), allocatable :: text
    character(len=24) :: buffer
    write(buffer,'(f24.2)') 100.0_wp*f
    text = trim(adjustl(buffer))
  end function percent_text

  !--- par%conv_crit = 'vol': the ionization state has converged when the
  !--- drift still to come is below par%gas_tol for x_HII, for He0 <-> He+,
  !--- and for He+ <-> He2+ where He2+ is at least 1% of the ionized helium,
  !--- or each sits on its Monte Carlo floor with no net drift of the
  !--- ionized volume (par%conv_drift_test; fixed_point_distance_mod; the test on the step alone
  !--- stopped the HII40 benchmark with its He I front 0.17 pc short, and
  !--- a floor read from the step ratios alone stopped a restart after 4
  !--- iterations with its H front still moving).
  logical function composition_converged() result(done)
    logical :: h_done, he_done, he3_done, h_floor, he_floor, he3_floor
    h_done = fixed_point_converged(hist_dx, par%gas_tol, par%conv_drift_test, &
                                  par%stop_on_noise_floor, h_floor)
    he_done = fixed_point_converged(hist_dhe1, par%gas_tol, par%conv_drift_test, &
                                   par%stop_on_noise_floor, he_floor)
    done = h_done .and. he_done
    stopped_on_floor = h_floor .or. he_floor
    if (dhe_vol(2) >= 0.0_wp) then
       he3_done = fixed_point_converged(hist_dhe3, par%gas_tol, par%conv_drift_test, &
                                       par%stop_on_noise_floor, he3_floor)
       done = done .and. he3_done
       stopped_on_floor = stopped_on_floor .or. he3_floor
    end if
  end function composition_converged

  ! Print every active measure, including those accepted by extrapolation,
  ! so the statistical stop and its finite accuracy cap can be audited.
  subroutine report_floor_stop(label, h, tol)
    character(len=*), intent(in) :: label
    type(iteration_history), intent(in) :: h
    real(kind=wp), intent(in) :: tol
    real(kind=wp) :: rho, ts(FLOOR_WINDOWS)
    logical :: accepted, by_floor
    accepted = fixed_point_converged(h, tol, par%conv_drift_test, .true., by_floor)
    call floor_statistics(h, rho, ts)
    write(*,'(a,a,a,es14.5e3,a,es14.5e3,a,es14.5e3,a,l1)') &
       ' FLOOR measure ', trim(label), ': d=', h%d(h%n), ' rho=', rho, &
       ' cap=', FLOOR_CAP_FACTOR*tol, ' floor=', by_floor
    if (h%n >= FLOOR_WINDOWS*NWIN) then
       write(*,'(a,*(es14.5e3,1x))') '   t(oldest to newest)=', ts
    else
       write(*,'(a,i0,a,i0,a)') '   t windows unavailable (', h%n, ' < ', &
          FLOOR_WINDOWS*NWIN, ' history entries; this measure passed extrapolation)'
    end if
  end subroutine report_floor_stop

  !--- one log line: the latest step d, the decay ratio rho, the drift still
  !--- to come e (or why e is not available), and the mean signed step s
  !--- over the window with its Student statistic t
  subroutine report_fixed_point_distance(label, h)
    character(len=*),        intent(in) :: label
    type(iteration_history), intent(in) :: h
    real(kind=wp) :: rho, dist, smean, tstat, ts(FLOOR_WINDOWS)
    logical :: available
    character(len=40) :: tail
    call fixed_point_distance(h, rho, dist, available)
    if (par%stop_on_noise_floor .and. .not. available) call floor_statistics(h, rho, ts)
    call net_drift(h, smean, tstat)
    write(tail,'(a,es10.2,a,f7.2)') ' s = ', smean, ' t = ', min(tstat, 9999.0_wp)
    if (available) then
       write(6,'(a,a9,3(a,es11.3),a,a)') '                  fixed point', label, &
          ': d = ', h%d(h%n), ',  rho = ', rho, ',  e = ', dist, ', ', trim(tail)
    else if (h%n < 4) then
       write(6,'(a,a9,a,es11.3,a,a)') '                  fixed point', label, &
          ': d = ', h%d(h%n), ',  (rho needs 4 iterations), ', trim(tail)
    else
       write(6,'(a,a9,2(a,es11.3),a,a)') '                  fixed point', label, &
          ': d = ', h%d(h%n), ',  rho = ', rho, ',  (not decaying), ', trim(tail)
    end if
  end subroutine report_fixed_point_distance

end program main
