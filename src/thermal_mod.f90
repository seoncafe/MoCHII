module thermal_mod
!---------------------------------------------------------------------------
! MoCHII: thermal balance — solve T_e with the ionization state.
!
! Per leaf, find T_e such that photoheating balances cooling:
!     H(T) = n_HI H_HI + n_HeI H_HeI + n_HeII H_HeII     (rate integrals,
!            per particle, from gas_rates_mod — T-independent)
!     C(T) = cooling_total(T, ...)                        (cooling_mod)
! where the ionization fractions at each trial T come from solve_ion_cell
! (photo + collisional vs recombination at that T).  Since C rises and the
! ionization response is mild, H - C falls through a stable root.  Where
! more than one stable root exists (thermal bistability), the one reached
! from the leaf's present temperature is taken: a bracket is searched from
! T_e in the direction heating or cooling drives it, with steps in ln T of
! 0.05 doubling up to 0.1, and Brent's method refines it to 1e-5 in ln T; no
! sign change before te_min or te_max clamps T_e exactly there.
!
! gas_thermal_update replaces gas_equilibrium_update when par%solve_te:
! it writes x, n_e AND T_e (under-relaxation on x) and returns
! max |delta x_HII| and max |delta T_e|/T_e.
!---------------------------------------------------------------------------
  use define
  use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                            gas_xHeIII, gas_ne, gas_Te, gas_nleaf, &
                            gas_state_update_end, &
                            gas_leaf_owner_first, gas_leaf_owner_stride
  use gas_rates_mod, only : gamma_HI, gamma_HeI, gamma_HeII, &
                            heat_HI, heat_HeI, heat_HeII, secondary_ionization
  use photoelectron_degradation_mod, only : ionized_fraction_svs
  use ion_balance_mod, only : solve_ion_cell, charge_neutrality_ne, NE_FLOOR_PER_H, under_relaxed, &
                              helium_change_measures, signed_change_measures, &
                              larger_state_sum, &
                              helium_charge_exchange_heating, &
                              neutral_hydrogen_convergence_count
  use ion_score_mod,   only : packet_crossed_leaf
  use cooling_mod,     only : cooling_total
  use utility,         only : abort_run
  implicit none
  private

  public :: gas_thermal_update

  !--- change measures and counts over some leaves (gas_thermal_update)
  type :: thermal_measures_type
     real(kind=wp) :: max_change(2) = 0.0_wp     ! |d x_HII|, |d T_e|/max(T_old, T_new)
     real(kind=wp) :: signed_change(2) = 0.0_wp  ! signed, in the leaves that hold them
     integer       :: leaf(2) = 0                ! those leaves
     real(kind=wp) :: sums(12) = 0.0_wp
     real(kind=wp) :: mass_te(2) = 0.0_wp
     real(kind=wp) :: grain(4) = 0.0_wp
     real(kind=wp) :: flags(8) = 0.0_wp
     integer       :: xhi_counts(3) = 0
  end type thermal_measures_type

contains

  !=========================================================================
  ! Net heating - cooling [erg cm^-3 s^-1] at trial temperature T for one
  ! leaf; the ionization state at T is solved self-consistently.
  !=========================================================================
  subroutine net_rate(il, T, caseA, xHI, xHII, xHeI, xHeII, xHeIII, ne, net, &
                      heat_star, heat_heii_ots, grain_terms, ionization_settled)
    integer,       intent(in)    :: il
    real(kind=wp), intent(in)    :: T
    logical,       intent(in)    :: caseA
    !--- x_HII and x_HeIII are carried beside x_HI and x_HeI, x_HeII
    !--- (solve_ion_cell): beyond the ionization fronts 1 - x_HI and
    !--- 1 - x_HeI - x_HeII do not represent them
    real(kind=wp), intent(inout) :: xHI, xHII, xHeI, xHeII, xHeIII
    real(kind=wp), intent(out)   :: ne, net
    !--- two terms of the heating, for gas_thermal_update's on-the-spot
    !--- validity count: the photoheating by the transported field and the
    !--- heat of the on-the-spot He II cascade [erg cm^-3 s^-1]
    real(kind=wp), intent(out), optional :: heat_star, heat_heii_ots
    !--- the grain terms [erg cm^-3 s^-1]: photoelectric heating, accretion
    !--- cooling, neutral gas-grain cooling
    real(kind=wp), intent(out), optional :: grain_terms(3)
    !--- the ionization fixed point at T met its tests (solve_ion_cell)
    logical,       intent(out), optional :: ionization_settled
    real(kind=wp) :: nH, heat, yHe, dgHI, dgHeI, dhHI, dhHeI, dhHeII, f_h_only

    nH = gas_nH(il)
    yHe = par%abund_He
    call solve_ion_cell(gamma_HI(il), gamma_HeI(il), gamma_HeII(il), &
                        nH, T, caseA, xHI, xHeI, xHeII, ne, il, f_h_only, xHII, &
                        xHeIII, ionization_settled)
    !--- photoheating; with par%use_sec_ion the part of each fast
    !--- photoelectron's energy that ionizes or excites instead of heating is
    !--- taken off, at the state the solve just reached.
    dhHI = 0.0_wp;  dhHeI = 0.0_wp;  dhHeII = 0.0_wp
    if (par%use_sec_ion) call secondary_ionization(il, &
         ionized_fraction_svs(ne, nH, yHe*nH), nH*xHI, nH*yHe*xHeI, &
         nH*yHe*xHeII, dgHI, dgHeI, dhHI, dhHeI, dhHeII)
    heat = nH*( xHI*(heat_HI(il) - dhHI) &
           + yHe*(xHeI*(heat_HeI(il) - dhHeI) + xHeII*(heat_HeII(il) - dhHeII)) )
    net = heat - cooling_total(T, nH, ne, xHI, xHII, xHeI, xHeII, xHeIII)
    if (present(heat_star)) heat_star = heat
    if (present(heat_heii_ots)) heat_heii_ots = 0.0_wp
    !--- trace-metal line cooling (registry)
    if (par%use_metals) then
       block
         use species_mod, only : metal_cooling, metal_heating, metal_freefree, &
                                 metal_cooling_H, metal_ionization_cooling, &
                                 metal_charge_exchange_heating, &
                                 species_stage_fractions
         use define, only : MAX_ION_STAGES, MAX_METAL_ELEMENTS
         real(kind=wp) :: frac(MAX_ION_STAGES, MAX_METAL_ELEMENTS)
         call species_stage_fractions(il, T, ne, nH*xHI, nH*xHII, frac)
         net = net - metal_cooling(T, nH, ne, frac)
         !--- atomic-hydrogen impact on the C I / C II / O I ground-term
         !--- fine structure: the increment over the electron-only
         !--- populations of the table above, from one statistical
         !--- equilibrium with both colliders; the dominant coolant wherever
         !--- the gas is neutral, whatever heats it.
         if (par%neutral_hydrogen_excitation) &
            net = net - metal_cooling_H(il, T, nH, ne, nH*xHI, frac)
         !--- metal free-free cooling, net-charge weighted (par%metal_freefree)
         if (par%metal_freefree) &
            net = net - metal_freefree(T, nH, ne, frac)
         !--- metal ionization energy budget (par%metal_heat): photoheating
         !--- in; recombination kinetic energy and collisional-ionization
         !--- energy out.
         if (par%metal_heat) &
            net = net + metal_heating(il, nH, frac) &
                  - metal_ionization_cooling(T, nH, ne, frac)
         !--- kinetic energy exchanged by the metal-H charge-exchange
         !--- reactions (par%charge_exchange_heating)
         if (par%charge_exchange_heating) &
            net = net + metal_charge_exchange_heating(T, nH, ne, &
                                                      nH*xHI, nH*xHII, frac)
       end block
    end if
    !--- the same for the He-H reactions of par%helium_charge_exchange
    if (par%charge_exchange_heating .and. par%helium_charge_exchange &
        .and. yHe > 0.0_wp) &
       net = net + helium_charge_exchange_heating(T, nH*xHI, nH*xHII, &
                                                  yHe*nH*xHeI, yHe*nH*xHeII)
    !--- He I 2^3S processes (par%hei_metastable_coupling): excitation into
    !--- the triplets, the collisional transfers out of 2^3S, its electron-
    !--- impact ionization, its photoionization heating and Penning
    !--- ionization of H, on the state just solved (the energy ledger is
    !--- derived in hei_metastable_mod's header).
    if (par%hei_metastable_coupling .and. yHe > 0.0_wp) then
       block
         use hei_metastable_mod, only : hei_triplet_rates_type, &
              hei_triplet_rates, hei_triplet_population, &
              hei_triplet_net_heating, hei_phi3_rate, hei_phi3_heating
         type(hei_triplet_rates_type) :: hr
         real(kind=wp) :: n3
         hr = hei_triplet_rates(T)
         n3 = hei_triplet_population(hr, ne, nH*xHI, nH*yHe*xHeI, &
                                     nH*yHe*xHeII, hei_phi3_rate(il))
         net = net + hei_triplet_net_heating(hr, ne, nH*xHI, nH*yHe*xHeI, &
                                             n3, hei_phi3_heating(il))
       end block
    end if
    !--- case-B on-the-spot He I recombination photons absorbed by H0
    !--- (par%hei_on_the_spot; the heat of each absorption is derived in
    !--- hei_recombination_photons_mod's header).  f_h_only is the share of
    !--- the photons only H0 can take that it did take (solve_ion_cell):
    !--- photons beyond its absorption limit heat nothing.
    if (par%hei_on_the_spot .and. (.not. caseA) .and. yHe > 0.0_wp) then
       block
         use hei_recombination_photons_mod, only : hei_ground_nodes, &
              hei_on_the_spot_heating
         net = net + hei_on_the_spot_heating(il, T, nH, ne, xHI, xHeI, xHeII, &
                                             hei_ground_nodes(T), f_h_only)
       end block
    end if
    !--- case-B on-the-spot He III recombination photons absorbed by H0 and
    !--- He0 (par%heii_on_the_spot; the heat of each absorption is derived in
    !--- heii_recombination_photons_mod's header)
    if (par%heii_on_the_spot .and. (.not. caseA) .and. yHe > 0.0_wp) then
       block
         use heii_recombination_photons_mod, only : heii_ots_nodes, &
              heii_on_the_spot_heating
         real(kind=wp) :: h2
         h2 = heii_on_the_spot_heating(heii_ots_nodes(T), ne, nH*xHI, &
                     yHe*nH*xHeI, yHe*nH*xHeII, &
                     yHe*nH*xHeIII, f_h_only)
         net = net + h2
         if (present(heat_heii_ots)) heat_heii_ots = h2
       end block
    end if
    !--- grains (par%grain_pe, par%gas_grain_energy_exchange): the WD01
    !--- photoelectric heating and the cooling by captured electrons and ions
    !--- at the charge distribution of this state (grain_photoelectric_mod),
    !--- and the energy neutral atoms exchange with the grains at T_d
    !--- (gas_grain_collision_mod)
    if (present(grain_terms)) grain_terms = 0.0_wp
    if (par%grain_pe .or. par%gas_grain_energy_exchange) then
       block
         use grain_size_bins_mod,     only : grain_leaf_scale
         use grain_photoelectric_mod, only : grain_photoelectric_leaf
         use gas_grain_collision_mod, only : gas_grain_neutral_cooling
         use dust_temp_mod,           only : t_dust
         real(kind=wp) :: gpe, lgr, lgd, td, s_other, s_pah
         gpe = 0.0_wp;  lgr = 0.0_wp;  lgd = 0.0_wp
         td = t_dust(il)
         if (par%grain_pe) &
            call grain_photoelectric_leaf(il, T, td, nH, ne, nH*xHII, &
                 yHe*nH*xHeII, yHe*nH*xHeIII, gpe, lgr)
         if (par%gas_grain_energy_exchange) then
            call grain_leaf_scale(il, nH, s_other, s_pah)
            lgd = gas_grain_neutral_cooling(T, td, nH*xHI, yHe*nH*xHeI, &
                                            nH*s_other, nH*s_pah)
         end if
         net = net + gpe - lgr - lgd
         if (present(grain_terms)) grain_terms = [gpe, lgr, lgd]
       end block
    end if
  end subroutine net_rate

  !=========================================================================
  ! Returns cell-max AND volume-integrated convergence measures
  ! (par%conv_crit picks which pair gates the iteration):
  !   dx_vol  = sum V |delta x_HII| / sum V x_HII
  !   dte_vol = sum V n_e |delta T_e| / sum V n_e T_e
  ! Each denominator is the larger of its value at the old and at the new
  ! state (ion_balance_mod::larger_state_sum), so dx_vol stays finite, at
  ! most 2 (sum V |delta x| <= sum V x_old + sum V x_new), also when the
  ! ionized volume collapses; max_dte divides by the larger of the old and
  ! the new T_e of the cell and is at most 1.
  ! The n_e weight removes the cells with vanishing heating (deep PDR /
  ! vacuum), whose te_min-pinned oscillation dominates max_dte.
  ! dhe_vol(2), the same measure for helium, which enters the 'vol'
  ! stopping test beside dx_vol (main.f90::composition_converged):
  !   dhe_vol(1) = sum V |delta x_HeI| / sum V (x_HeII + x_HeIII)  He0 <-> He+
  !   dhe_vol(2) = sum V |delta x_HeIII| / sum V x_HeIII      He+ <-> He2+
  ! (ion_balance_mod::helium_change_measures; dhe_vol(2) = -1 where He2+
  ! fills a negligible share of the volume).  drift_vol(3) are the signed
  ! counterparts of dx_vol, dhe_vol(1), dhe_vol(2) (the net change of
  ! x_HII, 1 - x_HeI, x_HeIII over the same denominators), which tell a
  ! moving front from the Monte Carlo floor (fixed_point_distance_mod).
  ! xhi_counts(3): MOCASSIN's measure, leaves with gas, leaves whose x_HI
  ! converged, leaves no packet crossed
  ! (ion_balance_mod::neutral_hydrogen_convergence_count; T_e does not
  ! enter it). Optional dte_signed is the gas-mass weighted temperature
  ! change sum V nH (Tnew - Told) / max(sum V nH Tnew, sum V nH Told,
  ! tinest).  Its weight does not change between iterations, so it averages
  ! to zero over any cycle of leaf states and the window mean on the Monte
  ! Carlo floor is the net drift alone; it sees the temperature only, so a
  ! decaying ionization at fixed T leaves it zero.  Weighting by the new n_e
  ! counts a leaf's rise to a warmer, more ionized state more than its fall
  ! and gives a positive mean on a stationary floor (single-zone clumps that
  ! jump between te_min and the warm root); the change of sum V ne T mixes
  ! in the ionization change.  It is formed leaf by leaf before the leaf is
  ! updated in place.
  !
  ! Two validity counts are printed when not empty: the leaves whose thermal
  ! balance has no root below par%te_max (heating wins there, T is held at
  ! te_max), and, in the on-the-spot mode, the leaves where the He II
  ! on-the-spot photons (par%heii_on_the_spot: the He2+ ground captures and,
  ! unless par%heii_diffuse transports it, the cascade) out-heat the
  ! transported field in gas optically thin at 40.8 eV (tau across the leaf
  ! < 0.01).
  ! There the cascade photons in fact travel on, and depositing their
  ! E - IP (up to ~27 eV each) in the leaf is not what on-the-spot
  ! absorption assumes: in an optically thin He III core it pins T at
  ! te_max (the G2a run, 2026-09-26).  The mode is left as defined;
  ! par%heii_diffuse = .true. transports that cascade alone (channel 5,
  ! heii_cascade_mod::heii_cascade_transported), and 'transported' carries
  ! every recombination photon.
  subroutine gas_thermal_update(max_dx, max_dte, dx_vol, dte_vol, dhe_vol, &
                                drift_vol, xhi_counts, dte_signed, signed_at_max)
    use mpi
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    use rank_sum_mod, only : largest_change_over_ranks
    implicit none
    real(kind=wp), intent(out) :: max_dx, max_dte, dx_vol, dte_vol, dhe_vol(2)
    real(kind=wp), intent(out) :: drift_vol(3)
    integer,       intent(out) :: xhi_counts(3)
    real(kind=wp), intent(out), optional :: dte_signed
    !--- the signed changes of x_HII and of T_e/max(T_e,old, T_e,new) in the
    !--- cells that hold max_dx and max_dte (the 'cell' floor stop)
    real(kind=wp), intent(out), optional :: signed_at_max(2)

    real(kind=wp) :: w
    real(kind=wp) :: max_local(2), signed_local(2)
    integer :: leaf_local(2)
    real(kind=wp) :: sum_local(12), sum_host(12), metrics(9)
    real(kind=wp) :: signed_te_step, mass_te_local(2), mass_te_host(2)
    real(kind=wp) :: flag_local(8), flag_host(8), grain_local(4), grain_host(4)
    logical :: caseA
    type(thermal_measures_type), allocatable :: blocks(:)
    integer :: first, stride, nblock, ib, block_first, block_last, k, ierr

    caseA = trim(par%recombination_continuum) /= 'on_the_spot'
    w     = par%ion_relax
    !--- In-place update: each leaf's new state is stored once its change
    !--- measures are formed; a cell solve reads the state of its own leaf
    !--- only (gas_state_mod, "Where the cell solves run").

    max_local = 0.0_wp
    signed_local = 0.0_wp
    leaf_local = 0
    sum_local = 0.0_wp
    mass_te_local = 0.0_wp
    grain_local = 0.0_wp
    xhi_counts = 0
    !--- the grain terms read T_d and the band field of this iteration
    if (par%grain_pe .or. par%gas_grain_energy_exchange) then
       block
         use dust_temp_mod,           only : dust_temp_compute
         use gas_rates_mod,           only : heat_dust
         use grain_photoelectric_mod, only : grain_field_forget
         call dust_temp_compute(heat_dust)
         call grain_field_forget()
       end block
    end if
    !--- validity counts: gas volume; leaves and volume at te_max; leaves and
    !--- volume where the on-the-spot He II cascade out-heats the field in
    !--- optically thin gas
    flag_local = 0.0_wp
    !--- Cyclic ownership over every rank of MPI_COMM_WORLD (gas_state_mod,
    !--- "Where the cell solves run") mixes cheap boundary-clamped cells with
    !--- expensive bracketed cells, and adding nodes divides the work.
    first  = gas_leaf_owner_first()
    stride = gas_leaf_owner_stride()
    nblock = cell_block_count(first, gas_nleaf, stride)
    allocate(blocks(nblock))
    !$omp parallel do schedule(dynamic, 1) private(ib, block_first, block_last)
    do ib = 1, nblock
       call cell_block_limits(first, gas_nleaf, stride, ib, block_first, block_last)
       call thermal_solve_leaves(block_first, block_last, stride, caseA, w, blocks(ib))
    end do
    !$omp end parallel do
    do ib = 1, nblock
       do k = 1, 2
          if (blocks(ib)%max_change(k) > max_local(k)) then
             max_local(k)    = blocks(ib)%max_change(k)
             signed_local(k) = blocks(ib)%signed_change(k)
             leaf_local(k)   = blocks(ib)%leaf(k)
          end if
       end do
       sum_local     = sum_local     + blocks(ib)%sums
       mass_te_local = mass_te_local + blocks(ib)%mass_te
       grain_local   = grain_local   + blocks(ib)%grain
       flag_local    = flag_local    + blocks(ib)%flags
       xhi_counts    = xhi_counts    + blocks(ib)%xhi_counts
    end do
    deallocate(blocks)

    !--- the maxima of the grid, and the signed change in the leaf of each
    do k = 1, 2
       call largest_change_over_ranks(max_local(k), leaf_local(k), signed_local(k))
    end do
    call MPI_ALLREDUCE(sum_local, sum_host, 12, MPI_DOUBLE_PRECISION, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(flag_local, flag_host, 8, MPI_DOUBLE_PRECISION, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(grain_local, grain_host, 4, MPI_DOUBLE_PRECISION, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    !--- an integer sum is exact and the same on every rank whatever the
    !--- reduction order, so the counts need no broadcast from rank 0
    call MPI_ALLREDUCE(MPI_IN_PLACE, xhi_counts, 3, MPI_INTEGER, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    !--- volume integrals of the grain terms at the solved states, against
    !--- the H/He photoheating by the transported field
    if (mpar%p_rank == 0 .and. (par%grain_pe .or. par%gas_grain_energy_exchange)) &
       write(*,'(a,4es11.3,a,3es10.2)') &
          '                  GRAIN: Sum V [H/He photoheating, photoelectric '// &
          'heating, accretion cooling, neutral gas-grain cooling] =', grain_host, &
          ' (code length^3 erg cm^-3 s^-1); per photoheating', &
          grain_host(2:4)/max(grain_host(1), tinest)
    if (mpar%p_rank == 0 .and. flag_host(1) > 0.0_wp) then
       if (flag_host(6) > 0.0_wp) write(*,'(a,i0)') &
          '                  WARNING: leaves where the temperature root'// &
          ' search reached its 100-step cap: ', nint(flag_host(6))
       if (flag_host(8) > 0.0_wp) write(*,'(a,i0)') &
          '                  WARNING: trial temperatures of the root search'// &
          ' whose ionization fixed point did not meet its tests in 400'// &
          ' iterations (their H - C sign comes from the last iterate): ', &
          nint(flag_host(8), kind=int64)
       if (flag_host(7) > 0.0_wp) write(*,'(a,i0)') &
          '                  WARNING: leaves where the ionization fixed point'// &
          ' at the solved temperature did not meet its tests in 400'// &
          ' iterations (the last iterate is written): ', nint(flag_host(7))
       if (flag_host(2) > 0.0_wp) write(*,'(a,f9.1,a,i0,a,es9.2,a)') &
          '                  NOTE: leaves at te_max = ', par%te_max, &
          ' K, where heating exceeds cooling: ', nint(flag_host(2)), ' (', &
          flag_host(3)/flag_host(1), ' of the gas volume)'
       if (flag_host(4) > 0.0_wp) then
          write(*,'(a,i0,a,es9.2,a)') &
             '                  NOTE: leaves where the on-the-spot He II'// &
             ' recombination photons out-heat the field in gas thin at'// &
             ' 40.8 eV (tau_leaf < 0.01), so that they leave the leaf, which'// &
             ' on-the-spot absorption does not describe: ', nint(flag_host(4)), &
             ' (', flag_host(5)/flag_host(1), ' of the gas volume)'
          if (par%heii_diffuse) then
             write(*,'(a)') '                        (the cascade is'// &
                ' transported; these are the He2+ ground captures, which'// &
                ' recombination_continuum = ''transported'' also carries)'
          else
             write(*,'(a)') '                        (heii_diffuse = .true.'// &
                ' transports the cascade, recombination_continuum ='// &
                ' ''transported'' every recombination photon)'
          end if
       end if
    end if
    max_dx  = max_local(1)
    max_dte = max_local(2)
    dx_vol  = sum_host(1) / max(larger_state_sum(sum_host(2), sum_host(9)), tinest)
    dte_vol = sum_host(3) / max(sum_host(4), sum_host(12), tinest)
    call MPI_ALLREDUCE(mass_te_local, mass_te_host, 2, MPI_DOUBLE_PRECISION, &
                       MPI_SUM, MPI_COMM_WORLD, ierr)
    signed_te_step = mass_te_host(1) / max(mass_te_host(2), tinest)
    dhe_vol = helium_change_measures(sum_host(5:8), sum_host(10:11))
    drift_vol = signed_change_measures(sum_host([9, 2, 10, 6, 11, 8]), dhe_vol)

    !--- every rank's copy completed
    call gas_state_update_end(.true.)

    !--- The metrics are reduced over MPI_COMM_WORLD; global rank 0's copy is
    !--- broadcast so that every rank makes the same loop-exit decision
    !--- whatever the reduction algorithm returns on each.
    metrics = [max_dx, max_dte, dx_vol, dte_vol, dhe_vol(1), dhe_vol(2), &
               drift_vol(1), drift_vol(2), drift_vol(3)]
    call MPI_BCAST(metrics, 9, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    max_dx  = metrics(1)
    max_dte = metrics(2)
    dx_vol  = metrics(3)
    dte_vol = metrics(4)
    dhe_vol = metrics(5:6)
    drift_vol = metrics(7:9)
    call MPI_BCAST(signed_te_step, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    if (present(dte_signed)) dte_signed = signed_te_step
    if (present(signed_at_max)) signed_at_max = signed_local
  end subroutine gas_thermal_update

  !=========================================================================
  ! The thermal and ionization solve of the leaves first, first+stride, ...
  ! <= last, each stored over its old state once its change measures are
  ! added to m.  A leaf's solve reads the state of that leaf only, so several
  ! threads may run this for different leaves at once.
  !=========================================================================
  subroutine thermal_solve_leaves(first, last, stride, caseA, w, m)
    use cellinfo_mod, only : leaf_volume, leaf_extent
    use photo_xsec, only : sigma_HI, sigma_HeI
    integer,       intent(in) :: first, last, stride
    logical,       intent(in) :: caseA
    real(kind=wp), intent(in) :: w                    ! par%ion_relax
    type(thermal_measures_type), intent(inout) :: m

    real(kind=wp) :: nH, ne, xHI, xHeI, xHeII, xHeIII, vol, xHII
    !--- the new state of the leaf, stored over the old one after its measures
    real(kind=wp) :: xHI_new, xHII_new, xHeI_new, xHeII_new, xHeIII_new, ne_new, te_new
    real(kind=wp) :: dcell, t0, ta, tb, dir, du, net_lo, net_mid, te
    logical :: bracketed, ion_settled, trial_settled, root_found
    real(kind=wp) :: ua, ub, uc, fa, fb, fc, ustep, uprev, tol1, um, p, q, r, sr
    !--- root tolerance on ln T: the bracket |ln T_hi - ln T_lo| that the
    !--- former bisection reached (T_hi/T_lo - 1 < 1e-5)
    real(kind=wp), parameter :: LNT_TOL = 1.0e-5_wp
    !--- first and largest step of the bracket search in ln T
    real(kind=wp), parameter :: LNT_FIRST_STEP = 0.05_wp, LNT_MAX_STEP = 0.1_wp
    real(kind=wp) :: h_star, h_ots, tau_leaf, gterm(3)
    real(kind=wp) :: t_last       ! the trial temperature that xHI .. ne belong to
    real(kind=wp), parameter :: E_HEII_LYA = 40.813_wp, TAU_THIN = 1.0e-2_wp
    logical :: at_te_max
    integer :: il, it

    do il = first, last, stride
       nH = gas_nH(il)
       if (nH <= 0.0_wp) then
          gas_ne(il) = 0.0_wp
          cycle
       end if

       !--- root in log T; ionization re-solved at each trial T.
       xHI = gas_xHI(il);  xHII = gas_xHII(il)
       xHeI = gas_xHeI(il);  xHeII = gas_xHeII(il);  xHeIII = gas_xHeIII(il)
       !--- The stable root reached from the leaf's present temperature:
       !--- start at T0 = gas_Te projected into [te_min, te_max] and step in
       !--- ln T in the direction of dT/dt (up where heating wins, down where
       !--- cooling wins) to the first sign change of H - C; Brent's method
       !--- then refines that bracket.  Where the gas is thermally bistable
       !--- (two stable roots, e.g., at an ionization front), this keeps the
       !--- branch the gas is on.  The step starts at LNT_FIRST_STEP and
       !--- doubles up to LNT_MAX_STEP: two crossings closer together than
       !--- that (a stable branch narrower than about 10 % in T) can be
       !--- stepped over.  T0 is the previous solution, or te_start (or the
       !--- restart temperature) in the first gas update, which therefore
       !--- also picks the branch there.  No sign change before a bound
       !--- clamps T exactly at that bound.
       t0 = min(max(gas_Te(il), par%te_min), par%te_max)
       call net_rate(il, t0, caseA, xHI, xHII, xHeI, xHeII, xHeIII, ne, net_lo, &
                     h_star, h_ots, gterm, trial_settled)
       t_last = t0
       call check_trial(il, t0, net_lo, trial_settled)
       at_te_max = .false.
       bracketed = .false.
       if (net_lo == 0.0_wp) then
          te = t0
       else
          dir = sign(1.0_wp, net_lo)
          ta = t0;  ua = log(t0);  fa = net_lo
          du = LNT_FIRST_STEP
          do
             !--- the next trial, exactly at the bound when the step reaches it
             if (dir > 0.0_wp) then
                tb = min(exp(ua + du), par%te_max)
             else
                tb = max(exp(ua - du), par%te_min)
             end if
             if (tb == ta) exit                     ! already at the bound
             ub = log(tb)
             call net_rate(il, tb, caseA, xHI, xHII, xHeI, xHeII, xHeIII, ne, fb, &
                           h_star, h_ots, gterm, trial_settled)
             t_last = tb
             call check_trial(il, tb, fb, trial_settled)
             if (fb == 0.0_wp .or. (fb > 0.0_wp .neqv. fa > 0.0_wp)) then
                bracketed = .true.
                exit
             end if
             ta = tb;  ua = ub;  fa = fb
             if (tb == par%te_min .or. tb == par%te_max) exit
             du = min(2.0_wp*du, LNT_MAX_STEP)
          end do
          if (.not. bracketed) then
             te = ta                                ! clamped at the bound
             at_te_max = dir > 0.0_wp
          else if (fb == 0.0_wp) then
             te = tb
          else
          !--- Brent's method on u = ln T inside the bracket [ua, ub]:
          !--- inverse quadratic or secant steps, a bisection step whenever
          !--- they would not shrink it fast enough (Brent 1973, ch. 4), to
          !--- a bracket of LNT_TOL in ln T.
          uc = ua;  fc = fa;  ustep = ub - ua;  uprev = ustep
          root_found = .false.
          do it = 1, 100
             if ((fb > 0.0_wp .and. fc > 0.0_wp) .or. (fb < 0.0_wp .and. fc < 0.0_wp)) then
                uc = ua;  fc = fa;  ustep = ub - ua;  uprev = ustep
             end if
             if (abs(fc) < abs(fb)) then
                ua = ub;  ub = uc;  uc = ua
                fa = fb;  fb = fc;  fc = fa
             end if
             tol1 = 2.0_wp*epsilon(1.0_wp)*abs(ub) + 0.5_wp*LNT_TOL
             um = 0.5_wp*(uc - ub)
             if (abs(um) <= tol1 .or. fb == 0.0_wp) then
                root_found = .true.
                exit
             end if
             if (abs(uprev) >= tol1 .and. abs(fa) > abs(fb)) then
                sr = fb/fa
                if (ua == uc) then
                   p = 2.0_wp*um*sr;  q = 1.0_wp - sr
                else
                   q = fa/fc;  r = fb/fc
                   p = sr*(2.0_wp*um*q*(q - r) - (ub - ua)*(r - 1.0_wp))
                   q = (q - 1.0_wp)*(r - 1.0_wp)*(sr - 1.0_wp)
                end if
                if (p > 0.0_wp) q = -q
                p = abs(p)
                if (2.0_wp*p < min(3.0_wp*um*q - abs(tol1*q), abs(uprev*q))) then
                   uprev = ustep;  ustep = p/q
                else
                   ustep = um;  uprev = ustep
                end if
             else
                ustep = um;  uprev = ustep
             end if
             ua = ub;  fa = fb
             if (abs(ustep) > tol1) then
                ub = ub + ustep
             else
                ub = ub + sign(tol1, um)
             end if
             t_last = exp(ub)
             call net_rate(il, t_last, caseA, xHI, xHII, xHeI, xHeII, xHeIII, ne, fb, &
                           h_star, h_ots, gterm, trial_settled)
             call check_trial(il, t_last, fb, trial_settled)
          end do
          if (.not. root_found) m%flags(6) = m%flags(6) + 1.0_wp
          te = exp(ub)
          end if
       end if
       !--- final consistent state at te, unless the last trial left it (an
       !--- unsettled trial goes on from its last iterate)
       if (te == t_last .and. trial_settled) then
          ion_settled = trial_settled
       else
          call net_rate(il, te, caseA, xHI, xHII, xHeI, xHeII, xHeIII, ne, net_mid, &
                        h_star, h_ots, gterm, ion_settled)
       end if
       if (.not. ion_settled) m%flags(7) = m%flags(7) + 1.0_wp
       vol = leaf_volume(il)
       m%grain(1) = m%grain(1) + vol*h_star
       m%grain(2:4) = m%grain(2:4) + vol*gterm
       m%flags(1) = m%flags(1) + vol
       if (at_te_max) then
          m%flags(2) = m%flags(2) + 1.0_wp
          m%flags(3) = m%flags(3) + vol
       end if
       if (h_ots > h_star) then
          tau_leaf = leaf_extent(il)*par%distance2cm*nH &
                     *(xHI*sigma_HI(E_HEII_LYA) &
                       + par%abund_He*xHeI*sigma_HeI(E_HEII_LYA))
          if (tau_leaf < TAU_THIN) then
             m%flags(4) = m%flags(4) + 1.0_wp
             m%flags(5) = m%flags(5) + vol
          end if
       end if

       !--- under-relaxation on x (both hydrogen fractions, each to its own
       !--- precision); te taken directly.
       xHI_new   = under_relaxed(gas_xHI(il), xHI, w)
       xHII_new  = under_relaxed(gas_xHII(il), xHII, w)
       xHeI_new  = under_relaxed(gas_xHeI(il), xHeI, w)
       xHeII_new = under_relaxed(gas_xHeII(il), xHeII, w)
       xHeIII_new = under_relaxed(gas_xHeIII(il), xHeIII, w)
       ne_new = nH * (xHII_new + par%abund_He*(xHeII_new + 2.0_wp*xHeIII_new))
       !--- metal electrons in the WRITTEN state too (the solve already
       !--- had them in its closure; the state n_e drives the n-level
       !--- excitation and the outputs — in the PDR zone it IS the
       !--- metal contribution, n_e ~ A_C n_H).  Charge neutrality is
       !--- re-solved at the under-relaxed H/He fractions and at the newly
       !--- solved te (the temperature the state is written at), seeded
       !--- from the n_e the cell solve converged to.
       if (par%metal_ne .and. par%use_metals) then
          block
            use species_mod, only : n_elements
            if (n_elements > 0) ne_new = &
               charge_neutrality_ne(il, te, nH, ne_new, xHI_new, xHII_new, ne)
          end block
       end if
       te_new = te
       call neutral_hydrogen_convergence_count(gas_xHI(il), xHI_new, &
                                               packet_crossed_leaf(il), &
                                               m%xhi_counts)
       !--- the cell maxima and the signed change of the cell that holds
       !--- each of them (signed_at_max)
       dcell = xHII_new - gas_xHII(il)
       if (abs(dcell) > m%max_change(1)) then
          m%max_change(1) = abs(dcell);  m%signed_change(1) = dcell;  m%leaf(1) = il
       end if
       dcell = (te_new - gas_Te(il))/max(te_new, gas_Te(il))
       if (abs(dcell) > m%max_change(2)) then
          m%max_change(2) = abs(dcell);  m%signed_change(2) = dcell;  m%leaf(2) = il
       end if
       m%sums(1) = m%sums(1) + vol*abs(xHII_new - gas_xHII(il))
       m%sums(2) = m%sums(2) + vol*xHII_new
       m%sums(3) = m%sums(3) &
                    + vol*ne_new*abs(te_new - gas_Te(il))
       m%sums(4) = m%sums(4) + vol*ne_new*te_new
       m%sums(5) = m%sums(5) + vol*abs(xHeI_new - gas_xHeI(il))
       m%sums(6) = m%sums(6) + vol*(xHeII_new + xHeIII_new)
       m%sums(7) = m%sums(7) + vol*abs(xHeIII_new - gas_xHeIII(il))
       m%sums(8) = m%sums(8) + vol*xHeIII_new
       m%sums(9)  = m%sums(9)  + vol*(xHII_new - gas_xHII(il))
       m%sums(10) = m%sums(10) + vol*(gas_xHeI(il) - xHeI_new)
       m%sums(11) = m%sums(11) + vol*(xHeIII_new - gas_xHeIII(il))
       m%sums(12) = m%sums(12) + vol*gas_ne(il)*gas_Te(il)
       m%mass_te(1) = m%mass_te(1) + vol*nH*(te_new - gas_Te(il))
       m%mass_te(2) = m%mass_te(2) + vol*nH*max(te_new, gas_Te(il))
       !--- the measures of this leaf are formed: its new state replaces the old
       gas_xHI(il) = xHI_new;  gas_xHII(il) = xHII_new
       gas_xHeI(il) = xHeI_new;  gas_xHeII(il) = xHeII_new;  gas_xHeIII(il) = xHeIII_new
       gas_ne(il) = ne_new;  gas_Te(il) = te_new
    end do
  contains

    !--- a trial value of H - C must be finite to give a sign; a trial whose
    !--- ionization fixed point did not settle is counted (flag 8)
    subroutine check_trial(il, T, net, settled)
      integer,       intent(in) :: il
      real(kind=wp), intent(in) :: T, net
      logical,       intent(in) :: settled
      character(len=160) :: msg
      if (.not. finite_number(net)) then
         write(msg,'(a,i0,a,es12.5,a)') 'gas_thermal_update: nonfinite heating - cooling in leaf ', &
              il, ' at T = ', T, ' K'
         call abort_run(trim(msg))
      end if
      if (.not. settled) m%flags(8) = m%flags(8) + 1.0_wp
    end subroutine check_trial

  end subroutine thermal_solve_leaves

end module thermal_mod
