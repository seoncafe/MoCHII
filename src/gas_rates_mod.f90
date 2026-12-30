module gas_rates_mod
!---------------------------------------------------------------------------
! MoCHII: photoionization and photoheating rate integrals.
!
! Each transported packet scores its path against the cross sections at its own
! photon energy (ion_score_mod), so the rate integrals
!     Gamma_i = Int 4 pi J_nu sigma_i(E) dnu / (h nu)          [s^-1]
!     H_i     = Int 4 pi J_nu sigma_i(E) dnu (1 - E_th,i/E)    [erg/s]
! per particle of species i (i = HI, HeI, HeII) are accumulated continuously
! rather than reconstructed from a binned tally.  gas_rates_compute has the
! reduced path sums normalized by the leaf volume, adds the trapped 584 A H
! rates, and hands the combined coefficients to the solver.  The
! ionizing-band tally jt_ion_sum(inu, il) supplies diagnostics and dust physics,
! and is written out
! with par%jnu_output as J_nu = jt_ion_sum / (4 pi V_leaf dnu distance2cm^2)
! [erg/s/cm^2/Hz/sr]; without it (and without the SEDust emission and the grain
! charge distribution of par%grain_pe, which also read it) the tally is not
! kept at all.
!
! gas_rates_write writes '<base>_rates.<ext>': Gamma / heating arrays,
! J_nu(nnu, nleaf) with par%jnu_output, the energy grid, and leaf centers.
!---------------------------------------------------------------------------
  use define
  use octree_mod,   only : amr_grid, leaf_of_row
  use leaf_image_mod, only : leaf_part_size, write_leaf_array
  use cellinfo_mod, only : leaf_volume, leaf_extent, write_leaf_size, write_leaf_centers, &
                           write_medium_keywords
  use jtally_mod,   only : jt_ion_sum
  use ion_band_mod, only : ion_e, ion_de, ion_dnu, nnu_band, source_luminosity
  use ion_score_mod, only : gamma_HI, gamma_HeI, gamma_HeII, heat_HI, heat_HeI, &
                            heat_HeII, photoelectron_deposition
  implicit none
  private

  public :: gas_rates_compute, gas_rates_write
  public :: gamma_HI, gamma_HeI, gamma_HeII, heat_HI, heat_HeI, heat_HeII
  public :: heat_dust
  public :: run_converged, run_iters, run_final_dx, run_final_dte, run_stop_reason
  public :: run_state_solved_in_field
  public :: secondary_ionization

  !--- The photoionization rates gamma_* [s^-1] and photoheating rates heat_*
  !--- [erg/s] of a particle of H I, He I, He II are rows of
  !--- ion_score_mod::leaf_rates, the same on every rank.
  !---
  !--- Secondary ionization by fast photoelectrons (par%use_sec_ion;
  !--- photoelectron_degradation_mod): photoelectron_deposition is the
  !--- photoelectron energy deposition rate above E_SECONDARY [erg/s of an
  !--- absorber particle], row (a-1)*N_EDEP + k for energy node k and absorber
  !--- a = H I, He I, He II.  Summed over k it is the part of heat_* whose
  !--- photoelectrons exceed E_SECONDARY.  It depends
  !--- on the radiation field only; the partition at the gas state is applied
  !--- by secondary_ionization, inside the cell solve.  Metals are not
  !--- partitioned: they are trace absorbers, and their photoelectron energy is
  !--- all heat.
  !--- EUV/FUV grain heating [erg s^-1 cm^-3]: the ionizing-band part of the
  !--- grain heating integral that the dust SED band misses;
  !--- consumed by the SEDust stage later.
  real(kind=wp), allocatable :: heat_dust(:)

  !--- convergence state of the gas iteration, set by main.f90 after the
  !--- loop (and for each iterate written under par%rates_write_interval)
  !--- and written to the rates-file header so an unconverged run is
  !--- self-documenting (the iteration can hit the cap without converging).
  logical       :: run_converged = .false.
  character(len=96) :: run_stop_reason = 'not converged (input state; no gas iteration)'
  integer       :: run_iters     = 0
  real(kind=wp) :: run_final_dx  = 0.0_wp
  real(kind=wp) :: run_final_dte = 0.0_wp
  !--- .true. when the written gas state was solved in the written field
  !--- (main.f90, final pass and final solve), so H, He, T_e, n_e and the
  !--- metal stages are the solution of the written rates; the field is the
  !--- transport of the state one solve earlier, run_final_dx/_dte apart.
  !--- .false. for rates-only runs (par%gas_niter < 1): the written state
  !--- is the input state.
  logical       :: run_state_solved_in_field = .false.

contains

  !=========================================================================
  subroutine gas_rates_compute()
    use ion_score_mod,      only : rates_from_path_sums
    use diffuse_mod,        only : diffuse_apply_hei_584
    use hei_metastable_mod, only : hei_phi3_update
    implicit none
    integer  :: nleaf

    nleaf = amr_grid%nleaf
    !--- heat_dust stays private: the dust emission transport adds the
    !--- reabsorbed infrared to it on every rank.  It exists only in a run
    !--- with dust (define::dust_opacity_used); every reader and writer is
    !--- behind par%ion_add_dust, so a run without dust holds no array.
    if (dust_opacity_used()) then
       if (allocated(heat_dust)) then
          if (size(heat_dust) /= nleaf) deallocate(heat_dust)
       end if
       if (.not. allocated(heat_dust)) allocate(heat_dust(nleaf))
       heat_dust = 0.0_wp
    end if

    !--- The reduced path sums at the packet energies become the rates of H, He
    !--- and the metals.  jt_ion_sum supplies spectral diagnostics and dust
    !--- physics only.
    call rates_from_path_sums()
    call diffuse_apply_hei_584(gamma_HI, heat_HI)
    call hei_phi3_update()
    if (par%ion_add_dust) then
       block
         use ion_score_mod, only : ion_score_apply_dust_heat
         call ion_score_apply_dust_heat(heat_dust)
       end block
    end if
  end subroutine gas_rates_compute

  !=========================================================================
  ! Secondary ionization at the gas state of leaf il (par%use_sec_ion):
  !   x = n_e/(n_H + n_He) and the neutral densities n_HI, n_HeI of the
  !   CURRENT iterate of the cell solve, n_HeII the He II absorber density.
  ! Returns the secondary photoionization rates dgHI, dgHeI [s^-1 per target
  ! particle], added to Gamma_HI, Gamma_HeI in the balance, and the heat each
  ! absorber particle does NOT deposit, dhHI, dhHeI, dhHeII [erg/s], taken
  ! off heat_* in the thermal sum:
  !   dh_a  = Sum_k [1 - f_heat(k)] edep(k,a),
  !   dg_t  = Sum_k c_t(k) Sum_a n_a edep(k,a) / E_th,t .
  ! Energy is conserved node by node: n_HI c_HI + n_HeI c_HeI = f_ion(k)
  ! <= 1 - f_heat(k), the rest being excitation that escapes as lines.
  !=========================================================================
  subroutine secondary_ionization(il, x, nHI, nHeI, nHeII, dgHI, dgHeI, &
                                  dhHI, dhHeI, dhHeII)
    use photoelectron_degradation_mod, only : N_EDEP, photoelectron_partition
    implicit none
    integer,       intent(in)  :: il
    real(kind=wp), intent(in)  :: x, nHI, nHeI, nHeII
    real(kind=wp), intent(out) :: dgHI, dgHeI, dhHI, dhHeI, dhHeII
    real(kind=wp) :: fh(N_EDEP), cHI(N_EDEP), cHeI(N_EDEP), dep(N_EDEP)
    real(kind=wp) :: edep(N_EDEP,3)

    call photoelectron_partition(x, nHI, nHeI, fh, cHI, cHeI)
    edep = reshape(photoelectron_deposition(:,il), [N_EDEP, 3])
    dep  = nHI*edep(:,1) + nHeI*edep(:,2) + nHeII*edep(:,3)
    dgHI   = sum(cHI *dep)/(eth_HI *ev2erg)
    dgHeI  = sum(cHeI*dep)/(eth_HeI*ev2erg)
    dhHI   = sum((1.0_wp - fh)*edep(:,1))
    dhHeI  = sum((1.0_wp - fh)*edep(:,2))
    dhHeII = sum((1.0_wp - fh)*edep(:,3))
  end subroutine secondary_ionization

  !=========================================================================
  !--- iterate = .true. (main.f90, par%rates_write_interval) writes the
  !--- state of the gas iteration in progress to <base>_rates_iterate: it is
  !--- written to a temporary name and renamed over the previous iterate
  !--- only once complete.  The header then records CONVERGD F, STATESOL F
  !--- and the iteration count, so restart_file can resume from it.
  subroutine gas_rates_write(iterate)
    use iofile_mod
    use utility, only : abort_run
    implicit none
    logical, intent(in), optional :: iterate
    type(io_file_type) :: file
    character(len=PATH_LEN) :: filename, partname
    logical :: write_iterate
    integer :: cmdstat, exitstat
    real(kind=wp), allocatable :: jnu(:,:)
    real(kind=wp) :: energy_emitted, energy_absorbed, energy_escaped, energy_lost
    integer :: status, il, inu, ic, nleaf, first, n, i

    ! The final transport of a rates-only run does not refresh the metal
    ! opacity. Publish the fractions for its newly written rates here.
    ! A solved state or iteration checkpoint has already refreshed them.
    if (par%use_metals .and. par%gas_niter < 1) then
       block
         use species_mod, only : species_stage_cache_refresh
         call species_stage_cache_refresh()
       end block
    end if

    if (mpar%p_rank /= 0) return
    nleaf = amr_grid%nleaf

    write_iterate = .false.
    if (present(iterate)) write_iterate = iterate
    status = 0
    if (write_iterate) then
       filename = trim(par%base_name)//'_rates_iterate'// &
                  trim(io_file_extension(par%file_format))
       partname = trim(par%base_name)//'_rates_iterate_part'// &
                  trim(io_file_extension(par%file_format))
    else
       filename = trim(par%base_name)//'_rates'// &
                  trim(io_file_extension(par%file_format))
       partname = filename
    end if
    call io_open_new(file, trim(partname), status)

    call write_leaf_array(file, gamma_HI, status)
    call io_put_keyword(file,'EXTNAME','Gamma_HI','H I photoionization rate [s^-1]',status)
    call io_put_keyword(file,'NNU_ION', par%nnu_ion, 'ionizing energy-bin count', status)
    call io_put_keyword(file,'NNU_BAND', nnu_band, 'total band bins (ionizing+FUV)', status)
    call io_put_keyword(file,'EION_MIN',par%eion_min,'band lower edge [eV]',    status)
    call io_put_keyword(file,'EION_MAX',par%eion_max,'band upper edge [eV]',    status)
    call io_put_keyword(file,'TOT_LUM', par%luminosity,'source luminosity scale [erg/s]',status)
    call io_put_keyword(file,'LUMREF',trim(par%luminosity_reference),'source normalization reference',status)
    !--- GRIDTYPE and DIST_CM on this first image, where restart_file reads
    !--- them (previous_state_mod), and the clump-medium keywords
    call write_medium_keywords(file, status)
    call io_put_keyword(file,'nphotons',par%no_photons, 'number of photons',    status)
    if (par%add_fuv) then
       call io_put_keyword(file,'EFUV_MIN',par%efuv_min,'FUV extension lower edge [eV]', status)
       call io_put_keyword(file,'FUVSAMP', trim(par%fuv_sampling), &
          'FUV packets: separate stratum or one CDF', status)
       if (trim(par%fuv_sampling) == 'separate') &
          call io_put_keyword(file,'NPHOTFUV',par%no_photons_fuv, &
             'FUV-stratum packets per pass', status)
    end if
    call io_put_keyword(file,'CONVERGD',run_converged,trim(run_stop_reason),status)
    call io_put_keyword(file,'NITERDON',run_iters,   'gas iterations run',      status)
    call io_put_keyword(file,'FINALDX', run_final_dx, 'last-solve max|delta x_HII|', status)
    call io_put_keyword(file,'FINALDTE',run_final_dte,'last-solve max|delta Te|/Te', status)
    call io_put_keyword(file,'STATESOL', run_state_solved_in_field, &
       'written state solved in the written field', status)
    !--- provenance of the spectral model behind these rates: packet energies
    !--- were sampled continuously from each source's spectrum, so the spectral
    !--- bins below carry the diagnostic spectrum only.
    call io_put_keyword(file,'IONEMODE','continuous', &
       'ionizing packet energy sampling', status)
    call io_put_keyword(file,'CDFRTOL', par%source_cdf_tol, &
       'source sampler relative tolerance', status)
    call io_put_keyword(file,'NUBINUSE','diagnostic_only', &
       'role of ionizing spectral bins', status)
    call io_put_keyword(file,'ENRGSAMP',trim(par%launch_sequence), &
       'energy/source sampling sequence', status)
    block
      use ion_score_mod, only : ion_score_energy_totals
      call ion_score_energy_totals(energy_emitted, energy_absorbed, &
                                   energy_escaped, energy_lost)
    end block
    !--- the physical totals of the pass (ion_score_mod): L_ESC is the direct
    !--- transmission plus the dust-scattered flights that leave the grid,
    !--- L_LOST the weight of walks that ended without leaving the nebula
    !--- (normally 0), and L_ABS = L_EMIT - L_ESC - L_LOST.
    call io_put_keyword(file,'L_EMIT',energy_emitted, &
       'all transported packets: star, FUV, diffuse',status)
    call io_put_keyword(file,'L_ABS',energy_absorbed, &
       'absorbed: L_EMIT - L_ESC - L_LOST',status)
    call io_put_keyword(file,'L_ESC',energy_escaped, &
       'escaped: direct + scattered out of grid',status)
    call io_put_keyword(file,'L_LOST',energy_lost, &
       'lost in walks (step cap, slab re-entry)',status)
    if (trim(par%diffuse_launch) == 'absorption_reemission') then
       block
         use ion_score_mod, only : ion_score_reemission_totals, ion_score_interaction_energy_totals
         use diffuse_mod, only : diffuse_nphot, diffuse_nominal_packet_lum, reemission_field_valid
         real(kind=wp) :: re, leafem, netabs, src, launched, ext, trans, dep, roul, cesc, clost, gas, dust
         call ion_score_reemission_totals(re, leafem, netabs)
         call ion_score_interaction_energy_totals(src, launched, ext, trans, dep, roul, cesc, clost, gas, dust)
         call io_put_keyword(file,'DIFLAUNC',trim(par%diffuse_launch), &
              'diffuse emission position rule',status)
         call io_put_keyword(file,'L_REEMIT',re, &
              'gas re-emission [erg/s]',status)
         call io_put_keyword(file,'L_LEAFEM',leafem, &
              'explicit leaf emission [erg/s]',status)
         call io_put_keyword(file,'L_NETABS',netabs, &
              'L_ABS minus L_REEMIT [erg/s]',status)
         call io_put_keyword(file,'L_SRCEMT',src, &
              'launched sources [erg/s]',status)
         call io_put_keyword(file,'L_DIREMT',launched, &
              'sources plus explicit emission [erg/s]',status)
         call io_put_keyword(file,'L_EXTING',ext, &
              'extinguished direct light [erg/s]',status)
         call io_put_keyword(file,'L_TRANS',trans, &
              'direct transmitted light [erg/s]',status)
         call io_put_keyword(file,'L_DEPOS',dep, &
              'signed net event deposition [erg/s]',status)
         call io_put_keyword(file,'L_ROULET',roul, &
              'signed roulette correction [erg/s]',status)
         call io_put_keyword(file,'L_CESC',cesc, &
              'continued escaping light [erg/s]',status)
         call io_put_keyword(file,'L_CLOST',clost, &
              'continued lost light [erg/s]',status)
         call io_put_keyword(file,'L_GASEVT',gas, &
              'gas event absorption [erg/s]',status)
         call io_put_keyword(file,'L_DUSTEVT',dust, &
              'dust event absorption [erg/s]',status)
         call io_put_keyword(file,'NLEAFEM',diffuse_nphot,'explicit leaf packet count',status)
         call io_put_keyword(file,'LPACKREF',diffuse_nominal_packet_lum,'reference packet luminosity [erg/s]',status)
         call io_put_keyword(file,'REVALID',reemission_field_valid,'previous field used for re-emission',status)
       end block
    end if
    if (trim(par%launch_sequence) == 'sobol') &
       call io_put_keyword(file,'QMCSEED',par%qmc_seed,'Sobol scramble seed',status)
    call write_leaf_array(file, gamma_HeI, status)
    call io_put_keyword(file,'EXTNAME','Gamma_HeI','He I photoionization rate [s^-1]',status)
    call write_leaf_array(file, gamma_HeII, status)
    call io_put_keyword(file,'EXTNAME','Gamma_HeII','He II photoionization rate [s^-1]',status)
    call write_leaf_array(file, heat_HI, status)
    call io_put_keyword(file,'EXTNAME','Heat_HI','H I photoheating [erg/s per HI]',status)
    call write_leaf_array(file, heat_HeI, status)
    call io_put_keyword(file,'EXTNAME','Heat_HeI','He I photoheating [erg/s per HeI]',status)
    call write_leaf_array(file, heat_HeII, status)
    call io_put_keyword(file,'EXTNAME','Heat_HeII','He II photoheating [erg/s per HeII]',status)
    if (par%ion_add_dust) then
       call write_leaf_array(file, heat_dust, status)
       !--- with par%dust_emis_transport this carries the reabsorbed thermal
       !--- infrared as well as the transported EUV/FUV band.
       call io_put_keyword(file,'EXTNAME','Heat_dust','grain heating [erg/s/cm^3]',status)
       block
         use dust_temp_mod, only : t_dust
         if (allocated(t_dust)) then
            call write_leaf_array(file, t_dust, status)
            call io_put_keyword(file,'EXTNAME','T_dust', &
                 'equilibrium mixture dust temperature [K]',status)
         end if
       end block
    end if

    !--- J_nu(nnu, nleaf) [erg/s/cm^2/Hz/sr], with par%jnu_output only
    !--- (the tally is not kept otherwise; jtally_mod::jtally_ion_needed)
    if (par%jnu_output) then
       allocate(jnu(nnu_band, min(leaf_part_size(nnu_band), nleaf)))
       call io_create_image(file, [nnu_band, nleaf], status)
       do first = 1, nleaf, leaf_part_size(nnu_band)
          n = min(leaf_part_size(nnu_band), nleaf-first+1)
          !$omp parallel do schedule(static) private(i, il, inu)
          do i = 1, n
             il = leaf_of_row(first+i-1)
             do inu = 1, nnu_band
                jnu(inu,i) = jt_ion_sum(inu,il) / (fourpi * leaf_volume(il) &
                             * ion_dnu(inu) * par%distance2cm**2)
             end do
          end do
          !$omp end parallel do
          call io_write_image_part(file, [nnu_band, nleaf], [1, first], [nnu_band, n], jnu, status)
       end do
       call io_put_keyword(file,'EXTNAME','J_nu','J(nu,leaf) [erg/s/cm^2/Hz/sr]',status)
       deallocate(jnu)
    end if

    !--- ionization structure (fixed initialization when gas_niter = 0).
    block
      use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                                gas_xHeIII, gas_ne, gas_Te
      call write_leaf_array(file, gas_xHI(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','x_HI','n_HI/n_H per leaf',status)
      !--- x_HII beside x_HI, to its own relative precision (beyond the
      !--- ionization front 1 - x_HI does not represent it)
      call write_leaf_array(file, gas_xHII(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','x_HII','n_HII/n_H per leaf',status)
      call write_leaf_array(file, gas_xHeI(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','x_HeI','n_HeI/n_He per leaf',status)
      call write_leaf_array(file, gas_xHeII(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','x_HeII','n_HeII/n_He per leaf',status)
      !--- x_HeIII to its own relative precision (1 - x_HeI - x_HeII is
      !--- rounding where He2+ is scarce)
      call write_leaf_array(file, gas_xHeIII(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','x_HeIII','n_HeIII/n_He per leaf',status)
      !--- the hydrogen density, 0 in vacuum (the same block, name and
      !--- meaning as n_H in <base>_emis): restart_file tells vacuum from
      !--- gas with it (previous_state_mod)
      call write_leaf_array(file, gas_nH(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','n_H','H density [cm^-3]',status)
      call write_leaf_array(file, gas_ne(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','n_e','electron density [cm^-3]',status)
      call write_leaf_array(file, gas_Te(1:nleaf), status)
      call io_put_keyword(file,'EXTNAME','T_e','electron temperature [K]',status)
      !--- He I 2^3S photoionization rate of the last transport pass: the
      !--- 2^3S population behind the He I diffuse channel of the next pass
      !--- reads it before that pass's own transport, so restart_file
      !--- restores it (previous_state_mod)
      if (par%hei_metastable_coupling) then
         block
           use hei_metastable_mod, only : hei_phi3_rates
           call write_leaf_array(file, hei_phi3_rates(), status)
         end block
         call io_put_keyword(file,'EXTNAME','Phi_HeI_23S', &
              'He I 2^3S photoionization rate [s^-1]',status)
      end if
      !--- clump medium: the H I photoionization optical depth along the
      !--- diameter at the Lyman edge on the written state,
      !---   Tau_LyEdge = 2 r_c distance2cm n_H x_HI sigma_HI(eth_HI).
      !--- A clump is one uniform zone; where this is >> 1 the stellar
      !--- field is absorbed in a skin, and the single-zone state averages an
      !--- ionized skin and a neutral core (md/CLUMP_MEDIUM_PLAN_2026-12-03.md,
      !--- Section 8, limit 1).  A diagnostic: restart_file does not read it.
      if (amr_grid%clump) then
         block
           use photo_xsec, only : sigma_HI
           real(kind=wp) :: sigma_edge
           real(kind=wp), allocatable :: tau_edge(:)
           allocate(tau_edge(nleaf))
           sigma_edge = sigma_HI(eth_HI)
           do il = 1, nleaf
              tau_edge(il) = leaf_extent(il)*par%distance2cm*gas_nH(il)*gas_xHI(il)*sigma_edge
           end do
           call write_leaf_array(file, tau_edge, status)
         end block
         call io_put_keyword(file,'EXTNAME','Tau_LyEdge', &
              'H I tau(13.598 eV) on diameter; >>1: unresolved',status)
      end if
    end block

    !--- absorption ledger by leaf (par%absorption_ledger): photons/s absorbed
    !--- by H0, He0, He+ in each leaf from each source (columns: 0 stellar
    !--- band, 1-8 diffuse channels, 9 stellar band below eion_min)
    if (par%absorption_ledger) then
       block
         use ion_score_mod, only : ion_score_ledger_leaf, LEDGER_NSRC
         real(kind=wp), allocatable :: led(:,:)          ! (source, leaf)
         character(len=10), parameter :: lname(3) = ['Ledger_H0 ', 'Ledger_He0', 'Ledger_He+']
         integer :: ia
         allocate(led(LEDGER_NSRC, min(leaf_part_size(LEDGER_NSRC), nleaf)))
         do ia = 1, 3
            call io_create_image(file, [nleaf, LEDGER_NSRC], status)
            do first = 1, nleaf, leaf_part_size(LEDGER_NSRC)
               n = min(leaf_part_size(LEDGER_NSRC), nleaf-first+1)
               !$omp parallel do schedule(static) private(i)
               do i = 1, n
                  call ion_score_ledger_leaf(ia, leaf_of_row(first+i-1), led(:,i))
               end do
               !$omp end parallel do
               call write_leaf_columns(led(:,1:n))
            end do
            call io_put_keyword(file,'EXTNAME',trim(lname(ia)), &
                 'photons/s absorbed, by leaf and source',status)
         end do
         deallocate(led)
       end block
    end if

    call io_append_image(file, ion_e, status, bitpix=-64)
    call io_put_keyword(file,'EXTNAME','E_bin','bin centers [eV]',status)
    call io_append_image(file, ion_de, status, bitpix=-64)
    call io_put_keyword(file,'EXTNAME','dE_bin','bin widths [eV]',status)

    call write_leaf_centers(file, status)
    call write_leaf_size(file, status)

    if (allocated(source_luminosity)) then
       call io_append_image(file, source_luminosity, status, bitpix=-64)
       call io_put_keyword(file,'EXTNAME','SourceLuminosity','internal source normalization',status)
       call io_put_keyword(file,'LUMREF',trim(par%luminosity_reference),'source normalization reference',status)
       call io_put_keyword(file,'COL1','Emin [eV]','full spectrum lower edge',status)
       call io_put_keyword(file,'COL2','Emax [eV]','-1 denotes infinity for Planck',status)
       call io_put_keyword(file,'COL3','Lfull [erg/s]','full source luminosity',status)
       call io_put_keyword(file,'COL4','Lion [erg/s]','transported ionizing luminosity',status)
       call io_put_keyword(file,'COL5','LFUV [erg/s]','transported FUV luminosity',status)
       call io_put_keyword(file,'COL6','Loutside [erg/s]','luminosity outside transport band',status)
       call io_put_keyword(file,'COL7','Ltransport [erg/s]','total transported source luminosity',status)
    end if

    !--- the stopping-test histories (fixed_point_distance_mod), oldest
    !--- iteration first, columns d and s; par%restart_iteration_history
    !--- reads them back
    block
      use fixed_point_distance_mod, only : iteration_history, hist_dx, &
                                           hist_dhe1, hist_dhe3
      call write_history(hist_dx,   'ConvHist_x_HII')
      call write_history(hist_dhe1, 'ConvHist_HeI_HeII')
      call write_history(hist_dhe3, 'ConvHist_HeII_HeIII')
    end block

    !--- converged metal stage fractions.
    if (par%use_metals) then
       block
         use species_mod, only : species_write
         call species_write(file, status, include_rates=.true.)
       end block
    end if

    if (trim(par%diffuse_launch) == 'absorption_reemission') then
       block
         use ion_score_mod, only : ion_score_absorbed_power_leaf, &
                                  ion_score_ledger_channels, LEDGER_NSRC, LEDGER_NABS
         real(kind=wp) :: le(0:LEDGER_NSRC-1), la(LEDGER_NABS,0:LEDGER_NSRC-1), &
                         ls(0:LEDGER_NSRC-1), ll(0:LEDGER_NSRC-1), ledger(LEDGER_NSRC,4)
         call write_leaf_array(file, ion_score_absorbed_power_leaf(), status)
         call io_put_keyword(file,'EXTNAME','GasAbsorbedPower','measured path absorption [erg/s]',status)
         call write_reemission_image('DiffuseStateLuminosity', 'frozen L_c [erg/s], leaf then channel')
         call write_reemission_image('DiffuseExplicitLuminosity', 'explicit X_c [erg/s], leaf then channel')
         call write_reemission_image('ReemittedLuminosity', 'measured Re_c [erg/s], leaf then channel')
         call write_reemission_image('GasEventAbsorption', 'gas event absorption [erg/s]')
         call write_reemission_image('RecombinationRate', 'N_rec [1/s]; H0 He0 He+')
         call write_reemission_image('PhotoionizationRatePrev', 'raw previous N_abs [1/s]; H0 He0 He+')
         call write_reemission_image('ReemissionPsi', 'N_abs/N_rec; -1 inactive; H0 He0 He+')
         call write_reemission_image('ReemissionEnergy', 'eps_re/max(psi,1) [erg]; H0 He0 He+')
         call write_reemission_image('ReemissionFraction', 'eps_re/eps; H0 He0 He+')
         if (par%absorption_ledger) then
            call ion_score_ledger_channels(le,la,ls,ll)
            ledger(:,1) = le; ledger(:,2) = sum(la,dim=1); ledger(:,3) = ls; ledger(:,4) = ll
            call io_append_image(file,ledger,status,bitpix=-64)
            call io_put_keyword(file,'EXTNAME','LedgerTotals','photons/s: emitted absorbed escaped lost',status)
         end if
       end block
    end if

    call io_close(file, status)
    if (status /= 0) call abort_run('failed to write rates file: '//trim(partname))
    if (write_iterate) then
       call execute_command_line('/bin/mv -f "'//trim(partname)//'" "'// &
            trim(filename)//'"', exitstat=exitstat, cmdstat=cmdstat)
       if (cmdstat /= 0 .or. exitstat /= 0) call abort_run( &
            'failed to rename '//trim(partname)//' to '//trim(filename))
       write(*,'(2a,i0)') ' ION: iterate written to: ', trim(filename)//', iteration ', run_iters
    else
       write(*,'(2a)') ' ION: rates written to: ', trim(filename)
    end if
  contains

    !--- the rows first..first+n-1 of an image (leaf, column) from values
    !--- stored as (column, leaf)
    subroutine write_leaf_columns(rows)
      real(kind=wp), intent(in) :: rows(:,:)
      real(kind=wp), allocatable :: columns(:,:)
      allocate(columns(size(rows,2), size(rows,1)))
      columns = transpose(rows)
      call io_write_image_part(file, [nleaf, size(rows,1)], [first, 1], shape(columns), columns, status)
    end subroutine write_leaf_columns

    !--- one quantity of absorption_reemission, by leaf and channel (1-8) or
    !--- by leaf and absorber (H0, He0, He+)
    subroutine write_reemission_image(name, comment)
      use ion_score_mod, only : ion_score_reemission_leaf
      use diffuse_mod,   only : diffuse_leaf_emission, diffuse_explicit_leaf_emission, &
                                diffuse_absorber_leaf
      character(len=*), intent(in) :: name, comment
      real(kind=wp), allocatable :: ch(:,:), event(:), psi(:,:), q(:,:), nr(:,:), na(:,:), f(:,:)
      integer :: ncol
      select case (name)
      case ('DiffuseStateLuminosity', 'DiffuseExplicitLuminosity', 'ReemittedLuminosity')
         ncol = 8
      case ('GasEventAbsorption')
         ncol = 1
      case default
         ncol = 3
      end select
      if (ncol == 1) then
         call io_create_image(file, [nleaf], status)
      else
         call io_create_image(file, [nleaf, ncol], status)
      end if
      do first = 1, nleaf, leaf_part_size(8)
         n = min(leaf_part_size(8), nleaf-first+1)
         allocate(ch(8,n), event(n), psi(3,n), q(3,n), nr(3,n), na(3,n), f(3,n))
         !$omp parallel do schedule(static) private(i, il)
         do i = 1, n
            il = leaf_of_row(first+i-1)
            select case (name)
            case ('DiffuseStateLuminosity')
               call diffuse_leaf_emission(ch(:,i:i), il)
            case ('DiffuseExplicitLuminosity')
               call diffuse_explicit_leaf_emission(ch(:,i:i), il)
            case ('ReemittedLuminosity', 'GasEventAbsorption')
               call ion_score_reemission_leaf(ch(:,i:i), event(i:i), il)
            case default
               call diffuse_absorber_leaf(psi(:,i:i), q(:,i:i), nr(:,i:i), na(:,i:i), f(:,i:i), il)
            end select
         end do
         !$omp end parallel do
         select case (name)
         case ('DiffuseStateLuminosity', 'DiffuseExplicitLuminosity', 'ReemittedLuminosity')
            call write_leaf_columns(ch)
         case ('GasEventAbsorption')
            call io_write_image_part(file, [nleaf], [first], [n], event, status)
         case ('RecombinationRate');        call write_leaf_columns(nr)
         case ('PhotoionizationRatePrev');  call write_leaf_columns(na)
         case ('ReemissionPsi');            call write_leaf_columns(psi)
         case ('ReemissionEnergy');         call write_leaf_columns(q)
         case ('ReemissionFraction');       call write_leaf_columns(f)
         end select
         deallocate(ch, event, psi, q, nr, na, f)
      end do
      call io_put_keyword(file,'EXTNAME',name,comment,status)
    end subroutine write_reemission_image

    subroutine write_history(h, name)
      use fixed_point_distance_mod, only : iteration_history
      type(iteration_history), intent(in) :: h
      character(len=*),        intent(in) :: name
      real(kind=wp), allocatable :: tab(:,:)
      if (h%n < 1) return
      allocate(tab(h%n, 2))
      tab(:,1) = h%d(1:h%n);  tab(:,2) = h%s(1:h%n)
      call io_append_image(file, tab, status, bitpix=-64)
      call io_put_keyword(file,'EXTNAME',name, &
           'stopping-test history: step d, signed step s',status)
      deallocate(tab)
    end subroutine write_history

  end subroutine gas_rates_write

end module gas_rates_mod
