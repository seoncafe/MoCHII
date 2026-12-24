module diffuse_mod
!---------------------------------------------------------------------------
! MoCHII: explicit diffuse ionizing field.
!
! Case B absorbs ground-level recombination photons on the spot.
! The explicit field replaces that: the equilibrium runs with CASE A rates
! and every recombination to the ground level emits an ionizing packet,
! transported exactly like a stellar packet.  Three continua:
!     H II  + e -> H I(1s)   : E >= 13.598 eV      (channel 1)
!     He II + e -> He I(1^1S): E >= 24.587 eV      (channel 2)
!     He III+ e -> He II(1s) : E >= 54.416 eV      (channel 3)
! and two EXCITED-level cascades, which the ground continua leave out and
! which are ionizing because the decay energies exceed 13.598 eV:
!     He I  n=2 terms        : channel 4, par%hei_diffuse  (hei_cascade_mod)
!     He III cascade         : channel 5, par%heii_diffuse (heii_cascade_mod)
! and two continua of every ion that the transported continuum carries too
! (since 2026-10-11; plan md/ATOMIC_PHYSICS_RESTORATION_PLAN_2026-10-11.md
! Phase 4, both on because the photons exist and ionize: in MOCASSIN v2's
! diffuse field, and absent here before):
!     X^(i+1) + e -> X^i(ground), every metal transition: channel 6
!         (milne_recomb_spectrum_mod: the Milne spectrum on the outer-shell
!         transport cross section, rate and spectrum from the same integral)
!     free-free of H+, He+, He2+ and (par%metal_freefree) the metal ions
!         inside the band: channel 7 (recomb_continuum_mod::freefree_band_*,
!         the coefficient of the written continuum)
! and, under par%metal_recombination_photons = 'valence_fractions' only,
!     X^(i+1) + e -> X^i, RR + DR, X^i with >= 3 electrons: channel 8, one
!         photon at 0.75 and one at 0.25 of the ionization potential of X^i
!         (the Cloudy c25.00 approximation, kept for comparison, not a
!         physical model: no atomic data; with channel 6 a ground capture is
!         counted twice; see define.f90).  Photons outside
!         [eion_min, eion_max) are not launched and their luminosity is
!         printed.
! Channels 1-4 and 6-8 run with par%recombination_continuum = 'transported'.
! With 'escaping' none is transported (every recombination photon leaves).
! With 'on_the_spot' channels 6 and 7 are not transported and their photons
! are not absorbed on the spot either: they leave the nebula, as with
! 'escaping'.  The on-the-spot mode absorbs locally the H and He photons
! the case-B rates assume; the metal ground photons are absorbed mostly by
! H0 and He0, not by the ion that emits them, so a local metal case B would
! be wrong, and an on-the-spot deposition into H0/He0 was not built for an
! approximation kept for comparison.  Their size is the channel 6 + 7 share
! the transported run prints (results in
! md/ATOMIC_PHYSICS_RESTORATION_RESULTS_2026-10-11.md, Phase 4).
! Channel 5 runs with it too, and also alone with 'on_the_spot' when
! par%heii_diffuse is set (heii_cascade_transported): the He III cascade
! transported, every other recombination photon absorbed on the spot.
! with rates alpha_1 = alpha_A - alpha_B per ground channel.  The ground
! photon energies follow par%diffuse_energy_model: 'milne' (default) samples
! the Milne free-bound spectrum E^2 sigma_pi(E) exp[-(E-E_th)/kT] on the
! transport cross sections (milne_recomb_spectrum_mod); 'exponential' draws
! E = E_th + kT_e x, x ~ Exp(1); 'threshold' puts every photon at E_th.
!
! Each iteration the leaf CDF is rebuilt from the current state:
! L_ch(leaf) = n_e n_recomb alpha_1(T) <E_ch> V_cm3, with <E_ch> the mean
! of the same energy distribution (ground_mean_energy).
! The diffuse packet count equals the ionizing source packet count,
! n_diff = par%nphotons, and every diffuse packet carries L_diffuse / n_diff,
! so they carry exactly L_diffuse (diffuse_build gives the reason for the
! count); sampling: leaf CDF over total leaf luminosity, then a channel CDF
! within the leaf.  Stored are the leaf CDF and the total of the local 584 A
! absorption, which each leaf computes again (diffuse_apply_hei_584);
! leaf_channel_emission computes the L_ch of a leaf where they are needed
! (the CDF, the launchers), always from the state and the Phi_3 the pass
! started with, neither of which changes before the pass has used them.
!
! par%diffuse_launch = 'absorption_reemission' (plan
! md/ABSORPTION_REEMISSION_PLAN_2026-11-13.md, Section 12, r7): re-emission
! by absorber s = H0, He0, He+ (index 1-3), with the channels of the ion
! the absorption produces, C(H0) = {1}, C(He0) = {2, 4}, C(He+) = {3, 5};
! metal absorption re-emits nothing.  For leaf i, from the frozen state,
!     N_rec,s = V n_e n_(s+) alpha_A,s(T_e)   recombinations of s+ [1/s]
!               (alphaA_HII, alphaA_HeII, alphaA_HeIII: the case-A
!               coefficients the ion balance uses with the transported
!               continuum, ion_balance_mod)
!     L_s     = Sum_{c in C(s)} L_c          their in-band emission [erg/s]
!     eps_s   = L_s / N_rec,s                in-band energy of one recombination
! and from the previous pass's field with the current densities
!     N_abs,s = V n_s Gamma_s   (ion_score_mod::previous_photoionizations)
!     psi_s   = N_abs,s / N_rec,s.
! The in-band energy one recombination can radiate is bounded,
!     eps_cap,s = E_th,s + 1.5 k T_e,   eps_re,s = min(eps_s, eps_cap,s),
!     f_s = eps_re,s / eps_s
! (a recombination radiates at most the ionization energy of s plus the
! kinetic energy of the captured electron, whose mean over recombining
! electrons lies below 1.5 kT since the capture cross section falls with
! energy).  eps_s exceeds it where L_s holds emission not powered by
! recombination (channel 4 with the 2^3S coupling carries collisionally
! populated decays) or N_rec,s is tiny; that share is not re-emitted but
! launched (a split, not a truncation: the luminosity is kept).
! A packet of energy E absorbed by s continues with its weight times
! y_s(E) = eps_re,s/(E max(psi_s, 1)) (raytrace_amr_mod::transport_ion_packet;
! reemitted_energy(s, i) = eps_re,s/max(psi_s, 1) [erg]); the channel within
! C(s) is drawn with probability L_c/L_s and the energy from that channel's
! sampler (sample_absorber_diffuse_photon).  The explicit launch is
!     X_c = L_c (1 - f_s min(psi_s, 1))  for c in C(s),  X_c = L_c  for 6, 7, 8
! (explicit_ch); the launchers draw the leaf from Sum_c X_c and the channel
! from X_c (pick_launch_channel; from the L_c in the default mode).
! N_rec,s = 0 or L_s = 0: no re-emission by s (reemitted_energy = 0), its
! channels launched whole, and psi_s stored as -1 (not computed).
! Without a valid previous field (first pass, restart, re-refinement)
! re-emission is off for the pass and X_c = L_c: that pass is the present
! scheme.  diffuse_build runs before the source packets of the pass
! (ionizing_field_mod), on the frozen state; it draws no random numbers.
! diffuse_channel_luminosity keeps the state emission,
! diffuse_remainder_luminosity is the explicit launch by channel.
!---------------------------------------------------------------------------
  use define
  use grid_array_mod, only : allocate_grid_array, free_grid_array
  use cellinfo_mod,  only : leaf_volume, leaf_random_position
  use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                            gas_xHeIII, gas_ne, gas_Te, gas_nleaf
  use recomb_mod
  use milne_recomb_spectrum_mod, only : milne_setup, milne_sample_energy, &
                                        milne_energy_per_recomb, milne_is_ready
  use hei_twophoton_mod, only : hei_2ph_sample_energy, &
                               hei_2ph_energy_per_decay
  use hei_recombination_photons_mod, only : hei_excited_decays, &
                                           hei_excited_decays_coupled, &
                                           hei_leaf_excited_decays, hei_584_hydrogen_rates, &
                                           HEI_E3S, HEI_E1P
  use heii_cascade_mod,  only : heii_branch_luminosity, heii_fb_sample_energy, &
                                heii_2q_sample_energy, heii_lyman_sample_energy, &
                                heii_cascade_transported
  use milne_recomb_spectrum_mod, only : milne_metal_count, &
                                        milne_metal_band_coefficient, &
                                        milne_metal_sample_energy
  use recomb_continuum_mod, only : freefree_band_coefficient, &
                                   freefree_band_sample_energy, FF_ZMAX
  implicit none
  private

  public :: diffuse_release

  public :: diffuse_build, gen_diffuse_photon, gen_diffuse_photon_qmc, &
            diffuse_nphot, diffuse_lum
  public :: hei_branch_energies, hei_branch_energies_coupled
  public :: diffuse_apply_hei_584, report_hei_584_absorption
  public :: diffuse_channel_luminosity, metal_valence_luminosity_outside
  public :: reemitted_energy, absorber_psi, diffuse_absorber_leaf, &
            diffuse_explicit_leaf_emission, sample_absorber_diffuse_photon, &
            reemission_field_valid, NABSORBER, ABSORBER_CHANNELS
  public :: reemit_at_absorption, sample_leaf_diffuse_photon, &
            diffuse_remainder_luminosity, diffuse_leaf_emission, &
            diffuse_packet_lum, diffuse_nominal_packet_lum

  integer, parameter :: NCH = 8                 ! diffuse emission channels
  !--- re-emitting absorbers H0, He0, He+ and their channels (r7)
  integer, parameter :: NABSORBER = 3
  integer, parameter :: ABSORBER_CHANNELS(2,NABSORBER) = &
     reshape([1, 0,  2, 4,  3, 5], [2, NABSORBER])
  integer, parameter :: CH_METAL_GROUND = 6, CH_FREEFREE = 7, CH_METAL_VALENCE = 8
  !--- channel-8 photon energies as fractions of the ionization potential of
  !--- the recombined ion (Cloudy c25.00 cont_createpointers.cpp)
  real(kind=wp), parameter :: VALENCE_FRACTION(2) = [0.75_wp, 0.25_wp]
  !--- total luminosity of each channel in the last diffuse_build [erg/s]
  real(kind=wp) :: diffuse_channel_luminosity(NCH) = 0.0_wp
  !--- channel-8 luminosity below eion_min and at or above eion_max in the
  !--- last diffuse_build [erg/s], world rank 0 only (not launched)
  real(kind=wp) :: metal_valence_luminosity_outside(2) = 0.0_wp
  !--- the leaf arrays are the same on every rank
  real(kind=wp), pointer, contiguous :: dif_cdf(:) => null()    ! leaf CDF (total energy)
  !--- (NCH, nleaf) the channel luminosities L_c of the last diffuse_build,
  !--- kept under absorption_reemission only: the re-emission reports of the
  !--- pass and the rates file (DiffuseStateLuminosity, written after the
  !--- final solve has changed the state) record them beside explicit_ch
  real(kind=wp), pointer, contiguous :: dif_ch(:,:) => null()
  !--- absorption_reemission (r7), the same on every rank:
  !--- reemitted_energy(s, i) = eps_re,s/max(psi_s, 1) [erg] (y_s(E) times the
  !--- photon energy; read by transport_ion_packet at an absorption by s),
  !--- absorber_psi(s, i) = psi_s (-1 where s does not re-emit), explicit_ch(c, i) = X_c [erg/s],
  !--- absorber_count(1:3, s, i) = N_rec,s, raw N_abs,s [1/s] and f_s
  real(kind=wp), pointer, contiguous, protected :: reemitted_energy(:,:) => null()
  real(kind=wp), pointer, contiguous, protected :: absorber_psi(:,:) => null()
  real(kind=wp), pointer, contiguous, protected :: absorber_count(:,:,:) => null()
  real(kind=wp), pointer, contiguous :: explicit_ch(:,:) => null()
  !--- 584 A photons absorbed locally by H in the last diffuse_build,
  !--- over the volume [s^-1]
  real(kind=wp) :: hei_584_absorptions = 0.0_wp
  !--- the pass has He I excited decays (channel 4), and with them the local
  !--- 584 A absorption (set by diffuse_build)
  logical :: hei_channel_on = .false.
  !--- channel 4 alone, for leaf_channel_emission
  logical, parameter :: HEI_CHANNEL(NCH) = &
     [.false., .false., .false., .true., .false., .false., .false., .false.]
  !--- the last diffuse_build had a valid previous field (re-emission on)
  logical, protected :: reemission_field_valid = .false.
  !--- .true. under par%diffuse_launch = 'absorption_reemission' (set by
  !--- diffuse_build, which in that mode runs before every ionizing transport)
  logical, protected :: reemit_at_absorption = .false.
  !--- explicit launch of each channel in the last diffuse_build [erg/s],
  !--- Sum_i X_c,i (absorption_reemission; zero otherwise)
  real(kind=wp) :: diffuse_remainder_luminosity(NCH) = 0.0_wp
  !--- total launched [erg/s]: the state emission, or under
  !--- absorption_reemission the explicit remainder Sum X_i
  real(kind=wp) :: diffuse_lum = 0.0_wp
  !--- luminosity carried by one diffuse packet [erg/s]: the diffuse
  !--- luminosity over the packet count diffuse_nphot = par%nphotons, so the
  !--- packets carry exactly diffuse_lum.
  real(kind=wp) :: diffuse_packet_lum = 0.0_wp
  !--- the luminosity of one ionizing source packet diffuse_build was given
  !--- (lpacket), kept as the reference the diffuse packet luminosity is
  !--- compared with (LPACKREF in the rates file) [erg/s]
  real(kind=wp) :: diffuse_nominal_packet_lum = 0.0_wp
  integer(kind=int64) :: diffuse_nphot = 0

  !--- He I excited channel (channel 4, par%hei_diffuse): the 2^3S decay is a
  !--- single 19.82 eV photon and the 2^1P decay the 21.22 eV (584 A) line
  !--- (HEI_E3S, HEI_E1P); the exits of each recombination come from
  !--- hei_recombination_photons_mod, which the case-B on-the-spot sources
  !--- use too, with the branch fractions of hei_cascade_mod (Benjamin,
  !--- Skillman & Smits 1999 with J. S. Mathis).
  !--- The in-band energy radiated per 2^1S decay now comes from the Drake
  !--- et al. (1969) shape (hei_twophoton_mod), not from a fixed 0.56 photons
  !--- times the mean of a flat spectrum.  The photon count was right to
  !--- 0.6%, but the flat surrogate overestimated the mean in-band photon
  !--- energy by 6% and the radiated in-band energy by 6.5%.

contains

  !=========================================================================
  subroutine diffuse_build(lpacket)
    use ion_score_mod, only : previous_photoionizations
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    implicit none
    real(kind=wp), intent(in) :: lpacket
    real(kind=wp) :: T, ne, vol, lum(NCH), hei(4), channel_sum(2*NCH+1)
    real(kind=wp) :: nabs(NABSORBER), nplus(NABSORBER), arec(NABSORBER)
    real(kind=wp) :: nrec, ls, psi, eps, eps_re, fs
    real(kind=wp), parameter :: ETH_ABSORBER(NABSORBER) = [eth_HI, eth_HeI, eth_HeII]
    integer :: is, k
    logical :: valid
    integer :: il
    logical :: all_channels
    integer, parameter :: LUMINOSITY_SUM_KIND = selected_real_kind(18, 300)
    real(kind=LUMINOSITY_SUM_KIND) :: absorbed584, absorbed584_block
    real(kind=wp) :: channel_block(NCH), outside_block(2)
    integer :: ib, nblock, block_first, block_last

    if (associated(dif_cdf)) then
       if (size(dif_cdf) /= gas_nleaf) call free_grid_array(dif_cdf)
    end if
    if (.not. associated(dif_cdf)) call allocate_grid_array(dif_cdf, [gas_nleaf])
    reemit_at_absorption = trim(par%diffuse_launch) == 'absorption_reemission'
    if (reemit_at_absorption) then
       if (associated(reemitted_energy)) then
          if (size(reemitted_energy, 2) /= gas_nleaf) then
             call free_grid_array(dif_ch)
             call free_grid_array(reemitted_energy)
             call free_grid_array(absorber_psi)
             call free_grid_array(explicit_ch)
             call free_grid_array(absorber_count)
          end if
       end if
       if (.not. associated(reemitted_energy)) then
          call allocate_grid_array(dif_ch, [NCH, gas_nleaf])
          call allocate_grid_array(reemitted_energy, [NABSORBER, gas_nleaf])
          call allocate_grid_array(absorber_psi, [NABSORBER, gas_nleaf])
          call allocate_grid_array(explicit_ch, [NCH, gas_nleaf])
          call allocate_grid_array(absorber_count, [3, NABSORBER, gas_nleaf])
       end if
    end if

    all_channels = trim(par%recombination_continuum) == 'transported'
    hei_channel_on = all_channels .and. par%hei_diffuse
    !--- dif_cdf holds the launched luminosity of each leaf until the running
    !--- sum below replaces it
    channel_sum = 0.0_wp
    absorbed584 = 0.0_LUMINOSITY_SUM_KIND
    nblock = cell_block_count(1, gas_nleaf, 1)
    !$omp parallel do ordered schedule(dynamic, 1) &
    !$omp private(ib, block_first, block_last, channel_block, absorbed584_block, il, lum, hei, vol)
    do ib = 1, nblock
       call cell_block_limits(1, gas_nleaf, 1, ib, block_first, block_last)
       channel_block = 0.0_wp;  absorbed584_block = 0.0_LUMINOSITY_SUM_KIND
       do il = block_first, block_last
          call leaf_channel_emission(il, lum, hei)
          channel_block = channel_block + lum
          if (hei_channel_on) then
             vol = leaf_volume(il)*par%distance2cm**3
             absorbed584_block = absorbed584_block + real(hei(4)*vol, LUMINOSITY_SUM_KIND)
          end if
          if (reemit_at_absorption) then
             dif_ch(:,il) = lum
          else
             dif_cdf(il) = sum(lum)
          end if
       end do
       !--- the blocks are added in their order, whatever thread formed them
       !$omp ordered
       channel_sum(1:NCH) = channel_sum(1:NCH) + channel_block
       absorbed584 = absorbed584 + absorbed584_block
       !$omp end ordered
    end do
    !$omp end parallel do
    !--- absorption_reemission (r7): psi_s, eps_re,s/max(psi_s, 1) and the
    !--- explicit launch X_c of the leaves filled above.  psi = -1
    !--- marks an absorber that does not re-emit there (no valid previous
    !--- field, N_rec,s = 0 or L_s = 0); its channels are launched whole.
    if (reemit_at_absorption) then
       call previous_photoionizations(1, nabs, valid)
       reemission_field_valid = valid
       !$omp parallel do schedule(static) firstprivate(valid) &
       !$omp private(il, is, k, nabs, T, ne, vol, nplus, arec, nrec, ls, psi, eps, eps_re, fs)
       do il = 1, gas_nleaf
          reemitted_energy(:,il) = 0.0_wp
          absorber_psi(:,il) = -1.0_wp
          absorber_count(:,:,il) = 0.0_wp
          explicit_ch(:,il) = dif_ch(:,il)
          if (.not. valid .or. gas_nH(il) <= 0.0_wp) cycle
          call previous_photoionizations(il, nabs, valid)
          T   = gas_Te(il)
          ne  = gas_ne(il)
          vol = leaf_volume(il)*par%distance2cm**3
          nplus = gas_nH(il)*[gas_xHII(il), par%abund_He*gas_xHeII(il), &
                              par%abund_He*gas_xHeIII(il)]
          !--- the case-A coefficients of the ion balance (transported
          !--- continuum: ion_balance_mod uses alphaA_* when the continuum is
          !--- not 'on_the_spot')
          arec = [alphaA_HII(T), alphaA_HeII(T), alphaA_HeIII(T)]
          do is = 1, NABSORBER
             nrec = vol*ne*nplus(is)*arec(is)
             ls = 0.0_wp
             do k = 1, 2
                if (ABSORBER_CHANNELS(k,is) > 0) ls = ls + dif_ch(ABSORBER_CHANNELS(k,is),il)
             end do
             absorber_count(1:2,is,il) = [nrec, nabs(is)]
             if (nrec <= 0.0_wp .or. ls <= 0.0_wp) cycle
             psi = nabs(is)/nrec
             eps = ls/nrec
             !--- eps_cap,s = E_th,s + 1.5 kT (header): the share above it
             !--- is launched, not re-emitted
             eps_re = min(eps, ETH_ABSORBER(is)*ev2erg + 1.5_wp*kboltz_cgs*T)
             fs = eps_re/eps
             absorber_count(3,is,il) = fs
             absorber_psi(is,il) = psi
             reemitted_energy(is,il) = eps_re/max(psi, 1.0_wp)
             do k = 1, 2
                if (ABSORBER_CHANNELS(k,is) > 0) explicit_ch(ABSORBER_CHANNELS(k,is),il) = &
                   dif_ch(ABSORBER_CHANNELS(k,is),il)*(1.0_wp - fs*min(psi, 1.0_wp))
             end do
          end do
       end do
       !$omp end parallel do
       !$omp parallel do ordered schedule(dynamic, 1) &
       !$omp private(ib, block_first, block_last, channel_block, il)
       do ib = 1, nblock
          call cell_block_limits(1, gas_nleaf, 1, ib, block_first, block_last)
          channel_block = 0.0_wp
          do il = block_first, block_last
             channel_block = channel_block + explicit_ch(:,il)
             dif_cdf(il) = sum(explicit_ch(:,il))
          end do
          !$omp ordered
          channel_sum(NCH+1:2*NCH) = channel_sum(NCH+1:2*NCH) + channel_block
          !$omp end ordered
       end do
       !$omp end parallel do
    end if


    !--- leaf CDF over total energy: the leaf luminosities become their
    !--- running sum in leaf order, the same on every rank
    diffuse_lum = 0.0_wp
    do il = 1, gas_nleaf
       diffuse_lum = diffuse_lum + dif_cdf(il)
       dif_cdf(il) = diffuse_lum
    end do
    if (diffuse_lum > 0.0_wp) then
       !$omp parallel do schedule(static) private(il)
       do il = 1, gas_nleaf
          dif_cdf(il) = dif_cdf(il)/diffuse_lum
       end do
       !$omp end parallel do
    end if
    channel_sum(2*NCH+1) = real(absorbed584, wp)
    diffuse_channel_luminosity = channel_sum(1:NCH)
    diffuse_remainder_luminosity = channel_sum(NCH+1:2*NCH)
    hei_584_absorptions = channel_sum(2*NCH+1)
    metal_valence_luminosity_outside = 0.0_wp
    if (all_channels .and. mpar%p_rank == 0 .and. &
        trim(par%metal_recombination_photons) == 'valence_fractions') then
       !$omp parallel do ordered schedule(dynamic, 1) &
       !$omp private(ib, block_first, block_last, outside_block, il, vol)
       do ib = 1, nblock
          call cell_block_limits(1, gas_nleaf, 1, ib, block_first, block_last)
          outside_block = 0.0_wp
          do il = block_first, block_last
             if (gas_nH(il) <= 0.0_wp) cycle
             vol = leaf_volume(il)*par%distance2cm**3
             outside_block = outside_block &
                + gas_ne(il)*vol*metal_valence_outside(il, gas_Te(il))
          end do
          !$omp ordered
          metal_valence_luminosity_outside = metal_valence_luminosity_outside + outside_block
          !$omp end ordered
       end do
       !$omp end parallel do
    end if
    diffuse_nominal_packet_lum = lpacket
    if (diffuse_lum > 0.0_wp) then
       !--- count: as many diffuse packets as source packets,
       !--- n = par%nphotons, each carrying diffuse_lum/n.  Where the diffuse
       !--- field decides the result (a shadow, the gas beyond an ionization
       !--- front) nearly all of a leaf's photoionization rate comes from
       !--- diffuse packets, so its relative error is set by the number of
       !--- diffuse packets that reach the leaf.  That number scales with n
       !--- and does not depend on L_diffuse/L_source.  A count proportional
       !--- to L_diffuse (one packet for each lpacket) gave few diffuse
       !--- packets in a medium from which most of the starlight escapes,
       !--- and needed the limit n <= par%nphotons in a state far more
       !--- ionized than the source can keep (a fully ionized initial state,
       !--- L_diffuse of hundreds of L_source); this count holds both cases.
       diffuse_nphot = par%nphotons
       diffuse_packet_lum = diffuse_lum/real(diffuse_nphot, wp)
    else
       diffuse_nphot = 0
       diffuse_packet_lum = lpacket
    end if
  end subroutine diffuse_build

  !=========================================================================
  ! The emission of leaf il from the current state: lum(c) = L_c [erg/s], the
  ! channel luminosities, and of channel 4 the branch emissivities
  ! hei(1:3) (2^3S, 2^1P, 2^1S) [eV cm^-3 s^-1] and the 584 A photons
  ! absorbed locally by H, hei(4) [cm^-3 s^-1].  The one routine for the
  ! leaf CDF, the launchers, the re-emission and the 584 A absorption, so
  ! they cannot disagree.  With wanted only the channels marked .true. are
  ! computed (each as in the full evaluation) and the others are zero.
  !=========================================================================
  subroutine leaf_channel_emission(il, lum, hei, wanted)
    integer,       intent(in)  :: il
    real(kind=wp), intent(out) :: lum(NCH), hei(4)
    logical, intent(in), optional :: wanted(NCH)
    real(kind=wp) :: T, ne, nH, vol, kT_eV, a1
    real(kind=wp) :: r3s, r1p, r2q, escape584
    real(kind=wp) :: lfb, llyman, l2q
    real(kind=wp) :: nHII, nHeII_n, nHeIII, xHeIII
    logical :: all_channels, want(NCH)

    want = .true.
    if (present(wanted)) want = wanted
    !--- the ground continua and the He I cascade are transported only with
    !--- the transported continuum; with the on-the-spot one channel 5 may be
    !--- transported alone (heii_cascade_transported)
    all_channels = trim(par%recombination_continuum) == 'transported'
    nH = gas_nH(il)
    lum = 0.0_wp
    hei = 0.0_wp
    if (nH <= 0.0_wp) return
    T  = gas_Te(il)
    ne = gas_ne(il)
    vol = leaf_volume(il)*par%distance2cm**3
    kT_eV  = kboltz_cgs*T/ev2erg
    xHeIII = gas_xHeIII(il)
    nHII    = nH*gas_xHII(il)
    nHeII_n = nH*par%abund_He*gas_xHeII(il)
    nHeIII  = nH*par%abund_He*xHeIII
    !--- channel energy luminosities [erg/s]
    if (all_channels) then
       if (want(1)) then
          a1 = alphaA_HII(T)   - alphaB_HII(T)
          lum(1) = ne*nHII   *a1*ground_mean_energy(1, eth_HI, kT_eV, T)*ev2erg*vol
       end if
       if (want(2)) then
          a1 = alphaA_HeII(T)  - alphaB_HeII(T)
          lum(2) = ne*nHeII_n*a1*ground_mean_energy(2, eth_HeI, kT_eV, T)*ev2erg*vol
       end if
       if (want(3)) then
          a1 = alphaA_HeIII(T) - alphaB_HeIII(T)
          lum(3) = ne*nHeIII *a1*ground_mean_energy(3, eth_HeII, kT_eV, T)*ev2erg*vol
       end if
       ! Channel 4 transports the triplet, the singlet two-photon
       ! continuum, and 584 A photons escaping a thin resonance.
       ! Trapped photons destroyed by H are the local rate hei(4).
       if (want(4) .and. par%hei_diffuse) then
          call hei_leaf_excited_decays(il, T, nH, ne, gas_xHI(il), gas_xHeI(il), &
               gas_xHeII(il), alphaB_HeII(T), r3s, r1p, r2q, escape584)
          hei = [r3s*HEI_E3S, escape584*HEI_E1P, &
                 r2q*hei_2ph_energy_per_decay(), r1p]
          lum(4) = vol*ev2erg*sum(hei(1:3))
       end if
    end if
    !--- channels 6 and 7: the metal ground continua and the free-free
    !--- emission inside the band
    if (all_channels) then
       if (want(CH_METAL_GROUND)) lum(CH_METAL_GROUND) = ne*vol*sum(metal_ground_weights(il, T))
       if (want(CH_FREEFREE)) lum(CH_FREEFREE) = ne*vol*sum(freefree_weights(il, T))
       if (want(CH_METAL_VALENCE) .and. &
           trim(par%metal_recombination_photons) == 'valence_fractions') &
          lum(CH_METAL_VALENCE) = ne*vol*sum(metal_valence_weights(il, T))
    end if
    !--- channel 5: He III cascade through He II (par%heii_diffuse), in
    !--- the case of the Lyman lines.  The free-bound term already carries
    !--- its own coefficient [erg cm^3/s]; the Lyman-line and 2^2S exits
    !--- are branches of alphaB_HeIII, which heii_branch_luminosity applies.
    if (want(5) .and. heii_cascade_transported()) then
       call heii_branch_luminosity(T, lfb, llyman, l2q)
       lum(5) = ne*nHeIII*vol*(lfb + llyman + l2q)
    end if
  end subroutine leaf_channel_emission

  !=========================================================================
  ! Emission channel ch of a packet launched from leaf il, from the uniform
  ! u, over the L_c of the leaf (leaf_channel_emission) or, under
  ! absorption_reemission, over the explicit launch X_c (explicit_ch); hei is
  ! set where ch = 4 needs it, for the He I decay branch.
  !=========================================================================
  subroutine pick_launch_channel(il, u, ch, hei)
    integer,       intent(in)  :: il
    real(kind=wp), intent(in)  :: u
    integer,       intent(out) :: ch
    real(kind=wp), intent(out) :: hei(4)
    real(kind=wp) :: lum(NCH)
    if (reemit_at_absorption) then
       lum = explicit_ch(:,il)
       ch  = pick_channel(lum, u)
       hei = 0.0_wp
       if (ch == 4) call leaf_channel_emission(il, lum, hei, HEI_CHANNEL)
    else
       call leaf_channel_emission(il, lum, hei)
       ch = pick_channel(lum, u)
    end if
  end subroutine pick_launch_channel

  !=========================================================================
  ! Add the 584 A photons absorbed locally by H to its rates of the pass; this
  ! absorption has no radiation path.  It is computed again from the state the
  ! pass was launched from, as in diffuse_build: the gas state has not changed
  ! since, and the 2^3S photoionization rate must still be that of the
  ! previous pass (call before hei_phi3_update).
  !=========================================================================
  subroutine diffuse_apply_hei_584(gamma_HI, heat_HI)
    real(kind=wp), intent(inout) :: gamma_HI(:), heat_HI(:)
    real(kind=wp) :: gamma584, heat584, lum(NCH), hei(4)
    integer :: il

    if (.not. hei_channel_on) return
    !$omp parallel do schedule(static) private(il, gamma584, heat584, lum, hei)
    do il = 1, gas_nleaf
       call leaf_channel_emission(il, lum, hei, HEI_CHANNEL)
       call hei_584_hydrogen_rates(gas_nH(il)*gas_xHI(il), hei(4), &
                                   gamma584, heat584)
       gamma_HI(il) = gamma_HI(il) + gamma584
       heat_HI(il) = heat_HI(il) + heat584
    end do
    !$omp end parallel do
  end subroutine diffuse_apply_hei_584

  subroutine report_hei_584_absorption()
    real(kind=wp) :: power, ionization, heat

    if (mpar%p_rank /= 0 .or. hei_584_absorptions <= 0.0_wp) return
    power = hei_584_absorptions*HEI_E1P*ev2erg
    ionization = hei_584_absorptions*eth_HI*ev2erg
    heat = hei_584_absorptions*(HEI_E1P - eth_HI)*ev2erg
    write(6,'(a,es23.15,a,3es23.15)') &
       '     He I 584 A local H ionizations [1/s]: ', hei_584_absorptions, &
       '  power / ionization / heat [erg/s]: ', power, ionization, heat
  end subroutine report_hei_584_absorption


  !=========================================================================
  ! The frozen-state emission L_c,i of the last diffuse_build [erg/s],
  ! emission(c, i) for channel c = 1..8 and leaf i: the emission the pass
  ! split by absorber (plan Section 12).  Only absorption_reemission stores
  ! it (dif_ch); in the default mode the result is zero, and
  ! leaf_channel_emission gives the emission of a leaf.
  !=========================================================================
  !--- (of the leaves from first_leaf on, default 1; so also below)
  subroutine diffuse_leaf_emission(emission, first_leaf)
    real(kind=wp), intent(out) :: emission(:,:)
    integer,       intent(in), optional :: first_leaf
    integer :: before
    before = 0
    if (present(first_leaf)) before = first_leaf - 1
    if (.not. associated(dif_ch)) then
       emission = 0.0_wp
       return
    end if
    emission = dif_ch(:,before+1:before+size(emission,2))
  end subroutine diffuse_leaf_emission

  !--- by absorber s and leaf, (NABSORBER, nleaf), of the last diffuse_build:
  !--- psi_s (-1 where s does not re-emit), eps_re,s/max(psi_s, 1) [erg],
  !--- N_rec,s and raw N_abs,s [1/s], and f_s = eps_re,s/eps_s
  !--- (absorption_reemission; zeros otherwise)
  subroutine diffuse_absorber_leaf(psi, energy, nrec, nabs, f, first_leaf)
    real(kind=wp), intent(out) :: psi(:,:), energy(:,:)
    real(kind=wp), intent(out), optional :: nrec(:,:), nabs(:,:), f(:,:)
    integer,       intent(in),  optional :: first_leaf
    integer :: i1, i2
    i1 = 1
    if (present(first_leaf)) i1 = first_leaf
    i2 = i1 + size(psi,2) - 1
    psi = 0.0_wp;  energy = 0.0_wp
    if (present(nrec)) nrec = 0.0_wp
    if (present(nabs)) nabs = 0.0_wp
    if (present(f)) f = 0.0_wp
    if (.not. associated(reemitted_energy)) return
    psi    = absorber_psi(:,i1:i2)
    energy = reemitted_energy(:,i1:i2)
    if (present(nrec)) nrec = absorber_count(1,:,i1:i2)
    if (present(nabs)) nabs = absorber_count(2,:,i1:i2)
    if (present(f))    f    = absorber_count(3,:,i1:i2)
  end subroutine diffuse_absorber_leaf

  !--- the explicit launch X_c,i [erg/s] of the last diffuse_build,
  !--- (NCH, nleaf) (absorption_reemission; zeros otherwise)
  subroutine diffuse_explicit_leaf_emission(x, first_leaf)
    real(kind=wp), intent(out) :: x(:,:)
    integer,       intent(in), optional :: first_leaf
    integer :: before
    before = 0
    if (present(first_leaf)) before = first_leaf - 1
    x = 0.0_wp
    if (.not. associated(explicit_ch)) return
    x = explicit_ch(:,before+1:before+size(x,2))
  end subroutine diffuse_explicit_leaf_emission

  !=========================================================================
  subroutine gen_diffuse_photon(photon)
    use random,       only : rand_number
    use ion_band_mod, only : ion_bin_of
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp) :: u, upos(3), cost, sint, phi, eph
    integer :: lo, hi, mid, il, ch

    !--- leaf from the CDF (binary search)
    u = rand_number()
    lo = 1;  hi = gas_nleaf
    do while (lo < hi)
       mid = (lo + hi)/2
       if (dif_cdf(mid) < u) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    il = lo

    !--- uniform position within the leaf (three draws, for x, y, z in turn)
    upos(1) = rand_number();  upos(2) = rand_number();  upos(3) = rand_number()
    call leaf_random_position(il, upos, photon%x, photon%y, photon%z)

    cost = 2.0_wp*rand_number() - 1.0_wp
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*rand_number()
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost

    !--- channel and energy within the leaf (Mersenne Twister draws, in the
    !--- order and with the arithmetic this launcher always had)
    call sample_leaf_diffuse_photon(il, ch, eph)

    !--- bin index by binary search of the band edges (the one source of truth
    !--- for BOTH the aligned and the legacy-log grid; recombination photons all
    !--- carry eph >= the channel threshold > eion_min, so they land in the
    !--- ionizing segment).  The old closed-form log formula assumed a pure
    !--- log grid and mis-binned under par%ion_align_edges.
    photon%inu = ion_bin_of(eph)

    photon%wgt     = 1.0_wp
    photon%Lpacket = diffuse_packet_lum
    photon%source_channel = ch
    !--- the packet carries the energy the emission channel actually sampled;
    !--- inu is only the diagnostic bin it lands in.
    photon%energy_eV = eph
    photon%nscatt  = 0
    photon%inside  = .true.
    photon%from_external = .false.      ! diffuse packets peel isotropically
    photon%icell_amr = il
  end subroutine gen_diffuse_photon

  !=========================================================================
  ! Channel and photon energy [eV] of one diffuse photon launched from leaf
  ! il, from the Mersenne Twister: the channel by pick_launch_channel (over
  ! the state emission L_c in the default mode, the explicit launch X_c
  ! under absorption_reemission), then the
  ! energy from that channel's own sampler (diffuse_channel_energy).  It
  ! touches no packet field (position, Lpacket, weight are the caller's).
  ! Used by the pseudorandom launcher gen_diffuse_photon; the Sobol launcher
  ! gen_diffuse_photon_qmc keeps its fixed dimension mapping u(7)-u(9) with
  ! the same channel energy functions.  The draws are, in order: the
  ! channel; then for channels 1-3 one energy variate; for channel 4 the
  ! decay branch and, for the two-photon branch only, its energy; for
  ! channels 5-8 the pick and the energy.  The caller must pass a leaf with
  ! emission (Sum L_c, or Sum X_c, > 0).
  !=========================================================================
  subroutine sample_leaf_diffuse_photon(il, ch, energy_eV)
    use random, only : rand_number
    implicit none
    integer,       intent(in)  :: il
    integer,       intent(out) :: ch
    real(kind=wp), intent(out) :: energy_eV
    real(kind=wp) :: hei(4)

    call pick_launch_channel(il, rand_number(), ch, hei)
    energy_eV = diffuse_channel_energy(il, ch, hei)
  end subroutine sample_leaf_diffuse_photon

  !=========================================================================
  ! Channel and photon energy [eV] of a re-emission after an absorption by
  ! absorber is (1 H0, 2 He0, 3 He+) in leaf il (absorption_reemission, plan
  ! Section 12): the channel within C(is) with probability L_c/L_s from the
  ! state emission of the channels of C(is) alone (leaf_channel_emission),
  ! then the energy from diffuse_channel_energy.
  ! Mersenne Twister draws.  The caller must pass an absorber with L_s > 0
  ! (reemitted_energy(is,il) > 0 guarantees it).
  !=========================================================================
  subroutine sample_absorber_diffuse_photon(il, is, ch, energy_eV)
    use random, only : rand_number
    implicit none
    integer,       intent(in)  :: il, is
    integer,       intent(out) :: ch
    real(kind=wp), intent(out) :: energy_eV
    real(kind=wp) :: lum(NCH), hei(4)
    logical :: wanted(NCH)
    integer :: k
    wanted = .false.
    do k = 1, 2
       if (ABSORBER_CHANNELS(k,is) > 0) wanted(ABSORBER_CHANNELS(k,is)) = .true.
    end do
    call leaf_channel_emission(il, lum, hei, wanted)
    ch = pick_channel(lum, rand_number())
    energy_eV = diffuse_channel_energy(il, ch, hei)
  end subroutine sample_absorber_diffuse_photon

  !=========================================================================
  ! Photon energy [eV] of one diffuse photon of channel ch in leaf il, from
  ! the Mersenne Twister; ground continua sample par%diffuse_energy_model
  ! (ground_photon_energy); the two excited channels sample their path by
  ! energy luminosity and then the energy within it -- channel 4 the He I
  ! decay branch (fixed line energies, or the Drake et al. 1969 two-photon
  ! shape), channel 5 the He III cascade path (free-bound CDF, the 40.813 eV
  ! line, or the Nussbaumer & Schmutz two-photon shape).
  !=========================================================================
  real(kind=wp) function diffuse_channel_energy(il, ch, hei) result(eph)
    use random, only : rand_number
    implicit none
    integer, intent(in) :: il, ch
    real(kind=wp), intent(in) :: hei(4)     ! channel-4 branches (leaf_channel_emission)
    real(kind=wp) :: u, kT_eV, ub
    real(kind=wp) :: be3s, be1p, be1s

    if (ch == 1) then
       eph = eth_HI
    else if (ch == 2) then
       eph = eth_HeI
    else if (ch == 3) then
       eph = eth_HeII
    end if
    if (ch <= 3) then
       kT_eV = kboltz_cgs*gas_Te(il)/ev2erg
       eph = ground_photon_energy(ch, eph, kT_eV, gas_Te(il), rand_number())
    else if (ch == 4) then
       be3s = hei(1)
       be1p = hei(2)
       be1s = hei(3)
       ub = rand_number()*(be3s + be1p + be1s)
       if (ub <= be3s) then
          eph = HEI_E3S
       else if (ub <= be3s + be1p) then
          eph = HEI_E1P
       else
          eph = hei_2ph_sample_energy(rand_number())
       end if
    else
       !--- drawn into named variables first: argument evaluation order is not
       !--- specified, and the two draws are the u(8), u(9) of the Sobol
       !--- launcher in that order.
       ub = rand_number()
       u  = rand_number()
       if (ch == 5) then
          eph = heii_cascade_energy(gas_Te(il), ub, u)
       else if (ch == CH_METAL_GROUND) then
          eph = metal_ground_energy(il, gas_Te(il), ub, u)
       else if (ch == CH_METAL_VALENCE) then
          eph = metal_valence_energy(il, gas_Te(il), ub, u)
       else
          eph = freefree_energy(il, gas_Te(il), ub, u)
       end if
    end if

  end function diffuse_channel_energy

  !=========================================================================
  ! Quasi-random diffuse launch.  Nine launch uniforms with FIXED dimension
  ! semantics (md/QUASI_RANDOM_LAUNCH.md), from the diffuse scramble stream:
  !   u(1)   emitting leaf (dif_cdf inverse);
  !   u(2-4) uniform position within the leaf;
  !   u(5)   mu = 2u-1;                 u(6) phi = 2 pi u;
  !   u(7)   emission channel (pick_launch_channel, inverse over the NCH channels);
  !   u(8)   first energy variate: channels 1-3 the ground-continuum energy
  !          (ground_photon_energy: the Milne CDF inverse by default);
  !          channel 4 the He I decay-branch pick; channel 5 the He II
  !          cascade-path pick (free-bound / Ly-alpha / two-photon);
  !          channel 6 the metal transition; channel 7 the ion charge;
  !          channel 8 the metal transition;
  !   u(9)   second energy variate: the He I two-photon energy from the
  !          tabulated Drake shape, the channel-5 free-bound / two-photon
  !          energy, the channel-6 Milne energy or the channel-7 free-free
  !          energy, or the channel-8 line (0.75 or 0.25 of the ionization
  !          potential) (else unused).
  ! Channels 5-8 reuse dimensions 8 and 9 rather than adding any, since
  ! their pick and their energy draw are the same two decisions channel 4
  ! makes.
  ! Every expression matches gen_diffuse_photon and its channel and energy
  ! draw sample_leaf_diffuse_photon (the channel from
  ! pick_launch_channel); the bin comes from ion_bin_of.
  !=========================================================================
  subroutine gen_diffuse_photon_qmc(photon, u)
    use ion_band_mod, only : ion_bin_of
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: u(:)
    real(kind=wp) :: uu, cost, sint, phi, eph, kT_eV, hei(4), ub
    real(kind=wp) :: be3s, be1p, be1s
    integer :: lo, hi, mid, il, ch

    !--- leaf from the CDF (binary search)
    uu = u(1)
    lo = 1;  hi = gas_nleaf
    do while (lo < hi)
       mid = (lo + hi)/2
       if (dif_cdf(mid) < uu) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    il = lo

    !--- uniform position within the leaf (dimensions 2-4)
    call leaf_random_position(il, u(2:4), photon%x, photon%y, photon%z)

    cost = 2.0_wp*u(5) - 1.0_wp
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*u(6)
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost

    !--- channel; ground continua sample par%diffuse_energy_model
    !--- (ground_photon_energy); the He I excited channel (4) samples its decay branch by energy
    !--- luminosity (fixed line energies; the two-photon branch from the
    !--- tabulated Drake shape).
    call pick_launch_channel(il, u(7), ch, hei)
    if (ch == 1) then
       eph = eth_HI
    else if (ch == 2) then
       eph = eth_HeI
    else if (ch == 3) then
       eph = eth_HeII
    end if
    if (ch <= 3) then
       kT_eV = kboltz_cgs*gas_Te(il)/ev2erg
       eph = ground_photon_energy(ch, eph, kT_eV, gas_Te(il), u(8))
    else if (ch == 4) then
       be3s = hei(1)
       be1p = hei(2)
       be1s = hei(3)
       ub = u(8)*(be3s + be1p + be1s)
       if (ub <= be3s) then
          eph = HEI_E3S
       else if (ub <= be3s + be1p) then
          eph = HEI_E1P
       else
          eph = hei_2ph_sample_energy(u(9))
       end if
    else if (ch == 5) then
       eph = heii_cascade_energy(gas_Te(il), u(8), u(9))
    else if (ch == CH_METAL_GROUND) then
       eph = metal_ground_energy(il, gas_Te(il), u(8), u(9))
    else if (ch == CH_METAL_VALENCE) then
       eph = metal_valence_energy(il, gas_Te(il), u(8), u(9))
    else
       eph = freefree_energy(il, gas_Te(il), u(8), u(9))
    end if

    photon%inu = ion_bin_of(eph)

    photon%wgt     = 1.0_wp
    photon%Lpacket = diffuse_packet_lum
    photon%source_channel = ch
    photon%energy_eV = eph
    photon%nscatt  = 0
    photon%inside  = .true.
    photon%from_external = .false.      ! diffuse packets peel isotropically
    photon%icell_amr = il
  end subroutine gen_diffuse_photon_qmc

  !--- In-band energy radiated per ground-state recombination [eV].  This is
  !--- what turns the recombination rate into the channel's energy luminosity,
  !--- so it MUST be the mean of the same distribution gen_diffuse_photon
  !--- samples; otherwise the emitted photon rate no longer equals
  !--- n_e n_ion alpha_1 V.
  !--- Energy radiated per He II recombination in each H-ionizing branch of
  !--- the He I cascade [eV], from the tabulated alpha_eff (hei_cascade_mod)
  !--- rather than the statistical 3/4 : 1/4 x 2/3 : 1/3 weights.  The
  !--- transport takes the same exits through leaf_channel_emission
  !--- (hei_leaf_excited_decays); this form is used by the gate
  !--- tests/hei_metastable_coupling of v1.00.
  subroutine hei_branch_energies(T_K, xHI, xHeI, e3s, e1p, e1s)
    real(kind=wp), intent(in)  :: T_K, xHI, xHeI
    real(kind=wp), intent(out) :: e3s, e1p, e1s
    real(kind=wp) :: r3s, r1p, r2q
    call hei_excited_decays(T_K, xHI, xHeI, r3s, r1p, r2q)
    e3s = r3s*HEI_E3S
    e1p = r1p*HEI_E1P
    !--- A converted decay radiates the 2^1S pair, 20.62 eV, not 21.22 eV;
    !--- the remaining 0.60 eV leaves as 2^1P -> 2^1S at 2.06 micron, which is
    !--- non-ionizing and so correctly absent from the band.
    e1s = r2q*hei_2ph_energy_per_decay()
  end subroutine hei_branch_energies

  !--- The same three branch energies with the 2^3S population coupled
  !--- (par%hei_metastable_coupling), per unit volume [eV cm^-3 s^-1]; the
  !--- exits are hei_excited_decays_coupled's (hei_recombination_photons_mod,
  !--- where the physics is written).
  subroutine hei_branch_energies_coupled(il, T_K, ne, nHI, nHeI, nHeII, &
                                         xHI, xHeI, e3s, e1p, e1s)
    integer,       intent(in)  :: il
    real(kind=wp), intent(in)  :: T_K, ne, nHI, nHeI, nHeII, xHI, xHeI
    real(kind=wp), intent(out) :: e3s, e1p, e1s
    real(kind=wp) :: r3s, r1p, r2q
    call hei_excited_decays_coupled(il, T_K, ne, nHI, nHeI, nHeII, xHI, xHeI, &
                                    r3s, r1p, r2q)
    e3s = r3s*HEI_E3S
    e1p = r1p*HEI_E1P
    e1s = r2q*hei_2ph_energy_per_decay()
  end subroutine hei_branch_energies_coupled

  !--- Emission channel from the uniform u: the first channel whose cumulative
  !--- energy luminosity passes u, over the channels that carry any.  A
  !--- channel switched off has weight zero and is skipped rather than left to
  !--- a final else, so a rounding step past the cumulative sum cannot select
  !--- it and reach a sampler that was never set up.  The comparison is the
  !--- same expression the if-chain used, so the draw is unchanged.
  integer function pick_channel(w, u) result(ch)
    real(kind=wp), intent(in) :: w(NCH), u
    real(kind=wp) :: acc, tot
    integer :: i
    tot = sum(w)
    acc = 0.0_wp
    ch  = 1
    do i = 1, NCH
       if (w(i) <= 0.0_wp) cycle
       acc = acc + w(i)
       ch  = i
       if (u*tot <= acc) return
    end do
  end function pick_channel

  !--- In-band luminosity of each metal ground continuum of leaf il per n_e
  !--- per unit volume [erg cm^-3 s^-1 per cm^-3]: n(X^(i+1)) times the
  !--- band coefficient of transition k.  One routine for the leaf emission
  !--- and both launchers, so the channel luminosity and the transition pick
  !--- cannot disagree; the stage fractions are the ones the packet opacity
  !--- uses (species_stage_cache_refresh, current gas state).
  function metal_ground_weights(il, T) result(w)
    use species_mod, only : species_transition, species_stage_fraction, elem_abund
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: w(MAX_METAL_TRANSITIONS)
    integer :: k, ie, it
    w = 0.0_wp
    if (.not. par%use_metals) return
    do k = 1, milne_metal_count()
       call species_transition(k, ie, it)
       w(k) = gas_nH(il)*elem_abund(ie)*species_stage_fraction(ie, it+1, il) &
              *milne_metal_band_coefficient(k, T)
    end do
  end function metal_ground_weights

  !--- In-band free-free luminosity of leaf il by net ion charge Z = 1..
  !--- FF_ZMAX, per n_e per unit volume: Z = 1 H+ and He+ (and the metal
  !--- stages II), Z = 2 He2+ (and stages III), Z >= 3 the metal stages
  !--- Z+1, the metals with par%metal_freefree (the switch of their cooling).
  function freefree_weights(il, T) result(w)
    use species_mod, only : n_elements, elem_nstage, elem_abund, &
                            species_stage_fraction
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: w(FF_ZMAX), nz(FF_ZMAX), nH
    integer :: ie, j, z
    nH = gas_nH(il)
    nz = 0.0_wp
    nz(1) = nH*(gas_xHII(il) + par%abund_He*gas_xHeII(il))
    nz(2) = nH*par%abund_He*gas_xHeIII(il)
    if (par%use_metals .and. par%metal_freefree) then
       do ie = 1, n_elements
          do j = 2, elem_nstage(ie)
             z = j - 1
             nz(z) = nz(z) + nH*elem_abund(ie)*species_stage_fraction(ie, j, il)
          end do
       end do
    end if
    do z = 1, FF_ZMAX
       w(z) = nz(z)*freefree_band_coefficient(z, T)
    end do
  end function freefree_weights

  !--- Photon energy [eV] of one channel-6 packet: the transition picked by
  !--- u_pick over metal_ground_weights, the energy from its Milne CDF.
  real(kind=wp) function metal_ground_energy(il, T_K, u_pick, u_energy) result(eph)
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T_K, u_pick, u_energy
    real(kind=wp) :: w(MAX_METAL_TRANSITIONS)
    integer :: k
    w = metal_ground_weights(il, T_K)
    k = pick_index(w(1:milne_metal_count()), u_pick)
    eph = milne_metal_sample_energy(k, T_K, u_energy)
  end function metal_ground_energy

  !--- Photon energy [eV] of one channel-7 packet: the charge picked by
  !--- u_pick over freefree_weights, the energy from its free-free CDF.
  real(kind=wp) function freefree_energy(il, T_K, u_pick, u_energy) result(eph)
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T_K, u_pick, u_energy
    integer :: z
    z = pick_index(freefree_weights(il, T_K), u_pick)
    eph = freefree_band_sample_energy(z, T_K, u_energy)
  end function freefree_energy

  !--- the first entry of w whose cumulative weight passes u (entries with
  !--- no weight skipped, as in pick_channel)
  integer function pick_index(w, u) result(k)
    real(kind=wp), intent(in) :: w(:), u
    real(kind=wp) :: acc, tot
    integer :: i
    tot = sum(w)
    acc = 0.0_wp
    k   = 1
    do i = 1, size(w)
       if (w(i) <= 0.0_wp) cycle
       acc = acc + w(i)
       k   = i
       if (u*tot <= acc) return
    end do
  end function pick_index

  !--- In-band channel-8 luminosity of each metal transition of leaf il per
  !--- n_e per unit volume [erg cm^-3 s^-1 per cm^-3]: n(X^(i+1)) times the
  !--- total (RR + DR) coefficient times the energy of the two photons, each
  !--- counted where it falls in [eion_min, eion_max).  X^i with fewer than
  !--- 3 electrons is left out, as in Cloudy (its iso-sequence ions).  One
  !--- routine for the leaf emission and both launchers.
  function metal_valence_weights(il, T) result(w)
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: w(MAX_METAL_TRANSITIONS), e(2), rate
    integer :: k, ie, it
    w = 0.0_wp
    do k = 1, metal_valence_count()
       if (.not. metal_valence_recombination(k, il, T, ie, it, rate, e)) cycle
       w(k) = rate*ev2erg*sum(e, mask=valence_line_in_band(e))
    end do
  end function metal_valence_weights

  !--- the same luminosity below eion_min (1) and at or above eion_max (2)
  function metal_valence_outside(il, T) result(lout)
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: lout(2), e(2), rate
    integer :: k, ie, it
    lout = 0.0_wp
    do k = 1, metal_valence_count()
       if (.not. metal_valence_recombination(k, il, T, ie, it, rate, e)) cycle
       lout(1) = lout(1) + rate*ev2erg*sum(e, mask=e < par%eion_min)
       lout(2) = lout(2) + rate*ev2erg*sum(e, mask=e >= par%eion_max)
    end do
  end function metal_valence_outside

  integer function metal_valence_count() result(n)
    use species_mod, only : species_transition_count
    n = 0
    if (par%use_metals) n = species_transition_count()
  end function metal_valence_count

  !--- transition k: its recombination rate per n_e [s^-1 per cm^-3, i.e.
  !--- n(X^(i+1)) alpha_RR+DR] and its two photon energies [eV]; .false. when
  !--- the recombined ion has fewer than 3 electrons
  logical function metal_valence_recombination(k, il, T, ie, it, rate, e) result(ok)
    use species_mod, only : species_transition, species_stage_fraction, &
                            species_recombination_coefficient, elem_abund, &
                            elem_eth, elem_atomic_number
    integer,       intent(in)  :: k, il
    real(kind=wp), intent(in)  :: T
    integer,       intent(out) :: ie, it
    real(kind=wp), intent(out) :: rate, e(2)
    call species_transition(k, ie, it)
    rate = 0.0_wp;  e = 0.0_wp
    !--- stage it (X^(it-1)+) keeps Z - it + 1 electrons
    ok = elem_atomic_number(ie) - it + 1 >= 3
    if (.not. ok) return
    rate = gas_nH(il)*elem_abund(ie)*species_stage_fraction(ie, it+1, il) &
           *species_recombination_coefficient(ie, it, T)
    e = VALENCE_FRACTION*elem_eth(ie, it)
  end function metal_valence_recombination

  elemental logical function valence_line_in_band(e) result(inb)
    real(kind=wp), intent(in) :: e
    inb = e >= par%eion_min .and. e < par%eion_max
  end function valence_line_in_band

  !--- Photon energy [eV] of one channel-8 packet: the transition picked by
  !--- u_pick over metal_valence_weights, then of its in-band lines the one
  !--- picked by u_line over their energy luminosities (equal photon rates,
  !--- so in proportion to the energies).
  real(kind=wp) function metal_valence_energy(il, T_K, u_pick, u_line) result(eph)
    use utility, only : abort_run
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T_K, u_pick, u_line
    real(kind=wp) :: w(MAX_METAL_TRANSITIONS), e(2), rate
    logical :: inb(2)
    integer :: k, ie, it
    w = metal_valence_weights(il, T_K)
    k = pick_index(w(1:metal_valence_count()), u_pick)
    if (.not. metal_valence_recombination(k, il, T_K, ie, it, rate, e)) &
       call abort_run('channel 8 picked a transition without photons')
    inb = valence_line_in_band(e)
    if (inb(1) .and. inb(2)) then
       eph = merge(e(1), e(2), u_line*(e(1) + e(2)) <= e(1))
    else if (inb(1)) then
       eph = e(1)
    else
       eph = e(2)
    end if
  end function metal_valence_energy

  !--- Photon energy [eV] of one He III cascade packet (channel 5).  The path
  !--- is picked by ENERGY luminosity from the same three terms
  !--- heii_branch_luminosity gives the leaf emission, so the branch CDF
  !--- and the channel luminosity cannot disagree.  One routine for both
  !--- launchers, for the same reason.
  real(kind=wp) function heii_cascade_energy(T_K, u_path, u_energy) result(eph)
    real(kind=wp), intent(in) :: T_K, u_path, u_energy
    real(kind=wp) :: lfb, llyman, l2q, ub
    call heii_branch_luminosity(T_K, lfb, llyman, l2q)
    ub = u_path*(lfb + llyman + l2q)
    if (ub <= lfb) then
       eph = heii_fb_sample_energy(T_K, u_energy)
    else if (ub <= lfb + llyman) then
       eph = heii_lyman_sample_energy(T_K, u_energy)
    else
       eph = heii_2q_sample_energy(u_energy)
    end if
  end function heii_cascade_energy

  real(kind=wp) function ground_mean_energy(ich, eth, kT_eV, T_K) result(mean_e)
    integer,       intent(in) :: ich
    real(kind=wp), intent(in) :: eth, kT_eV, T_K
    select case (trim(par%diffuse_energy_model))
    case ('milne')
       mean_e = milne_energy_per_recomb(ich, T_K)
    case ('exponential')
       mean_e = eth + kT_eV
    case default                          ! 'threshold'
       mean_e = eth
    end select
  end function ground_mean_energy

  !--- Photon energy [eV] of one ground-continuum packet from the uniform u.
  !--- One routine for both the pseudorandom and the Sobol launch, so the two
  !--- cannot drift apart.
  real(kind=wp) function ground_photon_energy(ich, eth, kT_eV, T_K, u) result(eph)
    integer,       intent(in) :: ich
    real(kind=wp), intent(in) :: eth, kT_eV, T_K, u
    select case (trim(par%diffuse_energy_model))
    case ('milne')
       eph = milne_sample_energy(ich, T_K, u)
    case ('exponential')
       eph = eth + kT_eV*(-log(max(u, tinest)))
    case default                          ! 'threshold'
       eph = eth
    end select
    eph = min(eph, par%eion_max*0.999_wp)
  end function ground_photon_energy

  subroutine diffuse_release()
    call free_grid_array(dif_cdf)
    call free_grid_array(dif_ch)
    call free_grid_array(reemitted_energy)
    call free_grid_array(absorber_psi)
    call free_grid_array(explicit_ch)
    call free_grid_array(absorber_count)
  end subroutine diffuse_release

end module diffuse_mod
