module ion_score_mod
!---------------------------------------------------------------------------
! Common ionizing-packet path scorer.
!
! Every direct analytic segment and every sampled scattered segment supplies
! the same path quantity
!
!   path_lum = Lpacket * weight * effective_path_length
!
! [erg/s * code length].  Every rate coefficient is scored at the packet's own
! photon%energy_eV; those reduced arrays are authoritative for gas_rates_mod,
! while private jt_ion_path scores become the published jt_ion_sum spectrum
! for diagnostics, SEDust, and grain heating.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use define
  use memory_mod, only : shared_host_rank, shared_host_size, sum_to_all_ranks, sum_to_root, &
                         shared_owner, allocate_shared, free_shared, publish_shared, shared_is_live, sum_into_shared
  use photoelectron_degradation_mod, only : N_EDEP, E_SECONDARY, &
                                            photoelectron_energy_weights
  implicit none
  private

  public :: ion_score_setup, ion_score_resize, ion_score_reset
  public :: score_ion_path, ion_score_reduce
  public :: ion_score_apply_hhe, ion_score_rates_publish
  public :: gamma_HI, gamma_HeI, gamma_HeII, heat_HI, heat_HeI, heat_HeII
  public :: ion_score_apply_dust_heat
  public :: ion_score_release
  public :: band_path_luminosity
  public :: ion_score_apply_sec
  public :: ion_score_energy_packet, ion_score_energy_totals
  public :: ion_score_scattered_escape, ion_score_lost_weight
  public :: ion_score_report_energy_closure, ion_score_report_metal_rates
  public :: ion_score_report_ledger, ion_score_ledger_leaf
  public :: LEDGER_NSRC

  !--- how a walk of raytrace_amr_mod ended, for the energy totals below.
  !--- FLIGHT_STOPPED_IN_GRID: a sampled flight reached its optical depth
  !--- inside the grid (the packet interacts there).  FLIGHT_ESCAPED: the
  !--- flight left through an open face (any face of a closed box, a z face
  !--- of the xy-periodic slab); for the edge walk, the direct transmission
  !--- e^-tau_edge leaves the grid (it is below double precision once the
  !--- walk stops at its opaque cutoff).  FLIGHT_LOST: the weight left the
  !--- calculation without leaving the nebula -- MAX_WALK_STEPS reached, or
  !--- no leaf found on re-entering the xy-periodic slab, or a start outside
  !--- the grid.  Russian roulette is not a loss: the survivors' 1/PSURV
  !--- keeps the expectation.
  integer, parameter, public :: FLIGHT_STOPPED_IN_GRID = 0
  integer, parameter, public :: FLIGHT_ESCAPED = 1
  integer, parameter, public :: FLIGHT_LOST = 2

  integer, parameter :: I_GHI = 1, I_GHEI = 2, I_GHEII = 3
  integer, parameter :: I_HHI = 4, I_HHEI = 5, I_HHEII = 6
  integer, parameter :: NHHE = 6
  !--- secondary-ionization (par%use_sec_ion) path-estimator layout: for each
  !--- absorber (H I, He I, He II) the photoelectron energy deposited above
  !--- E_SECONDARY, sigma (1 - E_th/E), split onto the N_EDEP energy nodes of
  !--- photoelectron_degradation_mod by the x-independent weights of E0, so
  !--- the state-dependent partition is applied afterwards exactly.  Row
  !--- (a-1)*N_EDEP + k is absorber a, node k.
  integer, parameter :: NSEC = 3*N_EDEP
  integer, parameter :: ENERGY_ACC_WP = selected_real_kind(18,300)

  real(kind=wp), allocatable :: hhe_rate_path(:,:) ! (NHHE,nleaf), private transport scores;
                                                   ! shared sums are stored separately; Sum(path_lum * coeff(E))
                                                   ! for the three photoionization
                                                   ! rates and the three photoheating
                                                   ! integrals.
  real(kind=wp), allocatable :: band_path(:)       ! (nleaf), private transport scores;
                                                   ! Sum(path_lum) over every scored
                                                   ! segment of every band the gas
                                                   ! iteration transports (ionizing,
                                                   ! FUV), all energies: positive
                                                   ! exactly when a packet crossed
                                                   ! the leaf in the pass.
  real(kind=wp), allocatable :: dust_abs_path(:)   ! (nleaf), private transport scores;
                                                   ! Sum(path_lum * sigma_abs,dust(E))
                                                   ! per leaf, the EUV/FUV grain-heating
                                                   ! integral.
  real(kind=wp), allocatable :: sec_ion_path(:,:)  ! (NSEC,nleaf), private transport scores;
                                                   ! shared sums are stored separately; the photoelectron
                                                   ! energy deposited above 30 eV,
                                                   ! by absorber and energy node.
  ! Private paths are transport scores only; published sums serve all readers.
  !--- hhe_rate_sum (NHHE, nleaf), node-shared: the path sums of the last
  !--- reduced pass from the reduction until ion_score_apply_hhe multiplies
  !--- them in place into the photoionization rates [s^-1] and photoheating
  !--- rates [erg/s per absorber particle], which it holds until the next
  !--- reduction: nothing reads it in between.
  real(kind=wp), pointer, contiguous :: hhe_rate_sum(:,:) => null()
  !--- the rates: views of the rows of hhe_rate_sum, associated with it and
  !--- nullified when it is freed
  real(kind=wp), pointer :: gamma_HI(:) => null(), gamma_HeI(:) => null(), &
                            gamma_HeII(:) => null()
  real(kind=wp), pointer :: heat_HI(:) => null(), heat_HeI(:) => null(), &
                            heat_HeII(:) => null()
  real(kind=wp), pointer, contiguous :: band_path_sum(:) => null()
  real(kind=wp), pointer, contiguous :: sec_ion_sum(:,:) => null()
  type(shared_owner) :: score_result_owner(3)
  integer :: score_nleaf = 0
  integer(kind=int64) :: direct_segments = 0_int64
  integer(kind=int64) :: scattered_segments = 0_int64
  !--- energy totals of the transported packets [erg/s], rank local in the
  !--- extended kind (_acc), then reduced.
  !--- (a) The direct split: each packet's luminosity L at its edge
  !---     transmission T = e^-tau_edge, extinguished L(1-T) and transmitted
  !---     L T.  emitted = extinguished + transmitted holds packet by packet,
  !---     so it checks the accumulation and reduction alone
  !---     (ion_score_report_energy_closure aborts past 5e-13).
  !--- (b) What the direct split cannot see: the weight of the scattered
  !---     flights that leave the grid (scattered_escaped), the weight lost
  !---     by a scattered flight (lost_scattered, which comes out of the
  !---     extinguished part) and the transmission of an edge walk that was
  !---     lost (lost_direct, which comes out of the transmitted part).
  !--- The physical totals are then
  !---     escaped  = transmitted - lost_direct + scattered_escaped
  !---     lost     = lost_direct + lost_scattered
  !---     absorbed = extinguished - scattered_escaped - lost_scattered
  !---              = emitted - escaped - lost,
  !--- formed from the extinguished part rather than from the emitted one so
  !--- that a run without scattering and without losses returns the direct
  !--- split itself, and an optically thin run keeps the precision of its
  !--- small absorbed power.  With scattering the absorbed total is exact
  !--- in expectation: the weight a_eff takes off at every interaction is
  !--- the absorbed share, and Russian roulette conserves the expectation.
  real(kind=wp) :: energy_emitted = 0.0_wp
  real(kind=wp) :: energy_extinguished = 0.0_wp
  real(kind=wp) :: energy_transmitted = 0.0_wp
  real(kind=wp) :: energy_scattered_escaped = 0.0_wp
  real(kind=wp) :: energy_lost_direct = 0.0_wp
  real(kind=wp) :: energy_lost_scattered = 0.0_wp
  !--- absorbed power by the path estimators the rates use [erg/s],
  !--- Sum path_lum kappa_abs over the scored segments (absorption_ledger
  !--- only); in expectation equal to the absorbed total above.
  real(kind=wp) :: energy_path_absorbed = 0.0_wp
  integer(kind=int64) :: lost_flights = 0_int64
  real(kind=ENERGY_ACC_WP) :: energy_emitted_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_extinguished_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_transmitted_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_scattered_escaped_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_lost_direct_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_lost_scattered_acc = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: energy_path_absorbed_acc = 0.0_ENERGY_ACC_WP
  !--- absorption ledger (par%absorption_ledger) [photons/s]: by source
  !--- (photon%source_channel 0..LEDGER_NSRC-1) the photons emitted, those
  !--- escaping (the direct transmission e^-tau_edge of every packet whose
  !--- edge walk was not lost, plus the weight of every scattered flight
  !--- that leaves the grid), and the
  !--- photons absorbed by each absorber, path_lum kappa_a / (E erg) on the
  !--- scored segments
  integer, parameter :: LEDGER_NSRC = 10, LEDGER_NABS = 5
  character(len=6), parameter :: LEDGER_ABS_NAME(LEDGER_NABS) = &
     ['H0    ', 'He0   ', 'He+   ', 'metals', 'dust  ']
  real(kind=ENERGY_ACC_WP) :: ledger_emitted(0:LEDGER_NSRC-1) = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: ledger_escaped(0:LEDGER_NSRC-1) = 0.0_ENERGY_ACC_WP
  real(kind=ENERGY_ACC_WP) :: ledger_absorbed(LEDGER_NABS,0:LEDGER_NSRC-1) = 0.0_ENERGY_ACC_WP
  !--- the same for H0, He0, He+ in every leaf [photons/s]:
  !--- (absorber, source, leaf), rank local then reduced, written to the
  !--- rates file as Ledger_H0 / Ledger_He0 / Ledger_He+ (nleaf, source)
  integer, parameter :: LEDGER_NLEAF_ABS = 3
  real(kind=wp), allocatable :: ledger_leaf(:,:,:)

contains

  subroutine ion_score_setup(nleaf)
    implicit none
    integer, intent(in) :: nleaf

    call ion_score_release()
    if (allocated(hhe_rate_path)) deallocate(hhe_rate_path)
    if (allocated(band_path)) deallocate(band_path)
    if (allocated(dust_abs_path)) deallocate(dust_abs_path)
    if (allocated(sec_ion_path)) deallocate(sec_ion_path)
    score_nleaf = nleaf
    allocate(hhe_rate_path(NHHE,nleaf))
    hhe_rate_path = 0.0_wp
    call allocate_shared(score_result_owner(1), hhe_rate_sum, [NHHE, nleaf])
    gamma_HI   => hhe_rate_sum(I_GHI,:)
    gamma_HeI  => hhe_rate_sum(I_GHEI,:)
    gamma_HeII => hhe_rate_sum(I_GHEII,:)
    heat_HI    => hhe_rate_sum(I_HHI,:)
    heat_HeI   => hhe_rate_sum(I_HHEI,:)
    heat_HeII  => hhe_rate_sum(I_HHEII,:)
    allocate(band_path(nleaf))
    band_path = 0.0_wp
    call allocate_shared(score_result_owner(2), band_path_sum, [nleaf])

    !--- EUV/FUV grain-heating integral: allocated only when dust is on.  Left
    !--- unallocated otherwise, so score_ion_path, the reduction, and the reset
    !--- are no-ops on the dust-off path.
    if (par%ion_add_dust) then
       allocate(dust_abs_path(nleaf))
       dust_abs_path = 0.0_wp
    end if

    !--- secondary-ionization integrals: allocated only when use_sec_ion is on.
    if (par%use_sec_ion) then
       allocate(sec_ion_path(NSEC,nleaf))
       sec_ion_path = 0.0_wp
       call allocate_shared(score_result_owner(3), sec_ion_sum, [NSEC, nleaf])
    end if

    if (par%use_metals) then
       block
         use species_mod, only : species_rate_path_setup
         call species_rate_path_setup(nleaf)
       end block
    end if
    if (allocated(ledger_leaf)) deallocate(ledger_leaf)
    if (par%absorption_ledger) then
       allocate(ledger_leaf(LEDGER_NLEAF_ABS, 0:LEDGER_NSRC-1, nleaf))
       ledger_leaf = 0.0_wp
    end if
    !--- He I 2^3S photoionization rate Phi_3 and its heating (the output
    !--- diagnostic par%hei_metastable and the coupling
    !--- par%hei_metastable_coupling)
    if (par%hei_metastable .or. par%hei_metastable_coupling) then
       block
         use hei_metastable_mod, only : hei_metastable_path_setup
         call hei_metastable_path_setup(nleaf)
       end block
    end if
  end subroutine ion_score_setup

  subroutine ion_score_resize(nleaf)
    integer, intent(in) :: nleaf
    call ion_score_setup(nleaf)
  end subroutine ion_score_resize

  subroutine ion_score_reset()
    if (.not. allocated(hhe_rate_path)) allocate(hhe_rate_path(NHHE, score_nleaf))
    if (.not. allocated(band_path)) allocate(band_path(score_nleaf))
    if (par%use_sec_ion .and. .not. allocated(sec_ion_path)) &
       allocate(sec_ion_path(NSEC, score_nleaf))
    if (allocated(hhe_rate_path)) hhe_rate_path = 0.0_wp
    if (allocated(band_path)) band_path = 0.0_wp
    if (allocated(dust_abs_path)) dust_abs_path = 0.0_wp
    if (allocated(sec_ion_path)) sec_ion_path = 0.0_wp
    direct_segments = 0_int64
    scattered_segments = 0_int64
    energy_emitted = 0.0_wp
    energy_extinguished = 0.0_wp
    energy_transmitted = 0.0_wp
    energy_scattered_escaped = 0.0_wp
    energy_lost_direct = 0.0_wp
    energy_lost_scattered = 0.0_wp
    energy_path_absorbed = 0.0_wp
    lost_flights = 0_int64
    energy_emitted_acc = 0.0_ENERGY_ACC_WP
    energy_extinguished_acc = 0.0_ENERGY_ACC_WP
    energy_transmitted_acc = 0.0_ENERGY_ACC_WP
    energy_scattered_escaped_acc = 0.0_ENERGY_ACC_WP
    energy_lost_direct_acc = 0.0_ENERGY_ACC_WP
    energy_lost_scattered_acc = 0.0_ENERGY_ACC_WP
    energy_path_absorbed_acc = 0.0_ENERGY_ACC_WP
    ledger_emitted = 0.0_ENERGY_ACC_WP
    ledger_escaped = 0.0_ENERGY_ACC_WP
    ledger_absorbed = 0.0_ENERGY_ACC_WP
    if (allocated(ledger_leaf)) ledger_leaf = 0.0_wp
    if (par%use_metals) then
       block
         use species_mod, only : species_rate_path_reset
         call species_rate_path_reset()
       end block
    end if
    if (par%hei_metastable .or. par%hei_metastable_coupling) then
       block
         use hei_metastable_mod, only : hei_metastable_path_reset
         call hei_metastable_path_reset()
       end block
    end if
  end subroutine ion_score_reset

  subroutine score_ion_path(photon, il, path_lum)
    use jtally_mod,       only : jt_ion_path, jt_ion_on
    use dust_ir_band_mod, only : transported_band, BAND_DUST_IR, &
                                 dust_ir_absorb_path
    use ion_packet_mod,   only : ion_packet_dust_optics
    implicit none
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: il
    real(kind=wp),     intent(in) :: path_lum
    integer :: inu
    real(kind=wp) :: energy, coeff(NHHE), sabs

    if (path_lum == 0.0_wp) return
    !--- Dust thermal re-emission packets sit below every gas photoionization
    !--- threshold, so they carry no photoionization, no photoheating, no
    !--- secondary ionization, and their energies lie outside
    !--- the ionizing-band bin grid jt_ion_path is defined on.  Their only
    !--- interaction is grain absorption, which is scored into the infrared
    !--- band's own estimator; every ionizing-band estimator is left untouched.
    if (transported_band == BAND_DUST_IR) then
       call ion_packet_dust_optics(photon, il, sabs)
       call dust_ir_absorb_path(il, path_lum*sabs)
       return
    end if
    inu = photon%inu
    if (jt_ion_on) jt_ion_path(inu,il) = jt_ion_path(inu,il) + path_lum
    band_path(il) = band_path(il) + path_lum
    !--- EUV/FUV grain-heating integral: accumulate the packet's dust absorption
    !--- cross section, evaluated at its exact energy for the grains of leaf il.
    if (allocated(dust_abs_path)) then
       call ion_packet_dust_optics(photon, il, sabs)
       dust_abs_path(il) = dust_abs_path(il) + path_lum*sabs
    end if
    !--- photoelectron energy above E_SECONDARY, by absorber and energy node,
    !--- at the packet's own energy.
    if (allocated(sec_ion_path)) then
       block
         real(kind=wp) :: en, sig(3), eth(3), w(N_EDEP)
         integer :: ia
         en  = photon%ionphys%energy_eV
         sig = [photon%ionphys%sigma_HI, photon%ionphys%sigma_HeI, &
                photon%ionphys%sigma_HeII]
         eth = [eth_HI, eth_HeI, eth_HeII]
         do ia = 1, 3
            if (en - eth(ia) <= E_SECONDARY) cycle
            call photoelectron_energy_weights(en - eth(ia), w)
            sec_ion_path((ia-1)*N_EDEP+1:ia*N_EDEP, il) = &
               sec_ion_path((ia-1)*N_EDEP+1:ia*N_EDEP, il) &
               + path_lum*sig(ia)*(1.0_wp - eth(ia)/en)*w
         end do
       end block
    end if
    if (photon%nscatt > 0) then
       scattered_segments = scattered_segments + 1_int64
    else
       direct_segments = direct_segments + 1_int64
    end if
    energy = photon%ionphys%energy_eV
    coeff(I_GHI)   = photon%ionphys%sigma_HI/(energy*ev2erg)
    coeff(I_GHEI)  = photon%ionphys%sigma_HeI/(energy*ev2erg)
    coeff(I_GHEII) = photon%ionphys%sigma_HeII/(energy*ev2erg)
    coeff(I_HHI)   = photon%ionphys%sigma_HI * &
                     max(1.0_wp-eth_HI/energy,0.0_wp)
    coeff(I_HHEI)  = photon%ionphys%sigma_HeI * &
                     max(1.0_wp-eth_HeI/energy,0.0_wp)
    coeff(I_HHEII) = photon%ionphys%sigma_HeII * &
                     max(1.0_wp-eth_HeII/energy,0.0_wp)
    hhe_rate_path(:,il) = hhe_rate_path(:,il) + path_lum*coeff
    if (par%use_metals) then
       block
         use species_mod, only : species_rate_path_score
         call species_rate_path_score(photon%ionphys%energy_eV, &
              photon%ionphys%sigma_metal, photon%ionphys%heat_metal, &
              photon%ionphys%n_metal, il, path_lum)
       end block
    end if
    if (par%hei_metastable .or. par%hei_metastable_coupling) then
       block
         use hei_metastable_mod, only : hei_metastable_path_score
         call hei_metastable_path_score(il, photon%ionphys%energy_eV, path_lum)
       end block
    end if
    if (par%absorption_ledger) call ledger_score(photon, il, path_lum)
  end subroutine score_ion_path

  !--- photons absorbed on one scored segment, by absorber, with the
  !--- opacity terms of ion_packet_opacity (dust: absorption only)
  subroutine ledger_score(photon, il, path_lum)
    use octree_mod,     only : amr_grid
    use gas_state_mod,  only : gas_nH, gas_xHI, gas_xHeI, gas_xHeII
    use ion_packet_mod, only : ion_packet_dust_optics
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: il
    real(kind=wp),     intent(in) :: path_lum
    real(kind=wp) :: kap(LEDGER_NABS), nH, sabs
    integer :: is
    nH = gas_nH(il)
    kap = 0.0_wp
    kap(1) = nH*gas_xHI(il)*photon%ionphys%sigma_HI*par%distance2cm
    kap(2) = nH*par%abund_He*gas_xHeI(il)*photon%ionphys%sigma_HeI*par%distance2cm
    kap(3) = nH*par%abund_He*gas_xHeII(il)*photon%ionphys%sigma_HeII*par%distance2cm
    if (par%use_metals .and. par%ion_metal_abs) then
       block
         use species_mod, only : species_cached_opacity
         kap(4) = nH*species_cached_opacity(photon%ionphys%sigma_metal, &
                  photon%ionphys%n_metal, il)*par%distance2cm
       end block
    end if
    if (par%ion_add_dust) then
       call ion_packet_dust_optics(photon, il, sabs)
       kap(5) = amr_grid%rhokap(il)*sabs
    end if
    is = min(max(photon%source_channel, 0), LEDGER_NSRC-1)
    kap = path_lum*kap/(photon%ionphys%energy_eV*ev2erg)
    ledger_absorbed(:,is) = ledger_absorbed(:,is) + real(kap, ENERGY_ACC_WP)
    ledger_leaf(:,is,il) = ledger_leaf(:,is,il) + kap(1:LEDGER_NLEAF_ABS)
    !--- the same absorptions in energy [erg/s], for the comparison with the
    !--- physical absorbed total (ion_score_report_energy_closure)
    energy_path_absorbed_acc = energy_path_absorbed_acc &
       + real(sum(kap), ENERGY_ACC_WP)*real(photon%ionphys%energy_eV*ev2erg, ENERGY_ACC_WP)
  end subroutine ledger_score

  !--- photons/s absorbed by absorber ia (1 H0, 2 He0, 3 He+) in every leaf
  !--- from source is, after ion_score_reduce
  ! Reduced leaf ledger values are valid on world rank 0 only.
  subroutine ion_score_ledger_leaf(ia, is, out)
    integer,       intent(in)  :: ia, is
    real(kind=wp), intent(out) :: out(:)
    out = ledger_leaf(ia, is, 1:size(out))
  end subroutine ion_score_ledger_leaf

  !--- one launched packet at its edge walk: the direct split of its
  !--- luminosity by the edge transmission e^-tau_edge.  edge_flight is how
  !--- the edge walk ended; FLIGHT_LOST (MAX_WALK_STEPS, or no leaf on
  !--- re-entering the xy-periodic slab) books the transmitted part as lost
  !--- instead of escaped.  That cannot undo the path estimates the walk has
  !--- already scored up to where it stopped, nor the forced interaction
  !--- drawn on its truncated tau_edge; it only keeps the truncated
  !--- transmission out of the escape and makes the event visible (lost
  !--- weight and count in the energy report, slab_walk_kills).
  subroutine ion_score_energy_packet(photon, tau_edge, edge_flight)
    use dust_ir_band_mod, only : transported_band, BAND_DUST_IR, &
                                 dust_ir_escape_packet
    type(photon_type), intent(in) :: photon
    real(kind=wp), intent(in) :: tau_edge
    integer, intent(in) :: edge_flight
    real(kind=wp) :: luminosity, transmission
    logical :: edge_lost
    edge_lost = edge_flight == FLIGHT_LOST
    !--- an infrared packet belongs to the dust thermal band's own ledger, not
    !--- to the ionizing band's.
    if (transported_band == BAND_DUST_IR) then
       call dust_ir_escape_packet(photon, tau_edge, edge_lost)
       return
    end if
    luminosity = photon%Lpacket*photon%wgt
    transmission = exp(-max(tau_edge,0.0_wp))
    energy_emitted_acc = energy_emitted_acc + real(luminosity, ENERGY_ACC_WP)
    !--- L (1 - T) at full relative accuracy for every tau_edge
    !--- (define::extinguished_fraction; L - L T vanished in thin media)
    energy_extinguished_acc = energy_extinguished_acc + real( &
       luminosity*extinguished_fraction(max(tau_edge,0.0_wp)), ENERGY_ACC_WP)
    energy_transmitted_acc = energy_transmitted_acc + real( &
       luminosity*transmission, ENERGY_ACC_WP)
    if (edge_lost) then
       energy_lost_direct_acc = energy_lost_direct_acc + real( &
          luminosity*transmission, ENERGY_ACC_WP)
       lost_flights = lost_flights + 1_int64
    end if
    if (par%absorption_ledger) then
       block
         integer :: is
         real(kind=wp) :: nphot
         is = min(max(photon%source_channel, 0), LEDGER_NSRC-1)
         nphot = luminosity/(photon%energy_eV*ev2erg)
         ledger_emitted(is) = ledger_emitted(is) + real(nphot, ENERGY_ACC_WP)
         if (.not. edge_lost) ledger_escaped(is) = ledger_escaped(is) &
            + real(nphot*transmission, ENERGY_ACC_WP)
       end block
    end if
  end subroutine ion_score_energy_packet

  !--- a dust-scattered flight left the grid through an open face
  !--- (raytrace_amr_mod::transport_ion_packet): its remaining weight
  !--- escapes.  The one entry point for both bands: an infrared packet goes
  !--- to the dust thermal band's escape and escaping spectrum; an ionizing
  !--- one to the escaped energy total always and, with
  !--- par%absorption_ledger, to its source's ledger escape [photons/s].
  subroutine ion_score_scattered_escape(photon)
    use dust_ir_band_mod, only : transported_band, BAND_DUST_IR, &
                                 dust_ir_scattered_escape
    type(photon_type), intent(in) :: photon
    real(kind=wp) :: luminosity
    integer :: is
    if (transported_band == BAND_DUST_IR) then
       call dust_ir_scattered_escape(photon)
       return
    end if
    luminosity = photon%wgt*photon%Lpacket
    energy_scattered_escaped_acc = energy_scattered_escaped_acc &
       + real(luminosity, ENERGY_ACC_WP)
    if (.not. par%absorption_ledger) return
    is = min(max(photon%source_channel, 0), LEDGER_NSRC-1)
    ledger_escaped(is) = ledger_escaped(is) + real( &
       luminosity/(photon%energy_eV*ev2erg), ENERGY_ACC_WP)
  end subroutine ion_score_scattered_escape

  !--- the remaining weight of a scattered flight left the calculation
  !--- without leaving the nebula (FLIGHT_LOST, or a flight the scattering
  !--- loop cannot continue): booked as lost in the band it belongs to.
  !--- Normally zero; nonzero values are reported, not hidden.
  subroutine ion_score_lost_weight(photon)
    use dust_ir_band_mod, only : transported_band, BAND_DUST_IR, &
                                 dust_ir_lost_weight
    type(photon_type), intent(in) :: photon
    if (transported_band == BAND_DUST_IR) then
       call dust_ir_lost_weight(photon%wgt*photon%Lpacket)
       return
    end if
    energy_lost_scattered_acc = energy_lost_scattered_acc &
       + real(photon%wgt*photon%Lpacket, ENERGY_ACC_WP)
    lost_flights = lost_flights + 1_int64
  end subroutine ion_score_lost_weight

  subroutine ion_score_reduce()
    use mpi
    implicit none
    integer :: ierr
    integer(kind=int64) :: counts(3)
    real(kind=wp) :: energy_totals(7)

    call sum_into_shared(hhe_rate_path, score_result_owner(1))
    deallocate(hhe_rate_path)
    call sum_into_shared(band_path, score_result_owner(2))
    deallocate(band_path)
    if (allocated(dust_abs_path)) call sum_to_all_ranks(dust_abs_path)
    if (allocated(sec_ion_path)) then
       call sum_into_shared(sec_ion_path, score_result_owner(3))
       deallocate(sec_ion_path)
    end if
    counts = [direct_segments, scattered_segments, lost_flights]
    call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 3, MPI_INTEGER8, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    direct_segments = counts(1)
    scattered_segments = counts(2)
    lost_flights = counts(3)
    energy_totals = real([energy_emitted_acc, energy_extinguished_acc, &
       energy_transmitted_acc, energy_scattered_escaped_acc, &
       energy_lost_direct_acc, energy_lost_scattered_acc, &
       energy_path_absorbed_acc], wp)
    call MPI_ALLREDUCE(MPI_IN_PLACE, energy_totals, 7, &
                       MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    energy_emitted = energy_totals(1)
    energy_extinguished = energy_totals(2)
    energy_transmitted = energy_totals(3)
    energy_scattered_escaped = energy_totals(4)
    energy_lost_direct = energy_totals(5)
    energy_lost_scattered = energy_totals(6)
    energy_path_absorbed = energy_totals(7)
    if (par%absorption_ledger) call ledger_reduce()
    if (par%use_metals) then
       block
         use species_mod, only : species_rate_path_reduce
         call species_rate_path_reduce()
       end block
    end if
    if (par%hei_metastable .or. par%hei_metastable_coupling) then
       block
         use hei_metastable_mod, only : hei_metastable_path_reduce
         call hei_metastable_path_reduce()
       end block
    end if
  end subroutine ion_score_reduce

  !--- the ledger sums over ranks, in double precision (the sums of each rank
  !--- were accumulated in the extended kind)
  subroutine ledger_reduce()
    use mpi
    real(kind=wp) :: buf((2 + LEDGER_NABS)*LEDGER_NSRC)
    integer :: ierr, n
    n = LEDGER_NSRC
    buf(1:n)         = real(ledger_emitted, wp)
    buf(n+1:2*n)     = real(ledger_escaped, wp)
    buf(2*n+1:)      = reshape(real(ledger_absorbed, wp), [LEDGER_NABS*n])
    call MPI_ALLREDUCE(MPI_IN_PLACE, buf, size(buf), MPI_DOUBLE_PRECISION, &
                       MPI_SUM, MPI_COMM_WORLD, ierr)
    ledger_emitted  = real(buf(1:n), ENERGY_ACC_WP)
    ledger_escaped  = real(buf(n+1:2*n), ENERGY_ACC_WP)
    ledger_absorbed = real(reshape(buf(2*n+1:), [LEDGER_NABS, n]), ENERGY_ACC_WP)
    call sum_to_root(ledger_leaf)
  end subroutine ledger_reduce

  !--- one row for each source that emitted: emitted, absorbed by each
  !--- absorber, escaped [photons/s], and the closure
  !--- (absorbed + escaped)/emitted - 1.  Without dust scattering every
  !--- packet closes exactly (the edge walk scores e^-tau_in - e^-tau_out
  !--- in each leaf, escaped is e^-tau_edge), so the closure is rounding.
  !--- With it the scattered absorption is a path-length estimator and the
  !--- escape is the direct transmission plus the scattered flights that
  !--- leave the grid; the two close in expectation, and a finite sample
  !--- leaves Monte Carlo noise.  A lost flight (FLIGHT_LOST, reported with
  !--- the energy totals) escapes nowhere, so it shows in the closure as
  !--- -lost/emitted.  The header names the pass (label).
  subroutine ion_score_report_ledger(label)
    character(len=*), intent(in) :: label
    character(len=8), parameter :: SRC_NAME(0:LEDGER_NSRC-1) = &
       ['star    ', 'dif1 HI ', 'dif2 HeI', 'dif3HeII', 'dif4 HeI', &
        'dif5HeII', 'dif6 met', 'dif7 ff ', 'dif8 val', 'star FUV']
    integer :: is
    real(kind=wp) :: em, ab(LEDGER_NABS), es
    if (.not. par%absorption_ledger .or. mpar%p_rank /= 0) return
    write(*,'(a,5(3x,a6),3x,a,3x,a,3x,3a)') ' LEDGER: source   emitted      ', &
       LEDGER_ABS_NAME, 'escaped    ', '(abs+esc)/em-1', '[', trim(label), ']'
    do is = 0, LEDGER_NSRC-1
       em = real(ledger_emitted(is), wp)
       if (em <= 0.0_wp) cycle
       ab = real(ledger_absorbed(:,is), wp)
       es = real(ledger_escaped(is), wp)
       write(*,'(a,a8,7es12.4e3,es11.2)') ' LEDGER: ', SRC_NAME(is), em, ab, es, &
          (sum(ab) + es)/em - 1.0_wp
    end do
  end subroutine ion_score_report_ledger

  !--- The H/He rates of the reduced pass, formed in place in hhe_rate_sum
  !--- (gamma_HI .. heat_HeII).  The node's ranks take disjoint leaves;
  !--- ion_score_rates_publish publishes them once every writer of the node
  !--- (diffuse_mod::diffuse_apply_hei_584 too) has finished.  Call once
  !--- after each reduction: a second call would normalize twice.
  subroutine ion_score_apply_hhe()
    use octree_mod, only : leaf_half
    implicit none
    real(kind=wp) :: fac
    integer :: il

    if (.not. associated(hhe_rate_sum)) &
       call abort_run('H/He path estimators are not allocated')
    do il = shared_host_rank() + 1, score_nleaf, shared_host_size()
       fac = 1.0_wp / ((2.0_wp*leaf_half(il))**3 * par%distance2cm**2)
       hhe_rate_sum(:,il) = hhe_rate_sum(:,il)*fac
    end do
  end subroutine ion_score_apply_hhe

  subroutine ion_score_rates_publish()
    call publish_shared(score_result_owner(1:1))
  end subroutine ion_score_rates_publish

  !--- Sum(path_lum) [erg/s * code length] of the last reduced pass in
  !--- leaf il over every band the gas iteration transports (band_path):
  !--- 4 pi J V integrated over the transported band, up to the factor of
  !--- ion_score_apply_hhe.  Positive exactly when a packet crossed the leaf.
  real(kind=wp) function band_path_luminosity(il) result(path)
    integer, intent(in) :: il
    path = band_path_sum(il)
  end function band_path_luminosity

  subroutine ion_score_apply_dust_heat(heat_dust)
    !--- EUV/FUV grain heating [erg/s/cm^3] per leaf.  dust_abs_path
    !--- = Sum(path_lum * sigma_abs,dust(E)) with the factor below is the
    !--- transport form of
    !---   heat_dust = 4 pi J_abs rhokap / distance2cm,
    !--- since jt_ion_sum = Sum path_lum gives 4 pi J dnu after the same factor.
    use octree_mod, only : leaf_half, amr_grid
    implicit none
    real(kind=wp), intent(out) :: heat_dust(:)
    real(kind=wp) :: fac
    integer :: il

    if (.not. allocated(dust_abs_path)) &
       call abort_run('dust-absorption path estimator is not allocated')
    do il = 1, score_nleaf
       fac = 1.0_wp / ((2.0_wp*leaf_half(il))**3 * par%distance2cm**2)
       heat_dust(il) = dust_abs_path(il)*fac &
                       * amr_grid%rhokap(il)/par%distance2cm
    end do
  end subroutine ion_score_apply_dust_heat

  !--- physical energy totals of the last reduced pass [erg/s]: emitted,
  !--- absorbed (in the gas and the grains), escaped (direct transmission
  !--- plus scattered flights leaving the grid) and lost; see the
  !--- definitions at the module variables.
  subroutine ion_score_energy_totals(emitted, absorbed, escaped, lost)
    real(kind=wp), intent(out) :: emitted, absorbed, escaped, lost
    emitted  = energy_emitted
    escaped  = energy_transmitted - energy_lost_direct + energy_scattered_escaped
    lost     = energy_lost_direct + energy_lost_scattered
    absorbed = energy_extinguished - energy_scattered_escaped - energy_lost_scattered
  end subroutine ion_score_energy_totals

  subroutine ion_score_report_energy_closure()
    !--- Two energy statements of the transported packets.
    !--- direct split: emitted = extinguished + transmitted per packet by
    !---    construction (each packet's luminosity is split by its edge
    !---    transmission), so the residual measures only the accumulation
    !---    error of the reduced sums; past 5e-13 the run aborts.  With dust
    !---    scattering "extinguished" includes the scattered-out energy, and
    !---    without it it is the absorbed energy.
    !--- physical: absorbed / escaped / lost (ion_score_energy_totals), the
    !---    quantities the rates file carries as L_ABS / L_ESC / L_LOST.
    !--- With par%absorption_ledger the absorbed power of the path estimators
    !--- the rates use is compared with the physical absorbed total; the two
    !--- agree exactly without scattering and to Monte Carlo noise with it.
    implicit none
    real(kind=wp) :: closure, emitted, absorbed, escaped, lost

    closure = abs(energy_extinguished+energy_transmitted-energy_emitted) / &
              max(energy_emitted,tiny(1.0_wp))
    call ion_score_energy_totals(emitted, absorbed, escaped, lost)
    if (mpar%p_rank == 0) then
       write(*,'(a,2(i0,1x))') &
          ' ION: continuous scored path segments direct/scattered = ', &
          direct_segments, scattered_segments
       write(*,'(a)') ' ION: continuous H/He direct rates: ACTIVE'
       write(*,'(a,3es14.6)') &
          ' ION: continuous energy direct split emitted/extinguished/transmitted = ', &
          energy_emitted, energy_extinguished, energy_transmitted
       write(*,'(a,es11.3)') &
          ' ION: continuous energy direct split closure = ', closure
       write(*,'(a,3es14.6,a,i0,a)') &
          ' ION: continuous energy absorbed/escaped/lost = ', &
          absorbed, escaped, lost, '  (', lost_flights, ' lost flights)'
       if (par%absorption_ledger) write(*,'(a,es14.6,a,es11.3)') &
          ' ION: continuous energy absorbed by the path estimators = ', &
          energy_path_absorbed, ';  minus absorbed, over emitted = ', &
          (energy_path_absorbed - absorbed)/max(emitted, tiny(1.0_wp))
       if (lost > 0.0_wp) write(*,'(a,es11.3,a)') &
          ' ION: WARNING: ', lost/max(emitted, tiny(1.0_wp)), &
          ' of the emitted energy was lost (MAX_WALK_STEPS or a failed'// &
          ' xy-periodic re-entry); the path estimates of those walks are partial.'
    end if
    if (closure > 5.0e-13_wp) then
       block
         character(len=160) :: reason
         write(reason,'(a,es11.3,a)') 'the continuous energy direct split closure ', &
            closure, ' exceeds 5e-13 (accumulation or reduction error).'
         call abort_run(trim(reason))
       end block
    end if
  end subroutine ion_score_report_energy_closure


  subroutine ion_score_apply_sec(edep)
    !--- Photoelectron energy deposition rate above E_SECONDARY [erg/s per
    !--- absorber particle], edep(k, a, leaf) for energy node k and absorber
    !--- a = 1 (H I), 2 (He I), 3 (He II): sec_ion_sum with the factor that
    !--- turns Sum(path_lum coeff) into Int 4 pi J_nu coeff dnu, as for the
    !--- photoheating.  Summed over k it is the part of heat_* whose
    !--- photoelectrons exceed E_SECONDARY.
    use octree_mod, only : leaf_half
    implicit none
    real(kind=wp), intent(inout) :: edep(:,:,:)   ! node-shared, this rank's share
    real(kind=wp) :: fac
    integer :: il

    if (.not. associated(sec_ion_sum)) &
       call abort_run('secondary-ionization path estimators are not allocated')
    !--- node-shared output: the node's ranks take disjoint leaves
    do il = shared_host_rank() + 1, score_nleaf, shared_host_size()
       fac = 1.0_wp / ((2.0_wp*leaf_half(il))**3 * par%distance2cm**2)
       edep(:,:,il) = reshape(sec_ion_sum(:,il)*fac, [N_EDEP, 3])
    end do
  end subroutine ion_score_apply_sec


  subroutine ion_score_report_metal_rates()
    if (.not. par%use_metals) return
    if (mpar%p_rank == 0) &
       write(*,'(a)') ' ION: continuous metal direct rates: ACTIVE'
  end subroutine ion_score_report_metal_rates

  subroutine ion_score_release()
    call publish_shared(score_result_owner)
    nullify(gamma_HI, gamma_HeI, gamma_HeII, heat_HI, heat_HeI, heat_HeII)
    if (shared_is_live(score_result_owner(1))) call free_shared(score_result_owner(1), hhe_rate_sum)
    if (shared_is_live(score_result_owner(2))) call free_shared(score_result_owner(2), band_path_sum)
    if (shared_is_live(score_result_owner(3))) call free_shared(score_result_owner(3), sec_ion_sum)
    if (allocated(hhe_rate_path)) deallocate(hhe_rate_path)
    if (allocated(band_path)) deallocate(band_path)
    if (allocated(sec_ion_path)) deallocate(sec_ion_path)
  end subroutine ion_score_release

end module ion_score_mod
