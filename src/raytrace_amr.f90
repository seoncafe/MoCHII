! MoCHII: copied from MoCafe_v2.00/src/raytrace_amr.f90 (2026-07-11)
module raytrace_amr_mod
!---------------------------------------------------------------------------
! AMR octree raytrace (dust-only).
!
!   Positions and path lengths are in CODE UNITS; amr_grid%rhokap(il) is the
!   grey dust opacity per code unit, so tau = rhokap*ds is dimensionless.
!   Octant traversal uses the precomputed neighbor table (amr_next_leaf,
!   O(1) per face crossing).  Face index iface: 1=+x 2=-x 3=+y 4=-y 5=+z 6=-z.
!
! Bound to the raytrace_to_tau / raytrace_to_edge procedure pointers for
! grid_type='amr'; scattering and peeling-off are SHARED with the Cartesian
! dust path (dust scattering is leaf-independent).  Boundary handling honors
! par%xy_periodic / xy_symmetry /
! xyz_symmetry (no frequency shift for grey dust); a space-filling octree has
! no refinement gaps, so amr_next_leaf alone suffices for the transport walk.
!
! MoCHII: the three ionizing-band walks (raytrace_ion_to_edge_amr,
! raytrace_ion_to_tau_amr, raytrace_ion_tau_only_amr) are the entry points
! for every medium; a clump medium (amr_grid%clump) is handed to
! raytrace_clump_mod before any leaf lookup, the 'car' raster with
! par%car_walk = 'dda' to the DDA walks below.  transport_ion_packet is
! shared by all media.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use octree_mod
  use jtally_mod, only : slab_tally_on, slab_bnd_add
  use ion_score_mod, only : score_ion_path, ion_score_energy_packet, &
                            ion_score_scattered_escape, ion_score_lost_weight, &
                            ion_score_forced_interaction, ion_score_interaction, &
                            ion_score_interaction_absorption, &
                            ion_score_reemission, ion_score_roulette, &
                            ion_score_continuation_factor, &
                            ion_score_gain_history_weight, &
                            FLIGHT_STOPPED_IN_GRID, FLIGHT_ESCAPED, FLIGHT_LOST
  use ion_packet_mod, only : build_ion_packet_physics, ion_packet_opacity, &
                             ion_packet_dust_optics, &
                             ion_packet_gas_opacity, ion_packet_absorber_opacities
  use raytrace_clump_mod, only : raytrace_ion_to_edge_clump, raytrace_ion_to_tau_clump, &
                                 raytrace_ion_tau_only_clump
  implicit none
  private

  public :: raytrace_to_tau_amr
  public :: raytrace_to_edge_amr
  public :: raytrace_ion_to_edge_amr
  public :: raytrace_ion_to_tau_amr
  public :: raytrace_ion_tau_only_amr
  public :: transport_ion_packet
  public :: slab_walk_report

  real(wp), parameter :: tau_huge = 745.2_wp  ! exp(-tau_huge) ~ 0 in double

  !--- Safety net for the xy-periodic slab walks.  A near-grazing ray (kz -> 0)
  !--- through a nearly transparent medium can wrap the x/y faces indefinitely
  !--- without ever reaching a z-face or accumulating tau.  The source-side
  !--- guards (beam theta strictly < 90 deg; isotropic mu floored away from 0)
  !--- prevent kz = 0 exactly, so any legitimate walk terminates; MAX_WALK_STEPS
  !--- caps the residual pathology far above any physical traversal length (a
  !--- normal slab crosses O(nz/mu) cells).  A capped packet is terminated
  !--- safely and counted in slab_walk_kills (rank-local, reported once); in
  !--- the ionizing and infrared transport its walk ends as FLIGHT_LOST, so
  !--- its remaining weight enters the energy totals as lost, not escaped.
  integer, parameter :: MAX_WALK_STEPS = 20000000
  integer :: slab_walk_kills = 0
  !--- Failure detector of par%diffuse_launch = 'absorption_reemission': the
  !--- interactions one packet history may take (photon%nevent) before the
  !--- run is stopped (history_event_limit).  An interaction keeps the
  !--- expected weight W t and Russian roulette ends a history once its
  !--- weight falls below WMIN, so a history whose t stays below 1 takes of
  !--- order ln(WMIN)/ln(t) interactions.  t may exceed 1 where the in-band
  !--- energy of a recombination exceeds the absorbed photon's (measured up
  !--- to 1.16 with the He I 2^3S coupling, 2026-11-13); only a region that
  !--- recycles without net destruction or escape comes near the limit.
  !--- Measured on the G1 sphere (pure hydrogen, 2026-11-13, 8 ranks):
  !--- 2.1e8 interactions in 58 s, about 4.6e5 per second on one rank, so
  !--- 1e7 interactions stop a non-destroying history within about 20 s,
  !--- while the longest pass there averaged about 200 interactions for one
  !--- history.
  integer, parameter :: MAX_HISTORY_EVENTS = 10000000

contains

  !=========================================================================
  ! Reduce and report the near-grazing max-step guard hits once.  Prints
  ! nothing when the guard never fired (the normal case).
  !=========================================================================
  subroutine slab_walk_report()
    use define
    use mpi
    implicit none
    integer :: ierr, total
    call MPI_ALLREDUCE(slab_walk_kills, total, 1, MPI_INTEGER, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    if (mpar%p_rank == 0 .and. total > 0) write(*,'(a,i0,a)') &
       ' WARNING: ', total, ' packet(s) hit the slab max-step guard '// &
       '(near-grazing ray in the periodic slab) and were terminated early.'
    slab_walk_kills = 0
  end subroutine slab_walk_report

  !=========================================================================
  subroutine raytrace_to_tau_amr(photon, grid, tau_in)
    use define
    implicit none
    type(photon_type), intent(inout) :: photon
    type(grid_type),   intent(inout) :: grid   ! unused for AMR; interface conformance
    real(wp),          intent(in)    :: tau_in

    integer  :: il, il_new, icell, iface
    real(wp) :: x, y, z, kx, ky, kz
    real(wp) :: tau, t_exit, d_step, rhokap

    !--- cube geometry only: no MoCHII path binds this walk to a clump medium
    if (amr_grid%clump) call abort_run('raytrace_to_tau_amr walks cube leaves; '// &
       'it is not defined for par%grid_type = ''clump''.')

    x  = photon%x;    y  = photon%y;    z  = photon%z
    kx = photon%kx;   ky = photon%ky;   kz = photon%kz
    il = photon%icell_amr

    if (il <= 0) then
      il = amr_find_leaf(x, y, z)
      if (il <= 0) then
        photon%inside = .false.
        return
      end if
    end if

    tau = 0.0_wp
    do while (photon%inside)
      icell = leaf_cell(il)
      call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
      rhokap = amr_grid%rhokap(il)

      if (tau + t_exit * rhokap >= tau_in) then
        if (rhokap > 0.0_wp) then
          d_step = (tau_in - tau) / rhokap
        else
          d_step = t_exit
        end if
        x = x + d_step * kx
        y = y + d_step * ky
        z = z + d_step * kz
        tau = tau_in
        exit
      end if

      tau = tau + t_exit * rhokap
      x = x + t_exit * kx
      y = y + t_exit * ky
      z = z + t_exit * kz

      il_new = amr_next_leaf(icell, iface, x, y, z)

      if (il_new <= 0) then
        if (par%xy_periodic) then
          select case (iface)
          case (1); x = x - amr_grid%xrange
          case (2); x = x + amr_grid%xrange
          case (3); y = y - amr_grid%yrange
          case (4); y = y + amr_grid%yrange
          end select
          if (iface <= 4) il_new = amr_find_leaf(x, y, z)
        else if (par%xyz_symmetry) then
          select case (iface)
          case (2);  kx = -kx;  il_new = il
          case (4);  ky = -ky;  il_new = il
          case (6);  kz = -kz;  il_new = il
          end select
        end if
      end if

      if (il_new <= 0) then
        photon%inside = .false.
        exit
      end if
      il = il_new
    end do

    photon%x  = x;   photon%y  = y;   photon%z  = z
    photon%kx = kx;  photon%ky = ky;  photon%kz = kz
    photon%icell_amr = il
  end subroutine raytrace_to_tau_amr

  !=========================================================================
  ! Integrate the dust optical depth from photon0 to the box edge.  photon0
  ! is read-only.  Bound to raytrace_to_edge for the peeling-off estimator.
  !=========================================================================
  subroutine raytrace_to_edge_amr(photon0, grid, tau)
    use define
    implicit none
    type(photon_type), intent(in)  :: photon0
    type(grid_type),   intent(in)  :: grid
    real(wp),          intent(out) :: tau

    integer  :: il, il_new, icell, iface
    real(wp) :: x, y, z, kx, ky, kz, t_exit, rhokap

    if (amr_grid%clump) call abort_run('raytrace_to_edge_amr walks cube leaves; '// &
       'it is not defined for par%grid_type = ''clump''.')
    x  = photon0%x;    y  = photon0%y;    z  = photon0%z
    kx = photon0%kx;   ky = photon0%ky;   kz = photon0%kz
    il = photon0%icell_amr

    tau = 0.0_wp
    if (il <= 0) then
      il = amr_find_leaf(x, y, z)
      if (il <= 0) return
    end if

    do
      icell  = leaf_cell(il)
      call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
      rhokap = amr_grid%rhokap(il)
      tau = tau + t_exit * rhokap
      if (tau >= tau_huge) return

      x = x + t_exit * kx
      y = y + t_exit * ky
      z = z + t_exit * kz
      il_new = amr_next_leaf(icell, iface, x, y, z)

      if (il_new <= 0) then
        if (par%xy_periodic) then
          select case (iface)
          case (1); x = x - amr_grid%xrange
          case (2); x = x + amr_grid%xrange
          case (3); y = y - amr_grid%yrange
          case (4); y = y + amr_grid%yrange
          end select
          if (iface <= 4) il_new = amr_find_leaf(x, y, z)
        else if (par%xyz_symmetry) then
          select case (iface)
          case (2);  kx = -kx;  il_new = il
          case (4);  ky = -ky;  il_new = il
          case (6);  kz = -kz;  il_new = il
          end select
        end if
      end if

      if (il_new <= 0) return
      il = il_new
    end do
  end subroutine raytrace_to_edge_amr

  !=========================================================================
  ! MoCHII: full ionizing-band transport of one packet.
  ! (1) analytic zero-variance direct tally to the edge (always);
  ! (2) when par%ion_dust_scatter: forced first interaction along the ray
  !     (weight w1 = 1 - e^-tau_edge, for every tau_edge > 0), albedo weight at each interaction
  !     (a_eff = kappa_sca,dust / kappa_ext), Henyey-Greenstein direction
  !     with g(E_b) from the kext table, Russian roulette below w_min;
  !     the flights after an interaction tally jt_ion_path along their sampled
  !     segments (the Lucy pathlength estimator, nevent > 0).  A sampled
  !     flight that leaves through an open face carries its remaining weight
  !     out of the grid (ion_score_scattered_escape); one that ends as
  !     FLIGHT_LOST, or that the loop cannot continue, books its weight as
  !     lost (ion_score_lost_weight); one ended by Russian roulette carries
  !     nothing, the survivors' 1/PSURV keeping the expectation.
  ! (3) under par%diffuse_launch = 'absorption_reemission', ionizing band
  !     only (the dust thermal band, transported_band = BAND_DUST_IR, keeps
  !     (2)): the interactions are sampled with or without dust scattering.
  !     At an interaction in leaf i, with kap = kap_gas + kap_abs,dust +
  !     kap_sca,dust at the packet energy (kap_sca,dust = 0 without
  !     par%ion_dust_scatter), k_s the opacity of the re-emitting absorber
  !     s = H0, He0, He+ and y_s(E) = diffuse_mod::reemitted_energy(s,i)/
  !     (E erg) (plan Section 12, r7),
  !         s_sca = kap_sca,dust/kap,  r = Sum_s (k_s/kap) y_s(E),
  !         t = s_sca + r;
  !     t = 0 ends the history; otherwise the weight is multiplied by t
  !     (no clipping: t exceeds 1 only where the in-band energy of one
  !     recombination exceeds the absorbed photon's, ion_score's maximum t)
  !     and the packet scatters with probability s_sca/t, else the absorber
  !     is drawn with probability k_s y_s / Sum and the packet is re-emitted
  !     at the absorption point as a diffuse packet of leaf i: same position,
  !     Lpacket and weight, isotropic direction, channel within C(s) and
  !     energy from diffuse_mod::sample_absorber_diffuse_photon
  !     (source_channel, energy_eV, inu and the packet cross sections reset;
  !     from_external cleared).  A history that passes
  !     MAX_HISTORY_EVENTS interactions stops the run (history_event_limit):
  !     it is outside the mode's domain, not a result to be truncated.
  ! Gas heating/ionization and dust heating derive from the same path
  ! estimators; the energy totals (ion_score_mod) take the direct split of
  ! the edge walk, the interactions, the roulette and the escapes and losses
  ! of the sampled flights.
  !=========================================================================
  subroutine transport_ion_packet(photon)
    use define
    use random,           only : rand_number
    use dust_ir_band_mod, only : transported_band, BAND_IONIZING
    use diffuse_mod,      only : reemit_at_absorption, reemitted_energy, NABSORBER
    implicit none
    type(photon_type), intent(inout) :: photon
    real(wp), parameter :: WMIN = 1.0e-4_wp, PSURV = 0.1_wp
    real(wp) :: tau_edge, wgt1, tau, a_eff, gg, cost, sint, phi
    real(wp) :: kx, ky, kz, ux, uy, uz, vx, vy, vz, norm
    real(wp) :: wgt_in, kap, kap_gas, kap_dabs, kap_sca, kap_reemit, kap_continue, t
    real(wp) :: sabs, ssca
    real(wp) :: k_abs(NABSORBER), k_reemit(NABSORBER), e_erg, u_abs
    integer  :: il, flight_end, is_abs
    logical  :: reemit, scatter, gained

    photon%nevent = 0
    photon%root_channel = photon%source_channel
    gained = .false.    ! the history has had an interaction with t > 1
    call build_ion_packet_physics(photon)
    call raytrace_ion_to_edge_amr(photon, tau_edge, flight_end)
    call ion_score_energy_packet(photon, tau_edge, flight_end)
    reemit = reemit_at_absorption .and. transported_band == BAND_IONIZING
    if (.not. (par%ion_add_dust .and. par%ion_dust_scatter) .and. .not. reemit) return
    !--- every positive optical depth forces an interaction: the
    !--- extinguished weight is 1 - e^-tau_edge however small tau_edge is
    if (tau_edge <= 0.0_wp) return

    !--- forced first interaction (direct J already tallied analytically):
    !--- weight w1 = 1 - e^-tau_edge and the stopping depth
    !--- -ln(1 - u w1), both at full relative accuracy for every
    !--- tau_edge > 0 (define::extinguished_fraction and its inverse)
    wgt1 = extinguished_fraction(tau_edge)
    photon%wgt = photon%wgt*wgt1
    call ion_score_forced_interaction(photon)
    tau = optical_depth_of_extinguished_fraction(rand_number()*wgt1)
    call raytrace_ion_to_tau_amr(photon, tau, flight_end)
    call score_flight_end(photon, flight_end)

    do while (photon%inside)
       il = photon%icell_amr
       if (il <= 0) then
          !--- inside with no leaf: not reached by the walks above, which
          !--- set a leaf whenever the flight stops in the grid
          call ion_score_lost_weight(photon)
          exit
       end if
       wgt_in = photon%wgt
       if (reemit) then
          if (photon%nevent >= MAX_HISTORY_EVENTS) call history_event_limit(photon, il)
          !--- the three opacities at the packet energy; kap is their sum,
          !--- the ion_packet_opacity of the flight that stopped here
          kap_gas  = ion_packet_gas_opacity(photon, il)
          kap_dabs = 0.0_wp
          kap_sca  = 0.0_wp
          if (par%ion_add_dust) then
             call ion_packet_dust_optics(photon, il, sabs, ssca)
             kap_dabs = amr_grid%rhokap(il)*sabs
             if (par%ion_dust_scatter) kap_sca = amr_grid%rhokap(il)*ssca
          end if
          kap = kap_gas + kap_dabs + kap_sca
          !--- the re-emitting absorbers: k_s y_s(E) [per code length]
          call ion_packet_absorber_opacities(photon, il, k_abs)
          e_erg = photon%energy_eV*ev2erg
          k_reemit = k_abs*reemitted_energy(:,il)/e_erg
          kap_reemit   = sum(k_reemit)
          kap_continue = kap_sca + kap_reemit
          if (kap > 0.0_wp) then
             call ion_score_interaction_absorption(photon, wgt_in, kap_gas/kap, &
                                                   kap_dabs/kap, kap_reemit/kap)
             t = kap_continue/kap
             call ion_score_continuation_factor(t)
             gained = gained .or. t > 1.0_wp
          else
             !--- no absorber and no scatterer: reached only by a zero-length
             !--- forced flight (a uniform draw of exactly 0) in an empty leaf
             t = 0.0_wp
          end if
          if (t <= 0.0_wp) then
             !--- nothing continues: the whole weight is deposited here
             photon%wgt = 0.0_wp
             call ion_score_interaction(photon, wgt_in)
             exit
          end if
          photon%wgt = photon%wgt*t
          call ion_score_interaction(photon, wgt_in)
          if (gained) call ion_score_gain_history_weight(photon%wgt)
          !--- branch: scattering with probability s/t = kap_sca/kap_continue
          if (kap_sca <= 0.0_wp) then
             scatter = .false.
          else if (kap_reemit <= 0.0_wp) then
             scatter = .true.
          else
             scatter = rand_number()*kap_continue < kap_sca
          end if
          if (.not. scatter) then
             !--- the absorber, with probability k_s y_s / Sum
             u_abs = rand_number()*kap_reemit
             is_abs = NABSORBER
             do while (is_abs > 1)
                if (u_abs >= sum(k_reemit(1:is_abs-1))) exit
                is_abs = is_abs - 1
             end do
             call reemit_diffuse_photon(photon, il, is_abs)
             call ion_score_reemission(photon)
             !--- peel-off of the re-emitted packet (imaging pass only):
             !--- isotropic, with the continued weight before roulette
             if (associated(ion_peel_reemission_hook)) &
                call ion_peel_reemission_hook(photon)
          end if
       else
          scatter = .true.
          !--- effective albedo at (bin, leaf): dust scattering / extinction
          call ion_packet_dust_optics(photon, il, sabs, ssca)
          a_eff = amr_grid%rhokap(il)*ssca &
                  / max(ion_packet_opacity(photon, il), tinest)
          photon%wgt = photon%wgt*a_eff
          call ion_score_interaction(photon, wgt_in)
       end if
       !--- peel-off of the scattered contribution (imaging pass only;
       !--- photon%k is still the incident direction here).
       if (scatter .and. associated(ion_peel_scatter_hook)) &
          call ion_peel_scatter_hook(photon)
       if (photon%wgt < WMIN) then
          wgt_in = photon%wgt
          if (rand_number() > PSURV) then
             call ion_score_roulette(photon, wgt_in, .false.)
             exit
          end if
          photon%wgt = photon%wgt/PSURV
          call ion_score_roulette(photon, wgt_in, .true.)
          if (gained) call ion_score_gain_history_weight(photon%wgt)
       end if
       if (scatter) then
          !--- Henyey-Greenstein scattering about the current direction,
          !--- with the asymmetry of the grains of this leaf
          call ion_packet_dust_optics(photon, il, sabs, g=gg)
          if (abs(gg) > 1.0e-3_wp) then
             cost = (1.0_wp + gg*gg - ((1.0_wp - gg*gg) &
                    /(1.0_wp + gg*(2.0_wp*rand_number() - 1.0_wp)))**2) &
                    /(2.0_wp*gg)
          else
             cost = 2.0_wp*rand_number() - 1.0_wp
          end if
          cost = min(max(cost, -1.0_wp), 1.0_wp)
          sint = sqrt(1.0_wp - cost*cost)
          phi  = twopi*rand_number()
          kx = photon%kx;  ky = photon%ky;  kz = photon%kz
          norm = sqrt(kx*kx + ky*ky + kz*kz)
          if (norm <= 0.0_wp) then
             call ion_score_lost_weight(photon)
             exit
          end if
          kx = kx/norm;  ky = ky/norm;  kz = kz/norm
          !--- orthonormal frame (u, v, k)
          if (abs(kz) < 0.99_wp) then
             ux = -ky;  uy = kx;  uz = 0.0_wp
          else
             ux = 0.0_wp;  uy = -kz;  uz = ky
          end if
          norm = sqrt(ux*ux + uy*uy + uz*uz)
          ux = ux/norm;  uy = uy/norm;  uz = uz/norm
          vx = ky*uz - kz*uy;  vy = kz*ux - kx*uz;  vz = kx*uy - ky*ux
          photon%kx = sint*(cos(phi)*ux + sin(phi)*vx) + cost*kx
          photon%ky = sint*(cos(phi)*uy + sin(phi)*vy) + cost*ky
          photon%kz = sint*(cos(phi)*uz + sin(phi)*vz) + cost*kz
          norm = sqrt(photon%kx**2 + photon%ky**2 + photon%kz**2)
          photon%kx = photon%kx/norm
          photon%ky = photon%ky/norm
          photon%kz = photon%kz/norm
          photon%nscatt = photon%nscatt + 1
       end if
       photon%nevent = photon%nevent + 1
       !--- next flight (unforced); segments tally into jt_ion_path
       tau = -log(max(rand_number(), tinest))
       call raytrace_ion_to_tau_amr(photon, tau, flight_end)
       call score_flight_end(photon, flight_end)
    end do
  end subroutine transport_ion_packet

  !=========================================================================
  ! Re-emission of a packet absorbed by absorber is (1 H0, 2 He0, 3 He+) at
  ! the absorption point (absorption_reemission): the position, leaf,
  ! Lpacket and weight are kept; the direction is isotropic; the channel
  ! within C(is) and the energy are drawn by
  ! diffuse_mod::sample_absorber_diffuse_photon (Mersenne Twister draws, in
  ! that order: mu, phi, channel, energy); the bin, the channel, the origin
  ! flag and the packet cross sections follow the new energy.
  !=========================================================================
  subroutine reemit_diffuse_photon(photon, il, is)
    use define
    use random,       only : rand_number
    use diffuse_mod,  only : sample_absorber_diffuse_photon
    use ion_band_mod, only : ion_bin_of
    implicit none
    type(photon_type), intent(inout) :: photon
    integer,           intent(in)    :: il, is
    real(wp) :: cost, sint, phi, eph
    integer  :: ch

    cost = 2.0_wp*rand_number() - 1.0_wp
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*rand_number()
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost
    call sample_absorber_diffuse_photon(il, is, ch, eph)
    photon%energy_eV = eph
    photon%inu = ion_bin_of(eph)
    photon%source_channel = ch
    photon%from_external = .false.      ! re-emitted packets peel isotropically
    call build_ion_packet_physics(photon)
  end subroutine reemit_diffuse_photon

  !=========================================================================
  ! A history passed MAX_HISTORY_EVENTS interactions: the run stops on every
  ! rank (abort_run), before any final product is written, with the leaf,
  ! weight and packet printed by the rank that found it.
  !=========================================================================
  subroutine history_event_limit(photon, il)
    use define
    implicit none
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: il
    character(len=160) :: event_line
    character(len=256) :: packet_line
    write(event_line,'(a,i0,a,i0,a,i0,a)') 'a packet history passed MAX_HISTORY_EVENTS = ', &
       MAX_HISTORY_EVENTS, ' events (interactions) at leaf ', il, ' (rank ', mpar%p_rank, ')'
    write(packet_line,'(a,es14.6,a,es14.6,a,f10.4,a,i0,a,i0,a,i0,a,i0)') &
       ' ERROR:   weight ', photon%wgt, ', Lpacket ', photon%Lpacket, &
       ' erg/s, energy ', photon%energy_eV, ' eV, channel ', photon%source_channel, &
       ', root ', photon%root_channel, ', launch ', photon%id, ', stream ', photon%istream
    call abort_run(trim(event_line)//new_line('a')//trim(packet_line)//new_line('a')// &
       ' ERROR:   the history recycles its weight with little '// &
       'destruction or escape (t close to 1 at its interactions); such an input '// &
       'is outside the domain of par%diffuse_launch = ''absorption_reemission''.'// &
       '  Run stopped.')
  end subroutine history_event_limit

  !=========================================================================
  ! Where a scattered flight's weight goes when the flight ends: out of the
  ! grid (FLIGHT_ESCAPED), out of the calculation (FLIGHT_LOST), or on to the
  ! next interaction (FLIGHT_STOPPED_IN_GRID, nothing to book).
  !=========================================================================
  subroutine score_flight_end(photon, flight_end)
    use define
    implicit none
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: flight_end
    select case (flight_end)
    case (FLIGHT_ESCAPED)
       call ion_score_scattered_escape(photon)
    case (FLIGHT_LOST)
       call ion_score_lost_weight(photon)
    end select
  end subroutine score_flight_end

  !=========================================================================
  ! Robust xy-periodic wrap for the octree walk.  A packet that leaves an
  ! x/y face (amr_next_leaf returned 0) is re-entered at the OPPOSITE face by
  ! setting the crossed coordinate to that face's EXACT boundary value, not by
  ! x -/+ xrange: the latter can land a rounding-epsilon outside [min,max], and
  ! amr_find_leaf then drops the packet (a photon loss that, at nx=1 where every
  ! lateral crossing wraps, over-attenuates the slab ~10x).  z faces escape.
  !=========================================================================
  subroutine slab_wrap_xy(iface, x, y)
    integer,  intent(in)    :: iface
    real(wp), intent(inout) :: x, y
    select case (iface)
    case (1); x = amr_grid%xmin    ! exited +x -> re-enter at -x
    case (2); x = amr_grid%xmax    ! exited -x -> re-enter at +x
    case (3); y = amr_grid%ymin
    case (4); y = amr_grid%ymax
    end select
  end subroutine slab_wrap_xy

  !=========================================================================
  ! Ionizing-band walk to optical depth tau_in (extinction ion_packet_opacity);
  ! the flights after an interaction (nevent > 0: a dust scattering or a
  ! re-emission) score their segments; the forced first flight does not.
  ! flight_end (ion_score_mod): FLIGHT_STOPPED_IN_GRID when the walk ends at
  ! tau_in inside the grid; FLIGHT_ESCAPED only when the flight leaves the
  ! grid through an open face (any face of a closed box, a z face of the
  ! xy-periodic slab); FLIGHT_LOST when it starts outside the grid, finds no
  ! leaf after an xy-periodic wrap, or hits MAX_WALK_STEPS (slab_walk_kills):
  ! those are not photons leaving the nebula.
  !=========================================================================
  subroutine raytrace_ion_to_tau_amr(photon, tau_in, flight_end)
    use define
    implicit none
    type(photon_type), intent(inout) :: photon
    real(wp),          intent(in)    :: tau_in
    integer,           intent(out)   :: flight_end

    integer  :: il, il_new, icell, iface, inu, nstep
    real(wp) :: x, y, z, kx, ky, kz
    real(wp) :: tau, t_exit, d_step, kap, wl
    logical  :: do_tally

    flight_end = FLIGHT_STOPPED_IN_GRID
    !--- the clump medium has no cells: its own walk, before any leaf lookup
    if (amr_grid%clump) then
       call raytrace_ion_to_tau_clump(photon, tau_in, flight_end)
       return
    end if
    if (amr_grid%car .and. trim(par%car_walk) /= 'amr') then
       call raytrace_ion_to_tau_car(photon, tau_in, flight_end)
       return
    end if

    inu = photon%inu
    do_tally = photon%nevent > 0
    wl = photon%wgt*photon%Lpacket

    x  = photon%x;    y  = photon%y;    z  = photon%z
    kx = photon%kx;   ky = photon%ky;   kz = photon%kz
    il = photon%icell_amr
    if (il <= 0) then
      il = amr_find_leaf(x, y, z)
      if (il <= 0) then
        photon%inside = .false.
        flight_end = FLIGHT_LOST
        return
      end if
    end if

    tau = 0.0_wp
    nstep = 0
    do while (photon%inside)
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        photon%inside = .false.;  slab_walk_kills = slab_walk_kills + 1
        flight_end = FLIGHT_LOST;  exit
      end if
      icell = leaf_cell(il)
      call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
      kap = ion_packet_opacity(photon, il)
      if (tau + t_exit*kap >= tau_in) then
        if (kap > 0.0_wp) then
          d_step = (tau_in - tau)/kap
        else
          d_step = t_exit
        end if
        if (do_tally) call score_ion_path(photon, il, wl*d_step)
        x = x + d_step*kx;  y = y + d_step*ky;  z = z + d_step*kz
        exit
      end if
      if (do_tally) call score_ion_path(photon, il, wl*t_exit)
      tau = tau + t_exit*kap
      x = x + t_exit*kx;  y = y + t_exit*ky;  z = z + t_exit*kz
      il_new = amr_next_leaf(icell, iface, x, y, z)
      if (il_new <= 0 .and. par%xy_periodic) then
        call slab_wrap_xy(iface, x, y)
        if (iface <= 4) il_new = amr_find_leaf(x, y, z)
      end if
      if (il_new <= 0) then
        photon%inside = .false.
        !--- an x/y face of the xy-periodic slab re-enters; one that found no
        !--- leaf after the wrap is a lost packet, not an escape.
        if (par%xy_periodic .and. iface <= 4) then
          flight_end = FLIGHT_LOST
        else
          flight_end = FLIGHT_ESCAPED
        end if
        !--- a scattered flight escaping a z-face is the diffuse/reflected
        !--- boundary contribution (the direct beam is tallied in the edge walk).
        if (slab_tally_on .and. iface >= 5) call slab_bnd_add(kz, wl)
        exit
      end if
      il = il_new
    end do

    photon%x = x;   photon%y = y;   photon%z = z
    photon%kx = kx; photon%ky = ky; photon%kz = kz
    photon%icell_amr = il
  end subroutine raytrace_ion_to_tau_amr

  !=========================================================================
  ! MoCHII: ionizing-band analytic edge walk.  Walks the packet
  ! from its birth point to the domain edge, accumulating the exact
  ! expectation of the pathlength tally in each leaf,
  !     jt_ion_path(inu, il) += wgt * Lpacket * (e^{-tau_in} - e^{-tau_out}) / kap
  ! with kap = ion_packet_opacity(photon, il), the packet's own extinction per
  ! code length at its exact energy (gas + optional dust).
  ! With no ionizing-band scattering, this zero-variance direct
  ! component is the complete tally; the packet needs no interaction
  ! sampling.  For the plane-parallel slab boundary condition (PP1) the walk
  ! wraps the x/y faces xy-periodically (slab_wrap_xy on the octree, index
  ! modulo on the car/DDA path); z faces remain open escapes.
  ! flight_end (ion_score_mod) is FLIGHT_ESCAPED when the walk reaches an
  ! open face, starts outside the grid, or stops at the opaque cutoff
  ! tau_huge (where e^-tau is below double precision), and FLIGHT_LOST when
  ! it hits MAX_WALK_STEPS or finds no leaf after an xy-periodic wrap: then
  ! tau_edge_out is the optical depth up to the stop, not to the edge.
  !=========================================================================
  subroutine raytrace_ion_to_edge_amr(photon0, tau_edge_out, flight_end)
    use define
    implicit none
    type(photon_type), intent(in) :: photon0
    real(wp), intent(out), optional :: tau_edge_out
    integer,  intent(out)           :: flight_end

    integer  :: il, il_new, icell, iface, inu, nstep
    real(wp) :: x, y, z, kx, ky, kz, t_exit, kap
    real(wp) :: tau, expo, expo_out, wl

    flight_end = FLIGHT_ESCAPED
    if (amr_grid%clump) then
       call raytrace_ion_to_edge_clump(photon0, tau_edge_out, flight_end)
       return
    end if
    if (amr_grid%car .and. trim(par%car_walk) /= 'amr') then
       call raytrace_ion_to_edge_car(photon0, tau_edge_out, flight_end)
       return
    end if

    x  = photon0%x;    y  = photon0%y;    z  = photon0%z
    kx = photon0%kx;   ky = photon0%ky;   kz = photon0%kz
    il  = photon0%icell_amr
    inu = photon0%inu
    wl  = photon0%wgt * photon0%Lpacket
    expo = 1.0_wp
    tau  = 0.0_wp
    if (present(tau_edge_out)) tau_edge_out = 0.0_wp

    if (il <= 0) then
      il = amr_find_leaf(x, y, z)
      if (il <= 0) return
    end if

    nstep = 0
    do
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        slab_walk_kills = slab_walk_kills + 1
        flight_end = FLIGHT_LOST
        exit
      end if
      icell = leaf_cell(il)
      call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
      kap = ion_packet_opacity(photon0, il)
      if (kap*t_exit > 0.0_wp) then
        !--- expo (1 - e^-kap l)/kap at full relative accuracy for every
        !--- kap l > 0 (define::extinguished_fraction): the difference
        !--- expo - expo_out lost ~1e-16/(kap l) of it and vanished below
        !--- kap l ~ 1e-16
        expo_out = expo*exp(-kap*t_exit)
        call score_ion_path(photon0, il, wl*expo*extinguished_fraction(kap*t_exit)/kap)
        expo = expo_out
      else
        call score_ion_path(photon0, il, wl*expo*t_exit)
      end if
      tau = tau + kap*t_exit
      if (tau >= tau_huge) exit

      x = x + t_exit * kx
      y = y + t_exit * ky
      z = z + t_exit * kz
      il_new = amr_next_leaf(icell, iface, x, y, z)
      if (il_new <= 0 .and. par%xy_periodic) then
        call slab_wrap_xy(iface, x, y)
        if (iface <= 4) il_new = amr_find_leaf(x, y, z)
      end if
      if (il_new <= 0) then
        !--- an x/y face of the xy-periodic slab that found no leaf after
        !--- the wrap is a lost packet, not an escape.
        if (par%xy_periodic .and. iface <= 4) flight_end = FLIGHT_LOST
        !--- a z-face escape carries the surviving luminosity to the boundary.
        if (slab_tally_on .and. iface >= 5) call slab_bnd_add(kz, expo*wl)
        exit
      end if
      il = il_new
    end do
    if (present(tau_edge_out)) tau_edge_out = tau
  end subroutine raytrace_ion_to_edge_amr

  !=========================================================================
  ! Incremental Amanatides-Woo walks for the Cartesian (car) grid
  ! (par%car_walk = 'dda'): tMax/tDelta for each ray along each axis, the inner loop
  ! advances by comparisons and additions only — no cell-geometry reads.
  ! The tally expressions are identical to the octree walks; only the
  ! step computation differs (results agree statistically, not bitwise).
  !=========================================================================
  subroutine dda_init(x, y, z, kx, ky, kz, ix, iy, iz, stp, tmax, tdel, ok)
    use define
    implicit none
    real(wp), intent(in)  :: x, y, z, kx, ky, kz
    integer,  intent(out) :: ix, iy, iz, stp(3)
    real(wp), intent(out) :: tmax(3), tdel(3)
    logical,  intent(out) :: ok
    real(wp) :: d, pos(3), kk(3), org(3)
    integer  :: n(3), a

    d = amr_grid%dcell
    pos = [x, y, z];  kk = [kx, ky, kz]
    org = [amr_grid%xmin, amr_grid%ymin, amr_grid%zmin]
    n   = [amr_grid%nx, amr_grid%ny, amr_grid%nz]
    ok = .true.
    ix = min(max(int((x - org(1))/d), 0), n(1)-1)
    iy = min(max(int((y - org(2))/d), 0), n(2)-1)
    iz = min(max(int((z - org(3))/d), 0), n(3)-1)
    block
      integer :: idx(3)
      idx = [ix, iy, iz]
      do a = 1, 3
         if (kk(a) > 0.0_wp) then
            stp(a)  = 1
            tmax(a) = (org(a) + real(idx(a)+1, wp)*d - pos(a))/kk(a)
            tdel(a) = d/kk(a)
         else if (kk(a) < 0.0_wp) then
            stp(a)  = -1
            tmax(a) = (org(a) + real(idx(a), wp)*d - pos(a))/kk(a)
            tdel(a) = -d/kk(a)
         else
            stp(a)  = 0
            tmax(a) = hugest
            tdel(a) = hugest
         end if
      end do
    end block
  end subroutine dda_init

  subroutine raytrace_ion_to_edge_car(photon0, tau_edge_out, flight_end)
    use define
    implicit none
    type(photon_type), intent(in) :: photon0
    real(wp), intent(out), optional :: tau_edge_out
    integer,  intent(out)           :: flight_end
    integer  :: ix, iy, iz, stp(3), a, il, inu, nx, ny, nz, nstep
    real(wp) :: tmax(3), tdel(3), t_cur, seg, kap, tau
    real(wp) :: wl, expo, expo_out
    logical  :: ok

    call dda_init(photon0%x, photon0%y, photon0%z, photon0%kx, &
                  photon0%ky, photon0%kz, ix, iy, iz, stp, tmax, tdel, ok)
    nx = amr_grid%nx;  ny = amr_grid%ny;  nz = amr_grid%nz
    inu = photon0%inu
    wl  = photon0%wgt*photon0%Lpacket
    expo = 1.0_wp;  tau = 0.0_wp;  t_cur = 0.0_wp
    if (present(tau_edge_out)) tau_edge_out = 0.0_wp
    flight_end = FLIGHT_ESCAPED

    nstep = 0
    do
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        slab_walk_kills = slab_walk_kills + 1
        flight_end = FLIGHT_LOST
        exit
      end if
      il  = 1 + ix + nx*(iy + ny*iz)
      a   = minloc(tmax, dim=1)
      seg = tmax(a) - t_cur
      kap = ion_packet_opacity(photon0, il)
      if (kap*seg > 0.0_wp) then
        !--- expo (1 - e^-kap l)/kap at full relative accuracy for every
        !--- kap l > 0 (define::extinguished_fraction): the difference
        !--- expo - expo_out lost ~1e-16/(kap l) of it and vanished below
        !--- kap l ~ 1e-16
        expo_out = expo*exp(-kap*seg)
        call score_ion_path(photon0, il, wl*expo*extinguished_fraction(kap*seg)/kap)
        expo = expo_out
      else
        call score_ion_path(photon0, il, wl*expo*seg)
      end if
      tau = tau + kap*seg
      if (tau >= tau_huge) exit
      t_cur = tmax(a)
      tmax(a) = tmax(a) + tdel(a)
      select case (a)
      case (1); ix = ix + stp(1)
                if (ix < 0 .or. ix >= nx) then
                  !--- slab: wrap x index (uniform grid: tmax/tdel unchanged).
                  if (par%xy_periodic) then; ix = modulo(ix, nx); else; exit; end if
                end if
      case (2); iy = iy + stp(2)
                if (iy < 0 .or. iy >= ny) then
                  if (par%xy_periodic) then; iy = modulo(iy, ny); else; exit; end if
                end if
      case (3); iz = iz + stp(3)
                if (iz < 0 .or. iz >= nz) then
                  !--- z-face escape: surviving luminosity to the boundary.
                  if (slab_tally_on) call slab_bnd_add(photon0%kz, expo*wl)
                  exit
                end if
      end select
    end do
    if (present(tau_edge_out)) tau_edge_out = tau
  end subroutine raytrace_ion_to_edge_car

  subroutine raytrace_ion_to_tau_car(photon, tau_in, flight_end)
    use define
    implicit none
    type(photon_type), intent(inout) :: photon
    real(wp),          intent(in)    :: tau_in
    integer,           intent(out)   :: flight_end
    integer  :: ix, iy, iz, stp(3), a, il, inu, nx, ny, nz, nstep
    real(wp) :: tmax(3), tdel(3), t_cur, seg, kap, tau, wl, d_step
    logical  :: ok, do_tally

    flight_end = FLIGHT_STOPPED_IN_GRID
    call dda_init(photon%x, photon%y, photon%z, photon%kx, photon%ky, &
                  photon%kz, ix, iy, iz, stp, tmax, tdel, ok)
    nx = amr_grid%nx;  ny = amr_grid%ny;  nz = amr_grid%nz
    inu = photon%inu
    do_tally = photon%nevent > 0
    wl = photon%wgt*photon%Lpacket
    tau = 0.0_wp;  t_cur = 0.0_wp

    nstep = 0
    do
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        photon%inside = .false.;  slab_walk_kills = slab_walk_kills + 1
        flight_end = FLIGHT_LOST;  exit
      end if
      il  = 1 + ix + nx*(iy + ny*iz)
      a   = minloc(tmax, dim=1)
      seg = tmax(a) - t_cur
      kap = ion_packet_opacity(photon, il)
      if (tau + seg*kap >= tau_in) then
        if (kap > 0.0_wp) then
          d_step = (tau_in - tau)/kap
        else
          d_step = seg
        end if
        if (do_tally) call score_ion_path(photon, il, wl*d_step)
        t_cur = t_cur + d_step
        exit
      end if
      if (do_tally) call score_ion_path(photon, il, wl*seg)
      tau = tau + seg*kap
      t_cur = tmax(a)
      tmax(a) = tmax(a) + tdel(a)
      select case (a)
      case (1); ix = ix + stp(1)
                if (ix < 0 .or. ix >= nx) then
                  !--- slab: wrap x index (uniform grid: tmax/tdel unchanged).
                  if (par%xy_periodic) then
                    ix = modulo(ix, nx)
                  else
                    photon%inside = .false.;  flight_end = FLIGHT_ESCAPED;  exit
                  end if
                end if
      case (2); iy = iy + stp(2)
                if (iy < 0 .or. iy >= ny) then
                  if (par%xy_periodic) then
                    iy = modulo(iy, ny)
                  else
                    photon%inside = .false.;  flight_end = FLIGHT_ESCAPED;  exit
                  end if
                end if
      case (3); iz = iz + stp(3); if (iz < 0 .or. iz >= nz) then
                   photon%inside = .false.;  flight_end = FLIGHT_ESCAPED
                   !--- scattered flight escaping a z-face: diffuse/reflected
                   !--- boundary contribution (direct beam is in the edge walk).
                   if (slab_tally_on) call slab_bnd_add(photon%kz, wl)
                   exit
                end if
      end select
    end do

    !--- final position from the total path length travelled.
    photon%x = photon%x + t_cur*photon%kx
    photon%y = photon%y + t_cur*photon%ky
    photon%z = photon%z + t_cur*photon%kz
    !--- the accumulated x/y are un-wrapped; fold them back into the box so
    !--- they match the wrapped index cell (icell_amr below).
    if (par%xy_periodic) then
       photon%x = photon%x - floor((photon%x - amr_grid%xmin)/amr_grid%xrange)*amr_grid%xrange
       photon%y = photon%y - floor((photon%y - amr_grid%ymin)/amr_grid%yrange)*amr_grid%yrange
    end if
    if (photon%inside) then
       photon%icell_amr = 1 + ix + nx*(iy + ny*iz)
    end if
  end subroutine raytrace_ion_to_tau_car

  subroutine raytrace_ion_tau_only_car(photon0, tau_out, complete)
    use define
    implicit none
    type(photon_type), intent(in)  :: photon0
    real(wp),          intent(out) :: tau_out
    logical,           intent(out) :: complete
    integer  :: ix, iy, iz, stp(3), a, il, inu, nx, ny, nz, nstep
    real(wp) :: tmax(3), tdel(3), t_cur, seg, tau
    logical  :: ok

    call dda_init(photon0%x, photon0%y, photon0%z, photon0%kx, &
                  photon0%ky, photon0%kz, ix, iy, iz, stp, tmax, tdel, ok)
    nx = amr_grid%nx;  ny = amr_grid%ny;  nz = amr_grid%nz
    inu = photon0%inu
    tau = 0.0_wp;  t_cur = 0.0_wp
    complete = .true.
    nstep = 0
    do
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        slab_walk_kills = slab_walk_kills + 1;  complete = .false.;  exit
      end if
      il  = 1 + ix + nx*(iy + ny*iz)
      a   = minloc(tmax, dim=1)
      seg = tmax(a) - t_cur
      tau = tau + ion_packet_opacity(photon0, il)*seg
      if (tau >= tau_huge) exit
      t_cur = tmax(a)
      tmax(a) = tmax(a) + tdel(a)
      select case (a)
      case (1); ix = ix + stp(1)
                if (ix < 0 .or. ix >= nx) then
                  !--- slab: wrap x index (uniform grid: tmax/tdel unchanged).
                  if (par%xy_periodic) then; ix = modulo(ix, nx); else; exit; end if
                end if
      case (2); iy = iy + stp(2)
                if (iy < 0 .or. iy >= ny) then
                  if (par%xy_periodic) then; iy = modulo(iy, ny); else; exit; end if
                end if
      case (3); iz = iz + stp(3); if (iz < 0 .or. iz >= nz) exit
      end select
    end do
    tau_out = tau
  end subroutine raytrace_ion_tau_only_car

  !=========================================================================
  ! MoCHII peel-off: optical depth from the photon position to the box
  ! edge along the photon direction at its band bin — NO tally (the peel
  ! contribution is virtual; tallying it would double count).
  !=========================================================================
  subroutine raytrace_ion_tau_only_amr(photon0, tau_out, complete)
    use define
    implicit none
    type(photon_type), intent(in)  :: photon0
    real(wp),          intent(out) :: tau_out
    !--- .false. when a walk stopped at its step limit (MAX_WALK_STEPS, or the
    !--- clump limit): tau_out is then only the depth up to the stop and the
    !--- caller must not use it as the optical depth to the edge
    logical,           intent(out) :: complete

    integer  :: il, il_new, icell, iface, inu, nstep
    real(wp) :: x, y, z, kx, ky, kz, t_exit, tau

    complete = .true.
    if (amr_grid%clump) then
       call raytrace_ion_tau_only_clump(photon0, tau_out, complete)
       return
    end if
    if (amr_grid%car .and. trim(par%car_walk) /= 'amr') then
       call raytrace_ion_tau_only_car(photon0, tau_out, complete)
       return
    end if

    x  = photon0%x;    y  = photon0%y;    z  = photon0%z
    kx = photon0%kx;   ky = photon0%ky;   kz = photon0%kz
    il  = photon0%icell_amr
    inu = photon0%inu
    tau = 0.0_wp
    if (il <= 0) then
      il = amr_find_leaf(x, y, z)
      if (il <= 0) then
        tau_out = 0.0_wp
        return
      end if
    end if

    nstep = 0
    do
      nstep = nstep + 1
      if (nstep > MAX_WALK_STEPS) then
        slab_walk_kills = slab_walk_kills + 1;  complete = .false.;  exit
      end if
      icell = leaf_cell(il)
      call amr_cell_exit(icell, x, y, z, kx, ky, kz, t_exit, iface)
      tau = tau + ion_packet_opacity(photon0, il)*t_exit
      if (tau >= tau_huge) exit
      x = x + t_exit*kx
      y = y + t_exit*ky
      z = z + t_exit*kz
      il_new = amr_next_leaf(icell, iface, x, y, z)
      if (il_new <= 0 .and. par%xy_periodic) then
        call slab_wrap_xy(iface, x, y)
        if (iface <= 4) il_new = amr_find_leaf(x, y, z)
      end if
      if (il_new <= 0) exit
      il = il_new
    end do
    tau_out = tau
  end subroutine raytrace_ion_tau_only_amr

end module raytrace_amr_mod
