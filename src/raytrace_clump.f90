! MoCHII: ionizing-band walks through the clump medium (par%grid_type =
! 'clump').  The alternation of interclump flights and clump chords follows
! MoCafe_v2.00/src/raytrace_clump.f90 (raytrace_to_tau_clump,
! raytrace_to_edge_clump); the scoring is that of the cube walks of
! raytrace_amr.f90 (raytrace_ion_to_edge_car, raytrace_ion_to_tau_car,
! raytrace_ion_tau_only_car).  Written for MoCHII v1.20 on 2026-12-04.
module raytrace_clump_mod
!---------------------------------------------------------------------------
! The medium is a sphere of radius par%rmax centered on the origin that holds
! non-overlapping spherical clumps; the clump index is the leaf index of every
! state and tally array.  Between the clumps is vacuum.
!
! Holder of a packet (photon%icell_amr):
!   > 0  the packet is inside that clump (a point on its closed surface
!        counts as inside);
!   = 0  the packet is between clumps.
! Membership of the domain is a separate test: a packet is in the domain
! while the forward distance to the sphere surface, sphere_exit_dist, is
! positive, that is for r < rmax and for r = rmax with r.k < 0.  A point
! rounded just outside rmax with an inward direction is also in the domain;
! its path up to the surface is vacuum, as clumps lie inside rmax.
!
! A ray is followed from its start point p0 along the unit direction k with
! the distance t from p0: every point of the walk is p0 + t k, so the chord
! of a clump is the difference of its two roots on one ray and does not
! carry the rounding of earlier steps.  A clump the ray has just left is
! skipped in the next search (next_clump_on_ray, skip_icl), and a containing
! clump or an inward start on a clump surface enters at distance zero.
!
! Opacity: kap = ion_packet_opacity(photon, icl) per code length, constant in
! a clump; it is never evaluated with index 0.  The interclump vacuum has no
! opacity and receives no score.
!
! The three walks:
!   raytrace_ion_to_edge_clump  zero-variance direct tally to the sphere
!       surface: a chord t of kap*t > 0 scores
!       wl expo (1 - e^-kap t)/kap and multiplies expo by e^-kap t; a chord
!       of kap*t = 0 scores the geometric wl expo t; the walk stops scoring
!       at tau_huge, where e^-tau is below double precision.
!   raytrace_ion_to_tau_clump   walk to a sampled optical depth; the flights
!       after an interaction (nevent > 0) score their segments wl d.  The
!       event point is inside a clump, where the position and the holder are
!       left.
!   raytrace_ion_tau_only_clump optical depth to the sphere surface, no
!       score (peel-off); complete = .false. when the step limit stopped it.
!
! flight_end (ion_score_mod): FLIGHT_ESCAPED when the walk reaches the
! sphere surface, including a ray that meets no clump, and when the edge
! walk stops at tau_huge; FLIGHT_STOPPED_IN_GRID when the stopping walk ends
! inside a clump; FLIGHT_LOST only when a walk exceeds its step limit
! (clump_walk_kills), which no legitimate ray reaches.
!---------------------------------------------------------------------------
  use define
  use octree_mod,     only : amr_grid
  use clump_mod,      only : ray_sphere_isect, sphere_exit_dist, next_clump_on_ray, &
                             clump_root_counts
  use ion_score_mod,  only : score_ion_path, FLIGHT_STOPPED_IN_GRID, &
                             FLIGHT_ESCAPED, FLIGHT_LOST
  use ion_packet_mod, only : ion_packet_opacity
  implicit none
  private

  public :: raytrace_ion_to_edge_clump, raytrace_ion_to_tau_clump
  public :: raytrace_ion_tau_only_clump
  public :: clump_ray_segment, clump_walk_report

  real(wp), parameter :: tau_huge = 745.2_wp  ! exp(-tau_huge) ~ 0 in double
  !--- A ray crosses each clump at most once, so a legitimate walk has at most
  !--- 2 N_clumps + 1 segments.  Rounding at a point where two clumps touch can
  !--- re-enter the clump just left along a vanishing chord, at most once for
  !--- each contact; the limit 4 N_clumps + 64 (64-bit, no overflow for any
  !--- clump count) is a failure detector above both, not a truncation of a
  !--- physical path.  A walk that reaches it ends as FLIGHT_LOST (edge and
  !--- stopping walks: the energy goes to the lost ledger) or, for the
  !--- optical-depth walk, returns complete = .false.; the peel-off callers
  !--- then drop the contribution (ion_peel_mod), never use a partial depth.
  integer(int64), parameter :: STEP_SLACK = 64_int64
  integer(int64) :: clump_walk_kills = 0_int64
  !--- Upper bound imposed on the step limit; huge (no effect) in every run.
  !--- Only the G-C2 driver lowers it, to exercise the failure path, which no
  !--- legitimate ray reaches.
  integer(int64), public :: clump_step_limit_cap = huge(1_int64)

contains

  !=========================================================================
  ! Reduce and report the step-limit hits of the clump walks (nothing when
  ! the limit never fired, the normal case) and the share of the sphere
  ! intersections that took the real128 branch.  Collective.
  !=========================================================================
  subroutine clump_walk_report()
    use mpi
    implicit none
    integer :: ierr
    integer(int64) :: total
    integer(int64) :: counts(3), sums(3)
    call MPI_ALLREDUCE(clump_walk_kills, total, 1, MPI_INTEGER8, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    if (mpar%p_rank == 0 .and. total > 0) write(*,'(a,i0,a)') &
       ' WARNING: ', total, ' clump walk(s) hit the step limit and ended '// &
       'as lost flights.'
    clump_walk_kills = 0
    !--- share of the sphere intersections evaluated in real128 (whole run)
    call clump_root_counts(counts(1), counts(2), counts(3))
    call MPI_ALLREDUCE(counts, sums, 3, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
    if (mpar%p_rank == 0) write(*,'(a,i0,a,i0,a,es10.3,a,i0,a,es10.3,a)') &
       ' CLUMP: sphere intersections ', sums(1), ', real128 residual ', sums(3), &
       ' (', real(sums(3), wp)/max(real(sums(1), wp), 1.0_wp), '), full real128 ', sums(2), &
       ' (', real(sums(2), wp)/max(real(sums(1), wp), 1.0_wp), ')'
  end subroutine clump_walk_report

  integer(int64) function clump_step_limit() result(nmax)
    nmax = min(4_int64*int(amr_grid%nleaf, int64) + STEP_SLACK, clump_step_limit_cap)
  end function clump_step_limit

  !=========================================================================
  ! Next segment of a ray in the clump medium.  The ray starts at (x0,y0,z0)
  ! with the unit direction (kx,ky,kz) [code length]; the walk has reached
  ! the distance t along it:
  !   icl      holder there (> 0 inside that clump, 0 between clumps);
  !   skip_icl the clump the ray has just left (0: none);
  !   t_left   forward distance to the sphere surface.
  ! Returns icl_seg, the clump of the next segment (0 when the ray meets no
  ! clump before the sphere surface), t_gap, the vacuum distance up to it
  ! (t_left when icl_seg = 0), and t_chord, the path inside it.  Every root
  ! is taken on the ray from its start point and shifted by t, so the moved
  ! point x0 + t k adds no rounding to an intersection; the chord comes from
  ! one evaluation (clump_mod::sphere_roots), not from the difference of two
  ! distances.  All three walks take their geometry from this routine.
  !=========================================================================
  subroutine clump_ray_segment(x0, y0, z0, t, kx, ky, kz, icl, skip_icl, t_left, &
                               icl_seg, t_gap, t_chord)
    real(wp), intent(in)  :: x0, y0, z0, t, kx, ky, kz, t_left
    integer,  intent(in)  :: icl, skip_icl
    integer,  intent(out) :: icl_seg
    real(wp), intent(out) :: t_gap, t_chord
    real(wp) :: te, tx, ch
    logical  :: found, hit
    if (icl > 0) then
       icl_seg = icl
       t_gap   = 0.0_wp
       call ray_sphere_isect(x0, y0, z0, kx, ky, kz, amr_grid%cx(icl), amr_grid%cy(icl), &
                             amr_grid%cz(icl), icl, te, tx, hit, ch)
       if (.not. hit) then
          t_chord = 0.0_wp
       else if (te - t > 0.0_wp) then
          t_chord = ch                      ! entry still ahead: the whole chord
       else
          t_chord = max(tx - t, 0.0_wp)
       end if
       t_chord = min(t_chord, max(t_left, 0.0_wp))
       return
    end if
    call next_clump_on_ray(x0, y0, z0, t, kx, ky, kz, skip_icl, max(t_left, 0.0_wp), &
                           te, tx, t_chord, icl_seg, found)
    if (.not. found) then
       icl_seg = 0
       t_gap   = max(t_left, 0.0_wp)
       t_chord = 0.0_wp
       return
    end if
    t_gap = te
  end subroutine clump_ray_segment

  !=========================================================================
  ! Analytic edge walk: the exact expectation of the path tally in every
  ! clump the ray crosses up to the sphere surface (see the module header).
  ! tau_edge_out is the optical depth to the surface, or up to the stop at
  ! tau_huge or at the step limit.
  !=========================================================================
  subroutine raytrace_ion_to_edge_clump(photon0, tau_edge_out, flight_end)
    type(photon_type), intent(in) :: photon0
    real(wp), intent(out), optional :: tau_edge_out
    integer,  intent(out)           :: flight_end
    real(wp) :: x0, y0, z0, kx, ky, kz, t, t_sph, t_gap, t_chord
    real(wp) :: kap, tau, expo, expo_out, wl
    integer  :: icl, skip, icl_seg
    integer(int64) :: nstep, nmax

    flight_end = FLIGHT_ESCAPED
    tau = 0.0_wp
    if (present(tau_edge_out)) tau_edge_out = 0.0_wp
    x0 = photon0%x;   y0 = photon0%y;   z0 = photon0%z
    kx = photon0%kx;  ky = photon0%ky;  kz = photon0%kz
    t_sph = sphere_exit_dist(x0, y0, z0, kx, ky, kz)
    if (t_sph <= 0.0_wp) return

    wl   = photon0%wgt*photon0%Lpacket
    expo = 1.0_wp
    icl  = max(photon0%icell_amr, 0)
    skip = 0
    t    = 0.0_wp
    nstep = 0_int64
    nmax  = clump_step_limit()
    do
       nstep = nstep + 1_int64
       if (nstep > nmax) then
          !$omp atomic update
          clump_walk_kills = clump_walk_kills + 1_int64
          flight_end = FLIGHT_LOST
          exit
       end if
       call clump_ray_segment(x0, y0, z0, t, kx, ky, kz, &
                              icl, skip, t_sph - t, icl_seg, t_gap, t_chord)
       if (icl_seg == 0) exit
       kap = ion_packet_opacity(photon0, icl_seg)
       if (kap*t_chord > 0.0_wp) then
          !--- expo (1 - e^-kap t)/kap at full relative accuracy for every
          !--- kap t > 0 (define::extinguished_fraction)
          expo_out = expo*exp(-kap*t_chord)
          call score_ion_path(photon0, icl_seg, wl*expo*extinguished_fraction(kap*t_chord)/kap)
          expo = expo_out
       else
          call score_ion_path(photon0, icl_seg, wl*expo*t_chord)
       end if
       tau = tau + kap*t_chord
       if (tau >= tau_huge) exit
       t    = t + t_gap + t_chord
       skip = icl_seg
       icl  = 0
    end do
    if (present(tau_edge_out)) tau_edge_out = tau
  end subroutine raytrace_ion_to_edge_clump

  !=========================================================================
  ! Walk to the optical depth tau_in.  The flights after an interaction
  ! (nevent > 0) score their segments wl d, the forced first flight does not
  ! (the edge walk has scored it).  At the event the packet is inside the
  ! clump of the last segment: photon%x,y,z is the event point and
  ! photon%icell_amr that clump.  A flight that reaches the sphere surface
  ! leaves the packet on the surface, outside (photon%inside = .false.),
  ! with holder 0.
  !=========================================================================
  subroutine raytrace_ion_to_tau_clump(photon, tau_in, flight_end)
    type(photon_type), intent(inout) :: photon
    real(wp),          intent(in)    :: tau_in
    integer,           intent(out)   :: flight_end
    real(wp) :: x0, y0, z0, kx, ky, kz, t, t_sph, t_gap, t_chord
    real(wp) :: kap, tau, wl, d_step
    integer  :: icl, skip, icl_seg
    integer(int64) :: nstep, nmax
    logical  :: do_tally

    flight_end = FLIGHT_STOPPED_IN_GRID
    x0 = photon%x;   y0 = photon%y;   z0 = photon%z
    kx = photon%kx;  ky = photon%ky;  kz = photon%kz
    t_sph = sphere_exit_dist(x0, y0, z0, kx, ky, kz)
    if (t_sph <= 0.0_wp) then
       photon%inside = .false.
       photon%icell_amr = 0
       flight_end = FLIGHT_ESCAPED
       return
    end if

    do_tally = photon%nevent > 0
    wl   = photon%wgt*photon%Lpacket
    icl  = max(photon%icell_amr, 0)
    skip = 0
    tau  = 0.0_wp
    t    = 0.0_wp
    nstep = 0_int64
    nmax  = clump_step_limit()
    do
       nstep = nstep + 1_int64
       if (nstep > nmax) then
          !$omp atomic update
          clump_walk_kills = clump_walk_kills + 1_int64
          photon%inside = .false.
          photon%icell_amr = 0
          flight_end = FLIGHT_LOST
          exit
       end if
       call clump_ray_segment(x0, y0, z0, t, kx, ky, kz, &
                              icl, skip, t_sph - t, icl_seg, t_gap, t_chord)
       if (icl_seg == 0) then
          !--- no clump before the sphere surface: the flight leaves
          t = t_sph
          photon%inside = .false.
          photon%icell_amr = 0
          flight_end = FLIGHT_ESCAPED
          exit
       end if
       t = t + t_gap
       kap = ion_packet_opacity(photon, icl_seg)
       if (tau + t_chord*kap >= tau_in) then
          if (kap > 0.0_wp) then
             d_step = min(max((tau_in - tau)/kap, 0.0_wp), t_chord)
          else
             d_step = t_chord
          end if
          if (do_tally) call score_ion_path(photon, icl_seg, wl*d_step)
          t = t + d_step
          photon%icell_amr = icl_seg
          exit
       end if
       if (do_tally) call score_ion_path(photon, icl_seg, wl*t_chord)
       tau  = tau + t_chord*kap
       t    = t + t_chord
       skip = icl_seg
       icl  = 0
    end do
    photon%x = x0 + t*kx
    photon%y = y0 + t*ky
    photon%z = z0 + t*kz
  end subroutine raytrace_ion_to_tau_clump

  !=========================================================================
  ! Optical depth from the packet position to the sphere surface along its
  ! direction, without any score (the peel-off contribution is virtual).
  ! Stops at tau_huge (complete: e^-tau is zero) and at the step limit
  ! (complete = .false.: tau_out is only a lower bound and must not be used).
  !=========================================================================
  subroutine raytrace_ion_tau_only_clump(photon0, tau_out, complete)
    type(photon_type), intent(in)  :: photon0
    real(wp),          intent(out) :: tau_out
    logical,           intent(out) :: complete
    real(wp) :: x0, y0, z0, kx, ky, kz, t, t_sph, t_gap, t_chord
    integer  :: icl, skip, icl_seg
    integer(int64) :: nstep, nmax

    tau_out = 0.0_wp
    complete = .true.
    x0 = photon0%x;   y0 = photon0%y;   z0 = photon0%z
    kx = photon0%kx;  ky = photon0%ky;  kz = photon0%kz
    t_sph = sphere_exit_dist(x0, y0, z0, kx, ky, kz)
    if (t_sph <= 0.0_wp) return
    icl  = max(photon0%icell_amr, 0)
    skip = 0
    t    = 0.0_wp
    nstep = 0_int64
    nmax  = clump_step_limit()
    do
       nstep = nstep + 1_int64
       if (nstep > nmax) then
          !$omp atomic update
          clump_walk_kills = clump_walk_kills + 1_int64
          complete = .false.
          exit
       end if
       call clump_ray_segment(x0, y0, z0, t, kx, ky, kz, &
                              icl, skip, t_sph - t, icl_seg, t_gap, t_chord)
       if (icl_seg == 0) exit
       tau_out = tau_out + ion_packet_opacity(photon0, icl_seg)*t_chord
       if (tau_out >= tau_huge) exit
       t    = t + t_gap + t_chord
       skip = icl_seg
       icl  = 0
    end do
  end subroutine raytrace_ion_tau_only_clump

end module raytrace_clump_mod
