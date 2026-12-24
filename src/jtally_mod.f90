! MoCHII: began as a copy of MoCafe_v2.00/src/jtally_mod.f90 (2026-07-11);
! none of the MoCafe routines remain.
module jtally_mod
  use grid_array_mod, only : allocate_grid_array, free_grid_array
  use rank_sum_mod, only : sum_over_ranks
!--- Radiation tallies of the ionizing-band transport.
!---
!--- (1) Band-resolved mean intensity of every leaf, jt_ion_sum(nnu_band,
!---     nleaf): the Lucy (1999) pathlength estimator, Sum(wgt*Lpacket*dl)
!---     in each (band bin, leaf) slot.  The forced first flight scores its
!---     analytic expectation wgt*Lpacket*(exp(-tau_in) - exp(-tau_out))/kap
!---     along the full ray (raytrace_ion_to_edge_amr); flights after an
!---     interaction score their sampled segments.  The threads of a rank
!---     score into its jt_ion_path under the lock of the leaf
!---     (ion_score_mod::score_ion_path); jtally_ion_reduce sums it over the
!---     ranks into jt_ion_sum, which gas_rates_mod converts to J_nu.
!--- (2) Emergent intensity at the z-boundaries of the plane-parallel slab.
  use define
  implicit none
  public

  !--- ionizing-band J tally (nnu_band, nleaf)
  logical :: jt_ion_on = .false.
  real(kind=wp), pointer, contiguous :: jt_ion_path(:,:) => null()
  real(kind=wp), pointer, contiguous, protected :: jt_ion_sum(:,:) => null()
  integer :: jt_ion_nleaf = 0

  !--- MoCHII plane-parallel slab: emergent-intensity boundary tally.  A packet
  !--- that escapes a z-face carries its surviving luminosity into (mu-bin, face)
  !--- with mu = |kz|; face 1 = top (+z, kz>0), face 2 = bottom (-z, kz<0).
  !--- slab_Iesc is the rank's (its threads add atomically) escaping energy [erg/s] per bin (ALLREDUCEd
  !--- at output).  slab_Lin is the entering luminosity; the absorbed part of
  !--- the energy budget is slab_Lin minus the escaping total.
  logical :: slab_tally_on = .false.
  integer :: slab_nmu      = 0
  real(kind=wp), allocatable :: slab_Iesc(:,:)     ! (nmu, 2)
  real(kind=wp) :: slab_Lin = 0.0_wp
  !--- which z-faces are illuminated (top = +z, bottom = -z).  The
  !--- reflection/transmission split of the escaping luminosity is only
  !--- defined when EXACTLY ONE face is lit (escape at the lit face = reflected,
  !--- at the opposite face = transmitted).
  logical :: slab_lit_top = .false., slab_lit_bot = .false.

contains

  !---------------------------------------------------------------
  ! Allocate the slab boundary tally (nmu uniform mu-bins in (0,1]).
  ! lit = [top, bottom] illuminated flags (drives the refl/tran labelling).
  subroutine slab_tally_setup(nmu, Lin, lit)
  implicit none
  integer,       intent(in) :: nmu
  real(kind=wp), intent(in) :: Lin
  logical,       intent(in) :: lit(2)
  if (allocated(slab_Iesc)) deallocate(slab_Iesc)
  slab_nmu = nmu
  allocate(slab_Iesc(nmu, 2));  slab_Iesc = 0.0_wp
  slab_Lin = Lin
  slab_lit_top = lit(1);  slab_lit_bot = lit(2)
  slab_tally_on = .true.
  end subroutine slab_tally_setup

  !---------------------------------------------------------------
  ! Add an escaping packet: mu = |kz|, face by sign(kz).  ergs = surviving
  ! luminosity (expo * wgt * Lpacket).
  subroutine slab_bnd_add(kz, ergs)
  implicit none
  real(kind=wp), intent(in) :: kz, ergs
  integer :: ib, iface
  real(kind=wp) :: mu
  if (.not. slab_tally_on) return
  mu = abs(kz)
  ib = min(max(int(mu*slab_nmu) + 1, 1), slab_nmu)
  iface = merge(1, 2, kz > 0.0_wp)      ! +z escape = top, -z = bottom
  !$omp atomic update
  slab_Iesc(ib, iface) = slab_Iesc(ib, iface) + ergs
  end subroutine slab_bnd_add

  !---------------------------------------------------------------
  subroutine slab_tally_reduce()
  use mpi
  implicit none
  integer :: ierr
  if (.not. slab_tally_on) return
  call MPI_ALLREDUCE(MPI_IN_PLACE, slab_Iesc, size(slab_Iesc), &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
  end subroutine slab_tally_reduce

  !---------------------------------------------------------------
  ! Write the emergent intensity I(mu) at the two z-boundaries plus the
  ! reflected/transmitted/absorbed energy budget (all normalized by the
  ! entering luminosity).  I(mu) [erg/s/cm^2/sr] uses F = 2 pi int I(mu) mu dmu:
  !   I(mu, face) = Iesc(bin, face) / (A_zface * 2 pi * mu * dmu).
  subroutine slab_write_Imu(fname)
  use octree_mod, only : amr_grid
  implicit none
  character(len=*), intent(in) :: fname
  real(kind=wp) :: azface, dmu, mu, Lesc_top, Lesc_bot, Labs, Lrefl, Ltran
  integer :: ib, u, nlit
  if (.not. slab_tally_on) return
  azface   = (amr_grid%xrange*par%distance2cm)*(amr_grid%yrange*par%distance2cm)
  dmu      = 1.0_wp/real(slab_nmu, wp)
  !--- always-valid base quantities: the raw luminosity escaping each z-face.
  Lesc_top = sum(slab_Iesc(:,1))      ! escaping the top    (+z)
  Lesc_bot = sum(slab_Iesc(:,2))      ! escaping the bottom (-z)
  Labs     = slab_Lin - Lesc_top - Lesc_bot
  nlit     = merge(1,0,slab_lit_top) + merge(1,0,slab_lit_bot)

  open(newunit=u, file=trim(fname), status='replace', action='write')
  write(u,'(a)')        '# MoCHII plane-parallel slab: emergent intensity I(mu) at the z-boundaries.'
  write(u,'(a,es14.6)') '# L_in           [erg/s] = ', slab_Lin
  write(u,'(a,es14.6,a,f8.5)') '# L_escape_top   [erg/s] = ', Lesc_top, '   fraction = ', Lesc_top/slab_Lin
  write(u,'(a,es14.6,a,f8.5)') '# L_escape_bottom[erg/s] = ', Lesc_bot, '   fraction = ', Lesc_bot/slab_Lin
  write(u,'(a,es14.6,a,f8.5)') '# L_absorbed     [erg/s] = ', Labs,     '   fraction = ', Labs/slab_Lin

  !--- reflection/transmission split is only meaningful with a single lit face.
  if (nlit == 1) then
     if (slab_lit_top) then
        write(u,'(a)') '# illuminated face = top: escape at top = reflected, at bottom = transmitted.'
        Lrefl = Lesc_top;  Ltran = Lesc_bot
     else
        write(u,'(a)') '# illuminated face = bottom: escape at bottom = reflected, at top = transmitted.'
        Lrefl = Lesc_bot;  Ltran = Lesc_top
     end if
     write(u,'(a,es14.6,a,f8.5)') '# L_reflected    [erg/s] = ', Lrefl, '   fraction = ', Lrefl/slab_Lin
     write(u,'(a,es14.6,a,f8.5)') '# L_transmitted  [erg/s] = ', Ltran, '   fraction = ', Ltran/slab_Lin
  else
     write(u,'(a)') '# both (or neither) faces illuminated: the top and bottom escape each mix'
     write(u,'(a)') '# reflection and transmission and are not separable without an incident-face tag.'
  end if

  write(u,'(a,es14.6)') '# A_zface        [cm^2]  = ', azface
  write(u,'(a)')        '#   mu        I_top[erg/s/cm^2/sr]   I_bot[erg/s/cm^2/sr]'
  do ib = 1, slab_nmu
     mu = (real(ib,wp) - 0.5_wp)*dmu
     write(u,'(f8.5,2es22.8)') mu, &
        slab_Iesc(ib,1)/(azface*twopi*mu*dmu), &
        slab_Iesc(ib,2)/(azface*twopi*mu*dmu)
  end do
  close(u)
  end subroutine slab_write_Imu

  !---------------------------------------------------------------
  !--- Ionizing-band tally setup/reduce.  The conversion to J_nu and the
  !--- rate integrals live in gas_rates_mod (they need the gas state).
  !--- The tally is kept only when something reads the band-resolved field
  !--- of the leaves: the J_nu output (par%jnu_output), the SEDust emission
  !--- (par%dust_sed with dust), or the grain charge distribution of
  !--- par%grain_pe (grain_photoelectric_mod).
  logical function jtally_ion_needed() result(need)
  need = par%jnu_output .or. (par%ion_add_dust .and. par%dust_sed) .or. &
         par%grain_pe
  end function jtally_ion_needed

  subroutine jtally_ion_setup(nleaf)
  use ion_band_mod, only : nnu_band
  implicit none
  integer, intent(in) :: nleaf
  real(kind=wp) :: tally_gib
  jt_ion_nleaf = nleaf
  tally_gib = real(nnu_band,wp)*nleaf*8.0_wp/1024.0_wp**3
  if (.not. jtally_ion_needed()) then
     call jtally_ion_release()
     jt_ion_on = .false.
     if (mpar%p_rank == 0) write(*,'(a,f0.3,a)') &
        ' ION: J tally off (neither jnu_output, the SEDust emission nor'// &
        ' grain_pe reads it, saving two arrays of ', tally_gib, ' GiB each on each MPI rank)'
     return
  end if
  if (mpar%p_rank == 0) write(*,'(a,i0,a,f0.3,a)') &
     ' ION: J tally: ', nleaf, ' leaves, two arrays of ', tally_gib, ' GiB each on each MPI rank'
  if (associated(jt_ion_sum)) then
     if (any(shape(jt_ion_sum) /= [nnu_band, nleaf])) call free_grid_array(jt_ion_sum)
  end if
  if (.not. associated(jt_ion_sum)) call allocate_grid_array(jt_ion_sum, [nnu_band, nleaf])
  if (associated(jt_ion_path)) then
    if (any(shape(jt_ion_path) /= [nnu_band, nleaf])) deallocate(jt_ion_path)
  end if
  if (.not.associated(jt_ion_path)) allocate(jt_ion_path(nnu_band, nleaf))
  jt_ion_path(:,:) = 0.0_wp
  jt_ion_on   = .true.
  end subroutine jtally_ion_setup

  !---------------------------------------------------------------
  !--- MoCHII: resize after octree re-refinement.
  subroutine jtally_ion_resize(nleaf)
  implicit none
  integer, intent(in) :: nleaf
  call jtally_ion_release()
  call jtally_ion_setup(nleaf)
  end subroutine jtally_ion_resize

  !---------------------------------------------------------------
  subroutine jtally_ion_reduce()
  implicit none
  if (.not. jt_ion_on) return
  call sum_over_ranks(jt_ion_path, jt_ion_sum)
  deallocate(jt_ion_path)
  end subroutine jtally_ion_reduce

  subroutine jtally_ion_reset()
    use ion_band_mod, only : nnu_band
    if (.not. jt_ion_on) return
    if (.not. associated(jt_ion_path)) allocate(jt_ion_path(nnu_band, jt_ion_nleaf))
    jt_ion_path = 0.0_wp
  end subroutine jtally_ion_reset

  subroutine jtally_ion_release()
    call free_grid_array(jt_ion_sum)
    if (associated(jt_ion_path)) deallocate(jt_ion_path)
    jt_ion_on = .false.
  end subroutine jtally_ion_release

end module jtally_mod
