module ion_band_mod
!---------------------------------------------------------------------------
! MoCHII: ionizing frequency band + ionizing-photon generation.
!
! The ionizing band covers photon energies [par%eion_min, par%eion_max] eV
! with par%nnu_ion log-spaced bins (par%nnu_ion is the immutable ionizing
! count; 10-20 bins reach percent-level rate integrals).  With par%add_fuv
! extra FUV bins are prepended and nnu_band is the total consumed
! downstream.  The SED grid covers dust wavelengths and is untouched; the
! ionizing band carries its own grids, source sampling, opacity, and J tally.
!
! Source spectrum in the band is resolved by component.  A single point
! source (and the global default) uses par%ion_spectrum (2-column file:
! E [eV], L_E) or, when empty, a Planck function B_nu(par%tstar).
! With several internal point sources, par%src_spectrum_file (one multi-column
! file: E then one L_E per source) column i or par%src_tstar(i) gives source i
! its own spectrum; the external field uses par%ext_spectrum / par%ext_tstar
! (see comp_shape / point_shape).
!
! par%spectrum_type fixes the column units of every file slot: 'shape_ev'
! (arbitrary, renormalized to the scale = legacy) or a PHYSICAL type ('per_ev',
! 'per_hz', 'per_ang', 'per_um').  A physical file is ABSOLUTE: bin luminosities
! come from the file integral directly (rescaled only when the scale is set);
! an unset scale DERIVES the luminosity from the file.  par%ext_spectrum may
! also name an analytic ISRF preset ('draine'/'habing'/'mathis', FUV-only,
! absolute, needs add_fuv; see preset_je).
!
! The default ionizing_band reference normalizes the ionizing segment to
! par%luminosity / src_lum(i); its diagnostic bins use midpoint quadrature.
! full_spectrum instead normalizes internal sources to the full table
! integral, or the bolometric Planck integral. Its diagnostic bins and packet
! luminosities use the same continuous CDF. External pi*J*A is unchanged.
!
! The bins are DIAGNOSTIC only: the band total ion_Ltot and the
! component-selection CDF src_cdf come from the continuous samplers' own
! integrals (setup_continuous_source_sampler), so the energy a packet carries is
! the energy its spectrum actually holds, not the 32-point midpoint quadrature
! of it.  Each component carries a FIXED physical quantity (ionizing luminosity,
! absolute file integral, entering flux pi*J*A), and the FUV/ionizing split
! comes from the sampler's ionizing fraction 1 - CDF(par%eion_min).
!
! With par%add_fuv the band has two parts, and par%fuv_sampling says how the
! packets are shared between them.  'proportional' draws every packet from
! the one CDF over [efuv_min, eion_max], so each part gets packets in
! proportion to its luminosity and every packet carries ion_Ltot / nphotons.
! 'separate' launches the two parts as strata with their own counts: the
! ionizing stratum draws par%nphotons packets from the spectrum conditioned
! on [eion_min, eion_max], u -> F(eion_min) + u [1 - F(eion_min)] in the same
! CDF, and the FUV stratum par%nphotons_fuv from [efuv_min, eion_min),
! u -> u F(eion_min).  A stratum's packet carries L_stratum / N_stratum, with
! L_stratum = sum over components of band_L F or band_L (1 - F), so each part
! is launched with exactly its luminosity; the component is picked within a
! stratum by its luminosity there.  Both strata sample the same spectrum model
! as 'proportional', so the two modes estimate the same field.
!---------------------------------------------------------------------------
  use utility, only : abort_run
  use define
  use energy_sampler_mod, only : energy_sampler_type, build_planck_sampler, &
       build_tabulated_sampler, build_tabulated_band_sampler, sample_energy_cdf, &
       energy_cdf_value, planck_full_integral
  implicit none
  private

  public :: ion_setup, gen_ion_photon, gen_ion_photon_qmc, ion_ext_preset_id
  public :: ion_e, ion_de, ion_nu, ion_dnu, ion_lum, ion_Ltot
  public :: ion_eedge, ion_bin_of, ion_qmc_ndim
  public :: nnu_band, nfuv_band
  public :: fuv_stratified, ion_L_ionizing, ion_L_fuv
  public :: band_packet_luminosity, band_packet_count, ionizing_packet_luminosity
  public :: LAUNCH_BAND_WHOLE, LAUNCH_BAND_IONIZING, LAUNCH_BAND_FUV
  public :: source_luminosity
  ! Columns for each internal source: full-range Emin/Emax [eV] (-1 means
  ! infinite Emax), Lfull, Lion, LFUV, Loutside, Ltransport [erg/s].
  ! Ionizing and FUV entries refer to the transported portions only.
  real(kind=wp), allocatable :: source_luminosity(:,:)
  real(kind=wp), allocatable :: source_metal_thresholds(:)

  !--- which part of the band a source packet is drawn from:
  !---   LAUNCH_BAND_WHOLE    the whole band, one CDF (no FUV extension, or
  !---                        par%fuv_sampling = 'proportional');
  !---   LAUNCH_BAND_IONIZING [eion_min, eion_max] (par%fuv_sampling =
  !---                        'separate');
  !---   LAUNCH_BAND_FUV      [efuv_min, eion_min) (the same).
  integer, parameter :: LAUNCH_BAND_WHOLE    = 0
  integer, parameter :: LAUNCH_BAND_IONIZING = 1
  integer, parameter :: LAUNCH_BAND_FUV      = 2

  real(kind=wp), allocatable :: ion_e(:)     ! bin center [eV]
  real(kind=wp), allocatable :: ion_de(:)    ! bin width  [eV]
  real(kind=wp), allocatable :: ion_nu(:)    ! bin center [Hz]
  real(kind=wp), allocatable :: ion_dnu(:)   ! bin width  [Hz]
  real(kind=wp), allocatable :: ion_lum(:)   ! total bin luminosity (sum over components) [erg/s]
  !--- Continuous-energy sampler for each source component, indexed exactly
  !--- like comp_kind / src_cdf (internal point sources
  !--- 1..nsource first, then the external field).  A single-component
  !--- configuration is simply ncomp = 1.  Each component samples its OWN
  !--- spectrum, so a mixed run never draws a photon energy from another
  !--- component's spectral shape.
  type(energy_sampler_type), allocatable :: source_energy_sampler(:)
  logical :: source_energy_sampler_ready = .false.
  !--- band bin EDGES [eV], size nnu_band+1, ascending.  The single source of
  !--- truth for mapping a photon energy to a bin: filled at ion_setup for BOTH
  !--- the aligned and the legacy-log grids (ion_bin_of does a binary search of
  !--- it).  Ascending because energies increase with bin index.
  real(kind=wp), allocatable, protected :: ion_eedge(:)

  !--- Source-component model.  The band is fed by par%nsource internal point
  !--- sources plus, independently, one external field (ON when
  !--- par%ext_intensity>0).  With more than one component the packets are split
  !--- among the components in proportion to their band luminosity (src_cdf),
  !--- and the photon energy is drawn from that component's own spectrum
  !--- (source_energy_sampler).  With exactly one component the single fast path
  !--- is taken, preserving the legacy RNG stream.
  integer :: ncomp = 1                          ! number of source components
  logical :: multi_src = .false.                ! .true. when ncomp >= 2
  integer,       allocatable :: comp_kind(:)    ! 0 = external, i>=1 = point source i
  real(kind=wp), allocatable :: src_cdf(:)      ! component-selection CDF (band totals)
  !--- total band luminosity carried by the packets: par%luminosity
  !--- ([eion_min, eion_max]) plus, with par%add_fuv, the FUV part of the
  !--- same source spectrum.
  real(kind=wp), protected :: ion_Ltot = 0.0_wp
  !--- the two parts of the band as launch strata (par%add_fuv with
  !--- par%fuv_sampling = 'separate'): fuv_stratified switches them on;
  !--- ion_L_ionizing / ion_L_fuv are the band luminosity above / below
  !--- par%eion_min summed over components [erg/s] (set whenever add_fuv is on,
  !--- for the log); comp_fuv_cdf(c) = F_c(eion_min), the FUV share of
  !--- component c's band CDF, which maps a uniform into either stratum;
  !--- comp_L_ionizing / comp_L_fuv and the normalized selection CDFs
  !--- src_cdf_ionizing / src_cdf_fuv pick the component within a stratum by
  !--- its luminosity there.
  logical,       protected :: fuv_stratified = .false.
  real(kind=wp), protected :: ion_L_ionizing = 0.0_wp
  real(kind=wp), protected :: ion_L_fuv      = 0.0_wp
  real(kind=wp), allocatable :: comp_fuv_cdf(:)
  real(kind=wp), allocatable :: comp_L_ionizing(:), comp_L_fuv(:)
  real(kind=wp), allocatable :: src_cdf_ionizing(:), src_cdf_fuv(:)

  !--- total number of band bins consumed downstream: nnu_band = the
  !--- ionizing bins (par%nnu_ion) plus, with par%add_fuv, nfuv_band FUV
  !--- bins prepended at the low-energy end.  par%nnu_ion stays the input
  !--- ionizing bin count (immutable); every band array and loop uses nnu_band.
  integer, protected :: nnu_band  = 0   ! total band bins (ionizing + FUV)
  integer, protected :: nfuv_band = 0   ! FUV bins at the low-energy end

  !--- Habing (1968) FUV energy density in 6-13.6 eV [erg/cm^3]; G0 = 1 unit.
  real(kind=wp), parameter :: HABING_U_FUV = 5.29e-14_wp

  !--- Energy grid on which an analytic ISRF preset is tabulated for continuous
  !--- sampling.  preset_je is a low-order polynomial in E (Draine) or a smooth
  !--- piecewise power law plus diluted blackbodies (Mathis), so 4096 uniform
  !--- points across the FUV band put the piecewise-linear CDF far below the
  !--- packet sampling noise.  The presets carry no flux above the Lyman limit
  !--- (Draine is defined on 5-13.6 eV; Mathis vanishes below 0.0912 um), so
  !--- PRESET_EMAX bounds the sampler support at the H I edge itself.  It was
  !--- 13.6 eV until 2026-09-25, which left 3.1e-5 of a preset's luminosity
  !--- in 13.598-13.6 eV, where it ionized hydrogen.
  integer,       parameter :: NPRESET     = 4096
  real(kind=wp), parameter :: PRESET_EMAX = eth_HI

  !--- Plane-parallel slab illumination (source_geometry = 'slab').  Per face
  !--- 1 = top (+z), 2 = bottom (-z): lit flag, mode (0 = beam, 1 = isotropic),
  !--- mu = cos(incidence), azimuth phi [rad], and the horizontal-face flux F_z
  !--- [erg/s/cm^2].  slab_ptop = probability of drawing the top face.
  logical       :: slab_lit(2)  = .false.
  integer       :: slab_mode(2) = 0
  real(kind=wp) :: slab_mu(2)   = 1.0_wp
  real(kind=wp) :: slab_phi(2)  = 0.0_wp
  real(kind=wp) :: slab_Fz(2)   = 0.0_wp
  real(kind=wp) :: slab_ptop    = 1.0_wp

contains

  !=========================================================================
  subroutine ion_setup(metal_eth, nmetal)
    use octree_mod, only : amr_grid
    implicit none
    !--- metal_eth(1:nmetal): active metal photoionization thresholds [eV],
    !--- gathered by the caller from the species registry. Used for aligned
    !--- diagnostic bins and mandatory Planck CDF knots.
    real(kind=wp), intent(in), optional :: metal_eth(:)
    integer,       intent(in), optional :: nmetal
    integer, parameter :: NSUB = 32
    real(kind=wp), allocatable :: eedge(:), meth(:)
    real(kind=wp) :: lo, hi
    real(kind=wp) :: Lnorm, Jband, uFUV
    integer :: nnu, nfuv, i, nmet, presid
    logical :: is_abs, derived

    if (allocated(source_metal_thresholds)) deallocate(source_metal_thresholds)
    if (trim(par%luminosity_reference) == 'full_spectrum') then
       nmet = 0
       if (present(nmetal) .and. present(metal_eth)) nmet = nmetal
       allocate(source_metal_thresholds(nmet))
       if (nmet > 0) source_metal_thresholds = metal_eth(1:nmet)
    end if
    !--- FUV extension: nnu_fuv extra log bins on [efuv_min, eion_min]
    !--- BELOW the par%nnu_ion ionizing bins.  par%nnu_ion stays the
    !--- immutable ionizing count; nnu_band = par%nnu_ion + nfuv is the
    !--- total bin count consumed by every band array.
    nfuv = 0
    if (par%add_fuv) then
       if (par%efuv_min >= par%eion_min) then
          call abort_run( &
             'add_fuv requires par%efuv_min < par%eion_min.')
       end if
       nfuv = par%nnu_fuv
    end if
    nnu = par%nnu_ion + nfuv     ! total band bins (par%nnu_ion is the immutable ionizing count)
    nnu_band  = nnu
    nfuv_band = nfuv
    allocate(eedge(nnu+1), ion_e(nnu), ion_de(nnu), ion_nu(nnu), &
             ion_dnu(nnu), ion_lum(nnu))

    lo = log(par%eion_min);  hi = log(par%eion_max)
    if (nfuv > 0) then
       do i = 1, nfuv                   ! FUV segment [efuv_min, eion_min)
          eedge(i) = exp(log(par%efuv_min) + (lo - log(par%efuv_min)) &
                     *real(i-1,wp)/real(nfuv,wp))
       end do
    end if
    if (par%ion_align_edges) then
       !--- ionizing segment [eion_min, eion_max]: bin edges pinned to the
       !--- ionization thresholds so no bin straddles one.
       nmet = 0
       if (present(nmetal))   nmet = nmetal
       if (nmet > 0 .and. present(metal_eth)) then
          allocate(meth(nmet));  meth = metal_eth(1:nmet)
       else
          allocate(meth(1));  meth = 0.0_wp;  nmet = 0
       end if
       call build_aligned_edges(eedge, nfuv, nnu, meth, nmet)
       deallocate(meth)
    else
       do i = nfuv+1, nnu+1             ! ionizing segment [eion_min, eion_max]
          eedge(i) = exp(lo + (hi - lo)*real(i-1-nfuv,wp)/real(nnu-nfuv,wp))
       end do
    end if
    do i = 1, nnu
       ion_e(i)   = sqrt(eedge(i)*eedge(i+1))          ! geometric bin center
       ion_de(i)  = eedge(i+1) - eedge(i)
       ion_nu(i)  = ion_e(i)  * ev2erg / h_planck_cgs
       ion_dnu(i) = ion_de(i) * ev2erg / h_planck_cgs
    end do

    !--- band bin luminosities and sampling CDFs.  Determine the source
    !--- components: par%nsource internal point sources plus one external field
    !--- (ON when par%ext_intensity>0, an ISRF preset is named, or a physical-
    !--- type par%ext_spectrum file is given).  With exactly one component the
    !--- single fast path runs (legacy RNG stream); otherwise the multi path
    !--- splits the packets among the components (each with its own spectrum).
    if (trim(par%source_geometry) == 'slab') then
       ncomp = 1;  multi_src = .false.       ! slab is its own single component
    else
       ncomp = par%nsource
       if (external_on()) ncomp = ncomp + 1
       multi_src = ncomp >= 2
    end if

    Lnorm = 0.0_wp;  Jband = 0.0_wp;  uFUV = 0.0_wp;  presid = 0;  derived = .false.
    if (.not. multi_src) then
       if (trim(par%source_geometry) == 'slab') then
          !===================== plane-parallel slab fast path ================
          !--- global-spectrum shape scaled so the ionizing-band luminosity
          !--- equals L_slab = sum_face F_z(face) * A_zface.  slab_setup fills
          !--- the F_z / mu / mode of each face used by emit_slab.
          call point_shape(ion_lum, eedge, nnu, NSUB, 1, .false., is_abs)
          call slab_setup(Lnorm)
          call finalize_source(ion_lum, nnu, nfuv, is_abs, Lnorm, Lnorm)
       else if (par%nsource == 0) then
          !===================== external-only fast path =====================
          !--- absolute (preset / physical file) or legacy (shape / Planck)
          !--- external field; build_ext_bins fills ion_lum with bin
          !--- luminosities [erg/s] directly and returns the diagnostics.
          call build_ext_bins(ion_lum, eedge, nnu, nfuv, NSUB, Lnorm, Jband, uFUV, presid)
       else
          !===================== single point source fast path ================
          !--- src_spectrum_file column 1 (if set) > global ion_spectrum >
          !--- global tstar Planck.  The legacy scalars rule here, so
          !--- src_tstar(1) is NOT consulted (use par%tstar with one source).
          if (trim(par%luminosity_reference) == 'full_spectrum') then
             call full_spectrum_point_bins(ion_lum, eedge, 1, .false., Lnorm)
             is_abs = spec_is_physical()
          else
             call point_shape(ion_lum, eedge, nnu, NSUB, 1, .false., is_abs)
             call finalize_source(ion_lum, nnu, nfuv, is_abs, par%luminosity, Lnorm)
          end if
          derived = is_abs .and. (par%luminosity <= 0.0_wp)
       end if
       !--- the binned band total, which is what log_fast_path reports;
       !--- setup_continuous_source_sampler below overwrites it with the sampler
       !--- integral, the same physics evaluated exactly instead of on the
       !--- 32-point midpoint sub-grid.
       ion_Ltot = sum(ion_lum)

       if (mpar%p_rank == 0) call log_fast_path(nnu, nfuv, Lnorm, Jband, uFUV, presid, derived)
    else
       !======================== multi-component path ========================
       call setup_multi_components(eedge, nnu, nfuv, NSUB)
    end if
    !--- keep the full band edge array (both grid types) as the one source of
    !--- truth for the energy -> bin mapping (ion_bin_of).
    if (allocated(ion_eedge)) deallocate(ion_eedge)
    allocate(ion_eedge(nnu+1))
    ion_eedge = eedge
    deallocate(eedge)

    !--- Continuous-energy source sampling: one sampler per source component
    !--- (point sources, external field, slab), each from its own spectrum.
    !--- The samplers are independent of ion_eedge/nnu_band; H/He/metal
    !--- thresholds are mandatory adaptive-CDF knots for the Planck cases.
    source_energy_sampler_ready = .false.
    call setup_continuous_source_sampler(metal_eth, nmetal)
    source_energy_sampler_ready = .true.

    !--- par%luminosity is left at its unset sentinel when a physical-type
    !--- (absolute) spectrum DERIVES the luminosity from the file integral.
    !--- Preserve the default derived-band convention. In full_spectrum mode
    !--- TOT_LUM instead records the full integral of the internal sources.
    if (allocated(source_luminosity)) then
       par%luminosity = sum(source_luminosity(3,:))
    else if (par%luminosity <= 0.0_wp) then
       par%luminosity = ion_Ltot
    end if
  end subroutine ion_setup

  !=========================================================================
  ! Build one continuous-energy sampler per source component, indexed exactly
  ! like comp_kind / src_cdf, so each component draws photon
  ! energies from its own spectrum.  Single-component configurations leave
  ! comp_kind unallocated (ion_setup's fast paths), and their one component is
  ! the lone point source, the external field, or the slab illumination.
  !
  ! This routine is the single authority for the continuous band total: it
  ! collects each component's band luminosity band_L from the SAMPLER integrals
  ! (the same fixed physical quantity the binned path normalizes to, divided by
  ! the sampler's ionizing fraction wherever the FUV part rides on the spectrum
  ! shape), then sets ion_Ltot = sum(band_L) and rebuilds the component-selection
  ! CDF src_cdf from the same numbers.  The binned ion_lum is left untouched: it
  ! is the diagnostic spectrum of the same band.
  !=========================================================================
  subroutine setup_continuous_source_sampler(metal_eth, nmetal)
    use octree_mod, only : amr_grid
    implicit none
    real(kind=wp), intent(in), optional :: metal_eth(:)
    integer,       intent(in), optional :: nmetal
    real(kind=wp), allocatable :: band_L(:)
    integer :: ic, ik, nmet
    real(kind=wp) :: elo, azface, f_ion

    nmet = 0
    if (present(nmetal) .and. present(metal_eth)) nmet = nmetal
    elo = par%eion_min
    if (par%add_fuv) elo = par%efuv_min

    if (allocated(source_energy_sampler)) deallocate(source_energy_sampler)
    allocate(source_energy_sampler(ncomp), band_L(ncomp))
    if (allocated(source_luminosity)) deallocate(source_luminosity)
    if (trim(par%luminosity_reference) == 'full_spectrum') then
       allocate(source_luminosity(7,par%nsource))
       source_luminosity = 0.0_wp
    end if

    do ic = 1, ncomp
       if (allocated(comp_kind)) then
          ik = comp_kind(ic)             ! multi-component: 0 = external, i>=1 = point i
       else if (trim(par%source_geometry) == 'slab') then
          ik = 1                         ! slab: spectrum resolved like point source 1
       else if (par%nsource == 0) then
          ik = 0                         ! external-only field
       else
          ik = 1                         ! single internal point source
       end if
       if (ik >= 1) then
          call build_point_source_sampler(source_energy_sampler(ic), ik, elo, &
                                          nmet, metal_eth, band_L(ic))
       else
          call build_external_field_sampler(source_energy_sampler(ic), elo, &
                                            nmet, metal_eth, band_L(ic))
       end if
    end do

    if (trim(par%source_geometry) == 'slab') then
       !--- plane-parallel illumination: the fixed physical quantity is the
       !--- IONIZING power entering one tile, L_slab = sum_face F_z * A_zface
       !--- (slab_setup filled slab_Fz before this call), not par%luminosity.
       !--- The spectrum shape is the point-source chain, so only this
       !--- normalization differs from what build_point_source_sampler set.
       azface = (amr_grid%xrange * par%distance2cm) &
              * (amr_grid%yrange * par%distance2cm)
       f_ion = ionizing_fraction(source_energy_sampler(1))
       if (f_ion <= 0.0_wp) then
          call abort_run( &
             'cannot rescale a source with no ionizing-band luminosity '// &
             'to an ionizing luminosity (the spectrum is FUV-only).')
       end if
       band_L(1) = sum(slab_Fz) * azface / f_ion
    end if

    ion_Ltot = sum(band_L(1:ncomp))
    if (multi_src) then
       !--- component-selection CDF over the SAMPLER band totals, so a packet's
       !--- component share matches the luminosity that component carries.
       src_cdf(1) = band_L(1)
       do ic = 2, ncomp
          src_cdf(ic) = src_cdf(ic-1) + band_L(ic)
       end do
       src_cdf = src_cdf / src_cdf(ncomp)
    end if

    call setup_band_strata(band_L)

    if (mpar%p_rank == 0) then
       f_ion = ionizing_fraction(source_energy_sampler(1))
       if (ncomp == 1 .and. nfuv_band > 0 .and. f_ion > 0.0_wp) then
          write(*,'(a,es14.6,a,es10.3)') &
             ' ION: continuous band total (sampler) = ', ion_Ltot, &
             ',  L_FUV/L_ion = ', 1.0_wp/f_ion - 1.0_wp
       else
          write(*,'(a,es14.6)') &
             ' ION: continuous band total (sampler) = ', ion_Ltot
       end if
    end if
    deallocate(band_L)
  end subroutine setup_continuous_source_sampler

  !=========================================================================
  ! The two parts of the band as launch strata.  Component c's band
  ! luminosity band_L(c) splits at par%eion_min by its own CDF,
  !   L_FUV(c) = band_L(c) F_c(eion_min),  L_ion(c) = band_L(c) [1 - F_c(eion_min)],
  ! the same split ionizing_fraction makes; the stratum totals and the
  ! selection CDFs within each stratum follow.  Without par%add_fuv the
  ! sampler support starts at eion_min, F_c = 0, and the ionizing part is the
  ! whole band.  The strata are USED only with par%fuv_sampling = 'separate'
  ! (fuv_stratified); the totals are printed whenever add_fuv is on.
  !=========================================================================
  subroutine setup_band_strata(band_L)
    implicit none
    real(kind=wp), intent(in) :: band_L(:)
    integer :: ic

    fuv_stratified = par%add_fuv .and. trim(par%fuv_sampling) == 'separate'
    if (allocated(comp_fuv_cdf)) deallocate(comp_fuv_cdf, comp_L_ionizing, &
       comp_L_fuv, src_cdf_ionizing, src_cdf_fuv)
    allocate(comp_fuv_cdf(ncomp), comp_L_ionizing(ncomp), comp_L_fuv(ncomp), &
             src_cdf_ionizing(ncomp), src_cdf_fuv(ncomp))
    do ic = 1, ncomp
       if (par%add_fuv) then
          comp_fuv_cdf(ic) = energy_cdf_value(source_energy_sampler(ic), par%eion_min)
       else
          comp_fuv_cdf(ic) = 0.0_wp
       end if
       comp_L_fuv(ic)      = band_L(ic)*comp_fuv_cdf(ic)
       comp_L_ionizing(ic) = band_L(ic)*(1.0_wp - comp_fuv_cdf(ic))
    end do
    ion_L_ionizing = sum(comp_L_ionizing)
    ion_L_fuv      = sum(comp_L_fuv)
    call cumulative_share(comp_L_ionizing, src_cdf_ionizing)
    call cumulative_share(comp_L_fuv,      src_cdf_fuv)
    !--- no_photons_fuv left out of the input (setup marks it -1): a quarter of
    !--- the ionizing launch, or the whole no_photons when no source has
    !--- ionizing luminosity (an FUV-only field, e.g. an ISRF preset), where
    !--- the FUV packets are the run's only packets.
    if (par%nphotons_fuv < 0_int64) then
       if (ion_L_ionizing > 0.0_wp) then
          par%nphotons_fuv = max(1_int64, par%nphotons/4_int64)
       else
          par%nphotons_fuv = par%nphotons
       end if
       par%no_photons_fuv = real(par%nphotons_fuv, wp)
       if (mpar%p_rank == 0 .and. fuv_stratified) then
          if (ion_L_ionizing > 0.0_wp) then
             write(*,'(a,i14,a)') ' FUV: no_photons_fuv = ', par%nphotons_fuv, &
                ' (no_photons/4; the input leaves it out)'
          else
             write(*,'(a,i14,a)') ' FUV: no_photons_fuv = ', par%nphotons_fuv, &
                ' (no_photons: no source has ionizing luminosity; the input leaves it out)'
          end if
       end if
    end if

    if (mpar%p_rank /= 0 .or. .not. par%add_fuv) return
    write(*,'(2a)') ' ION: FUV extension, fuv_sampling = ', trim(par%fuv_sampling)
    write(*,'(a,es14.6,a,es14.6,a,es10.2)') &
       '   L(eion_min-eion_max) = ', ion_L_ionizing, ',  L(efuv_min-eion_min) = ', &
       ion_L_fuv, ',  sum/L_band - 1 = ', (ion_L_ionizing + ion_L_fuv)/ion_Ltot - 1.0_wp
    if (fuv_stratified) then
       write(*,'(a,i14,a,es14.6,a)') '   ionizing stratum: ', &
          band_packet_count(LAUNCH_BAND_IONIZING), ' packets of ', &
          band_packet_luminosity(LAUNCH_BAND_IONIZING), ' erg/s'
       write(*,'(a,i14,a,es14.6,a)') '   FUV stratum     : ', &
          band_packet_count(LAUNCH_BAND_FUV), ' packets of ', &
          band_packet_luminosity(LAUNCH_BAND_FUV), ' erg/s'
       if (ion_L_fuv <= 0.0_wp) write(*,'(a)') &
          '   NOTE: no source spectrum carries luminosity in [efuv_min, eion_min) '// &
          '(a tabulated spectrum starting at or above eion_min), so the FUV '// &
          'stratum launches nothing.'
       if (ion_L_ionizing <= 0.0_wp) write(*,'(a)') &
          '   NOTE: no source spectrum carries luminosity in [eion_min, eion_max], '// &
          'so the ionizing stratum launches nothing.'
    else
       write(*,'(a,f8.5,a,i14,a)') '   ionizing share of the one CDF = ', &
          ion_L_ionizing/ion_Ltot, ' of ', par%nphotons, ' packets'
    end if
  end subroutine setup_band_strata

  !--- normalized cumulative shares of the component luminosities L(1:n), or
  !--- all zero when they sum to zero (the stratum then launches nothing).
  subroutine cumulative_share(L, cdf)
    implicit none
    real(kind=wp), intent(in)  :: L(:)
    real(kind=wp), intent(out) :: cdf(:)
    integer :: ic
    cdf(1) = L(1)
    do ic = 2, size(L)
       cdf(ic) = cdf(ic-1) + L(ic)
    end do
    if (cdf(size(L)) > 0.0_wp) then
       cdf = cdf / cdf(size(L))
    else
       cdf = 0.0_wp
    end if
  end subroutine cumulative_share

  !=========================================================================
  ! Luminosity [erg/s] carried by one source packet launched in band part
  ! iband: ion_Ltot / nphotons for the whole band (the expression the
  ! launchers always used, so the 'proportional' and no-FUV runs keep their
  ! bits), L_stratum / N_stratum for a stratum.  Zero for a stratum that
  ! launches nothing.
  !=========================================================================
  real(kind=wp) function band_packet_luminosity(iband) result(Lpk)
    implicit none
    integer, intent(in) :: iband
    integer(kind=int64) :: n
    select case (iband)
    case (LAUNCH_BAND_IONIZING)
       n = band_packet_count(iband)
       Lpk = 0.0_wp
       if (n > 0_int64) Lpk = ion_L_ionizing / real(n, wp)
    case (LAUNCH_BAND_FUV)
       n = band_packet_count(iband)
       Lpk = 0.0_wp
       if (n > 0_int64) Lpk = ion_L_fuv / real(n, wp)
    case default
       Lpk = ion_Ltot / real(par%nphotons, wp)
    end select
  end function band_packet_luminosity

  !=========================================================================
  ! Packets launched per transport pass in band part iband; a stratum with no
  ! luminosity launches none.
  !=========================================================================
  integer(kind=int64) function band_packet_count(iband) result(n)
    implicit none
    integer, intent(in) :: iband
    select case (iband)
    case (LAUNCH_BAND_IONIZING)
       n = 0_int64
       if (ion_L_ionizing > 0.0_wp) n = par%nphotons
    case (LAUNCH_BAND_FUV)
       n = 0_int64
       if (ion_L_fuv > 0.0_wp) n = par%nphotons_fuv
    case default
       n = par%nphotons
    end select
  end function band_packet_count

  !=========================================================================
  ! Luminosity of one IONIZING source packet [erg/s]: the scale the diffuse
  ! field divides its luminosity by to set its packet count, so the diffuse
  ! packets are as fine as the stellar packets that drive the ionization.
  ! Whole band: ion_Ltot / nphotons, as always.  Stratified: the ionizing
  ! stratum's L_ion / nphotons, which is the same number the run would use
  ! without the FUV extension -- the FUV packets have no bearing on how
  ! finely the recombination field must be sampled.  If no source has
  ! ionizing luminosity the FUV packet luminosity is the run's only scale.
  !=========================================================================
  real(kind=wp) function ionizing_packet_luminosity() result(Lpk)
    implicit none
    if (.not. fuv_stratified) then
       Lpk = band_packet_luminosity(LAUNCH_BAND_WHOLE)
    else if (band_packet_count(LAUNCH_BAND_IONIZING) > 0_int64) then
       Lpk = band_packet_luminosity(LAUNCH_BAND_IONIZING)
    else
       Lpk = band_packet_luminosity(LAUNCH_BAND_FUV)
    end if
  end function ionizing_packet_luminosity

  !=========================================================================
  ! Component for a uniform u within band part iband.  The whole band keeps
  ! the original search of src_cdf exactly; a stratum searches its own CDF and
  ! passes over components with no luminosity there, so a flat CDF step is
  ! never selected even at u = 0.
  !=========================================================================
  integer function component_in_band(u, iband) result(ic)
    implicit none
    real(kind=wp), intent(in) :: u
    integer,       intent(in) :: iband
    integer :: i
    select case (iband)
    case (LAUNCH_BAND_IONIZING)
       ic = last_lit_component(comp_L_ionizing)
       do i = 1, ncomp
          if (comp_L_ionizing(i) > 0.0_wp .and. u <= src_cdf_ionizing(i)) then
             ic = i;  exit
          end if
       end do
    case (LAUNCH_BAND_FUV)
       ic = last_lit_component(comp_L_fuv)
       do i = 1, ncomp
          if (comp_L_fuv(i) > 0.0_wp .and. u <= src_cdf_fuv(i)) then
             ic = i;  exit
          end if
       end do
    case default
       ic = ncomp
       do i = 1, ncomp
          if (u <= src_cdf(i)) then
             ic = i;  exit
          end if
       end do
    end select
  end function component_in_band

  integer function last_lit_component(L) result(ic)
    implicit none
    real(kind=wp), intent(in) :: L(:)
    integer :: i
    ic = size(L)
    do i = size(L), 1, -1
       if (L(i) > 0.0_wp) then
          ic = i;  exit
       end if
    end do
  end function last_lit_component

  !=========================================================================
  ! Photon energy [eV] of component ic for a uniform u within band part iband,
  ! by inverting the component's own band CDF F_c.  Whole band: F_c^-1(u),
  ! exactly the original draw.  Ionizing stratum: F_c^-1(F + u(1 - F)), and
  ! FUV stratum: F_c^-1(u F), with F = F_c(eion_min) -- the conditional
  ! distributions of the same spectrum on each side of eion_min.  The clamps
  ! keep a rounding-level draw on its own side of the boundary (eion_min is a
  ! knot of every Planck sampler, so they bind only at the ends).
  !=========================================================================
  real(kind=wp) function source_energy_in_band(ic, u, iband) result(energy)
    implicit none
    integer,       intent(in) :: ic, iband
    real(kind=wp), intent(in) :: u
    real(kind=wp) :: f
    select case (iband)
    case (LAUNCH_BAND_IONIZING)
       f = comp_fuv_cdf(ic)
       energy = max(sample_energy_cdf(source_energy_sampler(ic), f + u*(1.0_wp - f)), &
                    par%eion_min)
    case (LAUNCH_BAND_FUV)
       f = comp_fuv_cdf(ic)
       energy = min(sample_energy_cdf(source_energy_sampler(ic), u*f), &
                    nearest(par%eion_min, -1.0_wp))
    case default
       energy = sample_energy_cdf(source_energy_sampler(ic), u)
    end select
  end function source_energy_in_band

  !=========================================================================
  ! Fraction of a sampled spectrum's band luminosity that lies above
  ! par%eion_min, i.e. the ionizing segment's share: f_ion = 1 - CDF(eion_min).
  ! Without par%add_fuv the sampler support starts at par%eion_min, so f_ion = 1
  ! exactly and every band luminosity below reduces to its ionizing value.
  !=========================================================================
  real(kind=wp) function ionizing_fraction(sampler) result(f_ion)
    implicit none
    type(energy_sampler_type), intent(in) :: sampler
    f_ion = 1.0_wp - energy_cdf_value(sampler, par%eion_min)
  end function ionizing_fraction

  !=========================================================================
  ! Band luminosity [erg/s] of one source component from its continuous
  ! sampler.  Two normalizations, exactly the two finalize_source implements:
  !
  !  * scale > 0, or a 'shape_ev'/Planck spectrum (which always carries a scale):
  !    the fixed quantity is the IONIZING luminosity, so the band luminosity is
  !    L_ion / f_ion and the FUV part rides on the spectrum shape.
  !  * an absolute (physical-type) spectrum with no scale set: the band
  !    luminosity is DERIVED from the file itself, i.e. the sampler integral.
  !
  ! is_abs marks a physical-type file, as in finalize_source / comp_shape.
  !=========================================================================
  real(kind=wp) function source_band_luminosity(sampler, is_abs, scale) result(band_L)
    implicit none
    type(energy_sampler_type), intent(in) :: sampler
    logical,                   intent(in) :: is_abs
    real(kind=wp),             intent(in) :: scale
    real(kind=wp) :: f_ion
    if (is_abs .and. scale <= 0.0_wp) then
       band_L = sampler%total_integral
       return
    end if
    f_ion = ionizing_fraction(sampler)
    if (f_ion <= 0.0_wp) then
       call abort_run( &
          'cannot rescale a source with no ionizing-band luminosity '// &
          'to an ionizing luminosity (the spectrum is FUV-only).')
    end if
    band_L = scale / f_ion
  end function source_band_luminosity

  !=========================================================================
  ! Mandatory CDF knots for a Planck component sampler: the H I / He I / He II
  ! photoionization thresholds, the active metal thresholds, and (with
  ! par%add_fuv) the FUV/ionizing boundary par%eion_min.  Pinning the adaptive
  ! refinement to these energies keeps every photoionization edge resolved in
  ! the inverted CDF, independently of the diagnostic bin grid.
  !=========================================================================
  subroutine photoionization_threshold_knots(knots, nmet, metal_eth)
    implicit none
    real(kind=wp), allocatable, intent(out) :: knots(:)
    integer,                    intent(in)  :: nmet
    real(kind=wp), optional,    intent(in)  :: metal_eth(:)
    integer :: nk
    nk = 3 + nmet
    if (par%add_fuv) nk = nk + 1
    allocate(knots(nk))
    knots(1:3) = [eth_HI, eth_HeI, eth_HeII]
    if (nmet > 0 .and. present(metal_eth)) knots(4:3+nmet) = metal_eth(1:nmet)
    if (par%add_fuv) knots(nk) = par%eion_min
  end subroutine photoionization_threshold_knots

  !=========================================================================
  ! Point source is under par%luminosity_reference = 'full_spectrum': its
  ! luminosity scale (par%src_lum(is) when use_src_tstar, i.e. with several
  ! components; par%luminosity for a lone source) is the integral of the WHOLE
  ! spectrum, and the band sampler on [elo, par%eion_max] carries the share of
  ! it that falls inside the band.  The spectrum is resolved with point_shape's
  ! precedence: par%src_spectrum_file column is > par%src_tstar(is) Planck
  ! (only when use_src_tstar) > par%ion_spectrum file > par%tstar Planck.
  !
  ! A table is interpolated linearly in L_E after the unit conversion, and both
  ! the full integral (first to last row) and the band integral use that one
  ! model; a Planck spectrum takes its analytic integral over 0 < E < infinity,
  ! 6 zeta(4) (kT)^4, beside the adaptive band sampler.  A physical-type file
  ! with no positive scale keeps its own absolute integral (derived).
  !
  ! Outputs:
  !   sampler       band sampler on [elo, par%eion_max]
  !   band_L        luminosity carried by that band [erg/s]
  !   values(1:2)   energy range of the spectrum [eV]: the first and last
  !                 table rows, or 0 and -1 (= infinity) for a Planck spectrum
  !   values(3)     Lfull, the full-spectrum luminosity [erg/s] (the scale, or
  !                 the file integral when derived)
  !   values(4)     Lion, the part in [par%eion_min, par%eion_max)
  !   values(5)     LFUV, the part in [elo, par%eion_min) (0 without add_fuv)
  !   values(6)     Loutside = max(0, Lfull - band_L), the part not transported
  !   values(7)     Ltransport = band_L
  !   rescaled_from the file's own full integral when a physical-type file is
  !                 rescaled to a positive scale, else 0 (optional)
  ! values is the column source_luminosity(:,is), written to the rates file
  ! as the SourceLuminosity dataset.
  !=========================================================================
  subroutine full_spectrum_point_source(sampler, is, use_src_tstar, elo, band_L, values, &
                                        rescaled_from)
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    type(energy_sampler_type), intent(out) :: sampler
    integer, intent(in) :: is
    logical, intent(in) :: use_src_tstar
    real(kind=wp), intent(in) :: elo
    real(kind=wp), intent(out) :: band_L, values(7)
    real(kind=wp), intent(out), optional :: rescaled_from
    type(energy_sampler_type) :: full
    real(kind=wp), allocatable :: etab(:), ftab(:), knots(:)
    character(len=PATH_LEN) :: filename
    real(kind=wp) :: temperature, scale, integral, fion
    integer :: column, columns, ntab
    logical :: absolute_file

    ! Match point_shape's precedence, including the single-source convention.
    filename = par%ion_spectrum
    temperature = par%tstar
    column = 1; columns = 1
    scale = par%luminosity
    if (use_src_tstar) then
       scale = par%src_lum(is)
       if (par%src_tstar(is) > 0.0_wp) then
          filename = ''
          temperature = par%src_tstar(is)
       end if
    end if
    if (len_trim(par%src_spectrum_file) > 0) then
       filename = par%src_spectrum_file
       column = is; columns = par%nsource
    end if
    absolute_file = len_trim(filename) > 0 .and. spec_is_physical()
    values = 0.0_wp
    if (present(rescaled_from)) rescaled_from = 0.0_wp
    if (len_trim(filename) > 0) then
       if (absolute_file) then
          call read_phys_table(filename, column, columns, etab, ftab, ntab)
       else
          call read_shape_table(filename, column, columns, etab, ftab, ntab)
       end if
       if (.not. all(ieee_is_finite(etab)) .or. .not. all(ieee_is_finite(ftab))) &
            call abort_run('full_spectrum: nonfinite spectrum table')
       if (size(etab) < 2) call abort_run('full_spectrum: spectrum needs at least two rows')
       if (etab(1) <= 0.0_wp) call abort_run('full_spectrum: photon energies must be positive')
       ! The canonical interpolation is linear in L_E after unit conversion.
       ! Both the full integral and every transported interval use this model.
       call build_tabulated_sampler(full, etab, ftab)
       integral = full%total_integral
       values(1:2) = [etab(1), etab(ntab)]
       call build_tabulated_band_sampler(sampler, etab, ftab, elo, par%eion_max)
    else
       call photoionization_threshold_knots(knots, size(source_metal_thresholds), source_metal_thresholds)
       call build_planck_sampler(sampler, temperature, elo, par%eion_max, &
                                 par%source_cdf_tol, knots)
       integral = planck_full_integral(temperature)
       values(1:2) = [0.0_wp, -1.0_wp]
    end if
    if (.not. ieee_is_finite(integral) .or. integral <= 0.0_wp) &
         call abort_run('full_spectrum: invalid full spectrum integral')
    if (absolute_file .and. scale <= 0.0_wp) then
       values(3) = integral
       band_L = sampler%total_integral
    else
       if (.not. ieee_is_finite(scale) .or. scale <= 0.0_wp) &
            call abort_run('full_spectrum: source luminosity must be positive')
       values(3) = scale
       band_L = scale * (sampler%total_integral / integral)
       if (absolute_file .and. present(rescaled_from)) rescaled_from = integral
    end if
    if (.not. ieee_is_finite(band_L) .or. band_L <= 0.0_wp) &
         call abort_run('full_spectrum: invalid transported luminosity')
    fion = ionizing_fraction(sampler)
    values(4) = band_L * fion
    values(5) = band_L * (1.0_wp-fion)
    ! Only adaptive Planck quadrature roundoff can put the band above the
    ! analytic full integral; tolerate its requested integration accuracy.
    if (band_L > values(3)*(1.0_wp+10.0_wp*par%source_cdf_tol)) &
         call abort_run('full_spectrum: transported luminosity exceeds full luminosity')
    values(6) = max(0.0_wp, values(3)-band_L)
    values(7) = band_L
  end subroutine full_spectrum_point_source

  !=========================================================================
  ! Diagnostic band bins of point source is under 'full_spectrum', the
  ! counterpart of point_shape + finalize_source in the default mode.
  ! arr(i) is the luminosity [erg/s] that the band sampler of
  ! full_spectrum_point_source puts between edges(i) and edges(i+1), the exact
  ! difference of its CDF (no sub-grid quadrature), so sum(arr) = band_L;
  ! lion is the source's ionizing-band luminosity, values(4).  These bins fill
  ! ion_lum and the logged spectrum; the sampler built here is discarded and
  ! build_point_source_sampler builds the transported one again.  The note on
  ! a rescaled physical-type file is printed here, once for each source, as
  ! finalize_source prints it in the default mode.
  !=========================================================================
  subroutine full_spectrum_point_bins(arr, edges, is, use_src_tstar, lion)
    implicit none
    real(kind=wp), intent(out) :: arr(:), lion
    real(kind=wp), intent(in) :: edges(:)
    integer, intent(in) :: is
    logical, intent(in) :: use_src_tstar
    type(energy_sampler_type) :: sampler
    real(kind=wp) :: band_L, values(7), rescaled_from
    integer :: i
    call full_spectrum_point_source(sampler, is, use_src_tstar, edges(1), band_L, values, &
                                    rescaled_from)
    if (rescaled_from > 0.0_wp .and. mpar%p_rank == 0) &
       write(*,'(a,es12.4,a,es12.4)') &
          ' ION: NOTE: physical source rescaled from file integral', rescaled_from, &
          ' to', values(3)
    do i = 1, size(arr)
       arr(i) = band_L * (energy_cdf_value(sampler,edges(i+1))-energy_cdf_value(sampler,edges(i)))
    end do
    lion = values(4)
  end subroutine full_spectrum_point_bins

  !=========================================================================
  ! Continuous-energy sampler for internal point source is (and for the slab,
  ! which resolves its spectrum the same way; setup refuses
  ! par%src_spectrum_file for the slab, which has no column in it).  The spectrum chain mirrors
  ! point_shape / comp_shape exactly: par%src_spectrum_file column is >
  ! par%src_tstar(is) Planck (multi-component path only; a lone source keeps
  ! the legacy scalars) > par%ion_spectrum file > par%tstar Planck.  The band
  ! runs from elo (par%efuv_min with add_fuv, else par%eion_min) to
  ! par%eion_max.
  !
  ! band_L is this source's band luminosity [erg/s], set inside the SAME branch
  ! that resolved the spectrum so the normalization can never be attributed to
  ! a spectrum the sampler did not use.  The scale it is normalized to is
  ! par%luminosity for the lone source (legacy scalars rule) and
  ! par%src_lum(is) with several components.  In the default mode it is the
  ! ionizing-segment luminosity, as finalize_source takes it on the binned
  ! side; under par%luminosity_reference = 'full_spectrum' it is the
  ! full-spectrum luminosity, and full_spectrum_point_source resolves the
  ! spectrum, builds the sampler and fills source_luminosity(:,is).
  !=========================================================================
  subroutine build_point_source_sampler(sampler, is, elo, nmet, metal_eth, band_L)
    implicit none
    type(energy_sampler_type), intent(out) :: sampler
    integer,                   intent(in)  :: is
    real(kind=wp),             intent(in)  :: elo
    integer,                   intent(in)  :: nmet
    real(kind=wp), optional,   intent(in)  :: metal_eth(:)
    real(kind=wp),             intent(out) :: band_L
    real(kind=wp), allocatable :: etab(:), ftab(:), knots(:)
    real(kind=wp) :: tst, scale
    integer :: ntab

    if (multi_src) then
       scale = par%src_lum(is)
    else
       scale = par%luminosity
    end if

    if (trim(par%luminosity_reference) == 'full_spectrum') then
       call full_spectrum_point_source(sampler, is, multi_src, elo, band_L, source_luminosity(:,is))
       if (mpar%p_rank == 0) then
          write(*,'(a,i0,a,2es16.8)') ' ION: full_spectrum source ', is, &
               ' range [eV] (Emax=-1: infinity): ', source_luminosity(1:2,is)
          write(*,'(a,5es16.8)') ' ION: Lfull, Lion, LFUV, Loutside, Ltransport [erg/s]: ', &
               source_luminosity(3:7,is)
       end if
       return
    end if

    if (len_trim(par%src_spectrum_file) > 0) then
       if (spec_is_physical()) then
          call read_phys_table(par%src_spectrum_file, is, par%nsource, etab, ftab, ntab)
       else
          call read_shape_table(par%src_spectrum_file, is, par%nsource, etab, ftab, ntab)
       end if
       call build_tabulated_band_sampler(sampler, etab, ftab, elo, par%eion_max)
       deallocate(etab, ftab)
       band_L = source_band_luminosity(sampler, spec_is_physical(), scale)
       return
    end if

    tst = -1.0_wp
    if (multi_src) tst = par%src_tstar(is)
    if (tst > 0.0_wp) then
       call photoionization_threshold_knots(knots, nmet, metal_eth)
       call build_planck_sampler(sampler, tst, elo, par%eion_max, &
                                 par%source_cdf_tol, knots)
       deallocate(knots)
       band_L = source_band_luminosity(sampler, .false., scale)
       return
    end if

    if (len_trim(par%ion_spectrum) > 0) then
       if (spec_is_physical()) then
          call read_phys_table(par%ion_spectrum, 1, 1, etab, ftab, ntab)
       else
          call read_shape_table(par%ion_spectrum, 1, 1, etab, ftab, ntab)
       end if
       call build_tabulated_band_sampler(sampler, etab, ftab, elo, par%eion_max)
       deallocate(etab, ftab)
       band_L = source_band_luminosity(sampler, spec_is_physical(), scale)
       return
    end if

    call photoionization_threshold_knots(knots, nmet, metal_eth)
    call build_planck_sampler(sampler, par%tstar, elo, par%eion_max, &
                              par%source_cdf_tol, knots)
    deallocate(knots)
    band_L = source_band_luminosity(sampler, .false., scale)
  end subroutine build_point_source_sampler

  !=========================================================================
  ! Continuous-energy sampler for the external isotropic field.  The spectrum
  ! chain mirrors build_ext_bins / comp_shape exactly: an analytic ISRF preset
  ! > an absolute or shape par%ext_spectrum file > par%ext_tstar Planck >
  ! par%ion_spectrum file > par%tstar Planck.
  !
  ! A preset is tabulated on a dense uniform grid and inverted like any other
  ! tabulated spectrum.  The grid spans the band from elo up to PRESET_EMAX
  ! (the presets carry no flux above the Lyman limit), so the sampler support
  ! is the same energy range the binned preset luminosities cover; where the
  ! preset itself vanishes the density is zero and the CDF is flat, which
  ! leaves those energies unsampled.
  !
  ! band_L is the power the field carries into the illuminated surface
  ! A_surface [erg/s].  The field is ABSOLUTE (its J_E is physical) for a preset
  ! or a physical-type ext_spectrum file, exactly the two kinds build_ext_bins
  ! treats as absolute; anything else is a legacy shape carrying
  ! par%ext_intensity on its ionizing segment.
  !=========================================================================
  subroutine build_external_field_sampler(sampler, elo, nmet, metal_eth, band_L)
    use octree_mod, only : amr_grid
    implicit none
    type(energy_sampler_type), intent(out) :: sampler
    real(kind=wp),             intent(in)  :: elo
    integer,                   intent(in)  :: nmet
    real(kind=wp), optional,   intent(in)  :: metal_eth(:)
    real(kind=wp),             intent(out) :: band_L
    real(kind=wp), allocatable :: etab(:), ftab(:), knots(:)
    real(kind=wp) :: ehi_p, asurf, xr, yr, zr, f_ion
    logical :: is_abs
    integer :: ntab, presid, k

    presid = ion_ext_preset_id(par%ext_spectrum)
    is_abs = (presid > 0) .or. &
             (spec_is_physical() .and. len_trim(par%ext_spectrum) > 0)

    if (presid > 0) then
       ehi_p = min(par%eion_max, PRESET_EMAX)
       if (ehi_p <= elo) then
          block
            character(len=1024) :: reason
            write(reason,'(3a,f8.3,a)') &
                'the ISRF preset ', trim(par%ext_spectrum), &
                ' carries no flux above', PRESET_EMAX, &
                ' eV, so it does not overlap the band; lower par%efuv_min '// &
                '(with par%add_fuv) or drop the preset.'
            call abort_run(trim(reason))
          end block
       end if
       allocate(etab(NPRESET), ftab(NPRESET))
       do k = 1, NPRESET
          etab(k) = elo + (ehi_p - elo)*real(k-1,wp)/real(NPRESET-1,wp)
          ftab(k) = preset_je(etab(k), presid) * par%ext_scale
       end do
       call build_tabulated_sampler(sampler, etab, ftab)
       deallocate(etab, ftab)

    else if (len_trim(par%ext_spectrum) > 0) then
       if (spec_is_physical()) then
          call read_phys_table(par%ext_spectrum, 1, 1, etab, ftab, ntab)
       else
          call read_shape_table(par%ext_spectrum, 1, 1, etab, ftab, ntab)
       end if
       call build_tabulated_band_sampler(sampler, etab, ftab, elo, par%eion_max)
       deallocate(etab, ftab)

    else if (par%ext_tstar > 0.0_wp) then
       call photoionization_threshold_knots(knots, nmet, metal_eth)
       call build_planck_sampler(sampler, par%ext_tstar, elo, par%eion_max, &
                                 par%source_cdf_tol, knots)
       deallocate(knots)

    else if (len_trim(par%ion_spectrum) > 0) then
       if (spec_is_physical()) then
          call read_phys_table(par%ion_spectrum, 1, 1, etab, ftab, ntab)
       else
          call read_shape_table(par%ion_spectrum, 1, 1, etab, ftab, ntab)
       end if
       call build_tabulated_band_sampler(sampler, etab, ftab, elo, par%eion_max)
       deallocate(etab, ftab)

    else
       call photoionization_threshold_knots(knots, nmet, metal_eth)
       call build_planck_sampler(sampler, par%tstar, elo, par%eion_max, &
                                 par%source_cdf_tol, knots)
       deallocate(knots)
    end if

    !--- illuminated surface area [cm^2] (same geometry as build_ext_bins).
    if (trim(par%ext_geometry) == 'sph') then
       asurf = fourpi * (par%rmax * par%distance2cm)**2
    else
       xr = amr_grid%xrange * par%distance2cm
       yr = amr_grid%yrange * par%distance2cm
       zr = amr_grid%zrange * par%distance2cm
       asurf = 2.0_wp*(xr*yr + yr*zr + zr*xr)
    end if

    if (is_abs) then
       !--- absolute J_E: the interior mean intensity of an isotropic field
       !--- entering A is J itself, so L_band = pi A int J_E dE.  With
       !--- par%ext_intensity set the field is rescaled to that band-integrated
       !--- J, which makes L_band = pi A J exactly - no quadrature enters.
       if (par%ext_intensity > 0.0_wp) then
          band_L = pi * asurf * par%ext_intensity
       else
          band_L = pi * asurf * sampler%total_integral
       end if
    else
       !--- legacy shape: par%ext_intensity is the IONIZING-segment J, so the
       !--- entering ionizing power is pi J A and the FUV part rides on the
       !--- spectrum shape through f_ion.
       f_ion = ionizing_fraction(sampler)
       if (f_ion <= 0.0_wp) then
          call abort_run( &
             'the external spectrum has no luminosity inside the ionizing band.')
       end if
       band_L = pi * par%ext_intensity * asurf / f_ion
    end if
  end subroutine build_external_field_sampler

  !=========================================================================
  ! Bin index for a photon energy eph [eV]: the bin whose edges bracket eph
  ! (ion_eedge(i) <= eph < ion_eedge(i+1)), so an energy exactly on a threshold
  ! edge falls in the bin ABOVE that edge.  Binary search of ion_eedge, then
  ! clamped to the ionizing bins [nfuv_band+1, nnu_band].  Used for the diffuse
  ! recombination photons (all ionizing) on BOTH the aligned and the log grid.
  !=========================================================================
  integer function ion_bin_of(eph, include_fuv)
    implicit none
    real(kind=wp), intent(in) :: eph
    logical, intent(in), optional :: include_fuv
    integer :: lo, hi, mid
    logical :: fuv
    fuv = .false.
    if (present(include_fuv)) fuv = include_fuv
    lo = 1;  hi = nnu_band
    do while (lo < hi)
       mid = (lo + hi + 1)/2
       if (ion_eedge(mid) <= eph) then
          lo = mid
       else
          hi = mid - 1
       end if
    end do
    if (fuv) then
       ion_bin_of = min(max(lo, 1), nnu_band)
    else
       ion_bin_of = min(max(lo, nfuv_band+1), nnu_band)
    end if
  end function ion_bin_of

  !=========================================================================
  ! Number of quasi-random launch dimensions consumed by the current source
  ! configuration: 3 for a single internal point source (the stage-1 layout
  ! u = (frequency, mu, phi)); 7 for the fixed superset layout used by every
  ! other configuration (single external, multiple points, mixed).
  !=========================================================================
  integer function ion_qmc_ndim()
    implicit none
    if ((.not. multi_src) .and. trim(par%source_geometry) == 'point') then
       ion_qmc_ndim = 3
    else if ((.not. multi_src) .and. trim(par%source_geometry) == 'slab') then
       ion_qmc_ndim = 6      ! u1 freq, u2 face, u3/u4 xy, u5 mu, u6 phi
    else
       ion_qmc_ndim = 7
    end if
  end function ion_qmc_ndim

  !=========================================================================
  ! Multi-component band setup.  Builds one bin-luminosity array lum_c per
  ! component (each from its own spectrum), accumulates ion_lum = sum_c lum_c,
  ! and forms the component-selection CDF (src_cdf, over band totals).  Internal
  ! point sources are normalized to src_lum(i) (physical file with src_lum unset
  ! = derived from the file); the external field is built by build_ext_bins
  ! (absolute preset/physical file or legacy shape).
  !=========================================================================
  subroutine setup_multi_components(eedge, nnu, nfuv, nsub)
    implicit none
    real(kind=wp), intent(in) :: eedge(:)
    integer,       intent(in) :: nnu, nfuv, nsub
    real(kind=wp), allocatable :: lum_c(:), comp_L(:), src_used(:)
    logical,       allocatable :: src_derived(:)
    real(kind=wp) :: Lenter, Jband, uFUV
    logical :: ext_on, is_abs
    integer :: is, ic, presid

    ext_on = external_on()
    if (allocated(comp_kind))   deallocate(comp_kind)
    if (allocated(src_cdf))     deallocate(src_cdf)
    allocate(comp_kind(ncomp), comp_L(ncomp), src_cdf(ncomp), lum_c(nnu))
    allocate(src_used(max(par%nsource,1)), src_derived(max(par%nsource,1)))
    src_used = 0.0_wp;  src_derived = .false.
    ion_lum(:) = 0.0_wp
    Lenter = 0.0_wp;  Jband = 0.0_wp;  uFUV = 0.0_wp;  presid = 0

    ic = 0
    !--- internal point sources: each with its own resolved spectrum.
    do is = 1, par%nsource
       ic = ic + 1
       comp_kind(ic) = is
       if (trim(par%luminosity_reference) == 'full_spectrum') then
          call full_spectrum_point_bins(lum_c, eedge, is, .true., src_used(is))
          is_abs = spec_is_physical()
       else
          call point_shape(lum_c, eedge, nnu, nsub, is, .true., is_abs)
          call finalize_source(lum_c, nnu, nfuv, is_abs, par%src_lum(is), src_used(is))
       end if
       src_derived(is) = is_abs .and. (par%src_lum(is) <= 0.0_wp)
       comp_L(ic) = sum(lum_c)                     ! band total (incl. FUV)
       ion_lum = ion_lum + lum_c
    end do

    !--- external isotropic field (absolute preset/physical file or legacy).
    if (ext_on) then
       ic = ic + 1
       comp_kind(ic) = 0
       call build_ext_bins(lum_c, eedge, nnu, nfuv, nsub, Lenter, Jband, uFUV, presid)
       comp_L(ic) = sum(lum_c)
       ion_lum = ion_lum + lum_c
    end if

    ion_Ltot = sum(ion_lum)
    !--- component-selection CDF over the band totals.
    src_cdf(1) = comp_L(1)
    do ic = 2, ncomp
       src_cdf(ic) = src_cdf(ic-1) + comp_L(ic)
    end do
    src_cdf = src_cdf / src_cdf(ncomp)

    if (mpar%p_rank == 0) then
       call band_log(nnu, nfuv)
       write(*,'(a,i0,a)') ' ION: ', ncomp, ' source components:'
       do is = 1, par%nsource
          if (src_derived(is)) then
             write(*,'(a,i0,a,3(1x,f9.4),a,es12.4)') &
                '   point ', is, ': (x,y,z) =', par%src_x(is), par%src_y(is), &
                par%src_z(is), '  L_ion (derived) =', src_used(is)
          else
             write(*,'(a,i0,a,3(1x,f9.4),a,es12.4)') &
                '   point ', is, ': (x,y,z) =', par%src_x(is), par%src_y(is), &
                par%src_z(is), '  L_ion =', src_used(is)
          end if
       end do
       if (ext_on) then
          if (presid > 0) then
             write(*,'(4a,es12.4)') '   external (', trim(par%ext_geometry), &
                '): ISRF preset ', trim(par%ext_spectrum), '  L_enter =', Lenter
             write(*,'(a,es12.4,a,f9.3)') '     u_FUV [erg/cm^3] =', uFUV, &
                ',  G0 (Habing) =', uFUV/HABING_U_FUV
          else
             write(*,'(3a,es12.4,a,es12.4)') '   external (', trim(par%ext_geometry), &
                '): J =', Jband, '  L_enter =', Lenter
          end if
       end if
       write(*,'(a,es12.4)') ' ION: band total (all components) [erg/s] = ', ion_Ltot
    end if
    deallocate(lum_c, comp_L, src_used, src_derived)
  end subroutine setup_multi_components

  !=========================================================================
  ! rank-0 band-grid log line (shared by both setup paths).
  !=========================================================================
  subroutine band_log(nnu, nfuv)
    implicit none
    integer, intent(in) :: nnu, nfuv
    if (nfuv > 0) then
       write(*,'(a,i4,a,i4,a,f8.3,a,f8.3,a,f8.3,a)') ' ION: band: ', &
          nnu-nfuv, ' ionizing +', nfuv, ' FUV bins, ', par%efuv_min, &
          ' /', par%eion_min, ' -', par%eion_max, ' eV'
    else
       write(*,'(a,i4,a,f8.3,a,f8.3,a)') ' ION: band: ', nnu, ' bins, ', &
          par%eion_min, ' - ', par%eion_max, ' eV'
    end if
  end subroutine band_log

  !=========================================================================
  ! Resolve a component spectrum (file > component tstar > global file >
  ! global tstar) and fill its band bin array on the NSUB sub-grid.  is_abs
  ! is .true. when the source is a PHYSICAL-type file (arr then holds absolute
  ! bin integrals in the file's density units); .false. for a 'shape_ev' file or
  ! a Planck function (arr is an arbitrary-unit shape, renormalized later).
  !=========================================================================
  subroutine comp_shape(arr, eedge, nnu, nsub, specfile, tstar, is_abs)
    implicit none
    real(kind=wp),    intent(out) :: arr(:)
    real(kind=wp),    intent(in)  :: eedge(:)
    integer,          intent(in)  :: nnu, nsub
    character(len=*), intent(in)  :: specfile
    real(kind=wp),    intent(in)  :: tstar
    logical,          intent(out) :: is_abs
    character(len=256) :: eff_file
    real(kind=wp), allocatable :: etab(:), ftab(:)
    real(kind=wp) :: eff_T, e1, e2, es, fsum
    integer :: i, k, ntab
    is_abs = .false.
    if (len_trim(specfile) > 0) then
       eff_file = specfile;         eff_T = -1.0_wp
    else if (tstar > 0.0_wp) then
       eff_file = '';               eff_T = tstar
    else if (len_trim(par%ion_spectrum) > 0) then
       eff_file = par%ion_spectrum; eff_T = -1.0_wp
    else
       eff_file = '';               eff_T = par%tstar
    end if
    if (len_trim(eff_file) > 0) then
       if (spec_is_physical()) then
          !--- physical-type file: convert to (E [eV] ascending, X_E per eV)
          !--- and bin -> arr = absolute bin integrals (density units).
          call read_phys_table(eff_file, 1, 1, etab, ftab, ntab)
          call bin_interp(etab, ftab, ntab, eedge, nnu, nsub, arr)
          deallocate(etab, ftab)
          is_abs = .true.
       else
          call bin_lum_from_file(eff_file, eedge, nnu, nsub, arr)
       end if
    else
       if (eff_T <= 0.0_wp) then     ! no file and no positive temperature anywhere
          call abort_run( &
             'the ionizing band needs a spectrum: set par%tstar > 0, '// &
             'par%ion_spectrum, or a component spectrum (src_spectrum_file / '// &
             'src_tstar / ext_spectrum / ext_tstar).')
       end if
       do i = 1, nnu
          e1 = eedge(i);  e2 = eedge(i+1)
          fsum = 0.0_wp
          do k = 1, nsub
             es = e1 + (e2 - e1)*(real(k,wp) - 0.5_wp)/real(nsub,wp)
             fsum = fsum + planck_nu(es, eff_T)
          end do
          arr(i) = fsum * (e2 - e1)/real(nsub,wp)
       end do
    end if
  end subroutine comp_shape

  !=========================================================================
  ! Resolve an internal point source spectrum and fill its band bin array.
  ! Priority: par%src_spectrum_file column is (if set) > src_tstar(is) Planck
  ! (only when use_src_tstar) > global par%ion_spectrum file > global par%tstar
  ! Planck.  The single-component fast path passes use_src_tstar = .false. (a
  ! lone source uses par%tstar, not src_tstar - legacy scalars rule); the multi-
  ! component path passes .true.  is_abs marks a physical-type (absolute) file.
  !=========================================================================
  subroutine point_shape(arr, eedge, nnu, nsub, is, use_src_tstar, is_abs)
    implicit none
    real(kind=wp), intent(out) :: arr(:)
    real(kind=wp), intent(in)  :: eedge(:)
    integer,       intent(in)  :: nnu, nsub, is
    logical,       intent(in)  :: use_src_tstar
    logical,       intent(out) :: is_abs
    real(kind=wp), allocatable :: etab(:), ftab(:)
    real(kind=wp) :: tst
    integer :: ntab
    is_abs = .false.
    if (len_trim(par%src_spectrum_file) > 0) then
       if (spec_is_physical()) then
          call read_phys_table(par%src_spectrum_file, is, par%nsource, etab, ftab, ntab)
          call bin_interp(etab, ftab, ntab, eedge, nnu, nsub, arr)
          deallocate(etab, ftab)
          is_abs = .true.
       else
          call bin_lum_from_multicol(par%src_spectrum_file, is, par%nsource, &
                                     eedge, nnu, nsub, arr)
       end if
    else
       if (use_src_tstar) then
          tst = par%src_tstar(is)
       else
          tst = -1.0_wp                 ! global fallback only (fast path)
       end if
       call comp_shape(arr, eedge, nnu, nsub, '', tst, is_abs)
    end if
  end subroutine point_shape

  !=========================================================================
  ! .true. when par%spectrum_type is a physical (absolute) type.
  !=========================================================================
  logical function spec_is_physical()
    select case (trim(par%spectrum_type))
    case ('per_ev', 'per_hz', 'per_ang', 'per_um')
       spec_is_physical = .true.
    case default
       spec_is_physical = .false.
    end select
  end function spec_is_physical

  !=========================================================================
  ! The external field is ON when par%ext_intensity>0, an ISRF preset is named
  ! in par%ext_spectrum, or par%ext_spectrum is a physical-type file (absolute
  ! J), so a preset / absolute field needs no ext_intensity.
  !=========================================================================
  logical function external_on()
    external_on = (par%ext_intensity > 0.0_wp) .or. &
                  (ion_ext_preset_id(par%ext_spectrum) > 0) .or. &
                  (spec_is_physical() .and. len_trim(par%ext_spectrum) > 0)
  end function external_on

  !=========================================================================
  ! ISRF preset id for a par%ext_spectrum value (case-insensitive on the
  ! trimmed string): 1 = draine, 2 = habing, 3 = mathis; 0 = a file path.
  ! (Public so setup can validate the composable-external conditions.)
  !=========================================================================
  integer function ion_ext_preset_id(name)
    implicit none
    character(len=*), intent(in) :: name
    character(len=32) :: s
    integer :: i, c
    s = adjustl(name)
    do i = 1, len_trim(s)
       c = iachar(s(i:i))
       if (c >= iachar('A') .and. c <= iachar('Z')) s(i:i) = achar(c + 32)
    end do
    select case (trim(s))
    case ('draine');  ion_ext_preset_id = 1
    case ('habing');  ion_ext_preset_id = 2
    case ('mathis');  ion_ext_preset_id = 3
    case default;     ion_ext_preset_id = 0
    end select
  end function ion_ext_preset_id

  !=========================================================================
  ! Normalize a source bin array to its scale.  For a 'shape_ev'/Planck source
  ! (is_abs=.false.) the ionizing segment is rescaled to the scale (legacy).
  ! For a physical-type source (is_abs=.true.) the bins are absolute: an unset
  ! scale (<=0) is DERIVED (bins kept, Lused = ionizing-segment integral), a
  ! set scale rescales the ionizing segment to it.  Lused = the resulting
  ! ionizing-band luminosity.
  !=========================================================================
  subroutine finalize_source(arr, nnu, nfuv, is_abs, scale, Lused)
    implicit none
    real(kind=wp), intent(inout) :: arr(:)
    integer,       intent(in)    :: nnu, nfuv
    logical,       intent(in)    :: is_abs
    real(kind=wp), intent(in)    :: scale
    real(kind=wp), intent(out)   :: Lused
    real(kind=wp) :: lion, ltot
    lion = sum(arr(nfuv+1:nnu))
    if (is_abs) then
       if (scale > 0.0_wp) then          ! rescale the ionizing segment to scale
          if (lion <= 0.0_wp) then
             call abort_run( &
                'cannot rescale a source with no ionizing-band luminosity '// &
                'to an ionizing luminosity (the spectrum is FUV-only).')
          end if
          if (mpar%p_rank == 0) write(*,'(a,es12.4,a,es12.4)') &
             ' ION: NOTE: physical source rescaled from file integral', lion, &
             ' to', scale
          arr = arr / lion * scale
          Lused = scale
       else                              ! derive: keep the absolute file bins
          if (lion > 0.0_wp) then
             Lused = lion
          else
             ltot = sum(arr)             ! FUV-only source: keep the FUV bins
             if (ltot <= 0.0_wp) then
                call abort_run( &
                   'the source spectrum has no luminosity inside the band.')
             end if
             Lused = 0.0_wp
          end if
       end if
    else                                 ! legacy shape: renormalize to scale
       if (lion <= 0.0_wp) then
          call abort_run( &
             'the source spectrum has no luminosity inside the ionizing band.')
       end if
       arr = arr / lion * scale
       Lused = scale
    end if
  end subroutine finalize_source

  !=========================================================================
  ! Build the external field's bin LUMINOSITIES [erg/s] into arr.  Three
  ! spectrum kinds: an ISRF preset (analytic J_E), a physical-type file
  ! (absolute J_E), or a legacy 'shape_ev'/Planck spectrum.  For the absolute
  ! kinds each bin gets L_b = pi*A_surface*J_b (the interior mean intensity of
  ! an isotropic field entering an area A is J_b); if par%ext_intensity is also
  ! set the field is rescaled so the band-integrated interior J equals it, with
  ! a rank-0 note giving both J [erg/s/cm^2/sr] (ion_setup calls this once).  For
  ! the legacy kind the ionizing shape is renormalized and scaled by
  ! pi*ext_intensity*A (the original behavior).  Returns Lenter (ionizing-
  ! segment power), Jband (band-integrated interior J), uFUV (FUV energy
  ! density (4pi/c) int_FUV J dE), and presid (>0 = preset).
  !=========================================================================
  subroutine build_ext_bins(arr, eedge, nnu, nfuv, nsub, Lenter, Jband, uFUV, presid)
    use octree_mod, only : amr_grid
    implicit none
    real(kind=wp), intent(out) :: arr(:)
    real(kind=wp), intent(in)  :: eedge(:)
    integer,       intent(in)  :: nnu, nfuv, nsub
    real(kind=wp), intent(out) :: Lenter, Jband, uFUV
    integer,       intent(out) :: presid
    real(kind=wp), allocatable :: etab(:), ftab(:)
    real(kind=wp) :: asurf, xr, yr, zr, Jtot, dummyT
    logical :: is_abs, dum
    integer :: ntab

    !--- illuminated surface area [cm^2].
    if (trim(par%ext_geometry) == 'sph') then
       asurf = fourpi * (par%rmax * par%distance2cm)**2
       if (mpar%p_rank == 0 .and. par%rmax > 0.5_wp* &
           min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)) &
          write(*,'(a)') ' ION: WARNING: ext_geometry=sph rmax exceeds the box '// &
          'half-extent; part of the sphere falls outside the box (those '// &
          'entering packets are dropped).'
    else
       xr = amr_grid%xrange * par%distance2cm
       yr = amr_grid%yrange * par%distance2cm
       zr = amr_grid%zrange * par%distance2cm
       asurf = 2.0_wp*(xr*yr + yr*zr + zr*xr)
    end if

    presid = ion_ext_preset_id(par%ext_spectrum)
    if (presid > 0) then
       call bin_preset(presid, par%ext_scale, eedge, nnu, nsub, arr)   ! J bins
       is_abs = .true.
    else if (spec_is_physical() .and. len_trim(par%ext_spectrum) > 0) then
       call read_phys_table(par%ext_spectrum, 1, 1, etab, ftab, ntab)
       call bin_interp(etab, ftab, ntab, eedge, nnu, nsub, arr)        ! J bins
       deallocate(etab, ftab)
       is_abs = .true.
    else
       dummyT = par%ext_tstar
       call comp_shape(arr, eedge, nnu, nsub, par%ext_spectrum, dummyT, dum)
       is_abs = .false.
    end if

    if (is_abs) then
       Jtot = sum(arr)                            ! band-integrated interior J
       if (Jtot <= 0.0_wp) then
          call abort_run( &
             'the external spectrum has no luminosity inside the band.')
       end if
       if (par%ext_intensity > 0.0_wp) then        ! rescale to the target band J
          !--- the same note finalize_source prints for a rescaled physical
          !--- internal source: the field's own band J and the target.
          if (mpar%p_rank == 0) then
             if (presid > 0) then
                write(*,'(3a,es12.4,a,es12.4)') ' ION: NOTE: ISRF preset ', &
                   trim(par%ext_spectrum), ' rescaled from band J', Jtot, ' to', &
                   par%ext_intensity
             else
                write(*,'(a,es12.4,a,es12.4)') &
                   ' ION: NOTE: physical external field rescaled from file band J', &
                   Jtot, ' to', par%ext_intensity
             end if
          end if
          arr = arr * (par%ext_intensity / Jtot)
       end if
       arr = pi * asurf * arr                     ! J bins -> bin luminosities
    else
       call finalize_source(arr, nnu, nfuv, .false., 1.0_wp, dummyT)   ! ionizing shape -> 1
       arr = arr * (pi * par%ext_intensity * asurf)
    end if

    !--- diagnostics from the final bin luminosities (interior J_b = L_b/(pi A)).
    Jband  = sum(arr) / (pi * asurf)
    uFUV   = 0.0_wp
    if (nfuv > 0) uFUV = fourpi / clight_cgs * sum(arr(1:nfuv)) / (pi * asurf)
    Lenter = sum(arr(nfuv+1:nnu))
  end subroutine build_ext_bins

  !=========================================================================
  ! Threshold-aligned ionizing bin edges.  Fills eedge(nfuv+1 .. nnu+1)
  ! (the ionizing segment [eion_min, eion_max]) so that every ionization
  ! threshold strictly inside the band falls ON a bin edge.  The ionizing
  ! segment carries nion = nnu - nfuv bins, split among the sub-segments
  ! between consecutive thresholds; each sub-segment is log-uniform.
  !=========================================================================
  subroutine build_aligned_edges(eedge, nfuv, nnu, metal_eth, nmetal)
    implicit none
    real(kind=wp), intent(inout) :: eedge(:)
    integer,       intent(in)    :: nfuv, nnu, nmetal
    real(kind=wp), intent(in)    :: metal_eth(:)
    !--- MAXEDGE holds H/He plus every metal threshold (66 transitions with
    !--- stages I-VII) and the sub-segments between them
    integer, parameter :: MAXEDGE = 256
    real(kind=wp) :: cand(MAXEDGE), thr(MAXEDGE), points(MAXEDGE), w(MAXEDGE)
    real(kind=wp) :: tmp, lo, hi, wsum, frac
    integer :: ncand, nthr, nseg, nion, i, j, ipt, ib, r
    integer :: nb(MAXEDGE), off, best, ntot, itmp, ndrop
    integer :: cpri(MAXEDGE), tpri(MAXEDGE)
    logical :: dup
    real(kind=wp), parameter :: MERGE_TOL = 0.01_wp   ! |ln(T2/T1)| merge

    lo = par%eion_min;  hi = par%eion_max
    nion = nnu - nfuv

    !--- 1) collect candidate thresholds STRICTLY inside (eion_min, eion_max):
    !---    H I / He I / He II plus the active metal photoionization edges
    !---    (gathered by the caller from the species registry).  H/He carry
    !---    priority 1 so that a near-coincident metal edge does not displace
    !---    them in the merge (e.g. C II 24.383 vs He I 24.587 within 1%).
    ncand = 0
    call add_cand(cand, cpri, ncand, eth_HI,   1, lo, hi)
    call add_cand(cand, cpri, ncand, eth_HeI,  1, lo, hi)
    call add_cand(cand, cpri, ncand, eth_HeII, 1, lo, hi)
    do i = 1, nmetal
       if (metal_eth(i) > 0.0_wp) &
          call add_cand(cand, cpri, ncand, metal_eth(i), 0, lo, hi)
    end do

    !--- 2) sort ascending (insertion sort; ncand is small; carry priority)
    do i = 2, ncand
       tmp = cand(i);  itmp = cpri(i);  j = i - 1
       do while (j >= 1)
          if (cand(j) <= tmp) exit
          cand(j+1) = cand(j);  cpri(j+1) = cpri(j);  j = j - 1
       end do
       cand(j+1) = tmp;  cpri(j+1) = itmp
    end do

    !--- 2b) merge near-coincident thresholds.  Within a merged cluster keep
    !---    the higher-priority member (H/He over metal); ties keep the first.
    nthr = 0
    do i = 1, ncand
       dup = .false.
       if (nthr >= 1) then
          if (abs(log(cand(i)/thr(nthr))) < MERGE_TOL) dup = .true.
       end if
       if (dup) then
          if (cpri(i) > tpri(nthr)) then     ! promote H/He onto the edge
             thr(nthr)  = cand(i)
             tpri(nthr) = cpri(i)
          end if
       else
          nthr = nthr + 1
          thr(nthr)  = cand(i)
          tpri(nthr) = cpri(i)
       end if
    end do

    !--- 2c) graceful degradation: if the thresholds outnumber the ionizing
    !---    bins (nseg = nthr+1 > nion), drop the lowest-priority (metal)
    !---    thresholds - keeping H/He always - until they fit, removing the
    !---    most redundant metal first (smallest log-gap to a neighbor; the
    !---    band edges lo/hi are the outer neighbors).  So the aligned band is
    !---    safe at any nnu_ion: it resolves the big He edges plus as many
    !---    metal edges as the bins allow.
    ndrop = 0
    do while (nthr + 1 > nion)
       best = 0;  frac = 1.0e30_wp
       do i = 1, nthr
          if (tpri(i) /= 0) cycle            ! never drop H/He (priority 1)
          if (i == 1) then;  tmp = log(thr(i)/lo)
          else;              tmp = log(thr(i)/thr(i-1));  end if
          if (i == nthr) then;  tmp = min(tmp, log(hi/thr(i)))
          else;                 tmp = min(tmp, log(thr(i+1)/thr(i)));  end if
          if (tmp < frac) then;  frac = tmp;  best = i;  end if
       end do
       if (best == 0) exit                   ! only H/He remain - cannot reduce
       do i = best, nthr-1
          thr(i) = thr(i+1);  tpri(i) = tpri(i+1)
       end do
       nthr = nthr - 1;  ndrop = ndrop + 1
    end do
    if (ndrop > 0 .and. mpar%p_rank == 0) write(*,'(a,i0,a,i0,a)') &
       ' ION: align_edges: nnu_ion=', nion, ' too small for all edges; dropped ', &
       ndrop, ' metal threshold(s) (H/He kept; raise nnu_ion to align all).'

    !--- 3) split points: eion_min, interior thresholds, eion_max
    points(1) = lo
    do i = 1, nthr
       points(i+1) = thr(i)
    end do
    points(nthr+2) = hi
    nseg = nthr + 1

    !--- 5) need at least one bin per sub-segment.  After degradation this
    !---    only trips for an absurd nnu_ion below the H/He edge count.
    if (nion < nseg) then
       block
         character(len=1024) :: reason
         write(reason,'(a,i0,a,i0,a,i0,a)') &
             'ion_align_edges: nnu_ion=', nion, ' cannot fit ', nthr, &
             ' H/He thresholds; raise nnu_ion to >= ', nseg, '.'
         call abort_run(trim(reason))
       end block
    end if

    !--- 4) distribute nion bins over the nseg sub-segments by log width,
    !---    largest-remainder (Hamilton) with a floor of 1 per sub-segment.
    wsum = 0.0_wp
    do j = 1, nseg
       w(j) = log(points(j+1)) - log(points(j))
       wsum = wsum + w(j)
    end do
    ntot = 0
    do j = 1, nseg
       nb(j) = max(1, int(real(nion,wp)*w(j)/wsum))   ! floor(ideal), >= 1
       ntot  = ntot + nb(j)
    end do
    r = nion - ntot
    do while (r > 0)                 ! hand out by largest fractional remainder
       best = 1;  frac = -1.0_wp
       do j = 1, nseg
          tmp = real(nion,wp)*w(j)/wsum - real(nb(j),wp)
          if (tmp > frac) then
             frac = tmp;  best = j
          end if
       end do
       nb(best) = nb(best) + 1;  r = r - 1
    end do
    do while (r < 0)                 ! too many (floor-of-1 excess): remove
       best = 0;  frac = -1.0e30_wp
       do j = 1, nseg
          if (nb(j) <= 1) cycle
          tmp = real(nb(j),wp) - real(nion,wp)*w(j)/wsum   ! excess over ideal
          if (tmp > frac) then
             frac = tmp;  best = j
          end if
       end do
       if (best == 0) exit           ! cannot reduce further (all at 1)
       nb(best) = nb(best) - 1;  r = r + 1
    end do

    !--- 6) fill eedge inside each sub-segment (log-uniform); sub-segment
    !---    boundaries are the split points = thresholds.
    off = nfuv + 1                   ! eedge index of points(1) = eion_min
    eedge(off) = points(1)
    ipt = off
    do j = 1, nseg
       do ib = 1, nb(j)
          ipt = ipt + 1
          eedge(ipt) = exp(log(points(j)) + (log(points(j+1)) - log(points(j))) &
                       *real(ib,wp)/real(nb(j),wp))
       end do
    end do

    !--- 7) rank-0 log
    if (mpar%p_rank == 0) then
       write(*,'(a,i0,a,i0,a)') ' ION: align_edges on: ', nthr, &
          ' interior thresholds, ', nseg, ' sub-segments (bins each:'
       write(*,'(a,20(1x,i0))') '      ', (nb(j), j=1,nseg)
    end if
  end subroutine build_aligned_edges

  !=========================================================================
  ! Append E (with priority pri) to the candidate list if strictly inside
  ! (lo, hi).  Priority resolves near-coincident merges (H/He = 1 > metal 0).
  !=========================================================================
  subroutine add_cand(cand, cpri, ncand, E, pri, lo, hi)
    implicit none
    real(kind=wp), intent(inout) :: cand(:)
    integer,       intent(inout) :: cpri(:)
    integer,       intent(inout) :: ncand
    real(kind=wp), intent(in)    :: E, lo, hi
    integer,       intent(in)    :: pri
    if (E > lo .and. E < hi) then
       ncand = ncand + 1
       cand(ncand) = E
       cpri(ncand) = pri
    end if
  end subroutine add_cand

  !=========================================================================
  ! Planck B_nu at photon energy E [eV] and temperature T [K], arbitrary
  ! normalization per unit E (the constant prefactor cancels in ion_lum).
  !=========================================================================
  real(kind=wp) function planck_nu(E, T) result(B)
    real(kind=wp), intent(in) :: E, T
    real(kind=wp) :: x
    x = E * ev2erg / (kboltz_cgs * T)
    if (x < 700.0_wp) then
       B = E**3 / (exp(x) - 1.0_wp)
    else
       B = E**3 * exp(-x)          ! Wien tail, avoids overflow
    end if
  end function planck_nu

  !=========================================================================
  ! 2-column spectrum file (E [eV], L_E [arb per eV]; '#' comments), linear
  ! interpolation onto the sub-grid; zero outside the tabulated range.
  !=========================================================================
  subroutine bin_lum_from_file(fname, eedge, nnu, nsub, arr)
    implicit none
    character(len=*), intent(in) :: fname
    real(kind=wp), intent(in) :: eedge(:)
    integer,       intent(in) :: nnu, nsub
    real(kind=wp), intent(out):: arr(:)
    real(kind=wp), allocatable :: etab(:), ftab(:)
    character(len=256) :: line
    real(kind=wp) :: e1, e2, es, fsum, ei, fi
    integer :: unit, ios, ntab, i, k, j

    ntab = 0
    open(newunit=unit, file=trim(fname), status='old', iostat=ios)
    if (ios /= 0) then
       call abort_run('cannot open ' // trim(fname))
    end if
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       ntab = ntab + 1
    end do
    allocate(etab(ntab), ftab(ntab))
    rewind(unit)
    i = 0
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       i = i + 1
       read(line,*) etab(i), ftab(i)
    end do
    close(unit)

    do i = 1, nnu
       e1 = eedge(i);  e2 = eedge(i+1)
       fsum = 0.0_wp
       do k = 1, nsub
          es = e1 + (e2 - e1)*(real(k,wp) - 0.5_wp)/real(nsub,wp)
          fi = 0.0_wp
          if (es >= etab(1) .and. es <= etab(ntab)) then
             do j = 1, ntab-1
                if (es <= etab(j+1)) then
                   ei = (es - etab(j)) / (etab(j+1) - etab(j))
                   fi = ftab(j)*(1.0_wp - ei) + ftab(j+1)*ei
                   exit
                end if
             end do
          end if
          fsum = fsum + fi
       end do
       arr(i) = fsum * (e2 - e1)/real(nsub,wp)
    end do
    deallocate(etab, ftab)
  end subroutine bin_lum_from_file

  !=========================================================================
  ! Multi-column spectrum file for the internal point sources: column 1 =
  ! E [eV] (ascending), columns 2.. = L_E of source 1.. ('#' comments).  Bins
  ! the icol-th source (file column 1+icol) exactly like bin_lum_from_file
  ! (linear interpolation onto the NSUB sub-grid, zero outside the tabulated
  ! range).  Aborts when the file has fewer than nsrc source columns or icol
  ! lies outside 1..nsrc; a single rank-0 note (issued for icol=1) records any
  ! extra columns beyond nsrc.
  !=========================================================================
  subroutine bin_lum_from_multicol(fname, icol, nsrc, eedge, nnu, nsub, arr)
    implicit none
    character(len=*), intent(in) :: fname
    integer,       intent(in) :: icol, nsrc, nnu, nsub
    real(kind=wp), intent(in) :: eedge(:)
    real(kind=wp), intent(out):: arr(:)
    real(kind=wp), allocatable :: etab(:), ftab(:), row(:)
    character(len=1024) :: line
    real(kind=wp) :: e1, e2, es, fsum, ei, fi, extra
    integer :: unit, ios, ios2, ntab, i, k, j
    logical :: has_extra

    !--- the value column asked for must exist among the nsrc read; a source
    !--- index outside 1..nsrc (e.g. a component with no column of its own)
    !--- stops here instead of reading past the row.
    if (icol < 1 .or. icol > nsrc) then
       block
         character(len=1024) :: reason
         write(reason,'(3a,i0,a,i0,a)') '', trim(fname), &
             ': value column ', icol, ' requested, but only ', nsrc, &
             ' value column(s) are read from it.'
         call abort_run(trim(reason))
       end block
    end if
    ntab = 0
    open(newunit=unit, file=trim(fname), status='old', iostat=ios)
    if (ios /= 0) then
       call abort_run('cannot open ' // trim(fname))
    end if
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       ntab = ntab + 1
    end do
    allocate(etab(ntab), ftab(ntab), row(nsrc+1))
    rewind(unit)
    has_extra = .false.
    i = 0
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       i = i + 1
       read(line,*,iostat=ios2) row(1:nsrc+1)          ! E + one L_E per source
       if (ios2 /= 0) then
          block
            character(len=1024) :: reason
            write(reason,'(3a,i0,a)') &
                '', trim(fname), ' needs 1 + nsource(=', nsrc, &
                ') columns (E [eV] and one L_E for each source); it has too few.'
            call abort_run(trim(reason))
          end block
       end if
       if (i == 1) then                                ! detect extra columns once
          read(line,*,iostat=ios2) row(1:nsrc+1), extra
          if (ios2 == 0) has_extra = .true.
       end if
       etab(i) = row(1)
       ftab(i) = row(1+icol)
    end do
    close(unit)
    if (has_extra .and. icol == 1 .and. mpar%p_rank == 0) &
       write(*,'(3a,i0,a)') ' ION: NOTE: ', trim(fname), &
       ' has more than nsource(=', nsrc, ') data columns; using the first nsource.'

    do i = 1, nnu
       e1 = eedge(i);  e2 = eedge(i+1)
       fsum = 0.0_wp
       do k = 1, nsub
          es = e1 + (e2 - e1)*(real(k,wp) - 0.5_wp)/real(nsub,wp)
          fi = 0.0_wp
          if (es >= etab(1) .and. es <= etab(ntab)) then
             do j = 1, ntab-1
                if (es <= etab(j+1)) then
                   ei = (es - etab(j)) / (etab(j+1) - etab(j))
                   fi = ftab(j)*(1.0_wp - ei) + ftab(j+1)*ei
                   exit
                end if
             end do
          end if
          fsum = fsum + fi
       end do
       arr(i) = fsum * (e2 - e1)/real(nsub,wp)
    end do
    deallocate(etab, ftab, row)
  end subroutine bin_lum_from_multicol

  !=========================================================================
  ! Integrate a tabulated (E [eV] ascending, X_E per eV) spectrum onto the band
  ! bins on the NSUB midpoint sub-grid (linear interpolation, zero outside the
  ! table).  arr(i) = int_bin X_E dE.  Same quadrature as bin_lum_from_file, so
  ! a physical file bins exactly like a shape file (only the table units differ).
  !=========================================================================
  subroutine bin_interp(etab, ftab, ntab, eedge, nnu, nsub, arr)
    implicit none
    real(kind=wp), intent(in)  :: etab(:), ftab(:), eedge(:)
    integer,       intent(in)  :: ntab, nnu, nsub
    real(kind=wp), intent(out) :: arr(:)
    real(kind=wp) :: e1, e2, es, fsum, ei, fi
    integer :: i, k, j
    do i = 1, nnu
       e1 = eedge(i);  e2 = eedge(i+1)
       fsum = 0.0_wp
       do k = 1, nsub
          es = e1 + (e2 - e1)*(real(k,wp) - 0.5_wp)/real(nsub,wp)
          fi = 0.0_wp
          if (es >= etab(1) .and. es <= etab(ntab)) then
             do j = 1, ntab-1
                if (es <= etab(j+1)) then
                   ei = (es - etab(j)) / (etab(j+1) - etab(j))
                   fi = ftab(j)*(1.0_wp - ei) + ftab(j+1)*ei
                   exit
                end if
             end do
          end if
          fsum = fsum + fi
       end do
       arr(i) = fsum * (e2 - e1)/real(nsub,wp)
    end do
  end subroutine bin_interp

  !=========================================================================
  ! Read one value column from an arbitrary-shape spectrum as ascending
  ! (E [eV], L_E) points.  This is the continuous-sampler counterpart of the
  ! legacy midpoint bin readers and supports both two-column and one-source
  ! multi-column files through the same interface.  Aborts when a row has
  ! fewer than ncol+1 columns or icol lies outside 1..ncol.
  !=========================================================================
  subroutine read_shape_table(fname, icol, ncol, etab, ftab, ntab)
    implicit none
    character(len=*), intent(in) :: fname
    integer, intent(in) :: icol, ncol
    real(kind=wp), allocatable, intent(out) :: etab(:), ftab(:)
    integer, intent(out) :: ntab
    real(kind=wp), allocatable :: row(:)
    character(len=2048) :: line
    real(kind=wp) :: extra, tmp
    integer :: unit, ios, ios2, i, j
    logical :: has_extra

    !--- the value column asked for must exist among the ncol read; a source
    !--- index outside 1..ncol (e.g. a component with no column of its own)
    !--- stops here instead of reading past the row.
    if (icol < 1 .or. icol > ncol) then
       block
         character(len=1024) :: reason
         write(reason,'(3a,i0,a,i0,a)') '', trim(fname), &
             ': value column ', icol, ' requested, but only ', ncol, &
             ' value column(s) are read from it.'
         call abort_run(trim(reason))
       end block
    end if
    ntab = 0
    open(newunit=unit, file=trim(fname), status='old', iostat=ios)
    if (ios /= 0) then
       call abort_run('cannot open ' // trim(fname))
    end if
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       ntab = ntab + 1
    end do
    allocate(etab(ntab), ftab(ntab), row(ncol+1))
    rewind(unit)
    has_extra = .false.
    i = 0
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       i = i + 1
       read(line,*,iostat=ios2) row(1:ncol+1)
       if (ios2 /= 0) then
          block
            character(len=1024) :: reason
            write(reason,'(3a,i0,a)') &
                '', trim(fname), ' needs 1 + ', ncol, &
                ' columns (E [eV] and spectral density); it has too few.'
            call abort_run(trim(reason))
          end block
       end if
       if (i == 1) then
          read(line,*,iostat=ios2) row(1:ncol+1), extra
          if (ios2 == 0) has_extra = .true.
       end if
       etab(i) = row(1)
       ftab(i) = row(1+icol)
    end do
    close(unit)
    if (has_extra .and. icol == 1 .and. mpar%p_rank == 0) &
       write(*,'(3a,i0,a)') ' ION: NOTE: ', trim(fname), &
       ' has more than ', ncol, ' value column(s); using the first as needed.'

    do i = 2, ntab
       do j = i, 2, -1
          if (etab(j-1) <= etab(j)) exit
          tmp = etab(j-1);  etab(j-1) = etab(j);  etab(j) = tmp
          tmp = ftab(j-1);  ftab(j-1) = ftab(j);  ftab(j) = tmp
       end do
    end do
    deallocate(row)
  end subroutine read_shape_table

  !=========================================================================
  ! Read a physical-type spectrum file and return its icol-th value column as
  ! (E [eV] ascending, X_E per eV), converted from par%spectrum_type:
  !   'per_ev'  col1 E [eV],      X_E = value
  !   'per_hz'  col1 nu [Hz],     E = h*nu/e, X_E = X_nu*e/h
  !   'per_ang' col1 lambda [A],  E = hc/lambda, X_E = X_lam*hc/E^2   (hc [eV A])
  !   'per_um'  col1 lambda [um], E = hc/lambda, X_E = X_lam*hc/E^2   (hc [eV um])
  ! ncol = number of value columns (1 for a 2-column file; nsource for the
  ! multi-column source file).  Aborts when a row has fewer than ncol+1 columns
  ! or icol lies outside 1..ncol;
  ! a rank-0 note (once, icol=1) records extra columns.  Wavelength tables are
  ! E-descending after conversion, so the result is sorted ascending in E.
  !=========================================================================
  subroutine read_phys_table(fname, icol, ncol, etab, ftab, ntab)
    implicit none
    character(len=*), intent(in) :: fname
    integer,          intent(in) :: icol, ncol
    real(kind=wp), allocatable, intent(out) :: etab(:), ftab(:)
    integer,          intent(out) :: ntab
    real(kind=wp), allocatable :: row(:)
    character(len=2048) :: line
    real(kind=wp) :: c1, cv, ee, xe, extra, tmp, hc
    integer :: unit, ios, ios2, i, j
    logical :: has_extra

    !--- the value column asked for must exist among the ncol read; a source
    !--- index outside 1..ncol (e.g. a component with no column of its own)
    !--- stops here instead of reading past the row.
    if (icol < 1 .or. icol > ncol) then
       block
         character(len=1024) :: reason
         write(reason,'(3a,i0,a,i0,a)') '', trim(fname), &
             ': value column ', icol, ' requested, but only ', ncol, &
             ' value column(s) are read from it.'
         call abort_run(trim(reason))
       end block
    end if
    ntab = 0
    open(newunit=unit, file=trim(fname), status='old', iostat=ios)
    if (ios /= 0) then
       call abort_run('cannot open ' // trim(fname))
    end if
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       ntab = ntab + 1
    end do
    allocate(etab(ntab), ftab(ntab), row(ncol+1))
    rewind(unit)
    has_extra = .false.
    i = 0
    do
       read(unit,'(a)',iostat=ios) line
       if (ios /= 0) exit
       line = adjustl(line)
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       i = i + 1
       read(line,*,iostat=ios2) row(1:ncol+1)
       if (ios2 /= 0) then
          block
            character(len=1024) :: reason
            write(reason,'(3a,i0,a)') &
                '', trim(fname), ' needs 1 + ', ncol, &
                ' columns for spectrum_type /= shape_ev; it has too few.'
            call abort_run(trim(reason))
          end block
       end if
       if (i == 1) then
          read(line,*,iostat=ios2) row(1:ncol+1), extra
          if (ios2 == 0) has_extra = .true.
       end if
       c1 = row(1);  cv = row(1+icol)
       select case (trim(par%spectrum_type))
       case ('per_ev')
          ee = c1
          xe = cv
       case ('per_hz')
          ee = h_planck_cgs * c1 / ev2erg
          xe = cv * ev2erg / h_planck_cgs
       case ('per_ang')
          hc = hc_evAng                     ! eV * Angstrom
          ee = hc / c1
          xe = cv * hc / (ee*ee)
       case ('per_um')
          hc = hc_eVum                      ! eV * micron
          ee = hc / c1
          xe = cv * hc / (ee*ee)
       case default
          ee = c1;  xe = cv                 ! unreachable (physical types only)
       end select
       etab(i) = ee;  ftab(i) = xe
    end do
    close(unit)
    if (has_extra .and. icol == 1 .and. mpar%p_rank == 0) &
       write(*,'(3a,i0,a)') ' ION: NOTE: ', trim(fname), &
       ' has more than ', ncol, ' value column(s); using the first as needed.'

    !--- sort ascending in E (wavelength tables arrive descending).
    do i = 2, ntab
       do j = i, 2, -1
          if (etab(j-1) <= etab(j)) exit
          tmp = etab(j-1);  etab(j-1) = etab(j);  etab(j) = tmp
          tmp = ftab(j-1);  ftab(j-1) = ftab(j);  ftab(j) = tmp
       end do
    end do
    deallocate(row)
  end subroutine read_phys_table

  !=========================================================================
  ! Integrate an analytic ISRF preset J_E [erg/s/cm^2/sr/eV] onto the band bins
  ! on the NSUB midpoint sub-grid, times the dimensionless par%ext_scale.
  ! arr(i) = ext_scale * int_bin J_E dE  [erg/s/cm^2/sr].
  !=========================================================================
  subroutine bin_preset(id, scale, eedge, nnu, nsub, arr)
    implicit none
    integer,       intent(in)  :: id, nnu, nsub
    real(kind=wp), intent(in)  :: scale, eedge(:)
    real(kind=wp), intent(out) :: arr(:)
    real(kind=wp) :: e1, e2, es, fsum
    integer :: i, k
    do i = 1, nnu
       e1 = eedge(i);  e2 = eedge(i+1)
       fsum = 0.0_wp
       do k = 1, nsub
          es = e1 + (e2 - e1)*(real(k,wp) - 0.5_wp)/real(nsub,wp)
          fsum = fsum + preset_je(es, id)
       end do
       arr(i) = fsum * (e2 - e1)/real(nsub,wp) * scale
    end do
  end subroutine bin_preset

  !=========================================================================
  ! ISRF preset mean-intensity density J_E [erg/s/cm^2/sr/eV] at photon energy
  ! E [eV] (before par%ext_scale).  id: 1 = Draine (1978), 2 = Habing (Draine
  ! shape / 1.71), 3 = Mathis, Mezger & Panagia (1983).  Zero outside the FUV.
  !=========================================================================
  real(kind=wp) function preset_je(E, id) result(Je)
    implicit none
    real(kind=wp), intent(in) :: E
    integer,       intent(in) :: id
    select case (id)
    case (1);  Je = draine_je(E)
    case (2);  Je = draine_je(E) / 1.71_wp
    case (3);  Je = mathis_je(E)
    case default;  Je = 0.0_wp
    end select
  end function preset_je

  !=========================================================================
  ! Draine (1978) FUV interstellar field, J_E [erg/s/cm^2/sr/eV] on 5-13.6 eV
  ! (zero outside).  The polynomial is the energy-weighted photon fit
  ! F_ph(E) = E*N(E) = 1.658e6 E^2 - 2.152e5 E^3 + 6.919e3 E^4, so the energy
  ! mean intensity is J_E = ev2erg*F_ph.  This reproduces the canonical FUV
  ! energy density u = (4pi/c) int_{6}^{13.6} J_E dE = 8.94e-14 erg/cm^3
  ! (G0 = 1.69 in Habing units).
  !=========================================================================
  real(kind=wp) function draine_je(E) result(Je)
    implicit none
    real(kind=wp), intent(in) :: E
    real(kind=wp) :: Fph
    if (E < 5.0_wp .or. E > 13.6_wp) then
       Je = 0.0_wp
    else
       Fph = 1.658e6_wp*E**2 - 2.152e5_wp*E**3 + 6.919e3_wp*E**4
       Je  = ev2erg * Fph
    end if
  end function draine_je

  !=========================================================================
  ! Mathis, Mezger & Panagia (1983) ISRF, J_E [erg/s/cm^2/sr/eV].  The
  ! mean-intensity shape J_lambda is evaluated in SI [W m^-2 m^-1 sr^-1] with
  ! the coefficients as in SEDust radfield.f90 (mathis_jl_si), then converted:
  ! J_E = J_lambda(SI) * 10 * (hc [cm eV]) / E^2, where the 10 folds
  ! W m^-2 m^-1 -> erg s^-1 cm^-2 cm^-1 and hc/E^2 = |dlambda/dE|.
  !=========================================================================
  real(kind=wp) function mathis_je(E) result(Je)
    implicit none
    real(kind=wp), intent(in) :: E
    real(kind=wp) :: lam_um
    lam_um = hc_eVum / E                               ! [um]
    Je = mathis_jl_si(lam_um) * (10.0_wp*hc_eVcm) / (E*E)
  end function mathis_je

  !=========================================================================
  ! Mathis, Mezger & Panagia (1983) mean intensity J_lambda in SI
  ! [W m^-2 m^-1 sr^-1] as a function of lambda [um]; coefficients as in
  ! SEDust radfield.f90 (UV piecewise power laws + three diluted blackbodies,
  ! Draine-corrected 4000 K dilution).  CMB is omitted (negligible in the band).
  !=========================================================================
  real(kind=wp) function mathis_jl_si(lam_um) result(Jl)
    implicit none
    real(kind=wp), intent(in) :: lam_um
    if (lam_um < 0.0912_wp) then
       Jl = 0.0_wp
    else if (lam_um < 0.110_wp) then
       Jl = 3069.0_wp * lam_um**3.4172_wp
    else if (lam_um < 0.134_wp) then
       Jl = 1.627_wp
    else if (lam_um < 0.250_wp) then
       Jl = 0.0566_wp * lam_um**(-1.6678_wp)
    else
       Jl = 1.0e-14_wp  * bbody_si(7500.0_wp, lam_um) &
          + 1.65e-13_wp * bbody_si(4000.0_wp, lam_um) &
          + 4.0e-13_wp  * bbody_si(3000.0_wp, lam_um)
    end if
  end function mathis_jl_si

  !=========================================================================
  ! Planck spectral radiance B_lambda(T) in SI [W m^-2 m^-1 sr^-1], lambda [um];
  ! the form of SEDust radfield.f90 (bbody), with the exact SI 2019 h and k_B.
  !=========================================================================
  real(kind=wp) function bbody_si(T, lam_um) result(B)
    implicit none
    real(kind=wp), intent(in) :: T, lam_um
    real(kind=wp), parameter :: c_si  = 2.99792458e8_wp
    real(kind=wp), parameter :: h_si  = 1.0e-7_wp*h_planck_cgs  ! J s
    real(kind=wp), parameter :: kB_si = 1.0e-7_wp*kboltz_cgs    ! J/K
    real(kind=wp), parameter :: hc2   = 2.0_wp*h_si*c_si**2
    real(kind=wp), parameter :: hckB  = h_si*c_si/kB_si
    real(kind=wp) :: lam_m, x
    if (T <= 0.0_wp .or. lam_um <= 0.0_wp) then
       B = 0.0_wp;  return
    end if
    lam_m = lam_um * 1.0e-6_wp
    x = hckB / (T*lam_m)
    if (x >= 700.0_wp) then
       B = 0.0_wp
    else
       B = hc2 / lam_m**5 / (exp(x) - 1.0_wp)
    end if
  end function bbody_si

  !=========================================================================
  ! rank-0 log for the single-component fast path (point source or external-
  ! only field), including the derived-luminosity and preset diagnostics.
  !=========================================================================
  subroutine log_fast_path(nnu, nfuv, Lion, Jband, uFUV, presid, derived)
    implicit none
    integer,       intent(in) :: nnu, nfuv, presid
    real(kind=wp), intent(in) :: Lion, Jband, uFUV
    logical,       intent(in) :: derived
    call band_log(nnu, nfuv)
    if (trim(par%source_geometry) == 'slab') then
       !--- plane-parallel slab: slab_setup already logged the faces, F_z, and
       !--- L_slab; here we only report the spectrum shape.
       if (len_trim(par%ion_spectrum) > 0) then
          write(*,'(4a)') ' ION: spectrum file = ', trim(par%ion_spectrum), &
             ',  type = ', trim(par%spectrum_type)
       else
          write(*,'(a,es12.4)') ' ION: Planck spectrum, tstar [K] = ', par%tstar
       end if
    else if (par%nsource == 0) then
       !--- external-only field.
       if (presid > 0) then
          write(*,'(3a,es12.4)') ' ION: external ISRF preset = ', &
             trim(par%ext_spectrum), ',  ext_scale =', par%ext_scale
       else if (len_trim(par%ext_spectrum) > 0) then
          write(*,'(4a)') ' ION: external spectrum file = ', trim(par%ext_spectrum), &
             ',  type = ', trim(par%spectrum_type)
       else if (par%ext_tstar > 0.0_wp) then
          write(*,'(a,es12.4)') ' ION: external Planck, ext_tstar [K] = ', par%ext_tstar
       else if (len_trim(par%ion_spectrum) > 0) then
          write(*,'(4a)') ' ION: spectrum file = ', trim(par%ion_spectrum), &
             ',  type = ', trim(par%spectrum_type)
       else
          write(*,'(a,es12.4)') ' ION: Planck spectrum, tstar [K] = ', par%tstar
       end if
       write(*,'(3a)') ' ION: external field, geometry = ', &
          trim(par%ext_geometry), ' (isotropic)'
       if (par%ext_intensity > 0.0_wp) &
          write(*,'(a,es12.4)') ' ION: ext_intensity J [erg/s/cm^2/sr] = ', par%ext_intensity
       write(*,'(a,es12.4)') ' ION: entering ionizing power [erg/s]   = ', Lion
       write(*,'(a,es12.4)') ' ION: band-integrated J [erg/s/cm^2/sr] = ', Jband
       if (presid > 0 .or. uFUV > 0.0_wp) &
          write(*,'(a,es12.4,a,f9.3)') ' ION: u_FUV [erg/cm^3] =', uFUV, &
             ',  G0 (Habing) =', uFUV/HABING_U_FUV
    else
       !--- single point source.
       if (len_trim(par%src_spectrum_file) > 0) then
          write(*,'(4a)') ' ION: spectrum = column 1 of ', trim(par%src_spectrum_file), &
             ',  type = ', trim(par%spectrum_type)
       else if (len_trim(par%ion_spectrum) > 0) then
          write(*,'(4a)') ' ION: spectrum file = ', trim(par%ion_spectrum), &
             ',  type = ', trim(par%spectrum_type)
       else
          write(*,'(a,es12.4)') ' ION: Planck spectrum, tstar [K] = ', par%tstar
       end if
       if (derived) then
          write(*,'(a,es12.4)') ' ION: derived ionizing luminosity [erg/s] = ', Lion
       else
          write(*,'(a,es12.4)') ' ION: ionizing luminosity [erg/s] = ', Lion
       end if
    end if
    if (nfuv > 0 .and. Lion > 0.0_wp) write(*,'(a,es12.4,a,es10.3)') &
       ' ION: band total with FUV        = ', ion_Ltot, &
       ',  L_FUV/L_ion = ', (ion_Ltot - Lion)/Lion
  end subroutine log_fast_path

  !=========================================================================
  ! Ionizing source packet.  With a single source component the legacy fast
  ! path is taken (position/direction from par%source_geometry, energy from that
  ! component's spectrum).  With several components a component is drawn in
  ! proportion to its band luminosity (src_cdf), the packet is emitted from it,
  ! and its energy is drawn from that component's own spectrum:
  !   comp_kind = i>=1 - internal point source i (par%src_x/y/z(i)), isotropic;
  !   comp_kind = 0    - external field (par%ext_geometry 'rec'/'sph').
  ! Every packet of the whole band carries the same Lpacket = ion_Ltot /
  ! nphotons, so component c collects a band luminosity equal to its share of
  ! ion_Ltot.  band (default LAUNCH_BAND_WHOLE) restricts the draw to one
  ! stratum of par%fuv_sampling = 'separate': the component is picked by its
  ! luminosity in that stratum, the energy from its conditional CDF there, and
  ! the packet carries L_stratum / N_stratum (band_packet_luminosity).  The
  ! weight starts at 1 either way, so the Russian roulette of the dust
  ! scattering (raytrace_amr) keeps acting relative to the launch weight.
  ! photon%inu is the diagnostic bin the sampled energy falls in; the
  ! transported quantity is the energy itself.
  !=========================================================================
  subroutine gen_ion_photon(photon, band)
    use random,     only : rand_number
    implicit none
    type(photon_type), intent(inout) :: photon
    integer, intent(in), optional    :: band
    real(kind=wp) :: u, sampled_energy
    integer :: ic, ik, iband

    iband = LAUNCH_BAND_WHOLE
    if (present(band)) iband = band
    if (.not. source_energy_sampler_ready) &
       call abort_run('source energy sampler is not initialized')
    if (.not. multi_src) then
       !--- single-component fast path (legacy RNG stream): emit by geometry.
       select case (trim(par%source_geometry))
       case ('point')
          call emit_point(photon, par%xs_point, par%ys_point, par%zs_point)
       case ('external_rec')
          call emit_external_rec(photon)
       case ('external_sph')
          call emit_external_sph(photon)
       case ('slab')
          call emit_slab(photon)
       end select
       u = rand_number()
       sampled_energy = source_energy_in_band(1, u, iband)
    else
       !--- multi-component: pick a component, emit from it, draw its energy.
       u = rand_number()
       ic = component_in_band(u, iband)
       ik = comp_kind(ic)
       if (ik >= 1) then
          call emit_point(photon, par%src_x(ik), par%src_y(ik), par%src_z(ik))
       else if (trim(par%ext_geometry) == 'sph') then
          call emit_external_sph(photon)
       else
          call emit_external_rec(photon)
       end if
       u = rand_number()
       sampled_energy = source_energy_in_band(ic, u, iband)
    end if
    photon%inu = ion_bin_of(sampled_energy, include_fuv=.true.)

    photon%wgt     = 1.0_wp
    photon%Lpacket = band_packet_luminosity(iband)
    photon%energy_eV = sampled_energy
    photon%nscatt  = 0
    photon%inside  = .true.
    photon%icell_amr = launch_holder(photon)
  end subroutine gen_ion_photon

  !=========================================================================
  ! Quasi-random ionizing launch.  The launch uniforms carry FIXED dimension
  ! semantics so every packet consumes the same coordinate meaning
  ! (md/QUASI_RANDOM_LAUNCH.md).  Two layouts:
  !
  !  * SINGLE internal point source (stage-1, 3 dims) - preserved bit-for-bit:
  !      u(1) -> photon energy (the component's spectral CDF inverse);
  !      u(2) -> mu = 2u-1;  u(3) -> phi = 2 pi u.
  !  * SUPERSET (7 dims) - every other configuration (single external,
  !      multiple points, mixed):
  !      u(1) source component (src_cdf; unused with one component);
  !      u(2) photon energy (the component's spectral CDF);
  !      u(3) polar / incidence angle;   u(4) azimuth;
  !      u(5) rectangular entry face / sphere entry-point cos;
  !      u(6) first surface coordinate / sphere entry-point azimuth;
  !      u(7) second surface coordinate (rectangular only).
  !
  ! The emission expressions (isotropic point, Lambert external rec/sph, entry-
  ! surface pick, nudges, from_external/snx..snz flags) mirror the legacy
  ! gen_ion_photon path EXACTLY; only the uniforms are supplied instead of drawn.
  ! No Mersenne Twister draw is consumed, so the launch set is indexed by the
  ! global photon number and is independent of the MPI task count.  band has
  ! the meaning it has in gen_ion_photon; the dimension layout is the same in
  ! every band part.
  !=========================================================================
  subroutine gen_ion_photon_qmc(photon, u, band)
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: u(:)
    integer, intent(in), optional    :: band
    integer :: ic, ik, iband
    real(kind=wp) :: sampled_energy

    iband = LAUNCH_BAND_WHOLE
    if (present(band)) iband = band
    if (.not. source_energy_sampler_ready) &
       call abort_run('source energy sampler is not initialized')
    if ((.not. multi_src) .and. trim(par%source_geometry) == 'point') then
       !--- single point source: stage-1 layout (u1 = photon energy).
       call emit_point_qmc(photon, par%xs_point, par%ys_point, par%zs_point, &
                           u(2), u(3))
       sampled_energy = source_energy_in_band(1, u(1), iband)
    else if ((.not. multi_src) .and. trim(par%source_geometry) == 'slab') then
       !--- slab layout: u1 energy, u2 face, u3/u4 xy, u5 mu, u6 phi.
       call emit_slab_qmc(photon, u(2), u(3), u(4), u(5), u(6))
       sampled_energy = source_energy_in_band(1, u(1), iband)
    else if (.not. multi_src) then
       !--- single external component (nsource=0): superset angle/surface dims,
       !--- energy from the component's spectrum (u2).  d1 (component) is unused.
       if (trim(par%source_geometry) == 'external_sph') then
          call emit_external_sph_qmc(photon, u(3), u(4), u(5), u(6))
       else
          call emit_external_rec_qmc(photon, u(3), u(4), u(5), u(6), u(7))
       end if
       sampled_energy = source_energy_in_band(1, u(2), iband)
    else
       !--- multi-component: pick a component (u1), emit from it, draw its energy.
       ic = component_in_band(u(1), iband)
       ik = comp_kind(ic)
       if (ik >= 1) then
          call emit_point_qmc(photon, par%src_x(ik), par%src_y(ik), &
                              par%src_z(ik), u(3), u(4))
       else if (trim(par%ext_geometry) == 'sph') then
          call emit_external_sph_qmc(photon, u(3), u(4), u(5), u(6))
       else
          call emit_external_rec_qmc(photon, u(3), u(4), u(5), u(6), u(7))
       end if
       sampled_energy = source_energy_in_band(ic, u(2), iband)
    end if
    photon%inu = ion_bin_of(sampled_energy, include_fuv=.true.)

    photon%wgt     = 1.0_wp
    photon%Lpacket = band_packet_luminosity(iband)
    photon%energy_eV = sampled_energy
    photon%nscatt  = 0
    photon%inside  = .true.
    photon%icell_amr = launch_holder(photon)
  end subroutine gen_ion_photon_qmc

  !=========================================================================
  ! Holder (leaf index) of a launched source packet: the leaf containing the
  ! launch point.  In a clump medium a point source between clumps starts
  ! with 0 and one inside a clump with that clump; an external packet starts
  ! on the bounding sphere r = rmax with 0, its walk entering a clump
  ! tangent to the boundary at distance zero (raytrace_clump_mod).
  !=========================================================================
  integer function launch_holder(photon) result(il)
    use cellinfo_mod, only : leaf_at_point
    use octree_mod,   only : amr_grid
    implicit none
    type(photon_type), intent(in) :: photon
    if (amr_grid%clump .and. photon%from_external) then
       il = 0
    else
       il = leaf_at_point(photon%x, photon%y, photon%z)
    end if
  end function launch_holder

  !=========================================================================
  ! Emit an internal point source at (xs,ys,zs) with an isotropic 4pi
  ! direction.
  !=========================================================================
  subroutine emit_point(photon, xs, ys, zs)
    use random, only : rand_number
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: xs, ys, zs
    real(kind=wp) :: cost, sint, phi
    photon%from_external = .false.
    photon%x = xs
    photon%y = ys
    photon%z = zs
    cost = 2.0_wp*rand_number() - 1.0_wp
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*rand_number()
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost
  end subroutine emit_point

  !=========================================================================
  ! Emit an isotropic external field entering the box faces.  Pick a face
  ! weighted by area, a uniform point on it, then a cosine-weighted (Lambert)
  ! direction into the inward hemisphere -> isotropic interior field.
  !=========================================================================
  subroutine emit_external_rec(photon)
    use random,     only : rand_number
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp) :: mu, sinm, phi, cphi, sphi, nudge, span
    real(kind=wp) :: farea(6), fcum(6), fpick
    integer :: i, iface
    span  = min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
    nudge = 1.0e-6_wp * span
    farea(1) = amr_grid%yrange*amr_grid%zrange     ! +x face
    farea(2) = farea(1)                            ! -x face
    farea(3) = amr_grid%zrange*amr_grid%xrange     ! +y face
    farea(4) = farea(3)                            ! -y face
    farea(5) = amr_grid%xrange*amr_grid%yrange     ! +z face
    farea(6) = farea(5)                            ! -z face
    fcum(1) = farea(1)
    do i = 2, 6
       fcum(i) = fcum(i-1) + farea(i)
    end do
    fpick = rand_number()*fcum(6)
    iface = 6
    do i = 1, 6
       if (fpick <= fcum(i)) then
          iface = i;  exit
       end if
    end do
    mu   = sqrt(rand_number())              ! cos(angle from inward normal)
    sinm = sqrt(1.0_wp - mu*mu)
    phi  = twopi*rand_number()
    cphi = cos(phi);  sphi = sin(phi)
    photon%from_external = .true.
    select case (iface)
    case (1)   ! +x face, inward normal (-1,0,0)
       photon%x = amr_grid%xmax - nudge
       photon%y = amr_grid%ymin + amr_grid%yrange*rand_number()
       photon%z = amr_grid%zmin + amr_grid%zrange*rand_number()
       photon%kx = -mu;  photon%ky = sinm*cphi;  photon%kz = sinm*sphi
       photon%snx = -1.0_wp;  photon%sny = 0.0_wp;  photon%snz = 0.0_wp
    case (2)   ! -x face, inward normal (+1,0,0)
       photon%x = amr_grid%xmin + nudge
       photon%y = amr_grid%ymin + amr_grid%yrange*rand_number()
       photon%z = amr_grid%zmin + amr_grid%zrange*rand_number()
       photon%kx =  mu;  photon%ky = sinm*cphi;  photon%kz = sinm*sphi
       photon%snx =  1.0_wp;  photon%sny = 0.0_wp;  photon%snz = 0.0_wp
    case (3)   ! +y face, inward normal (0,-1,0)
       photon%x = amr_grid%xmin + amr_grid%xrange*rand_number()
       photon%y = amr_grid%ymax - nudge
       photon%z = amr_grid%zmin + amr_grid%zrange*rand_number()
       photon%kx = sinm*cphi;  photon%ky = -mu;  photon%kz = sinm*sphi
       photon%snx = 0.0_wp;  photon%sny = -1.0_wp;  photon%snz = 0.0_wp
    case (4)   ! -y face, inward normal (0,+1,0)
       photon%x = amr_grid%xmin + amr_grid%xrange*rand_number()
       photon%y = amr_grid%ymin + nudge
       photon%z = amr_grid%zmin + amr_grid%zrange*rand_number()
       photon%kx = sinm*cphi;  photon%ky =  mu;  photon%kz = sinm*sphi
       photon%snx = 0.0_wp;  photon%sny =  1.0_wp;  photon%snz = 0.0_wp
    case (5)   ! +z face, inward normal (0,0,-1)
       photon%x = amr_grid%xmin + amr_grid%xrange*rand_number()
       photon%y = amr_grid%ymin + amr_grid%yrange*rand_number()
       photon%z = amr_grid%zmax - nudge
       photon%kx = sinm*cphi;  photon%ky = sinm*sphi;  photon%kz = -mu
       photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz = -1.0_wp
    case (6)   ! -z face, inward normal (0,0,+1)
       photon%x = amr_grid%xmin + amr_grid%xrange*rand_number()
       photon%y = amr_grid%ymin + amr_grid%yrange*rand_number()
       photon%z = amr_grid%zmin + nudge
       photon%kx = sinm*cphi;  photon%ky = sinm*sphi;  photon%kz =  mu
       photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz =  1.0_wp
    end select
  end subroutine emit_external_rec

  !=========================================================================
  ! Emit an isotropic external field entering a bounding sphere of radius
  ! par%rmax centered on the box.  Uniform entry point on the sphere; cosine-
  ! weighted inward direction about the inward radial -rhat.
  !=========================================================================
  subroutine emit_external_sph(photon)
    use random,     only : rand_number
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp) :: cost, sint, phi, mu, sinm, cphi, sphi, nudge
    real(kind=wp) :: xc, yc, zc, rhx, rhy, rhz
    real(kind=wp) :: tx, ty, tz, bx, by, bz
    xc = 0.5_wp*(amr_grid%xmin + amr_grid%xmax)
    yc = 0.5_wp*(amr_grid%ymin + amr_grid%ymax)
    zc = 0.5_wp*(amr_grid%zmin + amr_grid%zmax)
    cost = 2.0_wp*rand_number() - 1.0_wp    ! uniform point on the unit sphere
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*rand_number()
    rhx = sint*cos(phi);  rhy = sint*sin(phi);  rhz = cost   ! outward radial
    photon%x = xc + par%rmax*rhx
    photon%y = yc + par%rmax*rhy
    photon%z = zc + par%rmax*rhz
    !--- orthonormal frame (t,b) perpendicular to the inward normal -rhat.
    call ortho_frame(-rhx, -rhy, -rhz, tx, ty, tz, bx, by, bz)
    mu   = sqrt(rand_number())
    sinm = sqrt(1.0_wp - mu*mu)
    phi  = twopi*rand_number()
    cphi = cos(phi);  sphi = sin(phi)
    photon%kx = -mu*rhx + sinm*(cphi*tx + sphi*bx)
    photon%ky = -mu*rhy + sinm*(cphi*ty + sphi*by)
    photon%kz = -mu*rhz + sinm*(cphi*tz + sphi*bz)
    photon%from_external = .true.
    photon%snx = -rhx;  photon%sny = -rhy;  photon%snz = -rhz   ! inward normal
    !--- cube media: nudge strictly inside the sphere.  A clump medium starts
    !--- the packet on r = rmax itself: its walks take r = rmax with an inward
    !--- direction as inside, and a shift could carry the packet past a small
    !--- clump tangent to the boundary and changes the impact parameter of
    !--- an oblique ray.
    if (.not. amr_grid%clump) then
       nudge = 1.0e-6_wp * min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
       photon%x = photon%x - nudge*rhx
       photon%y = photon%y - nudge*rhy
       photon%z = photon%z - nudge*rhz
    end if
  end subroutine emit_external_sph

  !=========================================================================
  ! Plane-parallel slab illumination setup.  Fills the module slab_* arrays
  ! (per face 1 = top +z, 2 = bottom -z) and returns L_slab [erg/s], the
  ! ionizing-band luminosity entering the tile = sum_face F_z(face) * A_zface,
  ! where the horizontal-face flux is F_z = mu*F_n (beam, mu = cos theta) or
  ! pi*I (isotropic).  slab_*_source is the band-integrated source strength.
  !=========================================================================
  subroutine slab_setup(Lslab)
    use octree_mod, only : amr_grid
    implicit none
    real(kind=wp), intent(out) :: Lslab
    real(kind=wp) :: azface, src(2), theta(2)
    integer :: f
    logical :: top, bot

    top = trim(par%slab_faces) == 'top'    .or. trim(par%slab_faces) == 'both'
    bot = trim(par%slab_faces) == 'bottom' .or. trim(par%slab_faces) == 'both'
    slab_lit = [top, bot]
    src   = [par%slab_top_source, par%slab_bot_source]
    theta = [par%slab_top_theta,  par%slab_bot_theta]
    slab_phi = [par%slab_top_phi, par%slab_bot_phi] * deg2rad
    slab_mode(1) = merge(1, 0, trim(par%slab_top_mode) == 'isotropic')
    slab_mode(2) = merge(1, 0, trim(par%slab_bot_mode) == 'isotropic')

    !--- horizontal (z-face) area of one periodic tile [cm^2].
    azface = (amr_grid%xrange * par%distance2cm) * (amr_grid%yrange * par%distance2cm)

    slab_Fz = 0.0_wp;  slab_mu = 1.0_wp
    do f = 1, 2
       if (.not. slab_lit(f)) cycle
       if (slab_mode(f) == 1) then
          slab_Fz(f) = pi * src(f)                       ! isotropic: F_z = pi I
          slab_mu(f) = 1.0_wp                            ! (unused; Lambert sampled)
       else
          slab_mu(f) = cos(theta(f) * deg2rad)           ! beam: mu = cos theta
          slab_Fz(f) = slab_mu(f) * src(f)               ! F_z = mu F_n
       end if
    end do

    Lslab = sum(slab_Fz) * azface
    if (Lslab <= 0.0_wp) then
       call abort_run( &
          'source_geometry=''slab'' has zero entering flux; set '// &
          'par%slab_top_source / par%slab_bot_source (> 0) on the lit face(s).')
    end if
    slab_ptop = slab_Fz(1) / sum(slab_Fz)

    if (mpar%p_rank == 0) then
       write(*,'(3a)')       ' ION: slab illumination, faces = ', trim(par%slab_faces)
       if (slab_lit(1)) write(*,'(a,es11.4,a,f6.2,a,i0)') &
          '   top    F_z = ', slab_Fz(1), ' erg/s/cm^2, mu = ', slab_mu(1), &
          ', mode(0=beam,1=iso) = ', slab_mode(1)
       if (slab_lit(2)) write(*,'(a,es11.4,a,f6.2,a,i0)') &
          '   bottom F_z = ', slab_Fz(2), ' erg/s/cm^2, mu = ', slab_mu(2), &
          ', mode(0=beam,1=iso) = ', slab_mode(2)
       write(*,'(a,es11.4,a,es11.4)') '   A_zface [cm^2] = ', azface, &
          ',  L_slab [erg/s] = ', Lslab
    end if
  end subroutine slab_setup

  !=========================================================================
  ! Emit one slab packet: draw a lit z-face (weighted by its F_z), place the
  ! entry point uniformly over the face, and set the direction (a collimated
  ! beam at the face's incidence angle, or a Lambert-isotropic ray into the
  ! inward hemisphere).  from_external + the inward normal drive the peel.
  !=========================================================================
  subroutine emit_slab(photon)
    use random,     only : rand_number
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp) :: mu, sinm, ph, nudge, span, sgn
    integer :: f

    span  = min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
    nudge = 1.0e-6_wp * span
    f = 1
    if (rand_number() > slab_ptop) f = 2      ! 1 = top (+z), 2 = bottom (-z)
    sgn = merge(-1.0_wp, 1.0_wp, f == 1)      ! inward z direction: top -> -z

    !--- entry point uniform over the illuminated z-face.
    photon%x = amr_grid%xmin + amr_grid%xrange*rand_number()
    photon%y = amr_grid%ymin + amr_grid%yrange*rand_number()
    if (f == 1) then
       photon%z = amr_grid%zmax - nudge
    else
       photon%z = amr_grid%zmin + nudge
    end if

    if (slab_mode(f) == 1) then
       !--- Lambert incidence; floor mu away from 0 so kz is never exactly 0
       !--- (a grazing ray would wrap the periodic x/y faces without escaping
       !--- in z).  This removes only a measure-zero direction.
       mu = max(sqrt(rand_number()), 1.0e-6_wp)
       ph = twopi*rand_number()
    else
       mu = slab_mu(f)                         ! beam: fixed incidence
       ph = slab_phi(f)
    end if
    sinm = sqrt(max(1.0_wp - mu*mu, 0.0_wp))
    photon%kx = sinm*cos(ph)
    photon%ky = sinm*sin(ph)
    photon%kz = sgn*mu

    photon%from_external = .true.
    photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz = sgn
  end subroutine emit_slab

  !=========================================================================
  ! Quasi-random twin of emit_slab: the same face pick / entry point / beam or
  ! Lambert direction, with the Mersenne draws replaced by launch uniforms
  ! (u_face, u_c1, u_c2 always; u_mu, u_phi for the isotropic mode).
  !=========================================================================
  subroutine emit_slab_qmc(photon, u_face, u_c1, u_c2, u_mu, u_phi)
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: u_face, u_c1, u_c2, u_mu, u_phi
    real(kind=wp) :: mu, sinm, ph, nudge, span, sgn
    integer :: f
    span  = min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
    nudge = 1.0e-6_wp * span
    f = 1
    if (u_face > slab_ptop) f = 2
    sgn = merge(-1.0_wp, 1.0_wp, f == 1)
    photon%x = amr_grid%xmin + amr_grid%xrange*u_c1
    photon%y = amr_grid%ymin + amr_grid%yrange*u_c2
    if (f == 1) then
       photon%z = amr_grid%zmax - nudge
    else
       photon%z = amr_grid%zmin + nudge
    end if
    if (slab_mode(f) == 1) then
       mu = max(sqrt(u_mu), 1.0e-6_wp);  ph = twopi*u_phi   ! floored (see emit_slab)
    else
       mu = slab_mu(f);  ph = slab_phi(f)
    end if
    sinm = sqrt(max(1.0_wp - mu*mu, 0.0_wp))
    photon%kx = sinm*cos(ph)
    photon%ky = sinm*sin(ph)
    photon%kz = sgn*mu
    photon%from_external = .true.
    photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz = sgn
  end subroutine emit_slab_qmc

  !=========================================================================
  ! Quasi-random emit helpers.  Each mirrors its legacy counterpart EXACTLY
  ! (same expressions, frames, nudges, from_external/snx..snz flags) with the
  ! Mersenne Twister draws replaced by the supplied launch uniforms.  The
  ! legacy routines are left untouched.
  !=========================================================================

  !--- isotropic internal point source at (xs,ys,zs): mu = 2 u_mu - 1,
  !--- phi = 2 pi u_phi (matches emit_point).
  subroutine emit_point_qmc(photon, xs, ys, zs, u_mu, u_phi)
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: xs, ys, zs, u_mu, u_phi
    real(kind=wp) :: cost, sint, phi
    photon%from_external = .false.
    photon%x = xs
    photon%y = ys
    photon%z = zs
    cost = 2.0_wp*u_mu - 1.0_wp
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*u_phi
    photon%kx = sint*cos(phi)
    photon%ky = sint*sin(phi)
    photon%kz = cost
  end subroutine emit_point_qmc

  !--- isotropic external field entering the box faces (matches
  !--- emit_external_rec): u_face -> area-weighted entry face, u_mu -> Lambert
  !--- incidence mu = sqrt(u_mu), u_phi -> incidence azimuth, u_c1/u_c2 -> the
  !--- two in-face coordinates (in the same positions rand_number() appeared).
  subroutine emit_external_rec_qmc(photon, u_mu, u_phi, u_face, u_c1, u_c2)
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: u_mu, u_phi, u_face, u_c1, u_c2
    real(kind=wp) :: mu, sinm, phi, cphi, sphi, nudge, span
    real(kind=wp) :: farea(6), fcum(6), fpick
    integer :: i, iface
    span  = min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
    nudge = 1.0e-6_wp * span
    farea(1) = amr_grid%yrange*amr_grid%zrange     ! +x face
    farea(2) = farea(1)                            ! -x face
    farea(3) = amr_grid%zrange*amr_grid%xrange     ! +y face
    farea(4) = farea(3)                            ! -y face
    farea(5) = amr_grid%xrange*amr_grid%yrange     ! +z face
    farea(6) = farea(5)                            ! -z face
    fcum(1) = farea(1)
    do i = 2, 6
       fcum(i) = fcum(i-1) + farea(i)
    end do
    fpick = u_face*fcum(6)
    iface = 6
    do i = 1, 6
       if (fpick <= fcum(i)) then
          iface = i;  exit
       end if
    end do
    mu   = sqrt(u_mu)                       ! cos(angle from inward normal)
    sinm = sqrt(1.0_wp - mu*mu)
    phi  = twopi*u_phi
    cphi = cos(phi);  sphi = sin(phi)
    photon%from_external = .true.
    select case (iface)
    case (1)   ! +x face, inward normal (-1,0,0)
       photon%x = amr_grid%xmax - nudge
       photon%y = amr_grid%ymin + amr_grid%yrange*u_c1
       photon%z = amr_grid%zmin + amr_grid%zrange*u_c2
       photon%kx = -mu;  photon%ky = sinm*cphi;  photon%kz = sinm*sphi
       photon%snx = -1.0_wp;  photon%sny = 0.0_wp;  photon%snz = 0.0_wp
    case (2)   ! -x face, inward normal (+1,0,0)
       photon%x = amr_grid%xmin + nudge
       photon%y = amr_grid%ymin + amr_grid%yrange*u_c1
       photon%z = amr_grid%zmin + amr_grid%zrange*u_c2
       photon%kx =  mu;  photon%ky = sinm*cphi;  photon%kz = sinm*sphi
       photon%snx =  1.0_wp;  photon%sny = 0.0_wp;  photon%snz = 0.0_wp
    case (3)   ! +y face, inward normal (0,-1,0)
       photon%x = amr_grid%xmin + amr_grid%xrange*u_c1
       photon%y = amr_grid%ymax - nudge
       photon%z = amr_grid%zmin + amr_grid%zrange*u_c2
       photon%kx = sinm*cphi;  photon%ky = -mu;  photon%kz = sinm*sphi
       photon%snx = 0.0_wp;  photon%sny = -1.0_wp;  photon%snz = 0.0_wp
    case (4)   ! -y face, inward normal (0,+1,0)
       photon%x = amr_grid%xmin + amr_grid%xrange*u_c1
       photon%y = amr_grid%ymin + nudge
       photon%z = amr_grid%zmin + amr_grid%zrange*u_c2
       photon%kx = sinm*cphi;  photon%ky =  mu;  photon%kz = sinm*sphi
       photon%snx = 0.0_wp;  photon%sny =  1.0_wp;  photon%snz = 0.0_wp
    case (5)   ! +z face, inward normal (0,0,-1)
       photon%x = amr_grid%xmin + amr_grid%xrange*u_c1
       photon%y = amr_grid%ymin + amr_grid%yrange*u_c2
       photon%z = amr_grid%zmax - nudge
       photon%kx = sinm*cphi;  photon%ky = sinm*sphi;  photon%kz = -mu
       photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz = -1.0_wp
    case (6)   ! -z face, inward normal (0,0,+1)
       photon%x = amr_grid%xmin + amr_grid%xrange*u_c1
       photon%y = amr_grid%ymin + amr_grid%yrange*u_c2
       photon%z = amr_grid%zmin + nudge
       photon%kx = sinm*cphi;  photon%ky = sinm*sphi;  photon%kz =  mu
       photon%snx = 0.0_wp;  photon%sny = 0.0_wp;  photon%snz =  1.0_wp
    end select
  end subroutine emit_external_rec_qmc

  !--- isotropic external field entering a bounding sphere (matches
  !--- emit_external_sph): u_cost/u_saz -> uniform entry point on the sphere,
  !--- u_mu -> Lambert incidence mu = sqrt(u_mu), u_phi -> incidence azimuth.
  subroutine emit_external_sph_qmc(photon, u_mu, u_phi, u_cost, u_saz)
    use octree_mod, only : amr_grid
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp),     intent(in)    :: u_mu, u_phi, u_cost, u_saz
    real(kind=wp) :: cost, sint, phi, mu, sinm, cphi, sphi, nudge
    real(kind=wp) :: xc, yc, zc, rhx, rhy, rhz
    real(kind=wp) :: tx, ty, tz, bx, by, bz
    xc = 0.5_wp*(amr_grid%xmin + amr_grid%xmax)
    yc = 0.5_wp*(amr_grid%ymin + amr_grid%ymax)
    zc = 0.5_wp*(amr_grid%zmin + amr_grid%zmax)
    cost = 2.0_wp*u_cost - 1.0_wp           ! uniform point on the unit sphere
    sint = sqrt(1.0_wp - cost*cost)
    phi  = twopi*u_saz
    rhx = sint*cos(phi);  rhy = sint*sin(phi);  rhz = cost   ! outward radial
    photon%x = xc + par%rmax*rhx
    photon%y = yc + par%rmax*rhy
    photon%z = zc + par%rmax*rhz
    !--- orthonormal frame (t,b) perpendicular to the inward normal -rhat.
    call ortho_frame(-rhx, -rhy, -rhz, tx, ty, tz, bx, by, bz)
    mu   = sqrt(u_mu)
    sinm = sqrt(1.0_wp - mu*mu)
    phi  = twopi*u_phi
    cphi = cos(phi);  sphi = sin(phi)
    photon%kx = -mu*rhx + sinm*(cphi*tx + sphi*bx)
    photon%ky = -mu*rhy + sinm*(cphi*ty + sphi*by)
    photon%kz = -mu*rhz + sinm*(cphi*tz + sphi*bz)
    photon%from_external = .true.
    photon%snx = -rhx;  photon%sny = -rhy;  photon%snz = -rhz   ! inward normal
    !--- cube media: nudge strictly inside the sphere.  A clump medium starts
    !--- the packet on r = rmax itself: its walks take r = rmax with an inward
    !--- direction as inside, and a shift could carry the packet past a small
    !--- clump tangent to the boundary and changes the impact parameter of
    !--- an oblique ray.
    if (.not. amr_grid%clump) then
       nudge = 1.0e-6_wp * min(amr_grid%xrange, amr_grid%yrange, amr_grid%zrange)
       photon%x = photon%x - nudge*rhx
       photon%y = photon%y - nudge*rhy
       photon%z = photon%z - nudge*rhz
    end if
  end subroutine emit_external_sph_qmc

  !=========================================================================
  ! Orthonormal frame: given a unit vector n = (nx,ny,nz), return two unit
  ! vectors t, b that complete a right-handed orthonormal basis (t, b, n).
  ! The seed axis is the coordinate axis most orthogonal to n (stable).
  !=========================================================================
  subroutine ortho_frame(nx, ny, nz, tx, ty, tz, bx, by, bz)
    implicit none
    real(kind=wp), intent(in)  :: nx, ny, nz
    real(kind=wp), intent(out) :: tx, ty, tz, bx, by, bz
    real(kind=wp) :: inv
    if (abs(nx) <= abs(ny) .and. abs(nx) <= abs(nz)) then
       tx = 0.0_wp;  ty = nz;  tz = -ny          ! t = n x x_hat
    else if (abs(ny) <= abs(nz)) then
       tx = -nz;  ty = 0.0_wp;  tz = nx          ! t = n x y_hat
    else
       tx = ny;  ty = -nx;  tz = 0.0_wp          ! t = n x z_hat
    end if
    inv = 1.0_wp / sqrt(tx*tx + ty*ty + tz*tz)
    tx = tx*inv;  ty = ty*inv;  tz = tz*inv
    bx = ny*tz - nz*ty                           ! b = n x t (unit)
    by = nz*tx - nx*tz
    bz = nx*ty - ny*tx
  end subroutine ortho_frame

end module ion_band_mod
