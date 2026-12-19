! MoCHII: copied from MoCafe_v2.00/src/define.f90 (2026-07-11)
module define
  use, intrinsic :: iso_fortran_env, only: real32, real64, real128, int32, int64
  use, intrinsic :: iso_c_binding,   only: c_double
public
private :: c_expm1, c_log1p

!! kind parameter for single and double precision (6 and 15 significant decimal digits)
!! precision of 32-, 64-, and 128-bit reals
!  integer, parameter :: sp = selected_real_kind(6, 37)
!  integer, parameter :: dp = selected_real_kind(15, 307)
!  integer, parameter :: qp = selected_real_kind(33, 4931)
!! precision of 32-, 64- bit integers
!  integer, parameter :: i4b = selected_int_kind(r=9)
!  integer, parameter :: i8b = selected_int_kind(r=18)
  integer, parameter :: sp  = real32
  integer, parameter :: dp  = real64
  integer, parameter :: qp  = real128
  integer, parameter :: i4b = int32
  integer, parameter :: i8b = int64
  !--- length of every file-path string: the path inputs of params_type and
  !--- the buffers that hold or build paths.  The inherited 128 characters
  !--- truncated longer paths silently (a restart gate looked for '.../co');
  !--- cfitsio opens names up to FLEN_FILENAME = 1025, HDF5 has no limit.
  integer, parameter :: PATH_LEN = 512

! working precision
! Note that (1) iwp (integer working precision) applies only to seed of KISS random number generator.
!           (2) nphotons is always 64-bit integer.
!           (3) other integer variables are always 32-bit integers.
!  integer, parameter :: wp  = sp
!  integer, parameter :: iwp = i4b
  integer, parameter :: wp  = dp
  integer, parameter :: iwp = i8b

! numerical values
  real(kind=wp), parameter :: pi      = 3.141592653589793238462643383279502884197_wp
  real(kind=wp), parameter :: twopi   = 6.283185307179586476925286766559005768394_wp
  real(kind=wp), parameter :: fourpi  = 12.56637061435917295385057353311801153679_wp
  real(kind=wp), parameter :: halfpi  = pi/2.0_wp
  real(kind=wp), parameter :: sqrttwo = sqrt(2.0_wp)

! conversion factor (radian to degree, degree to radian)
  real(kind=wp), parameter :: rad2deg = 180.0_wp/pi
  real(kind=wp), parameter :: deg2rad = pi/180.0_wp

! speed of light in km/s
  real(kind=wp), parameter :: speedc  = 2.99792458e5_wp

! h_planck = Planck's constant in m^2 kg/s (exact, SI 2019)
! massH    = Hydrogen mass in kg
  real(kind=wp), parameter :: h_planck = 6.62607015e-34_wp
  real(kind=wp), parameter :: massH    = 1.6737236e-27_wp
  real(kind=wp), parameter :: g0       = h_planck/massH

! distances: au exact by IAU 2012 Resolution B2; pc = (648000/pi) au by
! IAU 2015 Resolution B2
  real(kind=wp), parameter :: au2cm  = 1.495978707e13_wp
  real(kind=wp), parameter :: pc2cm  = 3.0856775814913673e18_wp
  real(kind=wp), parameter :: kpc2cm = pc2cm * 1e3_wp
  real(kind=wp), parameter :: ang2m  = 1.0e-10_wp
  real(kind=wp), parameter :: ang2km = 1.0e-13_wp
  real(kind=wp), parameter :: um2m   = 1.0e-6_wp
  real(kind=wp), parameter :: um2km  = 1.0e-9_wp

! MoCHII: cgs constants for the ionizing band and gas microphysics
  real(kind=wp), parameter :: h_planck_cgs = 6.62607015e-27_wp   ! erg s
  real(kind=wp), parameter :: clight_cgs   = 2.99792458e10_wp    ! cm/s
  real(kind=wp), parameter :: ev2erg       = 1.602176634e-12_wp  ! erg/eV
  !--- h c from the exact SI 2019 values of h, c and e:
  !--- 1.239841984332e-4 eV cm = 1.239841984332 eV um = 12398.41984332 eV Angstrom
  real(kind=wp), parameter :: hc_ergcm     = h_planck_cgs*clight_cgs ! erg cm
  real(kind=wp), parameter :: hc_eVcm      = hc_ergcm/ev2erg     ! eV cm
  real(kind=wp), parameter :: hc_eVum      = 1.0e4_wp*hc_eVcm    ! eV um
  real(kind=wp), parameter :: hc_evAng     = 1.0e8_wp*hc_eVcm    ! eV Angstrom
  real(kind=wp), parameter :: kboltz_cgs   = 1.380649e-16_wp     ! erg/K
  real(kind=wp), parameter :: me_cgs       = 9.1093837015e-28_wp ! g, electron mass
  real(kind=wp), parameter :: eth_HI       = 13.598_wp           ! eV, H I ionization threshold
  real(kind=wp), parameter :: eth_HeI      = 24.587_wp           ! eV, He I
  real(kind=wp), parameter :: eth_HeII     = 54.416_wp           ! eV, He II
  !--- He I 2^3S photoionization edge as sigma_3 is evaluated: the first
  !--- SIGMA3A coefficient of data/atomic/hei_metastable.txt (Norcross 1971
  !--- fit threshold; hei_metastable_mod checks that the file agrees).  The
  !--- NIST value, IP(He) - E(2^3S) = 24.587 - 19.820 = 4.7677 eV, is the one
  !--- the Phi_3 heating uses; the fit's edge sits 0.012 eV above it.  Sets the
  !--- default FUV floor par%efuv_min when the 2^3S population is used.
  real(kind=wp), parameter :: E_HEI_23S_SIGMA_EDGE = 4.78_wp       ! eV

! dust mass per hydrogen nuclei (g/H)
  real(kind=wp), parameter :: h2dust = 1.87e-26_wp

! kappa_v : dust extinction cross-section (cm^2/g) at V-band
  real(kind=wp), parameter :: kappa_v = 25992.6_wp

! maximum number of observers
  integer, parameter :: MAX_OBSERVERS = 181

! maximum number of stellar source components (multi-population SED)
  integer, parameter :: MAX_SRC = 16
  integer, parameter :: MAX_METAL_ELEMENTS = 11
  integer, parameter :: MAX_ION_STAGES = 7
  integer, parameter :: MAX_METAL_TRANSITIONS = MAX_METAL_ELEMENTS*(MAX_ION_STAGES-1)

! tinest = the smallest positive number
! eps    = the least positive number
!          that added to 1 returns a number that is greater than 1
! hugest = the hugest positive number
  real(kind=wp), parameter :: tinest = tiny(0.0_wp)
  real(kind=wp), parameter :: eps    = epsilon(0.0_wp)
  real(kind=sp), parameter :: eps_sp = epsilon(0.0_sp)
  real(kind=dp), parameter :: eps_dp = epsilon(0.0_dp)
  real(kind=wp), parameter :: hugest = huge(1.0_wp)

! define NaN
  real(real64),  parameter :: nan64 = transfer(-2251799813685248_int64, 1._real64)
  real(real32),  parameter :: nan32 = transfer(-4194304_int32, 1._real32)

! Ionizing packet physics evaluated once at the packet energy and reused
! across every crossed leaf.  The fixed metal capacity MAX_METAL_TRANSITIONS
! = 66 holds stages I-VII of all 11 metal elements.
  type ion_packet_physics_type
     real(kind=wp) :: energy_eV = 0.0_wp
     real(kind=wp) :: sigma_HI = 0.0_wp
     real(kind=wp) :: sigma_HeI = 0.0_wp
     real(kind=wp) :: sigma_HeII = 0.0_wp
     integer       :: n_metal = 0
     real(kind=wp) :: sigma_metal(MAX_METAL_TRANSITIONS) = 0.0_wp
     !--- photoheating coefficient of each transition, sum over the absorbing
     !--- subshells of sigma_s (1 - E_th,s/E) [cm^2] (species_cross_section)
     real(kind=wp) :: heat_metal(MAX_METAL_TRANSITIONS) = 0.0_wp
     !--- dust optics at the packet energy relative to the reference
     !--- extinction, split into the model's non-PAH (1) and PAH (2) grains;
     !--- dust_g = (<cos> of all grains, of the non-PAH, of the PAH).  A leaf
     !--- combines them with its own grain mix (ion_packet_dust_optics).
     real(kind=wp) :: dust_abs(2) = 0.0_wp
     real(kind=wp) :: dust_sca(2) = 0.0_wp
     real(kind=wp) :: dust_g(3) = 0.0_wp
  end type ion_packet_physics_type

! photon type
  type photon_type
     real(kind=wp) :: x,y,z
     real(kind=wp) :: kx,ky,kz
     real(kind=wp) :: nx,ny,nz
     real(kind=wp) :: mx,my,mz
     integer       :: icell,jcell,kcell
     integer       :: icell_amr   = 0    ! current leaf index (0 = unknown/outside; in a clump medium 0 = between clumps)
     integer       :: nscatt
     real(kind=wp) :: wgt
     logical       :: inside
     real(kind=wp) :: albedo, hgg
     !--- SED (multi-wavelength) mode: wavelength bin index, wavelength [um],
     !--- and the grey-rescaling factor s_ext = C_ext(lambda)/C_ext(lambda_ref).
     !--- s_ext = 1 in monochromatic mode (keeps the mono path bit-identical).
     integer       :: il     = 0
     real(kind=wp) :: lambda = 0.0_wp
     real(kind=wp) :: s_ext  = 1.0_wp
     !--- MoCHII: ionizing-band frequency bin index (0 = not an ionizing
     !--- photon).  Purely the diagnostic output-bin label of energy_eV: it
     !--- addresses the ionizing-band spectral tally and nothing else.  The grey s_ext
     !--- rescale does not apply in the ionizing band.
     integer       :: inu    = 0
     !--- Physical ionizing-packet energy [eV], sampled from the emitting
     !--- component's own spectrum (source) or emission channel (diffuse).
     !--- This is the transported quantity: every cross section, rate, and
     !--- heating coefficient the packet scores is evaluated at it.
     real(kind=wp) :: energy_eV = 0.0_wp
     type(ion_packet_physics_type) :: ionphys
     !--- physical luminosity carried by the packet [erg/s], used by the
     !--- energy (J_lambda) tally so stellar and dust-emission photons with
     !--- different packet energies combine correctly (1.0 in mono mode).
     real(kind=wp) :: Lpacket = 1.0_wp
     !--- MoCHII: where the ionizing-band packet came from, for the absorption
     !--- ledger (par%absorption_ledger): 0 the stellar ionizing band, 1-8 the
     !--- diffuse channel (diffuse_mod), 9 the stellar band below eion_min.
     integer       :: source_channel = 0
     !--- MoCHII: the source_channel the packet had at its launch.  It is
     !--- never relabeled: under par%diffuse_launch = 'absorption_reemission'
     !--- a re-emitted packet takes the new channel in source_channel and
     !--- keeps its root here (set by raytrace_amr_mod::transport_ion_packet).
     integer       :: root_channel = 0
     !--- MoCHII: interactions since the launch (dust scatterings and
     !--- re-emissions at a gas absorption), counted by transport_ion_packet.
     !--- A sampled flight scores its path segments when it is positive, so
     !--- the forced first flight (nevent = 0) is not scored and every later
     !--- flight is scored once.  nscatt counts the dust scatterings alone.
     integer       :: nevent = 0
     !--- MoCHII: entry-surface inward normal and origin flag, used ONLY by
     !--- the direct peel of external-field packets.  A Lambert-emitted
     !--- external packet peels a direct contribution weighted by
     !--- max(k_obs . snx, 0)/pi (cos of the observer direction against the
     !--- inward normal), not the isotropic 1/(4 pi) of a point/diffuse source.
     real(kind=wp) :: snx = 0.0_wp, sny = 0.0_wp, snz = 1.0_wp
     logical       :: from_external = .false.
     !--- MoCHII: the packet's own label, set at emission in main.f90.
     !--- id is the GLOBAL launch index (counting from 1) within its stream,
     !--- and istream says which loop emitted it, using the same numbering as
     !--- qmc_mod (QMC_STREAM_STELLAR = 1, QMC_STREAM_DIFFUSE = 2, and
     !--- QMC_STREAM_FUV = 3 for the FUV packets of par%fuv_sampling =
     !--- 'separate'), so the pair (id, istream) is a unique packet label: the
     !--- stellar, FUV and diffuse loops each run their own counter and would
     !--- otherwise collide.
     !--- Nothing in the transport reads them yet.  They exist so that a
     !--- routine deep in a packet history can identify its own photon without
     !--- threading the loop index through every call signature -- the
     !--- prerequisite for reserving quasi-random dimensions for scattering
     !--- orders, and for a counter-based generator keyed by (id, istream),
     !--- which would make a scattering run reproducible across MPI task
     !--- counts (today only the launch is task-count independent).
     integer(kind=int64) :: id      = 0
     integer             :: istream = 0
     ! Stokes parameters
     real(kind=wp) :: I,Q,U,V
  end type photon_type

! cylindrical grid type
! nr, np, nz          - number of cells
! rface, pface, zface - locations of cell faces
! opacity             - opacity per unit length
  type grid_type
     integer :: nx,ny,nz
     integer :: i0 = 0, j0 = 0, k0 = 0
     real(kind=wp) :: rmax
     real(kind=wp) :: xmin,xmax,xrange
     real(kind=wp) :: ymin,ymax,yrange
     real(kind=wp) :: zmin,zmax,zrange
     real(kind=wp) :: dx,dy,dz
     real(kind=wp), pointer :: xface(:)      => null()
     real(kind=wp), pointer :: yface(:)      => null()
     real(kind=wp), pointer :: zface(:)      => null()
     real(kind=wp), pointer :: rhokap(:,:,:) => null()
  end type grid_type

! input parameters
  type params_type
     integer(kind=int64) :: nphotons   = 1e5
     integer             :: nprint     = 1e7
     real(kind=wp)       :: no_photons = 1e5
     !--- FUV packets launched per transport pass when par%add_fuv and
     !--- par%fuv_sampling = 'separate' (below); nphotons_fuv is its 64-bit
     !--- copy, as nphotons is of no_photons.  Default when the input leaves
     !--- it out: no_photons/4, so the FUV extension costs a quarter of the
     !--- ionizing launch whatever the source's FUV share is -- or no_photons
     !--- when no source has ionizing luminosity (an FUV-only field), where
     !--- the FUV packets are all the run has (resolved in ion_band_mod once
     !--- the band luminosities are known).  With launch_sequence =
     !--- 'sobol' a power of 2 is preferable, as for no_photons: the FUV
     !--- packets are a Sobol prefix of their own stream, balanced at every
     !--- power of 2.
     !--- (2.5e4 is the default no_photons/4; setup replaces it by that rule
     !--- whenever the input leaves the item out.)
     real(kind=wp)       :: no_photons_fuv = 2.5e4_wp
     integer(kind=int64) :: nphotons_fuv   = 25000_int64
     real(kind=wp)       :: no_print   = 1e7
     integer       :: iseed        = 0
     !--- photon launch sequence: 'sobol' (default since 2026-09-25; the
     !--- inputs written before then pin 'random') or 'random' (Mersenne
     !--- Twister).  'sobol' is an Owen-scrambled Sobol launch: it draws
     !--- the launch of every source packet -- energy, source and position,
     !--- direction; point, multiple, slab and external sources alike -- on
     !--- one stream, and the launch of the diffuse (recombination) packets
     !--- on a second, decorrelated stream (ionizing_field_mod); the draws
     !--- made during transport (dust scattering) stay on the Mersenne
     !--- Twister.  qmc_seed selects the scramble; a different seed is an
     !--- independent replicate.  qmc_seed <= 0 (the default) draws the
     !--- seed at random on rank 0 (read_input, setup.f90); the drawn value
     !--- replaces qmc_seed, is written to the log and to the QMCSEED
     !--- keyword, and reproduces the run when it is set in the input.
     character(len=16) :: launch_sequence = 'sobol'
     integer           :: qmc_seed        = 0
     !--- Relative integration tolerance for the continuous Planck source CDF
     !--- (tabulated linear spectra are integrated/inverted analytically).
     real(kind=wp)     :: source_cdf_tol  = 1.0e-8_wp
     !--- Source luminosity [erg/s] of a lone internal point source, on the
     !--- integral named by par%luminosity_reference (the ionizing segment by
     !--- default).  Sentinel -999 = unset: setup maps it to 1.0 unless every
     !--- internal source has a physical-type (par%spectrum_type /= 'shape_ev')
     !--- file spectrum, whose luminosity is then DERIVED from the file.  With
     !--- two or more components the scales are src_lum (below): an unset
     !--- src_lum set is the equal split of this value for 'shape_ev'/Planck
     !--- spectra, and one point plus an external field takes src_lum(1) =
     !--- this value when src_lum(1) is unset.  The slab and the external
     !--- field have their own scales and do not read it.  The value written
     !--- as TOT_LUM is, after ion_setup:
     !---   'full_spectrum': sum over the internal sources of the full-
     !---       spectrum luminosity (each scale, or the file integral when
     !---       derived), sum(source_luminosity(3,:));
     !---   otherwise, every src_lum set (nsource >= 2): sum(src_lum);
     !---   otherwise, left unset with every internal source a physical-type
     !---       file (derived): the band total carried by the packets of ALL
     !---       components (ion_Ltot: the FUV part with add_fuv and an
     !---       external field included);
     !---   otherwise: the value given, or 1.0 when unset.
     real(kind=wp) :: luminosity   = -999.0_wp
     !--- Reference integral for internal-source luminosity and src_lum.
     !--- full_spectrum: entire input table, or 0 < E < infinity for Planck.
     !--- This does not extend the photon transport energy range.
     character(len=32) :: luminosity_reference = 'ionizing_band'
     real(kind=wp) :: tauhomo      = -999.0
     real(kind=wp) :: taumax       = -999.0
     real(kind=wp) :: lambda0      = 6563.0_wp
     !--- grid geometry parameters
     character(len=128) :: geometry = ''
     logical       :: xyz_symmetry    = .false.
     logical       :: xy_periodic     = .false.
     logical       :: z_symmetry      = .false.
     logical       :: sightline_tau   = .false.
     integer       :: nx   = 1
     integer       :: ny   = 1
     integer       :: nz   = 11
     real(kind=wp) :: xmax = 1.0_wp
     real(kind=wp) :: ymax = 1.0_wp
     real(kind=wp) :: zmax = 1.0_wp
     !--- to simulate spherical geometry
     integer       :: nr   = -999
     real(kind=wp) :: rmax = -999.0
     real(kind=wp) :: rmin = 0.0
     !real(kind=wp) :: rsource = 0.0_wp
     !--- MoCHII gas-density model applied to the leaf grid (both 'car' and
     !--- 'amr'): par%nH_const >= 0 overrides every leaf's nH with a uniform
     !--- value [cm^-3]; par%rmax > 0 zeroes nH outside radius rmax (sphere),
     !--- and par%rmin > 0 zeroes nH inside rmin (spherical shell).  Radii are
     !--- in par%distance_unit.  nH_const < 0 keeps the file/column density.
     real(kind=wp) :: nH_const = -1.0_wp
     !--- continuum parameters
     real(kind=wp) :: source_zscale          = nan64
     !--- radial scale length of an 'exponential' stellar disk source; when set,
     !--- x,y are drawn radially exponential (r ~ r*exp(-r/source_rscale))
     !--- instead of uniform over the plane.
     real(kind=wp) :: source_rscale          = nan64
     real(kind=wp) :: density_zscale         = nan64
     real(kind=wp) :: density_rscale         = nan64
     real(kind=wp) :: density_powerlaw_index = nan64
     !--- disk vertical profile ('exp' = exp(-|z|/zscale), 'sech' = sech^2(z/zscale))
     !--- and logarithmic spiral modulation (1 + spiral_amp*sin(m*(ln r/tan(pitch)-phi)))
     !--- applied to the cylinder dust density and to 'exp_spiral' disk sources.
     !--- spiral_m = 0 disables the arms.
     character(len=8)  :: density_zprofile = 'exp'
     integer           :: spiral_m         = 0
     real(kind=wp)     :: spiral_pitch     = 15.0_wp    ! pitch angle [deg]
     real(kind=wp)     :: spiral_amp       = 0.5_wp     ! spiral amplitude
     real(kind=wp) :: distance2cm          = kpc2cm
     character(len=128) :: distance_unit   = 'kpc'
     character(len=128) :: source_geometry = 'point'
     character(len=PATH_LEN) :: base_name       = ''
     character(len=PATH_LEN) :: out_file        = ''
     integer            :: out_bitpix      = -32
     logical            :: out_bitpix_force = .false.   ! .true. = keep out_bitpix, skip the float32->float64 auto-promote
     character(len=8)   :: file_format     = 'hdf5'
     !--- location of a point source.
     real(kind=wp) :: xs_point = 0.0_wp
     real(kind=wp) :: ys_point = 0.0_wp
     real(kind=wp) :: zs_point = 0.0_wp
     !--- band-integrated mean intensity J [erg s^-1 cm^-2 sr^-1] of the
     !--- isotropic external radiation field.  The external field is ON when
     !--- ext_intensity > 0 and COMPOSES with the internal point sources
     !--- (par%nsource); the entering ionizing-band power is pi*J*A_surface.
     real(kind=wp) :: ext_intensity = -1.0_wp
     !--- external-field entry geometry: 'rec' = through the box faces,
     !--- 'sph' = through a bounding sphere of radius par%rmax (needs rmax>0).
     character(len=8)   :: ext_geometry  = 'rec'
     !--- external-field spectrum: a 2-column file (E[eV], L_E) if nonblank,
     !--- else a Planck function at ext_tstar (K) if > 0, else the global
     !--- source spectrum (par%ion_spectrum / par%tstar).
     real(kind=wp)      :: ext_tstar     = -999.0_wp
     character(len=PATH_LEN) :: ext_spectrum  = ''
     !--- par%spectrum_type sets the COLUMN UNITS of every spectrum file slot
     !--- (par%ion_spectrum, par%src_spectrum_file, par%ext_spectrum):
     !---   'shape_ev' col1 E [eV] ascending, col2.. arbitrary (renormalized);
     !---   'per_ev'   col1 E [eV],      col2.. L_E or J_E     [.../eV];
     !---   'per_hz'   col1 nu [Hz],     col2.. L_nu or J_nu   [.../Hz];
     !---   'per_ang'  col1 lambda [A],  col2.. L_lam or J_lam [.../A];
     !---   'per_um'   col1 lambda [um], col2.. L_lam or J_lam [.../um].
     !--- Internal file slots carry luminosity densities L, par%ext_spectrum
     !--- carries intensity densities J.  A physical type is ABSOLUTE: bin
     !--- luminosities come from the file integral directly (rescaled only when
     !--- the scale par%luminosity / src_lum(i) / ext_intensity is set), while
     !--- 'shape_ev' keeps the legacy renormalize-to-scale behavior.
     !--- 'shape_ev' = an arbitrary-scaled density per eV on an E [eV] grid; for a
     !--- shape tabulated in wavelength or frequency, use the matching per_* type
     !--- and set the scale parameter (the file is then rescaled to it), so the
     !--- E^2 Jacobian is applied by the type conversion.  The eV in the name
     !--- is what distinguishes it from MoCafe's 'shape', which reads col1 as
     !--- lambda [um]: a MoCafe input carried over here is rejected by name
     !--- instead of being read as a different spectrum.
     character(len=16)  :: spectrum_type = 'shape_ev'
     !--- par%ext_spectrum may instead name a built-in analytic ISRF preset
     !--- (FUV-only, needs par%add_fuv; par%spectrum_type does not apply):
     !--- 'draine' (Draine 1978), 'habing' (Draine shape / 1.71), 'mathis'
     !--- (Mathis, Mezger & Panagia 1983).  par%ext_scale multiplies a preset.
     real(kind=wp)      :: ext_scale     = 1.0_wp
     !--- Plane-parallel slab illumination (par%source_geometry = 'slab', needs
     !--- par%xy_periodic).  Light enters the top (+z) and/or bottom (-z) face;
     !--- each face is a collimated beam at incidence angle theta or an isotropic
     !--- (Lambert) field, with its own source strength.  The horizontal-face
     !--- flux F_z (= mu*F_n for a beam, mu=cos theta; = pi*I for isotropic) is
     !--- the sole normalization: L = F_z * A_zface sets the packet weight and
     !--- every result per unit volume is independent of the tile area.  The spectrum
     !--- is the global one (par%tstar / par%ion_spectrum).
     character(len=8)   :: slab_faces    = 'top'    ! 'top' | 'bottom' | 'both'
     character(len=16)  :: slab_top_mode = 'beam'   ! 'beam' | 'isotropic'
     character(len=16)  :: slab_bot_mode = 'beam'
     real(kind=wp)      :: slab_top_theta = 0.0_wp  ! [deg] incidence from the inward normal
     real(kind=wp)      :: slab_bot_theta = 0.0_wp
     real(kind=wp)      :: slab_top_phi   = 0.0_wp  ! [deg] beam azimuth
     real(kind=wp)      :: slab_bot_phi   = 0.0_wp
     real(kind=wp)      :: slab_top_source = 0.0_wp ! I [erg/s/cm^2/sr] (iso) or F_n [erg/s/cm^2] (beam)
     real(kind=wp)      :: slab_bot_source = 0.0_wp
     integer            :: slab_nmu       = 20      ! emergent I(mu) boundary bins
     !--- master-slave algorithm.  There is deliberately no shared-memory switch
     !--- here.  A global one was tried and dropped: ranks accumulate into the
     !--- tally arrays, so placing those in one MPI shared window races.  Which
     !--- arrays are shared is therefore fixed at the allocation site, where the
     !--- read-only structure (octree connectivity, Cartesian face and opacity
     !--- arrays) calls allocate_shared directly for one copy per node.
     !--- use_master_slave selects how the ionizing-band photon indices are
     !--- split over the ranks (photon_schedule_mod): .false. = static cyclic,
     !--- .true. = rank 0 serves batches of num_send_at_once on demand.  On
     !--- hii40_bench at 70 ranks that takes the transport pass from a median
     !--- 52.1 s to 43.4 s (+20%), against the +29% upper bound the harmonic
     !--- mean predicts in md/MPI_LOAD_BALANCE_2026-08-02.md.
     !--- MoCafe defaults it .true.; MoCHII keeps .false. because under
     !--- launch_sequence = 'random' (which the recorded gates pin) the
     !--- schedule also selects which rank draws which packet, i.e. the
     !--- realization, so those gates would move.  Under 'sobol' (the default)
     !--- the two schedules transport the same packet set and differ only by
     !--- summation order.
     integer       :: num_send_at_once   = 10000
     logical       :: use_master_slave   = .false.
     logical       :: use_reduced_wgt    = .true.
     !--- Dust-related parameters
     real(kind=wp) :: hgg           = 0.6761_wp
     real(kind=wp) :: albedo        = 0.3253_wp
     !--- Reference extinction of the run's grains, C_ext/H at lambda_ref
     !--- [cm^2 per H].  Every leaf's grey opacity is n_dust times this per
     !--- code length, so it is a property of the grains named by dust_model
     !--- (or of the table ion_dust_kext names) rather than an independent
     !--- choice.  NEGATIVE (the default) = take it from those grains, which is
     !--- what gas_opacity_mod::dust_reference_extinction does before the grid
     !--- is built; the run prints the value it took.  A positive value is
     !--- taken as given -- for reproducing a published normalization, say --
     !--- and the run then prints it beside the grains' own number with the
     !--- ratio, and says so when they differ by more than 1%.  A run with
     !--- ion_add_dust = .false. carries no grains in the band and resolves a
     !--- negative value to 0.
     real(kind=wp) :: cext_dust     = -1.0_wp
     logical       :: use_stokes    = .true.
     character(len=PATH_LEN) :: scatt_mat_file = ''
     !--- SED (multi-wavelength) mode.  When
     !--- use_sed = .true., a single run transports photons over a log-spaced
     !--- wavelength grid [lambda_min, lambda_max] (um) with nlambda bins.
     !--- Dust properties C_ext/albedo/g vs lambda are read from kext_file
     !--- (e.g. SEDust calc_kext_astrodust.x output: lambda, albedo, <cos>,
     !--- C_ext/H columns; '#' comments).  The source spectrum is either a
     !--- 2-column file source_spectrum (lambda[um], L_lambda[arb]) or a
     !--- Planck function with temperature tstar (K).  The grid opacity and
     !--- par%taumax/tauhomo refer to the reference wavelength lambda_ref.
     logical            :: use_sed         = .false.
     integer            :: nlambda         = 128
     real(kind=wp)      :: lambda_min      = 0.0912_wp
     real(kind=wp)      :: lambda_max      = 2000.0_wp
     real(kind=wp)      :: lambda_ref      = 0.55_wp
     character(len=PATH_LEN) :: kext_file       = ''
     character(len=PATH_LEN) :: source_spectrum = ''
     real(kind=wp)      :: tstar           = -999.0_wp
     !--- MoCafe's switch of its J_lambda(cell) tally (<base>_jlam.<ext>).
     !--- MoCHII has no such tally; the key is kept so a MoCafe input parses,
     !--- and setup_mod::refuse_unused_mocafe_items refuses it when set.
     logical            :: save_jlam       = .false.
     !--- dust thermal emission via the SEDust library (Mode 1, Lucy
     !--- 1999; non-iterative first version).  Requires use_sed + save_jlam.
     !--- par%luminosity must be the physical stellar luminosity in erg/s for
     !--- absolute dust temperatures.  Writes '<base>_dustsed.<ext>'.
     logical            :: use_dustemis     = .false.
     !--- dust emission method: 'lucy' = Lucy 1999 + SEDust (equilibrium +
     !--- stochastic + PAH; iterable); 'bw01' = Bjorkman & Wood 2001 immediate
     !--- reemission (approximate, equilibrium mixture-mean opacity, no PAH).
     character(len=8)   :: dust_emission_method = 'lucy'
     !--- The grain population, which fixes BOTH the transport cross sections
     !--- and the emission (grain_model_mod), so naming it is the whole dust
     !--- physics of a run:
     !---   'astrodust' Hensley & Draine (2023) single composite grain + PAHs,
     !---               b/a = 1.4 oblate spheroids on the DH21 dielectric
     !---               function (the default);
     !---   'dl07'      Draine & Li (2007) astrosilicate + carbonaceous grains
     !---               + PAHs, on the WD01 size distribution;
     !---   'mrn'       Mathis, Rumpl & Nordsieck (1977) graphite + silicate
     !---               a^-3.5 power law over 0.005-0.25 um, Mie on the D03
     !---               dielectric functions.  It has NO PAH component -- its
     !---               smallest grain is a 50 A graphite sphere -- so a run on
     !---               it carries no aromatic features and f_ion_pah has
     !---               nothing to weight;
     !---   'zubko'     Zubko, Dwek & Arendt (2004) BARE-GR-S, on that model's
     !---               own ZDA optics tables.
     !--- SEDust also builds 'themis' and 'g18d', whose wavelength axis stops at
     !--- 31 eV and cannot cover the transported band, so MoCHII does not offer
     !--- them.
     character(len=16)  :: dust_model   = 'astrodust'
     !--- SEDust data directory: the ONE directory build_dust resolves
     !--- everything the named dust_model needs from, including the shared
     !--- material data SEDust used to open relative to its own sed/ directory.
     !---   <sed_data_dir>/<dust_model>/sedust_<dust_model>.h5
     !---        the model's optics -- wavelength axis, cross-section tables and
     !---        size-integrated extinction curve (/kext) in one file;
     !---   <sed_data_dir>/dielectric/
     !---        the optical constants and PAH cross sections the optics are
     !---        computed on, shared by the models;
     !---   <sed_data_dir>/zubko/ZDA_BARE_GR_S_Config.dat
     !---        the ZDA component definition, for dust_model = 'zubko'.
     !--- Blank (default) = auto-resolve to <executable dir>/SEDust/data at run
     !--- time (see read_input), so a fresh checkout works from any working
     !--- directory.  A path set here is taken as given: absolute, or relative
     !--- to the directory the run is launched from.
     character(len=PATH_LEN) :: sed_data_dir     = ''
     integer            :: sed_NT           = 200
     real(kind=wp)      :: sed_Tlo          = 2.7_wp
     real(kind=wp)      :: sed_Thi          = 5.0e3_wp
     !--- DL07 (Draine & Li 2007; dust_model='dl07') is built from its own
     !--- product under sed_data_dir, on its own wavelength axis.
     !--- sed_dl07_sdindex = WD01 size-distribution index (7 = MW R_V=3.1,
     !--- b_C=6e-5); sed_dl07_uisrf = reference radiation-field scaling U
     !--- (1 = MMP83 diffuse ISM), the field its PAH ionization balance is
     !--- computed at.  Both are ignored by the other models.
     integer            :: sed_dl07_sdindex = 7
     real(kind=wp)      :: sed_dl07_uisrf   = 1.0_wp
     !--- Precomputed size-integrated extinction curve (lambda, albedo, <cos>,
     !--- C_ext/H, C_abs/H, C_sca/H) that SEDust interpolates onto the model
     !--- wavelength grid to give the transport its cross sections.  Blank
     !--- (default) = /kext of the named dust_model's own product
     !--- (<sed_data_dir>/<dust_model>/sedust_<dust_model>.h5), written from the
     !--- same optics the model is built on and spanning its whole wavelength
     !--- axis.  Naming a file here overrides it, and that file must have been
     !--- computed from the same model and size distribution the emission uses,
     !--- which is what SEDust's calc_kext.x writes.  Either way the curve is
     !--- mandatory: the build fails if it cannot be read.  Taken as given:
     !--- absolute, or relative to the directory the run is launched from.
     !--- Not to be confused with ion_dust_kext, which REPLACES the served curve
     !--- with a file of its own and so leaves the emission on other grains.
     character(len=PATH_LEN) :: sed_kext         = ''
     !--- Lucy iteration for dust self-absorption (dust_emis_transport).
     !--- dust_niter = max transport passes (1 = one pass, no self-consistency
     !--- check); dust_no_photons = dust-emission packets per pass; dust_tol =
     !--- relative-change convergence on the total emitted (= absorbed)
     !--- luminosity.  An H II region is optically thin to its own infrared
     !--- (tau_IR ~ 1e-3), so successive passes change the total by the
     !--- reabsorbed fraction f, then f^2: two passes reach ~1e-6 there.
     !--- Optically thick models need more, which the change reported for each pass
     !--- measures.
     integer            :: dust_niter       = 2
     real(kind=wp)      :: dust_no_photons  = 1.0e6_wp
     real(kind=wp)      :: dust_tol         = 1.0e-3_wp
     !--- fast emission-table path: interpolate the
     !--- emission spectrum in the field-intensity scaling U over a fixed
     !--- reference shape, instead of an exact SEDust solve per cell.  Much
     !--- faster on large grids; approximate where the local spectral shape
     !--- departs from the reference (hardened fields near sources).
     logical            :: dust_fast_table  = .false.
     integer            :: dust_nU          = 40
     !--- single-temperature (equilibrium-only) SEDust solve: one mixture
     !--- equilibrium T per cell (dust_emission_single_teq).  Faster than the
     !--- full stochastic solve and gives the true Teq, but drops PAH /
     !--- stochastic-heating features.  More accurate than the B&W mixture mean.
     logical            :: dust_single_teq  = .false.
     !--- multiple internal point sources feeding the transported band.  Each
     !--- source i has its own luminosity src_lum(i) [erg/s] and position
     !--- src_x/y/z(i); packets split among the sources (and the external field)
     !--- in proportion to band luminosity.  When every src_lum is set,
     !--- par%luminosity becomes the informational total sum(src_lum) (the
     !--- 'full_spectrum' and derived cases are given at par%luminosity).
     !--- src_lum(i) is the integral named by
     !--- par%luminosity_reference: over the ionizing segment
     !--- [eion_min, eion_max) ('ionizing_band', default) or over the whole
     !--- spectrum ('full_spectrum').  Its spectrum is resolved as:
     !---   par%src_spectrum_file column i (if set) > src_tstar(i) Planck >
     !---   global par%ion_spectrum file > global par%tstar Planck.
     !--- src_tstar, src_lum and src_x/y/z are consulted on the multi-component
     !--- path (nsource >= 2, or one source plus an external field); a lone
     !--- source uses par%tstar, par%luminosity and par%xs/ys/zs_point (the
     !--- legacy scalars rule on the fast path), and setup notes src_*(1) set
     !--- there and entries beyond nsource as ignored.  setup refuses a run in
     !--- which an active component has no spectrum.
     !--- src_geometry / src_spectrum(i) / the disk-geometry parameters below are
     !--- the dust/SED source-population scaffold and are NOT consulted by the
     !--- ionizing band.
     integer            :: nsource                 = 1
     character(len=16)  :: src_geometry(MAX_SRC)   = 'point'
     real(kind=wp)      :: src_tstar(MAX_SRC)      = -999.0_wp
     character(len=PATH_LEN) :: src_spectrum(MAX_SRC)   = ''
     !--- one multi-column spectrum file for ALL internal point sources: the
     !--- first column is the abscissa of par%spectrum_type, then one column
     !--- for each source (a shape for 'shape_ev', a luminosity density for a
     !--- physical type).  Column i is normalized to src_lum(i) (column 1 of a
     !--- lone source to par%luminosity) on the integral
     !--- named by par%luminosity_reference (its ionizing segment by default,
     !--- the whole table with 'full_spectrum'); a physical-type column with
     !--- src_lum(i) unset keeps its own integral.  When nonblank it takes
     !--- priority over src_tstar / the global spectrum.  More data columns
     !--- than nsource: the first nsource are used (rank-0 note).  Fewer: the
     !--- run aborts.  The slab has no point source and refuses it; an
     !--- external-only run ignores it (rank-0 note).
     character(len=PATH_LEN) :: src_spectrum_file       = ''
     real(kind=wp)      :: src_lum(MAX_SRC)        = -999.0_wp
     real(kind=wp)      :: src_x(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_y(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_z(MAX_SRC)          = 0.0_wp
     real(kind=wp)      :: src_zscale(MAX_SRC)     = -999.0_wp
     real(kind=wp)      :: src_rscale(MAX_SRC)     = -999.0_wp
     !--- Sersic bulge (src_geometry = 'sersic'): index n, effective radius Re,
     !--- and vertical axial ratio (oblate flattening z = r*cos*axratio).
     real(kind=wp)      :: src_sersic_index(MAX_SRC) = 4.0_wp
     real(kind=wp)      :: src_reff(MAX_SRC)         = -999.0_wp
     real(kind=wp)      :: src_axial_ratio(MAX_SRC)  = 1.0_wp
     !--- boxiness exponent for 'boxy'/'bar'/'xbar' bulges (2 = ellipsoidal,
     !--- >2 = boxy, <2 = disky); src_reff sets the scale, src_sersic_index is
     !--- the 'boxy' power-law index, src_axial_ratio flattens z.
     real(kind=wp)      :: src_boxiness(MAX_SRC)     = 2.0_wp
     !--- HEALPix all-sky interior observer (Milky-Way case).  When
     !--- par%allsky = .true. the observer sits at par%allsky_x/y/z INSIDE the
     !--- grid and each event peels toward it, binned into the HEALPix pixel
     !--- (RING scheme, npix = 12*allsky_nside^2) of the incoming sky direction.
     logical            :: allsky        = .false.
     integer            :: allsky_nside  = 64       ! HEALPix nside (power of 2)
     real(kind=wp)      :: allsky_x      = 0.0_wp   ! interior observer position (code units)
     real(kind=wp)      :: allsky_y      = 0.0_wp
     real(kind=wp)      :: allsky_z      = 0.0_wp
     !--- Modified Random Walk for very optically thick cells; used
     !--- in the Lucy energy passes.  mrw_gamma is the trigger threshold on
     !--- R0*rho*kappa (nearest-wall optical depth); ~2 is typical.
     logical            :: use_mrw       = .false.
     real(kind=wp)      :: mrw_gamma     = 2.0_wp
     !--- grid-type selector: 'car' = single-level Cartesian with the DDA walk
     !--- (default), 'amr' = octree, 'clump' = spherical zones in vacuum.
     !--- read_input accepts 'uniform' as an alias for 'car'.
     character(len=8) :: grid_type        = 'car'
     logical          :: use_amr_grid     = .false.
     !--- AMR octree grid.  Leaf data are read from a generic AMR
     !--- file (FITS/HDF5/text) produced by the Python builders/converters;
     !--- amr_type='ramses' is rejected (convert to 'generic' first).  The
     !--- dust opacity of each leaf follows dust_density_law: 'global_dgr'
     !--- (nH*cext_dust*relative_DGR), 'from_file' (ndust column), 'laursen09'
     !--- or 'laursen09_live' ((Z_global/Z_ref)*nH*W*relative_DGR, with W the
     !--- grains that survive in ionized gas, physics_amr_mod: f_ion_dust of
     !--- the dust, and f_ion_pah of that dust's PAHs; a metallicity column is
     !--- refused).  'laursen09' takes xHI from the file (cube leaf files
     !--- supply it; clumps use the input XHI column when present and xHI_init
     !--- otherwise), 'laursen09_live' the computed state at every iteration.
     character(len=32)  :: amr_type   = 'generic'
     character(len=PATH_LEN) :: amr_file   = ''
     character(len=32)  :: dust_density_law = 'global_dgr'
     !--- relative_DGR is the dust-to-gas ratio relative to that of the grain
     !--- model: cext_dust is already an extinction per H, so 1 keeps the
     !--- model's own dust.
     real(kind=wp)      :: relative_DGR = 1.0_wp
     real(kind=wp)      :: Z_global   = 0.0134_wp
     real(kind=wp)      :: Z_ref      = 0.0134_wp
     !--- fraction of the dust that survives in ionized gas (laursen09 laws)
     real(kind=wp)      :: f_ion_dust = 0.3_wp
     ! Base sphere radius (code length), required for generation.
     real(wp) :: clump_radius = -1
     ! Base hydrogen density inside a sphere (cm^-3), required for generation.
     real(wp) :: clump_nH = -1
     ! Target shell volume fraction, used after explicit count and before covering factor.
     real(wp) :: clump_f_vol = -1
     ! Target mean intersections on a radial ray, used when count and volume fraction are unset.
     real(wp) :: clump_f_cov = -1
     ! Radius law exponent, factor proportional to distance^(-alpha) outside the central core.
     real(wp) :: clump_radius_alpha = 0
     ! Radius law scale in code length. A nonpositive value selects rmax.
     real(wp) :: clump_radius_r0 = -1
     ! Hydrogen density law exponent, factor proportional to distance^(-alpha) outside the core.
     real(wp) :: clump_density_alpha = 0
     ! Hydrogen density scale in code length. A nonpositive value selects rmax.
     real(wp) :: clump_density_r0 = -1
     ! Number density law exponent, factor proportional to distance^(-alpha) outside the core.
     real(wp) :: clump_number_alpha = 0
     ! Number density scale in code length. A nonpositive value selects rmax.
     real(wp) :: clump_number_r0 = -1
     ! Positive explicit population count takes precedence over both fraction targets.
     integer :: clump_N_clumps = -1
     ! Seed of the placement stream, independent of packet seed iseed.
     integer :: clump_seed = 12345
     ! Radial law for sphere radius: constant, powerlaw, gaussian, exponential or file.
     character(len=20) :: clump_radius_profile = 'constant'
     ! Radial law for hydrogen density, with the same choices as clump_radius_profile.
     character(len=20) :: clump_density_profile = 'constant'
     ! Radial law for number density of centers, with the same five choices.
     character(len=20) :: clump_number_profile = 'constant'
     ! ASCII columns: distance, radius factor, density factor, unused temperature, number factor.
     character(len=PATH_LEN) :: clump_profile_file = ''
     ! FITS/HDF5 columns X,Y,Z,R_CLUMP,NH, optional XHI,TE,NDUST. Empty selects generation.
     character(len=PATH_LEN) :: clump_input_file = ''
     ! Write the realized population in the selected output format.
     logical :: save_clump_info = .false.
     real(kind=wp) :: cone_opening    = 0.0_wp
     !--- output-related parameters
     logical       :: save_direc0   = .false.
     character(len=10)  :: output_normalization = 'luminosity'
     !--- distribution function for external illumination
     character(len=PATH_LEN) :: radiation_angular_PDF_file = ''
     !--- MoCHII: a uniform 3D density cube (FITS/HDF5, NAXIS1/2/3 = nx/ny/nz,
     !--- values = nH [cm^-3]) read onto the 'car' grid; nx/ny/nz come from the
     !--- file, the box is par%xmax/ymax/zmax.  reduce_factor downsamples by an
     !--- integer factor; centering selects the reduction anchor.
     character(len=PATH_LEN) :: density_file  = ''
     integer            :: reduce_factor = 1
     integer            :: centering     = 0
     !--- parameters for PEELING-OFF
     integer :: nobs = 1
     integer :: nxim = 129
     integer :: nyim = 129
     real(kind=wp) :: distance          = nan64
     real(kind=wp) :: inclination_angle(MAX_OBSERVERS) = nan64
     real(kind=wp) :: position_angle(MAX_OBSERVERS)    = nan64
     real(kind=wp) :: phase_angle(MAX_OBSERVERS)       = nan64
     real(kind=wp) :: alpha(MAX_OBSERVERS) = nan64
     real(kind=wp) :: beta(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: gamma(MAX_OBSERVERS) = nan64
     real(kind=wp) :: obsx(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsy(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: obsz(MAX_OBSERVERS)  = nan64
     real(kind=wp) :: dxim  = nan64
     real(kind=wp) :: dyim  = nan64
     !--- MoCHII: ionizing frequency band (nu >= 13.6 eV) and gas leaf state.
     !--- The band always transports source packets and tallies J_nu per leaf,
     !--- from which the photoionization rates Gamma_i and photoheating H_i
     !--- follow; with gas_niter = 0 the neutral fractions are held fixed, so
     !--- there is no equilibrium feedback but the band still runs.  MoCafe
     !--- carried a use_ion_band switch here because a dust continuum code can
     !--- run without any of this; in MoCHII there is no such mode, so the
     !--- switch is gone rather than accepting one legal value.
     integer            :: nnu_ion      = 16          ! diagnostic ionizing-energy bins
     real(kind=wp)      :: eion_min     = 13.598_wp   ! band lower edge [eV]
     real(kind=wp)      :: eion_max     = 100.0_wp    ! band upper edge [eV]
     !--- source spectrum in the band: 2-column file (E[eV], L_E[arb]) or,
     !--- when empty, a Planck function with par%tstar [K].
     character(len=PATH_LEN) :: ion_spectrum = ''
     !--- FUV extension of the band: nnu_fuv extra log bins on
     !--- [efuv_min, eion_min] BELOW the nnu_ion ionizing bins, so the
     !--- ionizing bin resolution is unchanged. With luminosity_reference =
     !--- 'ionizing_band', FUV luminosity is added from the same spectrum.
     !--- With 'full_spectrum', it is part of the specified total. H/He cross sections
     !--- vanish below threshold, so the FUV bins are absorbed by dust and
     !--- (with ion_metal_abs) low-threshold metal stages only; the He I 2^3S
     !--- photoionization rate Phi_3 (threshold 4.78 eV) is scored from them
     !--- too.
     !--- Defaults that depend on other items (setup.f90::
     !--- read_parameters_with_implicit_defaults), applied only to an item the
     !--- input leaves out:
     !---   add_fuv   .true. when anything in the run absorbs below the H I
     !---             edge: the He I 2^3S population (hei_metastable or
     !---             hei_metastable_coupling, with helium), a metal whose
     !---             neutral ionization potential is below 13.598 eV (C, S,
     !---             Mg, Fe, Si, Cl, Ca: C I 11.26 ... Ca I 6.11 eV), or dust
     !---             (ion_add_dust; grain heating and grain photoelectric
     !---             heating are driven by 6-13.6 eV); else .false.
     !---             Without it Phi_3 misses 4.78-13.6 eV, which for a 40 kK
     !---             star is ~10x the part above 13.6 eV that it counts, and
     !---             neutral carbon is 1.7-4.7x Cloudy's at HII40 (m8);
     !---   efuv_min  4.78 eV in the same cases -- the threshold of sigma_3 as
     !---             the code evaluates it (SIGMA3A in
     !---             data/atomic/hei_metastable.txt; the NIST ionization
     !---             energy of 2^3S, IP(He) - E(2^3S), is 4.7677 eV), below
     !---             every metal edge (Ca I 6.11 eV) -- else 6.0 eV.
     logical            :: add_fuv      = .false.
     real(kind=wp)      :: efuv_min     = 6.0_wp      ! FUV lower edge [eV]
     integer            :: nnu_fuv      = 8           ! FUV bins
     !--- How the source packets are shared between the two parts of the band
     !--- when add_fuv is on:
     !---   'separate'      (default) two strata with their own packet counts:
     !---                   no_photons packets drawn from each source spectrum
     !---                   restricted to [eion_min, eion_max] (the conditional
     !---                   CDF) and no_photons_fuv drawn from [efuv_min,
     !---                   eion_min).  A packet of either stratum carries
     !---                   L_stratum / N_stratum, so each part of the band gets
     !---                   exactly its luminosity.  The source components are
     !---                   selected within a stratum by their luminosity IN
     !---                   THAT stratum: a component with none there (a
     !---                   spectrum that starts above eion_min, in the FUV
     !---                   stratum) launches no packet in it, and a stratum
     !---                   with no luminosity at all launches nothing.  (An
     !---                   ISRF preset stops at the H I edge, PRESET_EMAX =
     !---                   eth_HI in ion_band_mod, so a preset-only run has
     !---                   no ionizing luminosity and launches only FUV
     !---                   packets, no_photons of them by default.)
     !---   'proportional'  one CDF over [efuv_min, eion_max] and no_photons
     !---                   packets in all: each part gets packets in proportion
     !---                   to its luminosity.  The ionizing share is 45% for a
     !---                   40 kK blackbody from 4.78 eV and 6% for 20 kK, so the
     !---                   ionizing solution runs on a fraction of no_photons.
     !---                   Kept so runs made with it reproduce bit for bit.
     !--- Without add_fuv the item has no effect.
     character(len=16)  :: fuv_sampling = 'separate'
     !--- Align diagnostic ionizing-energy bin edges to thresholds, so no bin
     !--- straddles an ionization edge.  This affects the ionizing-band spectral tally
     !--- resolution only; the transported energies are continuous.  Default ON.
     logical            :: ion_align_edges = .true.
     !--- further registry elements (default 0 = off; pass GAS-PHASE
     !--- values — Si and especially Ca are strongly depleted onto
     !--- grains, Cl is nearly undepleted; typical Orion gas-phase:
     !--- Si 3e-6, Cl 3e-7, Ca 2e-8).  Stages I-VII each, like every
     !--- metal; Cl has no VFKY96 outer-shell fit, so phfit2 sums its VY95
     !--- subshells at every energy.
     real(kind=wp)      :: abund_Si     = 0.0_wp
     real(kind=wp)      :: abund_Cl     = 0.0_wp
     real(kind=wp)      :: abund_Ca     = 0.0_wp
     !--- metal photoionization absorption in the packet opacity (active with
     !--- use_metals): sum over stages of n_el frac_i sigma_i(E), the phfit2
     !--- cross sections of species_mod::species_cross_section.
     !--- Small next to H/He above 13.6 eV but NOT negligible for the He
     !--- front: switching it off moves r(He^0 = 0.5) inward by 0.615 pc at
     !--- HII40, because the stages with thresholds in 21-40 eV (Ne I 21.56,
     !--- S II 23.33, C II 24.38, N II 29.60, S III 34.83, O II 35.12 eV)
     !--- preferentially remove the softest He-ionizing photons, and
     !--- sigma(He I)/sigma(H I) rises from 6.1 at 25 eV to 19.9 at 95 eV, so
     !--- the hardened surviving field is taken up by He^0 rather than H^0.
     !--- The response saturates upward: 0.615 pc per unit removed against
     !--- 0.103 pc per unit added.  Also the only GAS opacity in the FUV bins
     !--- (Mg I 7.65, C I 11.26, S I 10.36, Fe I 7.90 eV).
     logical            :: ion_metal_abs = .true.
     !--- PDR-zone physics.  metal_ne and metal_heat default ON: they are real
     !--- physics, they are what the published benchmark runs used, and the
     !--- measurement below is what settled it.  Inputs that
     !--- must reproduce a recorded gate set the two explicitly to .false.
     !--- COST OF SWITCHING THEM OFF, and the domain over which it is known,
     !--- 2026-07-31 on the Lexington benchmarks with only these two switches
     !--- changed (md/METAL_COUPLING_PLAN.md, gate G-M2).  Switching both off
     !--- lowers <T[NpNe]> by 21.3 K (0.26%) at HII40 and 5.8 K (0.084%) at
     !--- HII20, moves the fronts by at most 0.003 pc and L(Hbeta) by at most
     !--- 0.07%.  The two separate cleanly and add: metal_heat carries nearly
     !--- all of it (-21.1 and -5.7 K), metal_ne almost none (-0.2 and -0.1 K),
     !--- because the metal stages hold about 0.1% of the electrons and
     !--- <T[NpNe]> is weighted by n_p n_e.  That weighting is exactly why the
     !--- bound does NOT extend beyond the ionization front: there the metal
     !--- stages are the only electron source and n_e collapses without
     !--- metal_ne, so a PDR or neutral-gas run must switch them on.  The
     !--- published benchmark runs set both .true.
     !--- (tests/continuous_energy/hii{40,20}_continuous.in).
     !--- metal_ne:    electrons from the metal cascade join the n_e
     !---              closure (the only electrons beyond the I-front);
     !--- metal_heat:  the metal ionization energy budget joins the thermal
     !---              balance: photoheating (heating integrals accumulated
     !---              with the metal Gamma's) in, recombination kinetic
     !---              energy and collisional-ionization energy out
     !---              (species_mod::metal_ionization_cooling, added
     !---              2026-09-24);
     logical            :: metal_ne     = .true.
     logical            :: metal_heat   = .true.
     !--- metal_collisional_ionization: electron-impact ionization of the
     !---   metal stages (Voronov 1997; times the Dere 2007 ratio with
     !---   par%ci_model = 'dere_hybrid')
     !---   in the stage balance, and its ionization-energy loss in the
     !---   thermal balance.  Default on: physically required (it sets the
     !---   stages of hot gas and costs the gas the ionization energy);
     !---   MOCASSIN v2 reads the data but never applies it (collIon = 0),
     !---   which is a v2 omission, not a model choice.  .false. only for a
     !---   parity comparison with such a code.
     logical            :: metal_collisional_ionization = .true.
     !--- neutral_hydrogen_excitation: atomic-hydrogen impact on the
     !---   ground-term fine structure of C I, C II, O I (hcoll_<el>_<stage>.txt
     !---   beside the atom; Abrahamsson et al. 2007, Barinovs et al. 2005),
     !---   in the same level equilibrium as the electrons, for cooling and
     !---   lines.  Default on: it is the dominant excitation of these
     !---   coolants wherever the gas is neutral.  .false. only for parity
     !---   with electron-only codes.
     logical            :: neutral_hydrogen_excitation = .true.
     !--- langevin_charge_exchange: X^q + H -> X^(q-1) + H+ for q >= 5 at the
     !---   Langevin capture rate with unit transfer probability (Ferland et
     !---   al. 1997 form; 2 pi q e sqrt(alpha_H/mu), alpha_H = 4.5 a0^3),
     !---   an upper limit, not a measured rate.  Off by default because the
     !---   approximation is not established.  It acts only on stages with
     !---   q >= 5, i.e. once the stage roster reaches stage VI.
     logical            :: langevin_charge_exchange = .false.
     !--- grain_pe: the grain charge distribution, photoelectric heating of
     !---   the gas (with photodetachment) and the cooling of the gas by the
     !---   electrons and ions the grains capture, after Weingartner & Draine
     !---   (2001, ApJS 134, 263) for the grains of par%dust_model in the
     !---   field the transport has in each leaf (grain_photoelectric_mod;
     !---   gate tests/grain_photoelectric).  Left out of the input it is ON
     !---   whenever ion_add_dust and add_fuv are (setup.f90): physically
     !---   present wherever grains meet radiation and plasma.  It needs both;
     !---   it keeps the J_nu band tally (jtally_mod).  The Bakes & Tielens
     !---   (1994) fits it replaced and their pe_scale are removed.
     !--- gas_grain_energy_exchange: energy exchanged by neutral H and He
     !---   atoms striking grains, n_gr pi a^2 n_i v_i alpha_i 2k(T - T_d),
     !---   Hollenbach & McKee (1979) accommodation (gas_grain_collision_mod);
     !---   T_d the equilibrium mixture temperature of dust_temp_mod.  Left out
     !---   of the input it is ON whenever ion_add_dust is.  The electrons and
     !---   ions grains capture are counted by grain_pe.
     logical            :: grain_pe     = .false.
     logical            :: gas_grain_energy_exchange = .false.
     !--- He I EXCITED-level recombination radiation as a fourth diffuse
     !--- channel (needs recombination_continuum = 'transported'): every
     !--- case-B He II recombination reaches 1^1S through one n = 2 term
     !--- whose decay photon can ionize H.  Branch fractions from one consistent set of alpha_eff(T)
     !--- (hei_cascade_mod: 2^3S 19.82 eV, 2^1P 584 A = 21.22 eV, 2^1S
     !--- two-photon), the 2^1S energies from the Drake et al. (1969) shape
     !--- (hei_twophoton_mod), and the trapped 584 A photon split between
     !--- local H photoionization and conversion to 2^1S (the 2.06 micron
     !--- decay that ends the trapped photon's walk). A 584 A photon can
     !--- travel as continuum radiation after escaping a thin resonance.
     !--- Left out of the input it is on when the continuum is 'transported'
     !--- (setup.f90::read_parameters_with_implicit_defaults).
     logical            :: hei_diffuse  = .false.
     !--- He II EXCITED-level recombination radiation as a fifth diffuse
     !--- channel: what a He III recombination radiates on its way down
     !--- through He II, in the case of the Lyman lines.  With
     !--- recombination_continuum = 'transported' it joins the other four
     !--- channels; with 'on_the_spot' it is transported alone and the
     !--- on-the-spot He II photons keep only the ground captures, for a
     !--- He III zone optically thin at 40.8 eV (heii_cascade_mod::
     !--- heii_cascade_transported); with 'escaping' it has no effect.
     !--- Unlike the He I cascade
     !--- this is not a small correction -- the He II n = 2 threshold at
     !--- 13.604 eV sits just above the hydrogen edge, so the whole Balmer
     !--- continuum ionizes H, and the 2^2S pair spans 40.813 eV.  Three
     !--- paths (heii_cascade_mod): free-bound into n >= 2 (7.5-10% of the
     !--- channel), 2^2P Ly-alpha at 40.813 eV (64-70%), and the 2^2S
     !--- two-photon continuum (22-26%).  Matters only where He III exists.
     !--- Left out of the input it is on when the continuum is
     !--- 'transported', as hei_diffuse is, and off otherwise (so the
     !--- on-the-spot mode absorbs the cascade in place unless the input
     !--- sets it), provided the band reaches the
     !--- 40.813 eV He II Ly-alpha
     !--- (par%eion_max; a band that stops below it cannot make He III, and
     !--- the channel is then left off with a note).
     logical            :: heii_diffuse = .false.
     !--- free-free Gaunt factors from the van Hoof et al. (2014) table
     !--- (data/gauntff_vh14.dat) instead of the ported Hummer (1988)
     !--- getGauntFF within its stated range. False selects Hummer where
     !--- valid and this table outside that range, for the cooling and the
     !--- spectral coefficient alike (free_free_mod::free_free_gaunt).
     logical            :: gaunt_vh14   = .false.
     !--- secondary ionization of H I / He I by fast photoelectrons
     !--- (photoelectron_degradation_mod): a photoelectron of kinetic energy
     !--- E0 = h nu - E_th above 30 eV deposits f_heat(x, E0) of it as heat
     !--- (Dalgarno, Yan & Liu 1999 eq. 14 with the (1-x) closure) and
     !--- spends f_ion(x, E0) on ionizing H I and He I (Shull & van
     !--- Steenberg 1985 amplitudes with DYL99's E0 dependence), divided
     !--- over the neutrals actually present; x = n_e/(n_H + n_He) of the
     !--- current iterate of the cell solve.  Below 30 eV it thermalizes
     !--- fully.  H I, He I and He II photoelectrons; metal ones are all heat.
     !--- Off by default.
     logical            :: use_sec_ion  = .false.
     !--- metal free-free cooling in the thermal balance, weighted by the
     !--- net ion charge Z_ion = ionization stage - 1 (a stage-j metal ion
     !--- contributes n_ion Z_ion^2 gbar_ff(T,Z_ion), j >= 2): the trace
     !--- completion of the H II + He II/III free-free term. Enabled by default
     !--- at the user's explicit request, although the inspected MOCASSIN v2
     !--- thermal balance includes H and He free-free contributions only.
     logical            :: metal_freefree = .true.
     !--- peel-off imaging of the band: after convergence, one extra
     !--- transport pass peels direct (stellar + diffuse) and
     !--- dust-scattered contributions toward the observers
     !--- (par%obsx/y/z or par%alpha/beta/gamma, par%nxim/nyim,
     !--- par%dxim/dyim auto-sized) -> '<base>_image'.
     logical            :: ion_peel     = .false.
     !--- bin-resolved peel images: accumulate one image for each band
     !--- bin -> 'direct_cube'/'scatt_cube' (nxim, nyim, nnu_ion) blocks
     !--- (hardness maps, synthetic EUV/FUV photometry); the
     !--- band-integrated channel images are still written (derived from
     !--- the cube).
     logical            :: peel_bins    = .false.
     !--- car-grid walk: 'dda' (default) = dedicated incremental
     !--- Amanatides-Woo walks (tMax/tDelta for each ray, no cell-geometry
     !--- reads in the inner loop — the natural, fastest car traversal);
     !--- 'amr' = the octree walks with integer index arithmetic
     !--- replacing the neighbor table, a verification mode that is
     !--- bit-identical to the single-level octree run (the cross-check
     !--- DDA cannot provide — it differs at rounding by design).
     character(len=8)   :: car_walk     = 'dda'
     !--- convergence criterion: 'cell' = cell-max tests (max|dx_HII| <
     !--- gas_tol, max|dTe|/Te < gas_tol_te — stall at the front-cell MC
     !--- noise floor and at no-heating cells); 'vol' = volume-integrated
     !--- measures, d = sum V|dx_HII| / sum V x_HII and the same for
     !--- He0-He+ (and He+-He2+ where He2+ is >= 1% of ionized He), each
     !--- required to have its DRIFT STILL TO COME d rho/(1-rho) below
     !--- gas_tol, rho the decay ratio fitted over the last 8 steps, or to
     !--- sit on its Monte Carlo floor below gas_tol with no net change of
     !--- the ionized volume the window can resolve
     !--- (fixed_point_distance_mod), plus
     !---   sum V ne|dTe| / sum V ne Te         < gas_tol_te  (a step test).
     !--- Until 2026-09-25 'vol' tested the x_HII step alone, which stopped
     !--- the HII40 benchmark 21 iterations early with its He I front
     !--- 0.17 pc short.
     !--- 'cell_fraction' = MOCASSIN's test: a leaf with gas has converged
     !--- when |x_HI,new - x_HI,old|/x_HI,old <= conv_xHI_tol over one
     !--- iteration's solve (a leaf no transported packet crossed has
     !--- not), and the run stops when the share of converged leaves, a
     !--- count, not a volume weight, is >= conv_cell_fraction
     !--- (ion_balance_mod::neutral_hydrogen_convergence_count); T_e,
     !--- gas_tol, gas_tol_te and conv_drift_test do not enter it.
     !--- All measures, this share among them, are printed each iteration.
     character(len=16)  :: conv_crit    = 'cell'
     !--- MOCASSIN's measure: conv_xHI_tol (>= 0) is the largest relative
     !--- change of x_HI in a converged leaf (MOCASSIN convLimit), used for
     !--- the share printed every iteration whatever conv_crit is;
     !--- conv_cell_fraction (in (0, 1]) is the share of converged leaves
     !--- that stops the iteration with conv_crit = 'cell_fraction'
     !--- (MOCASSIN's minConvergence / 100).
     real(kind=wp)      :: conv_xHI_tol       = 0.05_wp
     real(kind=wp)      :: conv_cell_fraction = 0.95_wp
     !--- with conv_crit = 'vol': whether a measure on its Monte Carlo floor
     !--- must also show no net drift of the ionized volume over the window
     !--- (|mean s| < 2.365 sigma(s)/sqrt(8), fixed_point_distance_mod).
     !--- .false. accepts the floor on d < gas_tol alone, which does not see
     !--- a front still moving slowly under the noise (2026-09-26: an HII40
     !--- restart so stopped after 4 iterations, the H front 0.011 pc short).
     !--- Default .false. since 2026-10-18 (author's decision; .true. from
     !--- 2026-09-26, and the tests/ and results/ inputs that relied on it pin
     !--- .true.).
     logical            :: conv_drift_test = .false.
     !--- With conv_crit='vol': retain decaying extrapolation, or stop
     !--- on a Monte Carlo floor below 10 times the tolerance after three
     !--- disjoint eight-step windows without detectable signed drift.
     !--- Applies also to T_e when solved.  With conv_crit='cell' the run
     !--- also stops when that same test (extrapolation or floor) passes on
     !--- the cell values in place of the volume ones: max|delta x_HII| and,
     !--- with solve_te, max|delta Te|/Te, each with the signed change of the
     !--- cell that holds the maximum as its signed step.  It is a stopping
     !--- rule, not a convergence criterion.
     !--- Refused with 'cell_fraction'.  Default false preserves the old
     !--- tests. Valid for representative stationary noise; weak/correlated
     !--- drift or canceling local changes can escape the finite-window test.
     logical            :: stop_on_noise_floor = .false.
     !--- abort (nonzero exit) if the gas iteration hits gas_niter without
     !--- acceptance by the selected stopping test (including an opted-in
     !--- floor stop); default off -> warn but still write the output.
     logical            :: require_convergence = .false.
     !--- leaf-by-leaf line emissivities -> '<base>_emis' (HDF5/FITS):
     !--- emis_h (SH95 H I lines) and emis_<el>_<stage> blocks
     !--- [erg/s/cm^3; sum(emis*V) = L_line, rows match <base>_lines.txt]
     !--- with wl_* wavelength arrays, plus the state needed for maps
     !--- (LeafXYZ, n_H, n_e, T_e, x_HI/HII/HeI/HeII, x_<el>_stages).
     !--- Diagnostic lines (including the H/He recombination tables), all lines,
     !--- or a list of transitions read from 'file:<path>'. Only 'all' applies
     !--- emis_line_floor to metal maps. Explicit selections map every requested
     !--- line when emis_output is enabled, regardless of its luminosity.
     logical            :: emis_output  = .false.
     character(len=PATH_LEN) :: line_selection = 'diagnostic'
     real(kind=wp)      :: emis_line_floor = 1.0e-4_wp
     !--- write the ionizing-band mean intensity J_nu(nu, leaf) into
     !--- '<base>_rates' (dataset J_nu).  The binned tally behind it,
     !--- private transport scores and their node-shared result are kept when
     !--- something needs it: this output, the SEDust emission
     !--- (ion_add_dust with dust_sed), whose leaf spectrum reads it, or
     !--- grain_pe, whose grain charge distribution reads it.  The
     !--- photoionization and heating rates never use it (they come from the
     !--- energy-integrated path estimators of ion_score_mod).  Off by
     !--- default since 2026-09-26; before, the tally was always kept.
     logical            :: jnu_output   = .false.
     !--- optional collisional H I Balmer component (Halpha/Hbeta/Hgamma):
     !--- solve a 25-level H I atom with collisional excitation from the
     !--- ground level and write the non-recombination line luminosities as
     !--- separate 'hc' rows in <base>_lines.txt (audit item on the I-front /
     !--- hot-cell bias where n_HI and free electrons coexist).  Off by
     !--- default -> no change to the SH95 recombination H lines.
     logical            :: h_coll_effects = .false.
     !--- He I 2^3S (triplet metastable) output: on the written state,
     !--- write the 2^3S population of hei_metastable_mod leaf by leaf to
     !--- '<base>_heimeta' (n_2s3, Phi_3, alpha_3, Gamma_3, n_e, T_e).  Phi_3 (2^3S
     !--- photoionization, threshold 4.78 eV) uses the transported band;
     !--- setting either this or hei_metastable_coupling turns add_fuv on
     !--- from efuv_min = 4.78 eV unless the input sets those two itself.  Off
     !--- by default.
     logical            :: hei_metastable = .false.
     !--- He I 2^3S population coupled into the ionization balance, the
     !--- thermal balance and the He I diffuse channel (hei_metastable_mod).
     !--- The 2^3S state holds ~1e-7 of the helium but is where every
     !--- triplet recombination ends: photoionization (Phi_3) and electron-
     !--- impact ionization (C_3, Black 1981) of it return He to He+, undoing
     !--- that share of the recombinations; Penning + associative ionization
     !--- by H0 (Garcia Munoz 2025) ionizes hydrogen; the electron-impact
     !--- transfers (Bray et al. 2000 collision strengths) cool or heat the
     !--- gas with a closed energy ledger; and in the diffuse field the 19.82
     !--- eV photons are n_3 A_31, with the collisional transfers to 2^1S /
     !--- 2^1P feeding the two-photon and 584 A branches.  Default on:
     !--- physically required (the 2^3S population is real and every
     !--- triplet recombination passes through it).  .false. drops all of
     !--- this coupling (the output diagnostic par%hei_metastable uses the
     !--- same population either way) and reproduces the earlier solve bit
     !--- for bit; MOCASSIN v2 has the triplet recombination emission but no
     !--- population feedback.
     logical            :: hei_metastable_coupling = .true.
     !--- start the gas iteration from a previous run's <base>_rates file
     !--- (HDF5 or FITS): x_HI, x_HII, x_HeI, x_HeII, x_HeIII, T_e, n_e, the
     !--- metal photoionization rates and (with hei_metastable_coupling) the
     !--- He I 2^3S photoionization rate, leaf by leaf, matched by position so
     !--- the grid may differ (a file without x_HII or x_HeIII, written before
     !--- 2026-09-26/27, restarts from x_HII = 1 - x_HI and x_HeIII =
     !--- max(0, 1 - x_HeI - x_HeII), with a note); leaves with no
     !--- previous counterpart keep the *_init values below
     !--- (previous_state_mod).  Blank = a fresh start.  The stopping-test
     !--- histories are restored only with restart_iteration_history.
     character(len=PATH_LEN) :: restart_file = ''
     !--- with restart_file: also take the stopping-test histories the file
     !--- carries (ConvHist_x_HII, _HeI_HeII, _HeII_HeIII: the step d and the
     !--- signed step s of each iteration), so a resumed run of the same
     !--- physics continues the 8-iteration window instead of refilling it.
     !--- Default off: after a change of binary, physics or packet count the
     !--- old steps say nothing about the new iteration.  A file without the
     !--- histories is refused when this is on.
     logical            :: restart_iteration_history = .false.
     !--- gas-state initialization of a fresh start (restart_file replaces
     !--- it): ion fractions in [0, 1] and the He abundance n_He/n_H.
     !--- xHI_init is the x_HI of every leaf (an xHI column of the AMR file
     !--- wins), x_HII = 1 - x_HI.  Helium starts at x_HeI = xHeI_init,
     !--- x_HeII = xHeII_init, x_HeIII = 1 - xHeI_init - xHeII_init
     !--- (xHeI_init + xHeII_init <= 1), with one exception: with conv_crit =
     !--- 'cell_fraction' and both He items left out of the input, helium
     !--- starts as hydrogen does in each leaf, x_HeI = x_HI,
     !--- x_HeII = 1 - x_HI, x_HeIII = 0 (MOCASSIN's start, grid_mod.f90
     !--- setMotherGrid: X(He0) = X(H0) = H0in = 1e-5, X(He+) = 1 - X(He0)).
     !--- Either He item given in the input is the start of both.  The metal
     !--- stage fractions are not carried between iterations (every solve
     !--- forms them from the rates); the first transport pass takes them
     !--- from the rates of the start state, except with conv_crit =
     !--- 'cell_fraction' on a namelist start, where, as in MOCASSIN, the
     !--- first stage of every metal starts at the leaf's x_HI and the higher
     !--- stages at 0 until the first solve (main.f90, species_mod::
     !--- species_stage_start_as_hydrogen).
     real(kind=wp)      :: xHI_init     = 1.0_wp
     real(kind=wp)      :: xHeI_init    = 1.0_wp
     real(kind=wp)      :: xHeII_init   = 0.0_wp
     real(kind=wp)      :: abund_He     = 0.1_wp
     !--- add dust absorption into the ionizing band (dusty Stromgren
     !--- competition).  The leaf grey rhokap is scaled at each packet's
     !--- energy by (1-albedo) C_ext(E)/C_ext(lambda_ref) of the grain model
     !--- par%dust_model, or of the kext table ion_dust_kext when that is set
     !--- (it must then cover the EUV, e.g. kext_albedo_WD_MW_3.1_60_D03).
     !--- Scattering in the band is ion_dust_scatter.
     logical            :: ion_add_dust = .false.
     character(len=PATH_LEN) :: ion_dust_kext = ''
     !--- sample dust scattering in the band (forced first interaction
     !--- after the analytic direct walk; HG phase with g(E) from the
     !--- kext table; albedo weight + Russian roulette).  When off, the
     !--- scattered fraction simply passes (absorption-only treatment).
     logical            :: ion_dust_scatter = .false.
     !--- SEDust stochastic dust emission at output time (needs
     !--- ion_add_dust + sed_data_dir).
     logical            :: dust_sed     = .false.
     !--- transport the thermal infrared the grains reradiate: emit packets
     !--- from every leaf in proportion to Heat_dust V, carry them through the
     !--- same grain opacity the EUV/FUV band sees, and return what is
     !--- reabsorbed to Heat_dust (dust self-heating).  The escaping packets
     !--- are written as '<base>_dustesc.txt'.  Off leaves the historical
     !--- post-processing behavior: the emission spectrum is built from
     !--- Heat_dust and written, but its photons are never transported and
     !--- the infrared they deposit back in the nebula is dropped.
     logical            :: dust_emis_transport = .true.
     !--- dust-band leaf emissivities at these wavelengths [um] (finite
     !--- entries are active) -> '<base>_dustemis' with emis_dust /
     !--- wl_dust blocks [erg/s/cm^3/um]; the Python map maker projects
     !--- them like line emissivities (IR optically thin, so a column
     !--- map IS the image).
     real(kind=wp)      :: dust_emis_bands(8) = nan64
     !--- fraction of the PAHs of the surviving dust that survives in ionized
     !--- gas (laursen09 laws only): the PAHs of a leaf are
     !--- x_HI + f_ion_dust f_ion_pah x_HII of those in neutral gas, in the
     !--- opacity, the grain heating, the gas-grain physics and the SEDust
     !--- emission (physics_amr_mod).  Default 0: PAHs are destroyed inside
     !--- H II regions.  Which grains are PAH is the model's: astrodust and
     !--- Zubko have a PAH population, DL07 the two log-normal terms of its
     !--- carbonaceous size distribution (DL07 eq. 11).  The other laws keep
     !--- the model's own mixture everywhere.
     real(kind=wp)      :: f_ion_pah    = 0.0_wp
     !--- ionization equilibrium + opacity feedback iteration.
     !--- gas_niter = 0 keeps the single-pass behavior (no solve).
     !--- gas_niter is the iteration limit; the stopping test is set by
     !--- conv_crit (gas_tol is its tolerance for 'cell' and 'vol').  The electron
     !--- temperature has one key for each mode of solve_te, and an input
     !--- that gives the key of the other mode is refused (setup.f90):
     !---   te_fixed [K], solve_te = .false.: the T_e held in every leaf for
     !---       the whole run (a restart included: the restored T_e is
     !---       replaced);
     !---   te_start [K], solve_te = .true.: the starting T_e of every leaf
     !---       (the T_e of the first pass) unless restart_file supplies one.
     !--- ion_relax < 1 under-relaxes x between iterations (sharp I-fronts).
     integer            :: gas_niter    = 0
     real(kind=wp)      :: gas_tol      = 1.0e-3_wp
     real(kind=wp)      :: te_fixed     = 1.0e4_wp
     real(kind=wp)      :: te_start     = 1.0e4_wp
     real(kind=wp)      :: ion_relax    = 1.0_wp
     !--- write the iterate every rates_write_interval gas iterations to
     !--- <base>_rates_iterate (the <base>_rates layout, header CONVERGD F,
     !--- STATESOL F, NITERDON = the iteration), so a stopped run can be
     !--- resumed with par%restart_file.  Each write replaces the previous
     !--- one through a temporary file and a rename, so a run killed during
     !--- a write leaves the previous iterate intact.  0 or negative = never.
     integer            :: rates_write_interval = 0
     !--- what becomes of the ground-state recombination photons (the H I,
     !--- He I and He II ground continua, which can ionize):
     !---   'on_the_spot'  absorbed where they are made, the
     !---       Baker & Menzel case B for the continuum: the balance uses
     !---       alpha_B and no packets are emitted (the He I and He II
     !---       photons that can ionize H are given to it by
     !---       par%hei_on_the_spot and par%heii_on_the_spot);
     !---   'transported' (default since 2026-09-26)  emitted as
     !---       diffuse-field packets from every leaf and followed through the
     !---       grid (diffuse_mod); the balance uses alpha_A, the capture to
     !---       the ground state being balanced by wherever its photon is
     !---       absorbed; the He I and He III excited-cascade channels
     !---       (hei_diffuse, heii_diffuse) follow it when the input leaves
     !---       them out; and since 2026-10-11 also the ground continua of
     !---       every metal transition (diffuse channel 6, the Milne spectrum
     !---       on the outer-shell cross section) and the free-free emission
     !---       inside the band (channel 7; metal ions with metal_freefree),
     !---       always on with this mode (diffuse_mod);
     !---   'escaping'  lost from the nebula (optically thin continuum, case
     !---       A without transport); alpha_A and no packets.
     !--- (Replaces par%case_ab and par%diffuse_field, 2026-09-25: B/F was
     !--- 'on_the_spot', A/T 'transported', A/F 'escaping', and B/T was
     !--- the contradiction the code used to overrule.)
     !--- The default was 'on_the_spot' until 2026-09-26; the tests/ and
     !--- results/ inputs that relied on it pin it.
     character(len=16)  :: recombination_continuum = 'transported'
     !--- how the transported diffuse field (recombination_continuum =
     !--- 'transported') is emitted:
     !---   'leaf_emissivity' (default)  every pass launches the whole state
     !---       emission L_c,i = dif_ch(c,i) of every leaf as separate
     !---       packets, uniform in the leaf (diffuse_mod);
     !---   'absorption_reemission'  a packet of energy E absorbed by H0,
     !---       He0 or He+ (s) in leaf i continues at the absorption point as
     !---       a diffuse packet of the channels of the ion it produced
     !---       (C(H0) = {1}, C(He0) = {2, 4}, C(He+) = {3, 5}) with its weight
     !---       times eps_s/(E max(psi_s, 1)): eps_s the in-band energy of one
     !---       recombination of s+ and psi_s the photoionizations of s in the
     !---       previous pass's field over the recombinations of s+, both from
     !---       the current state; X_c = L_c (1 - min(psi_s, 1)) and the whole
     !---       of channels 6-8 are launched as in the default mode; metal
     !---       absorption re-emits nothing (diffuse_mod).  Needs
     !---       recombination_continuum = 'transported'.  Plan:
     !---       md/ABSORPTION_REEMISSION_PLAN_2026-11-13.md, Section 12.
     character(len=24)  :: diffuse_launch = 'leaf_emissivity'
     !--- what becomes of the Lyman-LINE photons (n >= 3 -> 1) of H I and
     !--- He II, which sets the recombination-line emissivities (SH95
     !--- tables): 'on_the_spot' (default) = absorbed by the ground state
     !--- where they are made and re-emitted as Balmer lines and Ly-alpha,
     !--- Baker & Menzel case B -- the photon is converted, not turned into
     !--- heat; 'escaping' = optically thin Lyman lines, case A.  A separate
     !--- question from the continuum: a nebula whose diffuse continuum is
     !--- transported still has optically thick Lyman lines.  (Replaces
     !--- par%line_case, 2026-09-25: 'B' / 'A'; 'follow' is gone.)
     character(len=16)  :: lyman_lines  = 'on_the_spot'
     !--- collisional ionization: 'voronov' (default, Voronov 1997) or
     !--- 'dere_hybrid' (Voronov scaled by the constant Dere 2007/Voronov
     !--- ratio per stage, Cloudy c23.01 DereRatio).
     character(len=16)  :: ci_model     = 'voronov'
     !--- H/He recombination: 'detailed_balance' (default) = the n=1
     !--- ground-level alpha_1 from the Milne relation (detailed balance) on
     !--- the transport photoionization cross sections for all three ions;
     !--- He I case B = Badnell 2023 RR+DR alpha_A - alpha_1, H I and He II
     !--- case B from the nl-resolved Storey & Hummer cascade
     !--- (hydrogenic_recombination_mod), case A = alpha_B + alpha_1;
     !--- 'hui_gnedin' = Hui & Gnedin 1997 case-A/B fits.  Renamed from
     !--- 'badnell_milne' on 2026-09-26; the old name is refused.
     character(len=16)  :: recomb_model = 'detailed_balance'
     !--- line cooling: 'local_ne' (default) = the Tier-1 line-cooling fits
     !--- suppressed by the level populations at the leaf electron density via a
     !--- precomputed (T, n_e) table built at setup from the n-level atom files
     !--- (density suppression of the low-critical-density lines, the physical
     !--- treatment the other photoionization codes carry); 'low_density' = the
     !--- Tier-1 fits used directly (the n_e -> 0 statistical-equilibrium limit,
     !--- retained to reproduce the earlier gates).  As n_e -> 0 the two coincide.
     character(len=16)  :: cooling_model = 'local_ne'
     !--- quenching of the H I two-photon continuum by collisional 2s -> 2p
     !--- transfer, which turns the decay into Ly-alpha.  'colliders' (default)
     !--- = A_2s/(A_2s + n_e q_e + n_p q_p + n(He+) q_He+ + n(He2+) q_He2+), each
     !--- partner with its own Pengelly & Seaton (1964) rate normalized to
     !--- Osterbrock & Ferland (2006) Table 4.10 (data/atomic/h_2s_2p_mixing.txt)
     !--- and A_2s = 8.2246 s^-1 (Drake 1986); protons do 8.3 times what
     !--- electrons do at 1e4 K.  'lumped_ne' = the MOCASSIN form, one
     !--- coefficient (the proton + electron sum) times n_e with A = 8.23,
     !--- which over-suppresses where the electrons do not come from hydrogen
     !--- (retained to reproduce the earlier gates).
     character(len=16)  :: twophoton_quenching = 'colliders'
     !--- charge exchange with hydrogen, X^i + H^+ <-> X^(i+1) + H^0.  Each
     !--- reaction moves one unit of charge between a metal and hydrogen, so
     !--- both partners must see it.  'two_way' (default) puts hydrogen's
     !--- side into the H balance,
     !---   n_HI (Gamma_H + C_H n_e + R_cx_out) = (alpha_H n_e + R_cx_in) n_HII,
     !--- with R_cx_in = sum k_CXI n(X^i) and R_cx_out = sum k_CXR n(X^(i+1))
     !--- read from the same cached coefficients the metal cascade uses, so
     !--- charge is conserved in the reacting pair.  'metal_only' keeps the
     !--- charge exchange in the metal cascade alone, which does not conserve
     !--- charge; it is retained only to reproduce the recorded gates and the
     !--- published benchmark numbers, and is NOT a physics option.
     character(len=16)  :: charge_exchange = 'two_way'
     !--- He-H charge exchange in the H/He balance (ion_balance_mod):
     !---   He+  + H  -> He  + H+   radiative (Stancil, Lepp & Dalgarno 1998
     !---                           (19), the Zygelman et al. 1989
     !---                           calculation times 1/4) plus
     !---                           non-radiative (Loreau et al. 2014 by
     !---                           reciprocity; Kingdon & Ferland 1996
     !---                           until 2026-09-26),
     !---   He++ + H  -> He+ + H+   (Kingdon & Ferland 1996),
     !---   He   + H+ -> He+ + H    (detailed balance on the non-radiative
     !---                           channel; Kimura et al. 1993 not used,
     !---                           see ion_balance_mod),
     !---   He+  + H+ -> He++ + H   (detailed balance on the KF96 rate).  Each reaction
     !--- enters both balances, so charge is conserved in the pair.  Default
     !--- on: Cloudy, MOCASSIN and EXHALE all carry it, and without it He+ is
     !--- overestimated wherever it meets atomic hydrogen.  .false. drops it
     !--- (reproduction of runs made before 2026-09-24 only).
     logical            :: helium_charge_exchange = .true.
     !--- charge-exchange heating.  A charge-exchange reaction moves the
     !--- electron between two binding energies; what the gas gains is the
     !--- ionization-potential difference less the excitation of the product
     !--- state that leaves as radiation (for radiative charge transfer
     !--- the photon; see ion_balance_mod on the Coulomb energy that
     !--- approximation leaves out), and an endothermic reaction
     !--- takes its defect from the gas:
     !---   dE = [IP(acceptor's product stage) - IP(donor)] - E_rad.
     !--- .true. adds, in the thermal balance (thermal_mod::net_rate),
     !--- the sum over the carried reactions of rate x dE: the metal-H
     !--- reactions under use_metals (species_mod::
     !--- metal_charge_exchange_heating; the defects, product states and
     !--- sources are the CXHEAT rows of data/atomic/element_*.txt, written by
     !--- tools/fitting/make_element_data.py: Kingdon & Ferland 1996 and the
     !--- electronic version of their tables distributed with Cloudy c25.00,
     !--- Barragan et al. 2006, Zhao et al. 2005, Rutherford & Vroom 1972)
     !--- and the He-H reactions under helium_charge_exchange
     !--- (ion_balance_mod::helium_charge_exchange_heating; Zygelman et al.
     !--- 1989).  A pair formed as one channel and its detailed-balance reverse
     !--- carries opposite defects and deposits nothing when the two balance.
     !--- Default on: the energy is real and charge exchange is carried in
     !--- the ionization balance anyway (MOCASSIN v2 leaves it out of its
     !--- thermal balance, an omission).  .false. leaves the thermal balance
     !--- as before 2026-09-25 (reproduction of recorded runs only).
     logical            :: charge_exchange_heating = .true.
     !--- thermal balance.  solve_te (default .true.) solves heating =
     !--- cooling by bisection on log T in [te_min, te_max] in every leaf,
     !--- with the ionization re-solved at each trial T; with conv_crit =
     !--- 'cell' or 'vol' convergence additionally requires the T_e step
     !--- below gas_tol_te (max |delta Te|/Te, or its n_e-weighted volume
     !--- measure with 'vol'; 'cell_fraction' has no T_e test).  Cooling
     !--- coefficient files are read from atomic_dir.  With solve_te the
     !--- starting Te of the first pass is te_start (the restored T_e with
     !--- restart_file); .false. holds every leaf at te_fixed for the whole
     !--- run.
     logical            :: solve_te     = .true.
     real(kind=wp)      :: te_min       = 1.0e3_wp
     real(kind=wp)      :: te_max       = 5.0e4_wp
     real(kind=wp)      :: gas_tol_te   = 1.0e-3_wp
     character(len=PATH_LEN) :: atomic_dir   = ''
     !--- Root of the shipped data tables (atomic tables, free-free Gaunt
     !--- factors, nebular continuum coefficients).  Left blank it is
     !--- resolved at setup to <directory of MoCHII.x>/data, so a run works
     !--- from any working directory; set it explicitly to point elsewhere.
     !--- atomic_dir defaults to <data_dir>/atomic when left blank.
     character(len=PATH_LEN) :: data_dir     = ''
     !--- solution-driven I-front re-refinement.  At iteration
     !--- refine_iter the octree is rebuilt: level refine_lmax where
     !--- refine_eps < x_HI < 1-refine_eps or a face-neighbor x_HI jump
     !--- exceeds refine_dx; refine_lbase elsewhere.  State maps by
     !--- position; the iteration then continues on the new grid.
     logical            :: refine_front = .false.
     integer            :: refine_iter  = 20
     integer            :: refine_lbase = 5
     integer            :: refine_lmax  = 7
     real(kind=wp)      :: refine_eps   = 1.0e-2_wp
     real(kind=wp)      :: refine_dx    = 0.2_wp
     !--- on-the-spot disposal of the He+ -> He0 recombination photons that
     !--- can ionize hydrogen (hei_recombination_photons_mod).  With
     !--- par%recombination_continuum = 'on_the_spot' the excited cascade --
     !--- 19.82 eV, the trapped 584 A H branch, and the 2^1S two-photon
     !--- continuum -- is absorbed by H0 where it is made, and of the ground
     !--- captures the share y that H0 absorbs (by opacity, over the Milne
     !--- spectrum) ionizes H instead of He0; each excited photon heats by
     !--- E - 13.598 eV, each ground capture by IP(He) - IP(H) = 10.989 eV
     !--- (the capture's kinetic energy returns with the photon).
     !--- .true. (default since 2026-09-25); .false. keeps
     !--- the earlier case B, in which every He recombination photon was
     !--- given back to helium and none ionized hydrogen.  No effect with
     !--- the continuum 'transported' or 'escaping'.
     logical            :: hei_on_the_spot = .true.
     !--- on-the-spot disposal of the He2+ -> He+ recombination photons
     !--- (heii_recombination_photons_mod; Osterbrock & Ferland 2006,
     !--- sec. 2.5).  With par%recombination_continuum = 'on_the_spot':
     !--- the ground captures (E >= 54.416 eV, alpha_1 of He III) are shared
     !--- by opacity among He+, He0 and H0 over the Milne spectrum; He+'s
     !--- share re-ionizes it (case B), the shares y_H and y_He of H0 and He0
     !--- ionize them, so He III recombines at alpha_B + (y_H + y_He) alpha_1.
     !--- The excited cascade through He II -- free-bound into n >= 2,
     !--- 40.813 eV Ly-alpha, the 2^2S pair, the three paths
     !--- par%heii_diffuse transports, counted from the same branch
     !--- luminosities (heii_cascade_mod) -- ionizes H0 below 24.587 eV and is
     !--- shared by H0 and He0 by opacity above it.  Each absorption heats by
     !--- E - IP(absorber) (IP(He+) - IP(absorber) for a ground capture).
     !--- Where He2+ exists this is the largest diffuse source of hydrogen
     !--- ionization (Osterbrock & Ferland Table 2.6: ~1.2 photons per H
     !--- recombination at n(He2+)/n(H+) = 0.15).  .true. (default);
     !--- .false. keeps the earlier case B, in which He2+ recombined at
     !--- alpha_B and its photons ionized nothing.  No effect with the
     !--- continuum 'transported' or 'escaping'.
     logical            :: heii_on_the_spot = .true.
     !--- ground-recombination continuum spectrum.  'milne' samples the
     !--- detailed-balance free-bound spectrum with the transport cross
     !--- section (milne_recomb_spectrum_mod) and is the physical model;
     !--- 'exponential' keeps E=Eth+kT Exp(1), the historical near-edge
     !--- approximation retained to reproduce earlier runs; 'threshold'
     !--- emits at Eth and is a sensitivity diagnostic, not a model.
     character(len=16)  :: diffuse_energy_model = 'milne'
     !--- photons a metal recombination releases besides its ground-state
     !--- continuum (channel 6), transported as diffuse channel 8 with the
     !--- transported continuum.  'none' (default): none.
     !--- 'valence_fractions': the approximation of Cloudy c25.00
     !--- (ion_recomb.cpp, cont_createpointers.cpp, rt_ots.cpp): every
     !--- RR + DR recombination X^(i+1) + e -> X^i with X^i keeping >= 3
     !--- electrons emits one photon at 0.75 and one at 0.25 of the
     !--- ionization potential of X^i; the photons inside
     !--- [eion_min, eion_max) are transported.  It carries no atomic data:
     !--- the true yield depends on the capture spectrum and the cascade, and
     !--- with channel 6 a ground capture is counted twice.  It is kept to
     !--- measure how much of a difference from Cloudy this term carries, and
     !--- is not a physical model (md/METAL_RECOMBINATION_DIFFUSE_PLAN_2026-10-14.md).
     character(len=24)  :: metal_recombination_photons = 'none'
     !--- absorption ledger (diagnostic, default off): every transport pass
     !--- prints, for each source (stellar band, diffuse channels 1-8, stellar
     !--- band below eion_min), the photons emitted and escaping and the
     !--- photons absorbed by H0, He0, He+, the metals and dust [s^-1], from
     !--- the same path estimators as the rates (ion_score_mod), and writes
     !--- the H0, He0, He+ absorptions of every leaf by source to the rates
     !--- file (Ledger_H0, Ledger_He0, Ledger_He+).  Costs one metal-opacity
     !--- sum for each scored segment and 30 doubles a leaf on every rank.
     logical            :: absorption_ledger = .false.
     !--- trace-metal registry.  Every abundance defaults to 0 (since
     !--- 2026-09-25; the inputs written before then pin the MOCASSIN
     !--- HII20/HII40 values C 2.2e-4, N 4.0e-5, O 3.3e-4, Ne 5.0e-5,
     !--- S 9.0e-6 they relied on), so an input names the metals it wants.
     !--- Left out of the input, use_metals is .true. if any abund_<El> is
     !--- > 0 and .false. otherwise, and metal_ne and metal_heat follow it
     !--- (setup.f90::read_parameters_with_implicit_defaults); a value the
     !--- input does set is kept.  use_metals is the master switch: when
     !--- .false. species_setup is never called, so the abund_<El> values
     !--- below are not read at all -- no metal ionization, opacity,
     !--- electrons, heating, cooling or lines, whatever they hold.  When
     !--- .true., an element is active if its abundance n(X)/n(H) > 0.
     !--- metal_ne, metal_heat and ion_metal_abs then switch the metal
     !--- electrons, photoheating and opacity individually.
     logical            :: use_metals   = .false.
     !--- metal excitation atoms (data/atomic/excitation/<model>/): level
     !--- populations, radiation, collisions, the matching cooling fits, the
     !--- atomic-H collision files and the charge-exchange product terms.
     !---   'chianti'      full CHIANTI 11.0.2 atoms (every bound level and
     !---                  every radiative and collision row; Stout for Cl VII,
     !---                  Ar II, Ca IV), md/atomic_stage_expansion/
     !---                  chianti_model_2026-10-11/
     !---   'mocassin_v2'  the MOCASSIN v2 atoms (plus the CHIANTI Fe II
     !---                  forbidden rows), for parity runs only
     !--- Cost of 'chianti' against 'mocassin_v2' (2026-10-11, 72 ranks,
     !--- 262144 leaves, 11 metals): +25 MB of memory on each rank (672 against
     !--- 647 MB), setup +0.5 min, one gas iteration +0.45 min, line output
     !--- +2.7 min.
     character(len=16)  :: metal_excitation_model = 'chianti'
     real(kind=wp)      :: abund_C      = 0.0_wp
     real(kind=wp)      :: abund_N      = 0.0_wp
     real(kind=wp)      :: abund_O      = 0.0_wp
     real(kind=wp)      :: abund_Ne     = 0.0_wp
     real(kind=wp)      :: abund_S      = 0.0_wp
     !--- argon, magnesium, iron (not in the MOCASSIN benchmark set;
     !--- default off; Mg/Fe are strongly depleted onto grains — use
     !--- gas-phase values, e.g. Mg ~ 3e-6, Fe ~ 3e-7 in HII regions).
     real(kind=wp)      :: abund_Ar     = 0.0_wp
     real(kind=wp)      :: abund_Mg     = 0.0_wp
     real(kind=wp)      :: abund_Fe     = 0.0_wp
     !--- number of scatterings, these are not input parameters.
     real(kind=wp) :: nscatt_tot  = 0.0_wp
     real(kind=wp) :: exetime     = 0.0_wp
  end type params_type

  !--- observer type
  type observer_type
     real(kind=wp) :: x,y,z
     real(kind=wp) :: inclination_angle = 0.0_wp
     real(kind=wp) :: position_angle    = 0.0_wp
     real(kind=wp) :: phase_angle       = 0.0_wp
     real(kind=wp) :: alpha             = nan64
     real(kind=wp) :: beta              = nan64
     real(kind=wp) :: gamma             = nan64
     real(kind=wp) :: distance          = -999.9_wp
     real(kind=wp) :: rmatrix(3,3)
     integer       :: nxim,nyim
     real(kind=wp) :: dxim,dyim
     real(kind=wp) :: steradian_pix
     real(kind=wp), pointer :: tau(:,:)    => null()
     real(kind=wp), pointer :: scatt(:,:)  => null()
     !--- 3-D wavelength-resolved images (nxim,nyim,nlambda) used when par%use_sed = .true.
     real(kind=wp), pointer :: scatt_sed(:,:,:)  => null()
     real(kind=wp), pointer :: direc_sed(:,:,:)  => null()
     real(kind=wp), pointer :: direc0_sed(:,:,:) => null()
     real(kind=wp), pointer :: direc(:,:)  => null()
     real(kind=wp), pointer :: direc0(:,:) => null()
     real(kind=wp), pointer :: I(:,:)      => null()
     real(kind=wp), pointer :: Q(:,:)      => null()
     real(kind=wp), pointer :: U(:,:)      => null()
     real(kind=wp), pointer :: V(:,:)      => null()
  end type observer_type

! scattering related global variables
  type scattering_matrix_type
     integer :: nPDF
     real(kind=wp), pointer :: coss(:)      => null()
     real(kind=wp), pointer :: S11(:)       => null()
     real(kind=wp), pointer :: S12(:)       => null()
     real(kind=wp), pointer :: S33(:)       => null()
     real(kind=wp), pointer :: S34(:)       => null()
     real(kind=wp), pointer :: phase_PDF(:) => null()
     integer,       pointer :: alias(:)     => null()
  end type scattering_matrix_type

  type params_mpi
     !--- p_rank    = process (thread) rank
     !--- h_rank    = host rank (rank defined for each process of a node)
     !--- nproc     = number of total processes
     !--- h_size    = number of processes sharing the node
     !--- hostcomm  = communicator for host
     !--- SAME_HRANK_COMM  = communicator for processes with the same h_rank
     !--- SAME_HRANK_NPROC = number of processes with the same h_rank
     integer :: p_rank
     integer :: h_rank
     integer :: nproc
     integer :: h_size
     integer :: hostcomm
     integer :: SAME_HRANK_COMM
     integer :: SAME_HRANK_NPROC
  end type params_mpi

  ! globar parameters
  type(params_type) :: par
  type(params_mpi)  :: mpar
  type(scattering_matrix_type) :: scatt_mat
  type(observer_type), allocatable :: observer(:)

  !--- MoCHII: scattered-peel hook (set to ion_peel_mod::ion_peel_scatter
  !--- during the imaging pass; a procedure pointer avoids the circular
  !--- dependence raytrace_amr <-> ion_peel).
  abstract interface
     subroutine peel_hook_intf(photon)
        import :: photon_type
        type(photon_type), intent(in) :: photon
     end subroutine peel_hook_intf
  end interface
  procedure(peel_hook_intf), pointer :: ion_peel_scatter_hook => null()
  !--- MoCHII: re-emission peel hook (par%diffuse_launch =
  !--- 'absorption_reemission'): called by transport_ion_packet after a gas
  !--- absorption has been re-emitted (new isotropic direction, channel and
  !--- energy set, from_external cleared), with the continued weight taken
  !--- before Russian roulette.  Installed by the imaging pass.
  procedure(peel_hook_intf), pointer :: ion_peel_reemission_hook => null()

  !------------------------------------------------------------
  ! define procedure pointers
  procedure(raytrace_tau), pointer :: raytrace_to_tau => null()
  abstract interface
     subroutine raytrace_tau(photon,grid,tau_in)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
     real(kind=wp),     intent(in)    :: tau_in
     end subroutine raytrace_tau
  end interface

  procedure(raytrace_edge), pointer :: raytrace_to_edge => null()
  abstract interface
     subroutine raytrace_edge(photon,grid,tau)
     import
     type(photon_type), intent(in)  :: photon
     type(grid_type),   intent(in)  :: grid
     real(kind=wp),     intent(out) :: tau
   end subroutine raytrace_edge
  end interface

  procedure(peeling_direct), pointer :: peeling_direct_photon => null()
  abstract interface
     subroutine peeling_direct(photon,grid)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
   end subroutine peeling_direct
  end interface

  procedure(peeling_scattered), pointer :: peeling_scattered_photon => null()
  abstract interface
     subroutine peeling_scattered(photon,grid)
     import
     type(photon_type), intent(in) :: photon
     type(grid_type),   intent(in) :: grid
   end subroutine peeling_scattered
  end interface

  procedure(scatter), pointer :: scattering => null()
  abstract interface
     subroutine scatter(photon,grid)
     import
     type(photon_type), intent(inout) :: photon
     type(grid_type),   intent(inout) :: grid
     end subroutine scatter
  end interface

  procedure(run_sim), pointer :: run_simulation => null()
  abstract interface
     subroutine run_sim(grid)
     import
     type(grid_type),   intent(inout) :: grid
     end subroutine run_sim
  end interface

  procedure(write_out), pointer :: write_output => null()
  abstract interface
     subroutine write_out(filename,grid)
     import
     character(len=*),  intent(in) :: filename
     type(grid_type),   intent(in) :: grid
     end subroutine write_out
  end interface
  !------------------------------------------------------------
  !--- the C library's expm1 and log1p (libimf with the Intel compilers,
  !--- libm otherwise), for the attenuation functions below
  interface
     pure real(c_double) function c_expm1(x) bind(C, name='expm1')
       import :: c_double
       real(c_double), value :: x
     end function c_expm1
     pure real(c_double) function c_log1p(x) bind(C, name='log1p')
       import :: c_double
       real(c_double), value :: x
     end function c_log1p
  end interface

contains

  !=========================================================================
  ! Attenuation at small optical depth.  1 - exp(-tau) and the difference
  ! of two transmissions lose ~1e-16/tau of their relative accuracy to
  ! cancellation and become exactly 0 below tau ~ 1e-16, so an optically
  ! thin path scored no absorption at all.  These forms keep full relative
  ! accuracy at every tau: measured against a 60-digit reference
  ! (mpmath) over tau = 1e-300 .. 50 with the build flags
  ! (-O3 -no-prec-div -fp-model fast=2), the largest relative error of
  ! extinguished_fraction is 1.03e-16 (0.93 ulp), and
  ! optical_depth_of_extinguished_fraction returns the exact inverse of its
  ! argument to the same accuracy (2026-11-13).  Valid for tau >= 0 and
  ! 0 <= f < 1; below the smallest normal number the flush-to-zero of the
  ! build gives 0.
  !=========================================================================
  !--- 1 - exp(-tau): the extinguished fraction of a beam over optical depth tau
  pure real(kind=wp) function extinguished_fraction(tau) result(f)
    real(kind=wp), intent(in) :: tau
    f = -c_expm1(-tau)
  end function extinguished_fraction

  !--- -ln(1 - f): the optical depth over which the fraction f is extinguished
  pure real(kind=wp) function optical_depth_of_extinguished_fraction(f) result(tau)
    real(kind=wp), intent(in) :: f
    tau = -c_log1p(-f)
  end function optical_depth_of_extinguished_fraction

  !--- exp(x) - 1 at full relative accuracy for small |x| (the Planck
  !--- denominator at long wavelengths, x = hc/(lambda k T) -> 0)
  pure real(kind=wp) function exp_minus_one(x) result(e)
    real(kind=wp), intent(in) :: x
    e = c_expm1(x)
  end function exp_minus_one
end module define
