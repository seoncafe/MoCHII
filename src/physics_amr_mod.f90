! MoCHII: copied from MoCafe_v2.00/src/physics_amr_mod.f90 (2026-07-11); the
! PAH survival and the leaf mixing of the grain components are MoCHII's.
module physics_amr_mod
!---------------------------------------------------------------------------
! Dust density laws of the AMR grid.
!
! 'laursen09' and 'laursen09_live' (Laursen et al. 2009): the dust follows the
! metals, and in ionized gas only part of it survives.  Relative to neutral gas
! of the same n_H, the grains present are
!   non-PAH grains   w_np  = x_HI + f_ion_dust x_HII
!   PAH grains       w_pah = x_HI + f_ion_dust f_ion_pah x_HII
! -- f_ion_dust of the dust survives in ionized gas, and f_ion_pah of the PAHs
! of that surviving dust.  With p0 the PAH share of the model's extinction at
! lambda_ref (dust_pah_ref_share), the reference extinction of a leaf is
!   rhokap = K n_H W,   W = (1 - p0) w_np + p0 w_pah,
!   K = (Z_global/Z_ref) cext_dust relative_DGR distance2cm dust_opac_norm.
! Only par%Z_global enters: grid_mod_amr refuses a metallicity column under
! either law, because rhokap could not then be split into its grains below.
! 'laursen09' takes x_HI from the input file once; 'laursen09_live' rebuilds
! rhokap from the computed state at every opacity refill (gas_opacity_fill).
!
! The PAH and non-PAH parts of a leaf are not stored; they follow from rhokap.
! With x_HII = 1 - x_HI, W is linear in x_HI,
!   W = c + (1 - c) x_HI,   c = f_ion_dust [(1 - p0) + p0 f_ion_pah],
! so x_HI = (W - c)/(1 - c) with W = rhokap/(K n_H), and
!   a = w_np/W,  b = w_pah/W         ((1 - p0) a + p0 b = 1)
! scale the model's non-PAH and PAH grains of the reference extinction.  That
! is the ionization state the opacity itself was built from (the live state
! under 'laursen09_live', the file's under 'laursen09'), so the two laws share
! one rule.  At c = 1 nothing is lost in ionized gas and a = b = 1.
!
! The other laws carry no ionized-gas depletion: every leaf has the model's own
! grain mixture (a = b = 1), and f_ion_dust, f_ion_pah do not enter.  The one
! mix (dust_leaf_grain_mix) serves the opacity, the grain heating and T_d, the
! photoelectric heating and gas-grain exchange, and the SEDust emission.
!---------------------------------------------------------------------------
  use define, only: wp, par
  implicit none
  private

  public :: dust_opac_norm, dust_pah_ref_share, dust_law_is_laursen
  public :: dust_survival, dust_leaf_grain_mix

  !--- Scale factor that put the INITIAL dust opacity on the requested
  !--- par%taumax (radial pole) or par%tauhomo (volume average).  It is
  !--- solved once, at grid setup, and then held fixed: for dust_density_law =
  !--- 'laursen09_live' every later opacity refill multiplies by it, so the
  !--- target sets the optical depth of the initial configuration and the
  !--- subsequent evolution comes from the ionization-dependent grain
  !--- survival alone.  It is deliberately never re-solved -- pinning the
  !--- realized tau to the target every iteration would defeat the live
  !--- dust model.  Without a target it stays 1.  Kept here rather than in
  !--- par because par%taumax/par%tauhomo are overwritten with the realized
  !--- values once the grid is built, so the factor cannot be recovered
  !--- from them afterward.
  real(wp), save :: dust_opac_norm = 1.0_wp

  !--- p0: the PAH share of the grain model's C_ext(lambda_ref), set with the
  !--- optics (gas_opacity_mod) before the grid is built; 0 without PAHs or
  !--- with optics from par%ion_dust_kext, which carries no PAH curve.
  real(wp), save :: dust_pah_ref_share = 0.0_wp

  !--- dust_density_law is 'laursen09' or 'laursen09_live' (set with p0).
  logical,  save :: dust_law_is_laursen = .false.

contains

  !=========================================================================
  ! W = (1 - p0) w_np + p0 w_pah: the dust of a leaf relative to neutral gas
  ! of the same n_H, under the laursen09 laws.
  !=========================================================================
  elemental real(wp) function dust_survival(xHI, xHII) result(w)
    real(wp), intent(in) :: xHI, xHII
    real(wp) :: p0
    p0 = dust_pah_ref_share
    w  = (1.0_wp - p0)*(xHI + par%f_ion_dust*xHII) &
       + p0*(xHI + par%f_ion_dust*par%f_ion_pah*xHII)
  end function dust_survival

  !=========================================================================
  ! Scales a (non-PAH) and b (PAH) of the model's grains in the reference
  ! extinction of leaf il: under the laursen09 laws they are recovered from
  ! rhokap (see the header); otherwise a = b = 1.
  !=========================================================================
  subroutine dust_leaf_grain_mix(il, a, b)
    use octree_mod,    only : amr_grid
    use gas_state_mod, only : gas_nH
    integer,  intent(in)  :: il
    real(wp), intent(out) :: a, b
    real(wp) :: p0, fd, fdp, c, kref, w, xh, wnp, wpah

    a = 1.0_wp;  b = 1.0_wp
    if (.not. dust_law_is_laursen) return
    p0  = dust_pah_ref_share
    fd  = par%f_ion_dust
    fdp = par%f_ion_dust*par%f_ion_pah
    c   = (1.0_wp - p0)*fd + p0*fdp
    if (c >= 1.0_wp) return
    kref = (par%Z_global/max(par%Z_ref, 1.0e-30_wp))*par%cext_dust &
         * par%relative_DGR*par%distance2cm*dust_opac_norm*gas_nH(il)
    if (kref <= 0.0_wp .or. amr_grid%rhokap(il) <= 0.0_wp) return
    w   = amr_grid%rhokap(il)/kref
    xh  = min(max((w - c)/(1.0_wp - c), 0.0_wp), 1.0_wp)
    wnp  = xh + fd*(1.0_wp - xh)
    wpah = xh + fdp*(1.0_wp - xh)
    w    = (1.0_wp - p0)*wnp + p0*wpah
    if (w <= 0.0_wp) return
    a = wnp/w;  b = wpah/w
  end subroutine dust_leaf_grain_mix

end module physics_amr_mod
