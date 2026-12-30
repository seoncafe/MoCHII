module ion_balance_mod
!---------------------------------------------------------------------------
! MoCHII: H/He photoionization equilibrium at fixed T_e.
!
! In each leaf, given the rate integrals Gamma_i (path estimators of the
! transported packets) and T_e = par%te_fixed, solve
!     n_HI  (Gamma_HI  + n_e C_HI )  = alpha_[AB](H II)   n_e n_HII
!     n_HeI (Gamma_HeI + n_e C_HeI)  = alpha_[AB](He II)  n_e n_HeII
!     n_HeII(Gamma_HeII+ n_e C_HeII) = alpha_[AB](He III) n_e n_HeIII
! with the closure  n_e = nH [ x_HII + y_He (x_HeII + 2 x_HeIII) ]
! by fixed-point iteration on n_e (closure_step).
! alpha_B when the ground-recombination photons are absorbed on the spot
! (par%recombination_continuum = 'on_the_spot'), alpha_A when they are
! transported (the default) or escape.
! With par%helium_charge_exchange (default on) the He-H charge-exchange
! reactions join both balances (cx_HeII_H and its companions below).
!
! The converged fractions are written to the gas-state arrays with
! under-relaxation par%ion_relax (1 = none; < 1 damps oscillation at sharp
! I-fronts, a known failure mode).
! The leaves are divided over all ranks of MPI_COMM_WORLD (gas_state_mod,
! gas_leaf_owner_first/stride); each rank solves its own from the reduced
! tallies and stores each leaf's new state over the old one once that
! leaf's change measures are formed; gas_state_update_end then completes
! the copy of every rank.
! The change measures are reduced over all ranks and broadcast
! from rank 0 so that every rank takes the same exit decision.
!---------------------------------------------------------------------------
  use define
  use gas_state_mod, only : gas_nH, gas_xHI, gas_xHII, gas_xHeI, gas_xHeII, &
                            gas_xHeIII, gas_ne, gas_Te, gas_nleaf, &
                            gas_state_update_end, &
                            gas_leaf_owner_first, gas_leaf_owner_stride
  use gas_rates_mod, only : gamma_HI, gamma_HeI, gamma_HeII, &
                            secondary_ionization
  use photoelectron_degradation_mod, only : ionized_fraction_svs
  use ion_score_mod, only : packet_crossed_leaf
  use recomb_mod
  implicit none
  private

  public :: gas_equilibrium_update, solve_ion_cell, charge_neutrality_ne
  public :: helium_change_measures, signed_change_measures, larger_state_sum
  public :: hydrogen_balance_residual, hydrogen_balance_residual_grid
  public :: cx_HeII_H, cx_HeI_Hp, cx_HeIII_H, cx_HeII_Hp
  public :: helium_charge_exchange_heating, nonradiative_HeII_H
  public :: NE_FLOOR_PER_H, under_relaxed
  public :: neutral_hydrogen_convergence_count

  !--- change measures and counts over some leaves (gas_equilibrium_update)
  type :: equilibrium_measures_type
     real(kind=wp) :: max_change = 0.0_wp        ! |d x_HII|
     real(kind=wp) :: signed_change = 0.0_wp     ! signed, in the leaf that holds it
     integer       :: leaf = 0                   ! that leaf
     real(kind=wp) :: sums(9) = 0.0_wp
     integer       :: xhi_counts(3) = 0
  end type equilibrium_measures_type

  !--- Lower bound on n_e/n_H in the cell solve and the charge-neutrality
  !--- closure: a guard against n_e = 0, not a physical floor.  n_e is the
  !--- charge-neutral root wherever that root lies above it.  Numerically,
  !--- every rate that multiplies n_e (alpha n_e, C n_e, the metal
  !--- recombinations) stays >= ~1e-43 s^-1 at n_H >= 1 cm^-3 and 3000 K,
  !--- far from underflow, so the stage ratios (capped at 1e150), the
  !--- logarithms of hydrogen_ionization_balance and n_e itself are finite
  !--- (with no ionizing photons and no collisional ionization the root is
  !--- n_e = 0, and the solve then stops here).  Physically, n_e/n_H = 1e-30
  !--- is far below any ionization neutral gas keeps: cosmic rays alone,
  !--- which MoCHII does not carry, give x_e >~ 1e-8.  Until 2026-09-26 the
  !--- bound was 1e-12, above the charge-neutral n_e of radiation-starved
  !--- leaves beyond the ionization front (1e-17 .. 1e-13 n_H measured), so
  !--- charge neutrality was not imposed there.
  real(kind=wp), parameter :: NE_FLOOR_PER_H = 1.0e-30_wp

  !--- ionization-potential differences for the detailed-balance reverses
  !--- [eV] (NIST ASD: H 13.598434, He 24.587387, He+ 54.417765):
  !--- He + H+ -> He+ + H and He+ + H+ -> He++ + H
  real(kind=wp), parameter :: DE_HEI_H  = 24.587387_wp - 13.598434_wp
  real(kind=wp), parameter :: DE_HEII_H = 54.417765_wp - 13.598434_wp

  !--- the metals at a trial n_HI, n_HII and n_e: their electrons [cm^-3] and
  !--- the charge exchange that makes H0 (per H+) and H+ (per H0) [s^-1]
  type metal_cascade_sums_type
     real(kind=wp) :: electrons = 0.0_wp
     real(kind=wp) :: h_recombination = 0.0_wp, h_ionization = 0.0_wp
  end type metal_cascade_sums_type

  !--- non-radiative He+ + H -> He + H+ (nonradiative_HeII_H), tabulated
  include 'heii_h_charge_exchange_data.inc'

contains

  !=========================================================================
  ! Single-cell H/He equilibrium at temperature T: fixed point on n_e.
  ! x* are in/out (start = current state).
  ! Shared by gas_equilibrium_update (fixed Te) and thermal_mod (Te solve).
  !=========================================================================
  ! With par%metal_ne and the optional leaf index il, electrons from the
  ! metal cascade join the n_e closure (species_ne; beyond the I-front
  ! they are the only electrons, e.g. n_e ~ n_CII in the PDR zone).
  !
  ! With par%charge_exchange = 'two_way' the reactions
  !     X^i + H^+ -> X^(i+1) + H^0        (rate R_cx_in  per H^+)
  !     X^(i+1) + H^0 -> X^i + H^+        (rate R_cx_out per H^0)
  ! enter hydrogen's balance as well as the metal cascade's, so the charge
  ! they move is conserved in the reacting pair:
  !     n_HI (Gamma_H + C_H n_e + R_cx_out) = (alpha_H n_e + R_cx_in) n_HII,
  ! solved for n_HII/n_HI with the exchange sums at each trial state
  ! (hydrogen_ionization_balance); x_HII is carried beside x_HI (yH), since
  ! beyond the ionization front 1 - x_HI cannot represent it.
  !
  ! With par%helium_charge_exchange the He-H reactions (rate coefficients
  ! k21 = cx_HeII_H, k12 = cx_HeI_Hp, k32 = cx_HeIII_H, k23 = cx_HeII_Hp)
  ! add, for each H,
  !     R_he_out = n_He (x_HeII k21 + x_HeIII k32)    (H0 -> H+)
  !     R_he_in  = n_He (x_HeI  k12 + x_HeII  k23)    (H+ -> H0)
  ! to hydrogen's balance, and n_HI k21 / n_HII k12 (k32 / k23 for the next
  ! stage) to helium's recombination / ionization, so the charge each
  ! reaction moves is counted on both sides.  The He fractions in R_he are
  ! those of the previous iterate; because an exchange
  ! moves charge without changing n_e, the loop then also requires x_HI and
  ! x_HeII to have stopped moving before it exits.
  !
  ! With par%hei_metastable_coupling (and il present) the He I 2^3S
  ! population n_3 = n_e [alpha_3 n_HeII + (q_13 + q_feed) n_HeI] / D
  ! (hei_metastable_mod) enters both balances at the current iterate:
  !  - helium: ionization of 2^3S by electrons (C_3) and photons (Phi_3)
  !    returns the atom to He+, adding (n_e C_3 + Phi_3) n_3 to He0 -> He+.
  !    n_3 is linear in n_HeI and n_HeII, so this is solved JOINTLY in the
  !    closed form, not lagged: with u = (n_e C_3 + Phi_3)/D, the share of
  !    2^3S atoms that end ionized,
  !      n_HeII/n_HeI = [Gamma + C n_e + u (q_13 + q_feed) n_e (+ CX)]
  !                     / [(alpha - u alpha_3) n_e (+ CX)],
  !    i.e. a share u of the triplet recombinations is undone and a share u
  !    of the collisional triplet excitations becomes a two-step ionization.
  !    alpha - u alpha_3 > 0 always (alpha_3 = f_3S alpha_B < alpha_B <= alpha).
  !    D is evaluated at this iterate's n_e and n_HI.
  !  - hydrogen: Penning + associative ionization He(2^3S) + H0 adds n_3 Q_31
  !    to the H0 ionization rate; n_3 there uses the previous iterate's
  !    helium fractions (the lag rhe_* already carry), so the exit test then
  !    also requires x_HI and x_HeII to have stopped moving.
  subroutine solve_ion_cell(gH, gHe1, gHe2, nH, T, caseA, &
                            xHI, xHeI, xHeII, ne, il, f_h_only, xHII, xHeIII, &
                            settled_out)
    use species_mod, only : species_ne_prepare, species_metal_sums, n_elements, &
                            metal_rates_type, metal_rates_at_electron_density
    use hei_metastable_mod, only : hei_triplet_rates_type, hei_triplet_rates, &
                                   hei_triplet_destruction, &
                                   hei_triplet_population, hei_phi3_rate
    use hei_recombination_photons_mod, only : hei_ground_nodes_type, &
                                   hei_ground_nodes, hei_on_the_spot_sources
    use heii_recombination_photons_mod, only : heii_ots_nodes_type, &
                                   heii_ots_nodes, heii_on_the_spot_sources
    real(kind=wp), intent(in)    :: gH, gHe1, gHe2, nH, T
    logical,       intent(in)    :: caseA
    real(kind=wp), intent(inout) :: xHI, xHeI, xHeII
    real(kind=wp), intent(out)   :: ne
    integer,       intent(in), optional :: il
    !--- fraction of the on-the-spot photons only H0 can absorb (the He I
    !--- excited cascade, the He II cascade below the He0 edge) that H0 did
    !--- absorb: 1 unless they outnumber hydrogen's recombinations
    real(kind=wp), intent(out), optional :: f_h_only
    !--- x_HII, to its own relative precision: beyond the ionization front
    !--- (x_HII ~ 1e-10 .. 1e-17) 1 - x_HI does not carry it.  In: the start
    !--- state beside x_HI (the stored gas_xHII); out: the solved state.
    !--- Left out, the solve starts from 1 - x_HI.
    real(kind=wp), intent(inout), optional :: xHII
    !--- x_HeIII likewise (the stored gas_xHeIII): the solve forms the three
    !--- helium fractions from the stage ratios r1 = n(He+)/n(He0) and
    !--- r2 = n(He2+)/n(He+), each to full relative precision, where
    !--- 1 - x_HeI - x_HeII is rounding once He2+ is scarce.  Left out, the
    !--- solve starts from max(0, 1 - x_HeI - x_HeII).
    real(kind=wp), intent(inout), optional :: xHeIII
    !--- .true. when the fixed point met its n_e and stage tests before the
    !--- cap on the passes (the state returned is the last iterate either way)
    logical, intent(out), optional :: settled_out
    logical :: fixed_point_met
    real(kind=wp) :: aH, aHe2, aHe3, cH, cHe1, cHe2, yHe
    type(metal_rates_type) :: metal_rates
    real(kind=wp) :: ne_old, xHe3, r1, r2
    real(kind=wp) :: nem, r_cx_in, r_cx_out
    real(kind=wp) :: k21, k12, k32, k23, rhe_in, rhe_out, xHI_old, xHeII_old
    real(kind=wp) :: xHe3_old
    real(kind=wp) :: gHt, gHe1t, dgHI, dgHeI, dh1, dh2, dh3
    logical :: with_metal_ne, with_metal_cx, with_he_cx, with_sec, settled
    logical :: accelerated            ! step from the slope of the last passes
    real(kind=wp) :: x_start(5)       ! x_HI, x_HII, x_HeI, x_HeII, x_HeIII
    real(kind=wp) :: ne_step, ne_before, ne_map   ! closure_step
    logical :: with_meta, with_ots, with_heii_ots
    type(hei_triplet_rates_type) :: hr
    type(hei_ground_nodes_type)  :: gnodes
    type(heii_ots_nodes_type)    :: hnodes
    real(kind=wp) :: aHe3B, yH3, yHe3, sH3, sHe3, num2, den2, sH3o, sfix
    real(kind=wp) :: recH, ionH, yH, yH_old, sabs, supply, u_prev
    real(kind=wp) :: aHe2B, a1He, y_ots, s_gnd, s_exc
    real(kind=wp) :: phi3, r_pen, u3, num1, den1, gHe1b
    logical :: joint
    type(metal_cascade_sums_type) :: cascade
    integer :: it

    !--- the two feedbacks are independent: counting the metal electrons is
    !--- par%metal_ne, conserving charge in the charge-exchange pair is
    !--- par%charge_exchange.  Either one needs the (leaf, T) rate cache.
    with_metal_ne = .false.
    with_metal_cx = .false.
    if (present(il) .and. par%use_metals .and. n_elements > 0) then
       with_metal_ne = par%metal_ne
       with_metal_cx = trim(par%charge_exchange) == 'two_way'
    end if
    !--- T is fixed inside the fixed point: evaluate the metal rate
    !--- coefficients once (species_metal_sums reduces each iteration
    !--- below to multiply-adds).
    if (with_metal_ne .or. with_metal_cx) call species_ne_prepare(il, T)

    yHe = par%abund_He
    if (caseA) then
       aH = alphaA_HII(T);  aHe2 = alphaA_HeII(T);  aHe3 = alphaA_HeIII(T)
    else
       aH = alphaB_HII(T);  aHe2 = alphaB_HeII(T);  aHe3 = alphaB_HeIII(T)
    end if
    cH = ci_HI(T);  cHe1 = ci_HeI(T);  cHe2 = ci_HeII(T)
    with_he_cx = par%helium_charge_exchange .and. yHe > 0.0_wp
    if (with_he_cx) then
       k21 = cx_HeII_H(T);   k12 = cx_HeI_Hp(T)
       k32 = cx_HeIII_H(T);  k23 = cx_HeII_Hp(T)
    end if
    rhe_in = 0.0_wp;  rhe_out = 0.0_wp
    !--- secondary ionization by fast photoelectrons (par%use_sec_ion) at the
    !--- current iterate: x, n_HI and n_HeI of this very solve, not of the
    !--- previous transport pass.
    with_sec = par%use_sec_ion .and. present(il)
    gHt = gH;  gHe1t = gHe1
    !--- He I 2^3S coupling: the rate set at this T once, Phi_3 of the leaf
    with_meta = par%hei_metastable_coupling .and. present(il) .and. yHe > 0.0_wp
    if (with_meta) then
       hr   = hei_triplet_rates(T)
       phi3 = hei_phi3_rate(il)
    end if
    r_pen = 0.0_wp
    !--- case-B on-the-spot He I recombination photons (par%hei_on_the_spot,
    !--- hei_recombination_photons_mod): the excited cascade and the share y
    !--- of the ground captures that H0 absorbs ionize hydrogen; helium keeps
    !--- alpha_B + y alpha_1.  The share y falls with n(H0), so the ground
    !--- captures join hydrogen's photoionization rate per H0 at the previous
    !--- iterate.  The excited photons lie below the He0 edge and have no
    !--- other absorber: their number does not fall with n(H0), so they are
    !--- an absolute source sfix (per n_H) in hydrogen's balance, which
    !--- x_HI = 0 bounds where they outnumber hydrogen's recombinations
    !--- (heii_recombination_photons_mod, "Absorption limit").
    with_ots = par%hei_on_the_spot .and. (.not. caseA) .and. present(il) &
               .and. yHe > 0.0_wp
    if (with_ots) then
       gnodes = hei_ground_nodes(T)
       aHe2B  = aHe2
       a1He   = alphaA_HeII(T) - aHe2B
    end if
    !--- case-B on-the-spot He III recombination photons (par%heii_on_the_spot,
    !--- heii_recombination_photons_mod): the ground-capture shares y_H, y_He
    !--- and the excited cascade ionize H0 and He0.  Both sources join the
    !--- photoionization rates per absorber at the previous iterate, as the
    !--- He I ground captures do, except H0's share of the excited cascade,
    !--- which joins sfix (heii_recombination_photons_mod, "Absorption
    !--- limit"); He III keeps alpha_B + (y_H + y_He) alpha_1.  As a
    !--- rate per He0 the source stays finite as n(He0) -> 0 (its share falls
    !--- with it); a source count held at the previous share
    !--- could exceed the He+ -> He0 recombinations that replenish He0 and
    !--- leave the closed form without a positive solution.  In the He2+
    !--- zone, where H0 and He0 are both trace absorbers, even the lagged
    !--- rate per He0 let the two shares trade places from pass to pass, so
    !--- there the two neutral fractions are solved together
    !--- (joint_neutral_fractions, below).
    with_heii_ots = par%heii_on_the_spot .and. (.not. caseA) .and. &
                    present(il) .and. yHe > 0.0_wp
    if (with_heii_ots) then
       hnodes = heii_ots_nodes(T)
       aHe3B  = aHe3
    end if

    if (present(xHeIII)) then
       xHe3 = xHeIII
    else
       xHe3 = max(0.0_wp, 1.0_wp - xHeI - xHeII)
    end if
    !--- x_HII from here on is carried as its own variable (yH): beyond the
    !--- ionization front 1 - x_HI cannot represent it
    if (present(xHII)) then
       yH = xHII
    else
       yH = 1.0_wp - xHI
    end if
    ne = nH * (yH + yHe*(xHeII + 2.0_wp*xHe3))
    ne = max(ne, NE_FLOOR_PER_H*nH)
    nem = 0.0_wp;  r_cx_in = 0.0_wp;  r_cx_out = 0.0_wp
    sfix = 0.0_wp
    fixed_point_met = .false.
    !--- share of the way from n_e to the n_e of the solved state that a pass
    !--- moves: 1/(1 - G') for the map G of the pass, at the start with the G'
    !--- of pure hydrogen, d ln x_HII/d ln n_e = -x_HI, then from the last two
    !--- passes (closure_step).  That slope describes a pass that is a function
    !--- of n_e alone, or nearly (the lagged helium charge exchange and 2^3S).
    !--- The secondary electrons and the on-the-spot photons feed the last
    !--- state back too strongly for it: there the share is 1/2 from the
    !--- start.  A cell that 40 passes did not settle starts again from its
    !--- initial state with the share 1/2.  Where 200 passes with 1/2 did not
    !--- settle either, the state jumps back and forth (secondary electrons of
    !--- keV photons), and the share is 1/4 for up to 200 more.
    accelerated = .not. (with_sec .or. with_ots .or. with_heii_ots)
    x_start     = [xHI, yH, xHeI, xHeII, xHe3]
    if (accelerated) then
       ne_step = 1.0_wp/(1.0_wp + min(max(xHI, 0.0_wp), 1.0_wp))
    else
       ne_step = 0.5_wp
    end if
    it = 0
    do while (it < 400)
       it = it + 1
       if (accelerated .and. it > 40) then
          xHI   = x_start(1)
          yH    = x_start(2)
          xHeI  = x_start(3)
          xHeII = x_start(4)
          xHe3  = x_start(5)
          ne    = max(nH*(yH + yHe*(xHeII + 2.0_wp*xHe3)), NE_FLOOR_PER_H*nH)
          ne_step     = 0.5_wp
          accelerated = .false.
          it          = 1
       end if
       if (it > 200) ne_step = 0.25_wp
       ne_old = ne
       xHI_old = xHI;  yH_old = yH;  xHeII_old = xHeII;  xHe3_old = xHe3
       !--- ln(n_HII/n_HI) of the previous iterate, where the root search of
       !--- hydrogen_ionization_balance starts (-700 / 700 bound it)
       u_prev = log(max(yH, 1.0e-300_wp)) - log(max(xHI, 1.0e-300_wp))
       if (with_sec) then
          call secondary_ionization(il, ionized_fraction_svs(ne, nH, yHe*nH), &
               nH*xHI, nH*yHe*xHeI, nH*yHe*xHeII, dgHI, dgHeI, dh1, dh2, dh3)
          gHt = gH + dgHI;  gHe1t = gHe1 + dgHeI
       end if
       if (with_ots) then
          call hei_on_the_spot_sources(il, T, nH, ne, xHI, xHeI, xHeII, gnodes, &
                                       y_ots, s_gnd, s_exc)
          gHt  = gH + s_gnd/(nH*max(xHI, 1.0e-12_wp))
          if (with_sec) gHt = gHt + dgHI
          aHe2 = aHe2B + y_ots*a1He
          sfix = s_exc/nH
       end if
       joint = .false.
       if (with_heii_ots) then
          call heii_on_the_spot_sources(hnodes, ne, nH*xHI, yHe*nH*xHeI, &
               yHe*nH*xHeII, yHe*nH*xHe3, yH3, yHe3, sH3, sHe3, sH3o)
          if (.not. (with_sec .or. with_ots)) gHt = gH
          if (.not. with_sec) gHe1t = gHe1
          gHe1b = gHe1t
          gHt   = gHt   + sH3/(nH*max(xHI, 1.0e-12_wp))
          gHe1t = gHe1t + sHe3/(yHe*nH*max(xHeI, 1.0e-12_wp))
          aHe3  = aHe3B + (yH3 + yHe3)*hnodes%a1
          !--- in the He2+ zone H0 and He0 are both trace absorbers of the
          !--- same cascade, and their shares are solved together
          !--- (joint_neutral_fractions) instead of He0's being lagged
          joint = xHe3 > 1.0e-3_wp
       end if
       if (with_he_cx) then
          rhe_out = yHe*nH*(xHeII*k21 + xHe3*k32)
          rhe_in  = yHe*nH*(xHeI*k12  + xHeII*k23)
       end if
       !--- the stage densities the two charge-exchange sums need depend on
       !--- n_HI and n_HII through the charge-exchange terms of the cascade
       !--- itself.  Taking them from the previous iterate was the whole
       !--- difficulty: substituting into hydrogen's balance with the charge-exchange terms lagged gives a map of slope
       !--- R_in/(R_in + alpha_H n_e), which tends to 1 in partially neutral
       !--- gas, so the exit test below was met only after 124 passes at
       !--- x_HII = 0.18, 239 at 0.10 and 1285 at 0.021 against the 200-pass
       !--- cap, and such a cell left this loop with x_HII high by ~8%.
       !--- hydrogen_ionization_balance removes that by solving the balance at
       !--- this n_e rather than substituting into it: one call now reaches the
       !--- converged state to 3.6e-11 at every x_HII down to 0.02
       !--- (md/ION_BALANCE_CONVERGENCE_PLAN.md, S1 to S3).
       if (with_metal_ne .or. with_metal_cx) &
          call metal_rates_at_electron_density(ne_old, metal_rates)
       if (with_meta) then
          !--- Penning ionization of H by He(2^3S), n_3 from this iterate's
          !--- n_e, x_HI and the previous iterate's helium (lagged, like the
          !--- rhe terms, which are zero here without helium charge exchange);
          !--- an ionization of H0, so it joins Gamma_H.
          r_pen = hr%pen*hei_triplet_population(hr, ne, nH*xHI, &
                     yHe*nH*xHeI, yHe*nH*xHeII, phi3)
       end if
       !--- hydrogen's balance at this n_e (hydrogen_ionization_balance):
       !--- recombinations per H+ and ionizations per H0 other than the
       !--- metal charge exchange, which the root evaluates at each trial
       !--- state when it is two-way and which hydrogen's balance leaves out
       !--- when it acts on the metals alone; the helium and
       !--- Penning terms are lagged (zero when their options are off), and
       !--- the on-the-spot cascades enter as the absolute source sfix plus
       !--- H0's share of the He II cascade at each trial.  Solved in the
       !--- ratio n_HII/n_HI, so x_HII keeps its relative precision beyond
       !--- the ionization front, where it is ~1e-10 .. 1e-17.
       recH = aH*ne + rhe_in
       ionH = gHt + cH*ne + rhe_out + r_pen
       if (joint) then
          call joint_neutral_fractions()
       else if (with_metal_cx .or. with_ots .or. with_heii_ots) then
          call hydrogen_ionization_balance(nH, ne, recH, ionH, sfix, &
                  with_heii_ots, hnodes, yHe*nH*xHeI, yHe*nH*xHe3, &
                  with_metal_cx, metal_rates, xHI, yH, u_prev, cascade)
       else if (recH + ionH > 0.0_wp) then
          xHI = recH/(recH + ionH)
          yH  = ionH/(recH + ionH)
       else
          xHI = 1.0_wp;  yH = 0.0_wp
       end if
       !--- the metal electrons, and with two-way exchange its sums, at the
       !--- hydrogen just solved: returned by its root where that evaluated
       !--- the cascade last at the solution, computed here otherwise
       if (with_metal_cx .and. .not. joint) then
          nem = cascade%electrons
          r_cx_in = cascade%h_recombination
       else if (with_metal_ne .or. with_metal_cx) then
          call species_metal_sums(nH, nH*xHI, nH*yH, metal_rates, &
                                  nem, r_cx_in, r_cx_out)
          if (.not. with_metal_cx) r_cx_in = 0.0_wp
       end if
       !--- r1 = He+/He0, r2 = He++/He+.  Cap at 1e150 (physical values stay
       !--- below ~1e15 given the ne floor) so r1*r2 cannot overflow to Inf
       !--- and produce a 0*Inf = NaN in xHeII below.
       if (with_heii_ots) then
          !--- the same balances as the branches below, assembled term by term
          !--- so that the He III photons (already in gHe1t and aHe3) leave the
          !--- other paths' arithmetic untouched
          num1 = gHe1t + cHe1*ne
          den1 = aHe2*ne
          num2 = gHe2 + cHe2*ne
          den2 = aHe3*ne
          if (with_meta) then
             u3   = (ne*hr%c3 + phi3)/hei_triplet_destruction(hr, ne, nH*xHI, phi3)
             num1 = num1 + u3*(hr%q13 + hr%qfeed)*ne
             den1 = den1 - u3*hr%alpha3*ne
          end if
          if (with_he_cx) then
             num1 = num1 + k12*nH*yH
             den1 = den1 + k21*nH*xHI
             num2 = num2 + k23*nH*yH
             den2 = den2 + k32*nH*xHI
          end if
          r1 = min(num1/den1, 1.0e150_wp)
          r2 = min(num2/den2, 1.0e150_wp)
       else if (with_meta) then
          !--- He0 -> He+ through 2^3S, solved jointly (header comment)
          u3   = (ne*hr%c3 + phi3)/hei_triplet_destruction(hr, ne, nH*xHI, phi3)
          num1 = gHe1t + cHe1*ne + u3*(hr%q13 + hr%qfeed)*ne
          den1 = (aHe2 - u3*hr%alpha3)*ne
          if (with_he_cx) then
             num1 = num1 + k12*nH*yH
             den1 = den1 + k21*nH*xHI
             r2 = min((gHe2 + cHe2*ne + k23*nH*yH) &
                      / (aHe3*ne + k32*nH*xHI), 1.0e150_wp)
          else
             r2 = min((gHe2 + cHe2*ne) / (aHe3*ne), 1.0e150_wp)
          end if
          r1 = min(num1/den1, 1.0e150_wp)
       else if (with_he_cx) then
          r1 = min((gHe1t + cHe1*ne + k12*nH*yH) &
                   / (aHe2*ne + k21*nH*xHI), 1.0e150_wp)
          r2 = min((gHe2 + cHe2*ne + k23*nH*yH) &
                   / (aHe3*ne + k32*nH*xHI), 1.0e150_wp)
       else
          r1 = min((gHe1t + cHe1*ne) / (aHe2*ne), 1.0e150_wp)
          r2 = min((gHe2 + cHe2*ne) / (aHe3*ne), 1.0e150_wp)
       end if
       if (.not. joint) then
          xHeI   = 1.0_wp / (1.0_wp + r1 + r1*r2)
          xHeII  = xHeI * r1
          xHe3 = xHeII * r2
       end if
       ne = nH * (yH + yHe*(xHeII + 2.0_wp*xHe3))
       if (with_metal_ne) ne = ne + nem
       ne = max(ne, NE_FLOOR_PER_H*nH)
       if (accelerated .and. it > 1) &
          call closure_step(it, ne_old, ne, ne_before, ne_map, ne_step)
       ne_before = ne_old
       ne_map    = ne
       ne = max(ne_old + ne_step*(ne_map - ne_old), NE_FLOOR_PER_H*nH)
       settled = .true.
       if (with_he_cx .or. with_sec .or. with_meta .or. with_ots &
           .or. with_heii_ots) settled = &
          hydrogen_settled() &
          .and. abs(xHeII - xHeII_old) <= 1.0e-10_wp*xHeII + tiny(1.0_wp) &
          .and. abs(xHe3 - xHe3_old) <= 1.0e-10_wp*xHe3 + tiny(1.0_wp)
       !--- the distance of n_e from the n_e of its state, whatever step
       !--- follows
       if (abs(ne_map - ne_old) <= 2.0e-10_wp*ne_old .and. settled) then
          fixed_point_met = .true.
          exit
       end if
    end do
    if (present(settled_out)) settled_out = fixed_point_met
    !--- the share of the on-the-spot photons given to H0 that it can absorb
    !--- at the state reached: no more than the recombinations (and charge
    !--- exchanges) that make H0.  1 wherever the balance closed; below 1
    !--- only where the helium cascades outnumber that supply, where no local
    !--- balance exists (heii_recombination_photons_mod, "Absorption limit")
    !--- and the photons beyond it are dropped from the heat too.
    if (present(f_h_only)) then
       f_h_only = 1.0_wp
       if (with_ots .or. with_heii_ots) then
          sabs = 0.0_wp
          if (with_ots) then
             call hei_on_the_spot_sources(il, T, nH, ne, xHI, xHeI, xHeII, &
                                          gnodes, y_ots, s_gnd, s_exc)
             sabs = s_gnd + s_exc
          end if
          if (with_heii_ots) then
             call heii_on_the_spot_sources(hnodes, ne, nH*xHI, yHe*nH*xHeI, &
                  yHe*nH*xHeII, yHe*nH*xHe3, yH3, yHe3, sH3, sHe3, sH3o)
             sabs = sabs + sH3 + sH3o
          end if
          supply = (aH*ne + r_cx_in + rhe_in)*nH*yH
          if (sabs > supply) f_h_only = max(supply, 0.0_wp)/sabs
       end if
    end if
    if (present(xHII)) xHII = yH
    if (present(xHeIII)) xHeIII = xHe3

  contains

    !--- hydrogen has stopped moving: the smaller of x_HI and x_HII, which
    !--- the balance resolves to its own relative precision, changed by no
    !--- more than 1e-10 of itself (the larger one is its complement)
    logical function hydrogen_settled()
      if (xHI <= yH) then
         hydrogen_settled = abs(xHI - xHI_old) <= 1.0e-10_wp*xHI + tiny(1.0_wp)
      else
         hydrogen_settled = abs(yH - yH_old) <= 1.0e-10_wp*yH + tiny(1.0_wp)
      end if
    end function hydrogen_settled

    !=======================================================================
    ! H0 and He0 in the He2+ zone, where both are trace absorbers of the
    ! He II on-the-spot cascade (the parts above the He0 edge are shared by
    ! opacity, n sigma) and of the He2+ ground captures (shared with He+).
    ! With He0's share entering its balance as a rate per He0 at the
    ! previous iterate, the two shares traded places from pass to pass and
    ! a cell could leave the loop with hydrogen's balance open by O(1)
    ! (He/H = 0.1: 0.89 in the He III core of the G2a run; He/H = 0.2 in
    ! tests/heii_on_the_spot (g)).  Here, at this pass's n_e and He2+/He+
    ! ratio r2, x_HeI is the root of helium's balance
    !
    !    F(x) = N1 x + s_He(x_HI(x), x)/(y n_H) - D1 (1 - x)/(1 + r2) ,
    !
    ! N1 the ionization rate of He0 per He0 without the He II photons, D1
    ! the recombination rate of He+ per He+, s_He the He0 share of the He II
    ! photons at the trial state, and x_HI(x) hydrogen's own root at that
    ! n(He0) (hydrogen_ionization_balance).  F(0) < 0 while hydrogen's root
    ! stays finite as n(He0) -> 0, because the He0 share then vanishes with
    ! n(He0); F rises with x (He0's share grows, H0's falls), so the root
    ! is unique; Illinois in ln x, which can be 1e-12.  Where the cascades
    ! outnumber both recombination supplies, hydrogen's root falls with
    ! n(He0), He0's share stays finite and F(0) > 0: helium_supply_limit.  The charge-exchange and 2^3S terms of N1 and D1 are taken at
    ! the trial x_HI, the He2+/He+ ratio at the pass's (lagged) state.
    !=======================================================================
    subroutine joint_neutral_fractions()
      real(kind=wp) :: ta, tb, tx, Fa, Fb, Fx, scale
      integer :: k
      r2 = min(helium_upper_ratio(), 1.0e150_wp)
      ta = log(1.0e-30_wp);  Fa = helium_residual(ta)
      tb = 0.0_wp;           Fb = helium_residual(tb)
      if (Fb <= 0.0_wp) then
         tx = tb
      else if (Fa >= 0.0_wp) then
         call helium_supply_limit(ta)
         return
      else
         scale = abs(Fa) + abs(Fb)
         tx = tb
         do k = 1, 100
            if (Fb == Fa) exit
            tx = tb - Fb*(tb - ta)/(Fb - Fa)
            tx = min(max(tx, min(ta, tb)), max(ta, tb))
            Fx = helium_residual(tx)
            if (abs(Fx) <= 1.0e-14_wp*scale) exit
            if (abs(tb - ta) <= 1.0e-12_wp) exit
            if (Fx*Fb < 0.0_wp) then
               ta = tb;  Fa = Fb
            else
               Fa = 0.5_wp*Fa         ! Illinois
            end if
            tb = tx;  Fb = Fx
         end do
      end if
      Fx = helium_residual(tx)        ! leaves x_HI and helium at the root
    end subroutine joint_neutral_fractions

    !--- Both neutrals absorption-limited: even at x_HeI = e^lnx (1e-30),
    !--- with x_HI at hydrogen's own root, He0 would absorb more He II
    !--- photons than He+ -> He0 recombinations supply, which happens when
    !--- the cascades outnumber hydrogen's and helium's recombinations
    !--- together.  No local balance exists for both; He0 is given exactly
    !--- its supply (F = 0) by raising H0's share, i.e. x_HI above
    !--- hydrogen's root at fixed x_HeI, and hydrogen's excess is what
    !--- f_h_only then drops from the heat and the H0 absorptions.  Only the
    !--- ratio n_HI/n_HeI matters here; F falls with x_HI (H0's share
    !--- grows) and is negative at x_HI = 1, so Illinois in ln x_HI.
    subroutine helium_supply_limit(lnx)
      real(kind=wp), intent(in) :: lnx
      real(kind=wp) :: ha, hb, hx, Fa, Fb, Fx
      integer :: k
      Fa = helium_residual(lnx)
      ha = log(max(xHI, 1.0e-300_wp))
      hb = 0.0_wp;  Fb = helium_residual(lnx, hb)
      hx = hb
      if (Fb < 0.0_wp) then
         do k = 1, 200
            if (Fb == Fa) exit
            hx = hb - Fb*(hb - ha)/(Fb - Fa)
            hx = min(max(hx, min(ha, hb)), max(ha, hb))
            Fx = helium_residual(lnx, hx)
            if (abs(Fx) <= 1.0e-14_wp*(abs(Fa) + abs(Fb))) exit
            if (abs(hb - ha) <= 1.0e-13_wp*max(1.0_wp, abs(hx))) exit
            if (Fx*Fb < 0.0_wp) then
               ha = hb;  Fa = Fb
            else
               Fa = 0.5_wp*Fa         ! Illinois
            end if
            hb = hx;  Fb = Fx
         end do
      end if
      Fx = helium_residual(lnx, hx)   ! leaves the state at the root
    end subroutine helium_supply_limit

    !--- He2+/He+ at the pass's state (the same terms as the r2 of the
    !--- closed forms below)
    real(kind=wp) function helium_upper_ratio() result(r)
      r = (gHe2 + cHe2*ne)/(aHe3*ne)
      if (with_he_cx) r = (gHe2 + cHe2*ne + k23*nH*yH) &
                          /(aHe3*ne + k32*nH*xHI)
    end function helium_upper_ratio

    !--- F at x_HeI = exp(lnx); sets xHI, xHeI, xHeII, xHeIII to that state.
    !--- x_HI is hydrogen's root there, or exp(lnxh) where given
    !--- (helium_supply_limit, hydrogen's balance left open)
    real(kind=wp) function helium_residual(lnx, lnxh) result(F)
      real(kind=wp), intent(in) :: lnx
      real(kind=wp), intent(in), optional :: lnxh
      real(kind=wp) :: n1, d1, y_h, y_he, s_h, s_he, s_ho
      xHeI   = exp(lnx)
      xHeII  = (1.0_wp - xHeI)/(1.0_wp + r2)
      xHe3 = xHeII*r2
      if (present(lnxh)) then
         xHI = exp(lnxh);  yH = 1.0_wp - xHI
      else
         call hydrogen_ionization_balance(nH, ne, recH, ionH, sfix, &
                 .true., hnodes, yHe*nH*xHeI, yHe*nH*xHe3, &
                 with_metal_cx, metal_rates, xHI, yH, u_prev)
      end if
      call heii_on_the_spot_sources(hnodes, ne, nH*xHI, yHe*nH*xHeI, &
           yHe*nH*xHeII, yHe*nH*xHe3, y_h, y_he, s_h, s_he, s_ho)
      n1 = gHe1b + cHe1*ne
      d1 = aHe2*ne
      if (with_meta) then
         u3 = (ne*hr%c3 + phi3)/hei_triplet_destruction(hr, ne, nH*xHI, phi3)
         n1 = n1 + u3*(hr%q13 + hr%qfeed)*ne
         d1 = d1 - u3*hr%alpha3*ne
      end if
      if (with_he_cx) then
         n1 = n1 + k12*nH*yH
         d1 = d1 + k21*nH*xHI
      end if
      F = n1*xHeI + s_he/(yHe*nH) - d1*xHeII
    end function helium_residual

  end subroutine solve_ion_cell

  !=========================================================================
  ! He-H charge-exchange rate coefficients [cm^3 s^-1]
  ! (par%helium_charge_exchange).  The Kingdon & Ferland (1996, ApJS 106,
  ! 205; KF96) Table 1 fits used for He++ + H (and, before 2026-09-26, for
  ! the non-radiative He+ + H) are their eq. (7),
  !   k = a 1e-9 t4^b [1 + c exp(d t4)],  t4 = T/1e4.
  !
  ! cx_HeII_H: He+ + H -> He + H+, the sum of two channels that the common
  ! calculation (Zygelman, Dalgarno, Kimura & Lane 1989, PRA 40, 2340) keeps
  ! apart:
  !  - radiative, He+ + H -> He + H+ + photon, through the A 1Sigma+ ->
  !    X 1Sigma+ transition: 1.20e-15 (T/300)^0.25 (Stancil, Lepp &
  !    Dalgarno 1998, ApJ 509, 1, Table 1 reaction 19; read: "Zygelman et
  !    al. 1989, multiplied by 0.25 to account for approach probability
  !    factor").  That fit is one quarter of Zygelman's "Direct" column
  !    (5.36, 4.21, 4.41, 4.50, 4.83, 5.99e-15 at 1, 10, 100, 200, 400,
  !    1000 K; the fit is 0.83x the quarter at 100 K and 1.08x at 1000 K;
  !    the "Total" column adds radiative association to HeH+), the quarter
  !    being the
  !    probability of approach in the singlet,
  !    (2S+1)(2-delta_0Lambda) / [(2L_a+1)(2S_a+1)(2L_b+1)(2S_b+1)] = 1/4
  !    for He+(2S) + H(2S) (Courtney et al. 2021, ApJ 919, 70, eqs. 4-6).
  !    Zygelman tabulates only to 1000 K, so above that the T^0.25 is an
  !    extrapolation.  Courtney et al. recompute the process to 1e6 K (their
  !    Fig. 3; md/heii_h_charge_exchange/RADIATIVE_CHANNEL_2026-09-26.md):
  !    the fit is within 2% of it over 1e3-1e4 K, 7-13% high at 1.5e4-3e4 K
  !    and 2-3x low below 1000 K.  Until 2026-09-26 MoCHII used Glover &
  !    Jappsen (2007) R26, 1.25e-15 (T/300)^0.25, the same data with a 4%
  !    higher normalization (3-6% above Courtney over 1e3-1e4 K); EXHALE
  !    carries the same SLD98 row.
  !  - non-radiative, He+ + H -> He(1s2) + H+: nonradiative_HeII_H, from
  !    the reverse calculation of Loreau, Ryabchenko & Vaeck (2014, J. Phys.
  !    B 47, 135204; read) by microscopic reversibility, unpolarized (the
  !    statistical weights give the singlet 1/4); tabulated offline by
  !    tools/fitting/make_heii_h_charge_exchange.py (validity there and at
  !    the function).  It replaced (2026-09-26) the KF96 He+ row, a = 7.47e-6,
  !    b = 2.06, c = 9.93, d = -3.89, which at 5e4-1e5 K reproduces
  !    Zygelman's singlet-conditional rate without the 1/4, and below 2e4 K
  !    exceeds the bound Zygelman's own Figure 8 sets (>= 11x at 1e4 K), so
  !    no constant factor could have mended it; it was 93x this rate at
  !    1e4 K (md/heii_h_charge_exchange/).
  !   At 8000 K the two give 2.73e-15 and 9.7e-17 cm^3 s^-1: the radiative
  !   channel carries He+ + H at nebular temperatures.
  ! cx_HeI_Hp: He + H+ -> He+ + H, the detailed-balance reverse of the
  ! non-radiative channel alone (the radiative channel has no collisional
  ! reverse):
  !   k = [g(He+) g(H) / (g(He) g(H+))] exp(-dE/kT) k_nr = 4 exp(-dE/kT) k_nr,
  ! dE = 10.989 eV; the reduced-mass factor (mu/mu')^(3/2) of the two pairs
  ! is 1 + 6e-4 and is dropped.  One process, so one calculation and its
  ! reverse.
  !   The direct calculation of this endothermic direction by Kimura, Lane,
  ! Dalgarno & Dixson (1993, ApJ 405, 801; Glover & Jappsen 2007 R27 fit it)
  ! is NOT used, for a reason read from the published paper (p. 802): its
  ! Table 1 gives charge-transfer cross sections from 20 eV only, above a
  ! 10.99 eV threshold, and the Table 3 rates it integrates to imply an
  ! apparent activation energy of 4.33 eV between 8000 and 1e4 K (15.2 eV
  ! between 6000 and 8000 K).  For an endothermic reaction the Tolman
  ! activation energy cannot fall below about E_th - (3/2) kT = 9.7 eV
  ! there, so the table is not reliable at nebular temperatures.  It was
  ! adopted for a few hours on 2026-09-24 (35x this rate at 1e4 K, 0.16x at
  ! 3e4 K); the Lexington benchmarks moved by 0.02 K or less either way.
  ! cx_HeIII_H: He++ + H -> He+ + H+, KF96 He++ row, a = 1e-5, b = c = d = 0
  ! (1e3-1e7 K; West, Lane & Cohen 1982).  cx_HeII_Hp is its detailed-
  ! balance reverse: the statistical-weight ratio g(He++) g(H) /
  ! (g(He+) g(H+)) is 1 and dE = 40.819 eV.
  !=========================================================================
  real(kind=wp) function cx_HeII_H(T) result(k)
    real(kind=wp), intent(in) :: T
    k = 1.20e-15_wp*(T/300.0_wp)**0.25_wp + nonradiative_HeII_H(T)
  end function cx_HeII_H

  real(kind=wp) function cx_HeI_Hp(T) result(k)
    real(kind=wp), intent(in) :: T
    k = 4.0_wp*exp(-DE_HEI_H*ev2erg/(kboltz_cgs*T))*nonradiative_HeII_H(T)
  end function cx_HeI_Hp

  real(kind=wp) function cx_HeIII_H(T) result(k)
    real(kind=wp), intent(in) :: T
    k = 1.0e-14_wp + 0.0_wp*T
  end function cx_HeIII_H

  real(kind=wp) function cx_HeII_Hp(T) result(k)
    real(kind=wp), intent(in) :: T
    k = exp(-DE_HEII_H*ev2erg/(kboltz_cgs*T))*cx_HeIII_H(T)
  end function cx_HeII_Hp

  !--- Non-radiative He+ + H -> He + H+ [cm^3 s^-1], linear in log k vs
  !--- log T on the generated table (1e3-1e6 K, 0.02 dex), held outside it.
  !--- Validity (Loreau et al. 2014 through reciprocity):
  !---  - 2e4-5e4 K: set by their quantal cross sections, within the
  !---    energy-frame reading (eV/u taken as the proton's laboratory energy
  !---    per nucleon; the center-of-mass reading is 35-48% lower) and the
  !---    fit accuracy (< 25% at 100-400 eV/u, < 5% elsewhere).
  !---  - below ~2e4 K: increasingly set by the cross section between the
  !---    reverse threshold (13.66 eV/u) and 15 eV/u, where there are no
  !---    quantal data.  There sigma_r ~ (x - x_th)^(1/2) joined to the fit at
  !---    15 eV/u, i.e. sigma_f v constant at low forward energy (ion-atom
  !---    capture with an energy-independent transfer probability, an
  !---    assumption no calculation tests).  The fit carried through the
  !---    threshold and sigma_r = 0 there bracket it: 1.32x and 0.46x at
  !---    1e4 K, 3.6x and 1.5e-5x at 1000 K.  Held below 1000 K.
  !---  - above ~3e4 K: Loreau et al. and Zygelman et al. (1989), the
  !---    calculation behind the KF96 fit used before, disagree by up to 1e3
  !---    in the cross section above ~5 eV; the Loreau value is used because
  !---    its two quantal methods and the Latypov & Shaporenko measurement
  !---    agree with it, and the rate there is uncertain by that conflict.
  real(kind=wp) function nonradiative_HeII_H(T) result(k)
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: x, w
    integer :: i
    x = (min(max(log10(T), heii_h_cx_logT(1)), heii_h_cx_logT(HEII_H_CX_NT)) &
         - heii_h_cx_logT(1)) / (heii_h_cx_logT(2) - heii_h_cx_logT(1))
    i = min(int(x) + 1, HEII_H_CX_NT - 1)
    w = x - real(i - 1, wp)
    k = 10.0_wp**((1.0_wp - w)*heii_h_cx_logk(i) + w*heii_h_cx_logk(i+1))
  end function nonradiative_HeII_H

  !=========================================================================
  ! Charge-exchange heating of the four He-H reactions [erg cm^-3 s^-1]
  ! (par%charge_exchange_heating with par%helium_charge_exchange): each
  ! reaction's rate times the kinetic energy one event gives the gas, the
  ! ionization-potential difference less what leaves as radiation.
  !  - He+ + H -> He + H+, non-radiative: the rate is the ground-to-ground
  !    channel He+(1s) + H(1s) <-> He(1s2 1S) + H+ (Loreau et al. 2014,
  !    their process 1 reversed; Zygelman et al. 1989, PRA 40, 2340, read,
  !    likewise couple only the A 1Sigma+ entrance and X 1Sigma+ exit), so
  !    the whole IP(He) - IP(H) = 10.989 eV goes to the gas (He 2 3S at
  !    19.82 eV is out of reach).
  !  - He+ + H -> He + H+ + photon, radiative: the photon carries the
  !    defect (Zygelman et al.: emission peaked near 113 nm, the A-X
  !    separation at large R); nothing to the gas.
  !  - He + H+ -> He+ + H, the detailed-balance reverse of the non-radiative
  !    channel: takes the 10.989 eV back, so the pair deposits nothing when
  !    the two balance.
  !  - He++ + H -> He+ + H+: the KF96 rate is their 1e-14 cm^3 s^-1 value,
  !    which KF96 (Sec. 3.1) sets for reactions that proceed by radiative
  !    charge transfer; the photon then carries the defect.  Capture into
  !    He+(n=2), resonant with H(1s), would give the gas only the 0.006 eV
  !    reduced-mass difference and radiate the rest as He II 304 A.  West,
  !    Lane & Cohen (1982, PRA 26, 3164; read), the paper KF96 cite, find
  !    the radiative channel (He+(1s) + H+ + photon) dominant at low
  !    energy.  APPROXIMATION, marked: the heat of that channel is set to
  !    zero, but it is not zero.  The photon is emitted at an internuclear
  !    distance R and carries the electronic separation Delta E(R) of the
  !    2p sigma and 1s sigma states; the products (He+ + H+, which repel)
  !    keep Delta E(infinity) - Delta E(R) as kinetic energy.  Their Fig. 2
  !    has Delta E(R) at its minimum, ~1.15 a.u., near R = 2.7 a0 and
  !    ~1.4 a.u. at 10 a0, against 1.5 a.u. (40.8 eV) at infinity, so the
  !    gas keeps ~3-10 eV per event for emission anywhere in that range.
  !    They give no emission spectrum (their method "bypasses a
  !    determination of the emission spectrum"), so no mean is available
  !    to adopt.  The same holds for the radiative X2+ + H rows of the
  !    metals (make_element_data.py).  Where He2+ meets H0 at all these
  !    reactions are a small term of the heat.
  !  - He+ + H+ -> He++ + H, cx_HeII_Hp: from ground-state reactants the
  !    reaction must take the whole IP(He+) - IP(H) = 40.819 eV from the
  !    gas.  That rate is the detailed-balance reverse of the ground channel
  !    of He++ + H, which is not the channel the forward rate describes, so
  !    this pair does not cancel; at 1e4 K the rate is ~1e-35 cm^3 s^-1.
  !=========================================================================
  !--- (He++ + H gives nothing, so n(He++) does not enter.)
  real(kind=wp) function helium_charge_exchange_heating(T, nHI, nHII, nHeI, &
                                                        nHeII) result(heat)
    real(kind=wp), intent(in) :: T, nHI, nHII, nHeI, nHeII
    heat = ( (nonradiative_HeII_H(T)*nHeII*nHI - cx_HeI_Hp(T)*nHeI*nHII)*DE_HEI_H &
           - cx_HeII_Hp(T)*nHeII*nHII*DE_HEII_H ) * ev2erg
  end function helium_charge_exchange_heating

  !=========================================================================
  ! Hydrogen's ionization balance at fixed n_e, per n_H:
  !
  !     x_HII (rec + R_in) = x_HI (ion + R_out) + s ,
  !
  !   rec    recombinations per H+ other than the metal charge exchange:
  !          alpha_H n_e + R_he_in
  !   ion    ionizations per H0 other than it: Gamma_H + C_H n_e + R_he_out
  !          + Penning
  !   R_in, R_out   the metal charge-exchange sums at the trial n_HI, n_HII
  !          when metal_cx, else zero, without the exchanges that the reverse
  !          reaction undoes: the balance of the metal stages is added to
  !          hydrogen's, so that they cancel in the equations and not in the
  !          numbers (species_metal_sums, r_net_in and r_net_out)
  !   s      the on-the-spot excited cascades that only H0 absorbs:
  !          s1 (the He I cascade) plus, with with_heii, H0's share of the
  !          He II cascade at the trial n_HI, which turns on steeply as n(H0)
  !          passes n(He0) in the He2+ zone, where a lagged share oscillates
  !          (heii_recombination_photons_mod, "Absorption limit").
  !
  ! The unknown is the ratio u = ln(n_HII/n_HI), from which BOTH fractions
  ! follow to full relative precision,
  !     x_HI = 1/(1 + e^u),   x_HII = 1/(1 + e^-u),
  ! and the residual compares the two sides as the logarithm of their ratio,
  !     G(u) = ln[x_HII (rec + R_in)] - ln[x_HI (ion + R_out) + s]
  !          = u + ln[(rec + R_in)/(ion + R_out + s/x_HI)] ,
  ! which is u - u* for constant rates and s = 0, so a unit-slope step from the
  ! previous iterate's u lands on the root, and Illinois keeps the bracket
  ! once one is found.
  !
  ! The search ends when the secant through the last two trials puts the
  ! root within TOL_U = 1e-12 of the last one (a relative error of 1e-12 in
  ! n_HII/n_HI; the passes of solve_ion_cell are compared at 1e-10), or when
  ! |G| <= TOL_G, the rounding of G.
  !
  ! Why not x_HI on [0,1], as until 2026-09-26.  That residual,
  ! x (ion + rec + R_in + R_out) - (rec + R_in) + s, has terms of size R_in
  ! while the balance itself is x_HII R_in.  Beyond the ionization front,
  ! where R_in ~ 3e-11 s^-1 and x_HII ~ 1e-11 .. 1e-17, the balance sits 10
  ! to 16 digits below the terms, and there the near-resonant exchange
  ! X + H+ <-> X+ + H runs close to its own balance (x_HII R_in = x_HI R_out
  ! to 1e-4), costing four more.  Measured in the 1e5 K blackbody HII40 run
  ! at te_min: 1 - x_HI came out with a 1-2% rounding scatter at
  ! x_HII ~ 1e-10 and as exactly 0 or ~1e-12 at x_HII ~ 1e-16, the damped
  ! n_e loop of solve_ion_cell never settled (200-pass cap, |dn_e|/n_e up
  ! to 1 at exit), and n_e and the metal stages of those leaves changed by
  ! up to 97% with the rank count.
  !
  ! Why not the whole exchange sums, as until 2026-12-23.  In gas almost
  ! without ionization the two sums agree to more digits than a number
  ! carries.  At 3000 K, n_H = 1 cm^-3 and an ionization rate of H0 below
  ! 1e-45 s^-1 every x_HII then met the balance, and x_HII stayed at its
  ! starting value of 1e-15 where the solution is 4e-20 to 3e-17.
  !
  ! Bracket and limits.  G rises with u (x_HII rises, and s and R_out fall
  ! with n_HI); on [U_LO, U_HI] = [-700, 700] (x_HII or x_HI down to 1e-304):
  !   ion + R_out + s = 0 at U_LO   nothing ionizes H: x_HI = 1, x_HII = 0;
  !   G(U_LO) >= 0                  x_HII below 1e-304: that bound is kept;
  !   G(U_HI) <= 0                  the cascades outnumber every
  !                                 recombination: x_HI = 0, the absorption
  !                                 limit (heii_recombination_photons_mod).
  !
  ! A root find rather than substitution, because where the near-resonant
  ! O0 + H+ pair locks oxygen to hydrogen the two exchange terms cancel in
  ! this balance and the substitution map has slope R_in/(R_in + alpha_H n_e)
  ! -> 1 in partially neutral gas (1285 passes at x_HII = 0.021 against a
  ! 200-pass cap); every trial here re-evaluates the whole cascade at that
  ! state (md/ION_BALANCE_CONVERGENCE_PLAN.md, S1 to S3).
  !=========================================================================
  subroutine hydrogen_ionization_balance(nH, ne, rec, ion, s1, with_heii, g, &
       nHeI, nHeIII, metal_cx, metal_rates, xHI, xHII, u_start, cascade)
    use species_mod, only : species_metal_sums, metal_rates_type
    use heii_recombination_photons_mod, only : heii_ots_nodes_type, &
                                               heii_cascade_to_H
    real(kind=wp),             intent(in)  :: nH, ne, rec, ion, s1, nHeI, nHeIII
    logical,                   intent(in)  :: with_heii, metal_cx
    type(heii_ots_nodes_type), intent(in)  :: g
    !--- the cascade's rates at ne, used only with metal_cx
    type(metal_rates_type),    intent(in)  :: metal_rates
    real(kind=wp),             intent(out) :: xHI, xHII
    !--- ln(n_HII/n_HI) of the previous iterate: the bracket is searched
    !--- outward from it instead of spanning [U_LO, U_HI]
    real(kind=wp),             intent(in), optional :: u_start
    !--- the metal electrons and exchange sums at the returned state (zero
    !--- without metal_cx)
    type(metal_cascade_sums_type), intent(out), optional :: cascade
    real(kind=wp), parameter :: U_LO = -700.0_wp, U_HI = 700.0_wp
    real(kind=wp), parameter :: TOL_G = 1.0e-14_wp, TOL_U = 1.0e-12_wp
    !--- the value of G where nothing ionizes H (its logarithm is infinite);
    !--- its products with a step in u or with another G stay finite
    real(kind=wp), parameter :: G_NO_IONIZATION = 1.0e100_wp
    real(kind=wp) :: ua, ub, ux, Ga, Gb, Gx, h
    integer :: k
    logical :: bracketed

    bracketed = .false.
    if (present(u_start)) then
       !--- from the previous iterate: a unit-slope step (G = u - u* for
       !--- constant rates), then secant extrapolation until G changes sign
       !--- or the root is reached.  A step that left more than a tenth of G
       !--- is followed by one at least 2x as long; none grows more than 100x
       ua = min(max(u_start, U_LO), U_HI)
       Ga = residual(ua)
       if (abs(Ga) <= TOL_G) then
          call fractions(ua)
          return
       end if
       h = -Ga
       do k = 1, 40
          ub = min(max(ua + h, U_LO), U_HI)
          Gb = residual(ub)
          if (root_reached(ua, Ga, ub, Gb)) then
             call fractions(ub)
             return
          end if
          if (Ga*Gb <= 0.0_wp) then
             bracketed = .true.
             exit
          end if
          if (ub == U_LO .or. ub == U_HI) exit
          if (Gb /= Ga) then
             h = -Gb*(ub - ua)/(Gb - Ga)
             if (abs(Gb) > 0.1_wp*abs(Ga)) &
                h = sign(max(abs(h), 2.0_wp*abs(ub - ua)), h)
             h = sign(min(abs(h), 100.0_wp*abs(ub - ua)), h)
          else
             h = 2.0_wp*(ub - ua)
          end if
          ua = ub;  Ga = Gb
       end do
    end if
    if (.not. bracketed) then
       ua = U_LO;  Ga = residual(ua)
       if (Ga >= G_NO_IONIZATION) then
          xHI = 1.0_wp;  xHII = 0.0_wp
          return
       end if
       if (Ga >= 0.0_wp) then       ! x_HII below 1e-304
          call fractions(U_LO)
          return
       end if
       ub = U_HI;  Gb = residual(ub)
       if (Gb <= 0.0_wp) then       ! the absorption limit
          xHI = 0.0_wp;  xHII = 1.0_wp
          return
       end if
    end if
    if (Gb == 0.0_wp) then
       call fractions(ub)
       return
    end if
    ux = ub
    do k = 1, 200
       if (Gb == Ga) exit
       ux = ub - Gb*(ub - ua)/(Gb - Ga)
       ux = min(max(ux, min(ua, ub)), max(ua, ub))
       Gx = residual(ux)
       if (ux == ub .or. root_reached(ub, Gb, ux, Gx)) exit
       if (abs(ub - ua) <= 1.0e-13_wp*max(1.0_wp, abs(ux))) exit
       if (Gx*Gb < 0.0_wp) then
          ua = ub;  Ga = Gb
       else
          Ga = 0.5_wp*Ga          ! Illinois: halve the stale endpoint
       end if
       ub = ux;  Gb = Gx
    end do
    call fractions(ux)

  contains

    !--- the trial (un, Gn) is the root to the tolerance: the secant through
    !--- it and the trial before it, (uo, Go), crosses zero within TOL_U
    logical function root_reached(uo, Go, un, Gn)
      real(kind=wp), intent(in) :: uo, Go, un, Gn
      root_reached = abs(Gn) <= TOL_G .or. &
                     (un /= uo .and. abs(Gn*(un - uo)) <= TOL_U*abs(Gn - Go))
    end function root_reached

    !--- x_HI and x_HII at u, each to full relative precision; every return
    !--- follows the residual of the same u, whose sums go with them (at the
    !--- absorption limit, those of x_HI = e^-700)
    subroutine fractions(u)
      real(kind=wp), intent(in) :: u
      real(kind=wp) :: e
      e = exp(-abs(u))
      if (u >= 0.0_wp) then
         xHII = 1.0_wp/(1.0_wp + e);  xHI = e/(1.0_wp + e)
      else
         xHI = 1.0_wp/(1.0_wp + e);  xHII = e/(1.0_wp + e)
      end if
    end subroutine fractions

    !--- G(u) (rec + R_in >= alpha_H n_e > 0 by the n_e floor).  Toward the
    !--- ends of the bracket the logarithms of x_HI and x_HII are taken from
    !--- u itself, so neither side underflows
    real(kind=wp) function residual(u) result(r)
      real(kind=wp), intent(in) :: u
      real(kind=wp) :: nem, r_cx_in, r_cx_out, rin, rout, s, l1, lnHI, lnHII
      call fractions(u)
      nem = 0.0_wp;  r_cx_in = 0.0_wp;  r_cx_out = 0.0_wp;  rin = 0.0_wp;  rout = 0.0_wp
      if (metal_cx) call species_metal_sums(nH, nH*xHI, nH*xHII, metal_rates, &
                            nem, r_cx_in, r_cx_out, r_net_in=rin, r_net_out=rout)
      if (present(cascade)) cascade = metal_cascade_sums_type(nem, r_cx_in, r_cx_out)
      s = s1
      if (with_heii) s = s + heii_cascade_to_H(g, ne, nH*xHI, nHeI, nHeIII)/nH
      if (xHI > 1.0e-150_wp .and. ion + rout + s > 1.0e-250_wp) then
         r = u + log((rec + rin)/(ion + rout + s/xHI))
         return
      end if
      l1    = log(1.0_wp + exp(-abs(u)))
      lnHII = min(u, 0.0_wp) - l1
      lnHI  = min(-u, 0.0_wp) - l1
      if (s > 0.0_wp) then
         r = lnHII + log(rec + rin) - log(xHI*(ion + rout) + s)
      else if (ion + rout > 0.0_wp) then
         r = lnHII + log(rec + rin) - (lnHI + log(ion + rout))
      else
         r = G_NO_IONIZATION
      end if
    end function residual
  end subroutine hydrogen_ionization_balance

  !=========================================================================
  ! Electron density of a state whose H/He fractions are already fixed, from
  ! charge neutrality including the metal cascade (par%metal_ne):
  !     n_e = n_e(H,He) + sum_el n_H A_el sum_i (i-1) f_i(n_e)
  ! The metal stage fractions f_i depend on n_e themselves (recombination
  ! goes as n_e alpha), so this is a scalar fixed point, solved with the
  ! same steps and tolerance solve_ion_cell uses for its own n_e closure
  ! (closure_step).  A single evaluation of the metal term at the H/He-only
  ! electron density is NOT the solution: beyond the ionization front the
  ! H/He term vanishes, so that argument is the n_e -> 0 limit in which
  ! nothing can recombine and every low-IP metal comes out fully ionized.
  !
  ! Its purpose is the WRITTEN state: the under-relaxed H/He fractions are
  ! not the ones solve_ion_cell converged with, and the stage fractions
  ! written alongside (species_write) are evaluated at the written n_e and
  ! T_e — so n_e must satisfy charge neutrality at exactly those fractions
  ! or the output describes two different gases.
  !
  ! ne_seed is the electron density the cell solve converged to; starting
  ! there keeps the iteration on the branch the physics solve selected.
  ! T is the temperature the state is WRITTEN at (par%te_fixed, or the
  ! newly solved T_e), which is not in general the last trial temperature
  ! of the thermal bisection, so the (leaf, T) rate cache is refilled here
  ! rather than inherited.
  !=========================================================================
  real(kind=wp) function charge_neutrality_ne(il, T, nH, ne_HHe, xHI, xHII, &
                                             ne_seed) result(ne)
    use species_mod, only : species_ne_prepare, species_ne_cached
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T, nH, ne_HHe, xHI, xHII, ne_seed
    real(kind=wp) :: ne_old, nHI, nHII, ne_step, ne_before, ne_map
    integer :: it

    call species_ne_prepare(il, T)
    nHI  = nH*xHI
    nHII = nH*xHII
    ne   = max(ne_seed, NE_FLOOR_PER_H*nH)
    ne_step = 1.0_wp
    do it = 1, 200
       ne_old = ne
       ne = ne_HHe + species_ne_cached(nH, ne_old, nHI, nHII)
       ne = max(ne, NE_FLOOR_PER_H*nH)
       if (it > 1) call closure_step(it, ne_old, ne, ne_before, ne_map, ne_step)
       ne_before = ne_old
       ne_map    = ne
       ne = max(ne_old + ne_step*(ne_map - ne_old), NE_FLOOR_PER_H*nH)
       if (abs(ne_map - ne_old) <= 2.0e-10_wp*ne_old) exit
    end do
  end function charge_neutrality_ne

  !=========================================================================
  ! The step of the electron-density fixed point n_e = G(n_e) from its last
  ! two passes, x0 -> G0 and x -> G: 1/(1 - G') with the secant slope G', the
  ! step that ends at the fixed point of a linear map.  G' is kept in
  ! [-3, 0.5]; a change of n_e too small to give a slope keeps the last step;
  ! after 40 passes the step is 1/2, which converges for every G' in (-3, 1).
  !=========================================================================
  pure subroutine closure_step(pass, x, G, x0, G0, step)
    integer,       intent(in)    :: pass
    real(kind=wp), intent(in)    :: x, G, x0, G0
    real(kind=wp), intent(inout) :: step
    if (pass > 40) then
       step = 0.5_wp
    else if (abs(x - x0) > 1.0e-13_wp*x) then
       step = 1.0_wp/(1.0_wp - min(max((G - G0)/(x - x0), -3.0_wp), 0.5_wp))
    end if
  end subroutine closure_step

  !=========================================================================
  ! Relative residual of hydrogen's ionization balance on the WRITTEN state
  ! of leaf il, including both charge-exchange terms:
  !
  !   eps = | n_HI (Gamma_H + C_H n_e + R_cx_out) - (alpha_H n_e + R_cx_in) n_HII |
  !         / the larger of the two sides
  !
  ! (0 where they balance, 1 where one of them is absent: a leaf that nothing
  ! ionizes and that still recombines under par%ion_relax < 1)
  ! with the metal R_cx of hydrogen_ionization_balance, i.e. without the
  ! exchanges that the reverse reaction undoes, which would hide an open
  ! balance in neutral gas.
  !
  ! Inside solve_ion_cell the two sides of every charge-exchange pair are
  ! formed from the same cached coefficients and the same stage densities, so
  ! the pair balances by construction there.  What this measures is the state
  ! actually written out, which differs from the solved one because the H/He
  ! fractions are under-relaxed toward it (par%ion_relax) while the metal
  ! stage fractions written alongside are evaluated at the written n_e and T.
  !
  ! With par%charge_exchange = 'metal_only' the metal R_cx terms are dropped
  ! here as well, the He-H terms follow par%helium_charge_exchange, and the
  ! Penning term n_3 Q_31 follows par%hei_metastable_coupling, so the
  ! residual always measures the equation the run actually solves.
  !
  ! Both hydrogen fractions are the stored ones (gas_xHI, gas_xHII), each to
  ! its own relative precision, so the residual resolves the balance beyond
  ! the ionization front too; until 2026-09-26 the state carried x_HI alone,
  ! n_HII = n_H (1 - x_HI) had the relative precision eps/(1 - x_HI) there,
  ! and leaves with 1 - x_HI < 1e-10 had to be left out.
  !=========================================================================
  real(kind=wp) function hydrogen_balance_residual(il, T, nH, xHI, xHII, ne) &
                                                  result(eps)
    use species_mod, only : species_ne_prepare, species_metal_sums, n_elements, &
                            metal_rates_type, metal_rates_at_electron_density
    integer,       intent(in) :: il
    real(kind=wp), intent(in) :: T, nH, xHI, xHII, ne
    real(kind=wp) :: aH, cH, nHI, nHII, nem, r_cx_in, r_cx_out, loss, gain
    real(kind=wp) :: r_all_in, r_all_out
    real(kind=wp) :: dgHI, dgHeI, dh1, dh2, dh3, s_only
    type(metal_rates_type) :: metal_rates

    r_cx_in  = 0.0_wp
    r_cx_out = 0.0_wp
    if (par%use_metals .and. n_elements > 0 .and. &
        trim(par%charge_exchange) == 'two_way') then
       call species_ne_prepare(il, T)
       call metal_rates_at_electron_density(ne, metal_rates)
       call species_metal_sums(nH, nH*xHI, nH*xHII, metal_rates, &
                 nem, r_all_in, r_all_out, r_net_in=r_cx_in, r_net_out=r_cx_out)
    end if
    if (trim(par%recombination_continuum) /= 'on_the_spot') then
       aH = alphaA_HII(T)
    else
       aH = alphaB_HII(T)
    end if
    cH   = ci_HI(T)
    nHI  = nH*xHI
    nHII = nH*xHII
    !--- He-H charge exchange on the written He fractions
    if (par%helium_charge_exchange .and. par%abund_He > 0.0_wp) then
       r_cx_out = r_cx_out + par%abund_He*nH*(gas_xHeII(il)*cx_HeII_H(T) &
                                              + gas_xHeIII(il)*cx_HeIII_H(T))
       r_cx_in  = r_cx_in  + par%abund_He*nH*(gas_xHeI(il)*cx_HeI_Hp(T) &
                                              + gas_xHeII(il)*cx_HeII_Hp(T))
    end if
    !--- secondary ionization at the written state (par%use_sec_ion)
    dgHI = 0.0_wp
    if (par%use_sec_ion) call secondary_ionization(il, &
         ionized_fraction_svs(ne, nH, par%abund_He*nH), nHI, &
         par%abund_He*nH*gas_xHeI(il), par%abund_He*nH*gas_xHeII(il), &
         dgHI, dgHeI, dh1, dh2, dh3)
    loss = nHI*(gamma_HI(il) + dgHI + cH*ne + r_cx_out)
    !--- H0's share of the on-the-spot excited cascades
    s_only = 0.0_wp
    !--- Penning ionization by He(2^3S) on the written state
    !--- (par%hei_metastable_coupling)
    if (par%hei_metastable_coupling .and. par%abund_He > 0.0_wp) then
       block
         use hei_metastable_mod, only : hei_triplet_rates_type, &
              hei_triplet_rates, hei_triplet_population, hei_phi3_rate
         type(hei_triplet_rates_type) :: hr
         hr = hei_triplet_rates(T)
         loss = loss + nHI*hr%pen*hei_triplet_population(hr, ne, nHI, &
                par%abund_He*nH*gas_xHeI(il), par%abund_He*nH*gas_xHeII(il), &
                hei_phi3_rate(il))
       end block
    end if
    !--- on-the-spot He I recombination photons (par%hei_on_the_spot)
    if (par%hei_on_the_spot .and. &
        trim(par%recombination_continuum) == 'on_the_spot' .and. &
        par%abund_He > 0.0_wp) then
       block
         use hei_recombination_photons_mod, only : hei_ground_nodes, &
              hei_on_the_spot_sources
         real(kind=wp) :: y_ots, s_gnd, s_exc
         call hei_on_the_spot_sources(il, T, nH, ne, xHI, gas_xHeI(il), &
              gas_xHeII(il), hei_ground_nodes(T), y_ots, s_gnd, s_exc)
         loss = loss + s_gnd
         s_only = s_only + s_exc
       end block
    end if
    !--- on-the-spot He III recombination photons (par%heii_on_the_spot)
    if (par%heii_on_the_spot .and. &
        trim(par%recombination_continuum) == 'on_the_spot' .and. &
        par%abund_He > 0.0_wp) then
       block
         use heii_recombination_photons_mod, only : heii_ots_nodes, &
              heii_on_the_spot_sources
         real(kind=wp) :: yH3, yHe3, sH3, sHe3, sH3o, nHe
         nHe = par%abund_He*nH
         call heii_on_the_spot_sources(heii_ots_nodes(T), ne, nHI, &
              nHe*gas_xHeI(il), nHe*gas_xHeII(il), &
              nHe*gas_xHeIII(il), &
              yH3, yHe3, sH3, sHe3, sH3o)
         loss = loss + sH3
         s_only = s_only + sH3o
       end block
    end if
    !--- counted in full: where the helium cascades outnumber hydrogen's
    !--- recombinations no local balance exists, and this residual is what
    !--- shows it (heii_recombination_photons_mod, "Absorption limit")
    gain = (aH*ne + r_cx_in)*nHII
    loss = loss + s_only
    eps  = abs(loss - gain) / max(loss, gain, tinest)
  end function hydrogen_balance_residual

  !=========================================================================
  ! The same residual over the grid: its maximum over leaves and its
  ! volume-weighted mean, over every gas leaf with x_HII > 0 (a leaf whose
  ! solve found nothing ionizing hydrogen carries x_HII = 0 and no balance).
  ! Diagnostic only — it is printed, not acted on.
  !=========================================================================
  subroutine hydrogen_balance_residual_grid(eps_max, eps_vol)
    use mpi
    use cellinfo_mod, only : leaf_volume
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    implicit none
    real(kind=wp), intent(out) :: eps_max, eps_vol
    real(kind=wp) :: eps, vol, sums(2), largest, part(2)
    real(kind=wp), allocatable :: block_max(:), block_sums(:,:)
    integer :: first, stride, nblock, ib, block_first, block_last, il, ierr

    !--- every rank evaluates its own leaves (gas_state_mod, "Where the cell
    !--- solves run"); the sums and the maximum are reduced over
    !--- MPI_COMM_WORLD and global rank 0's values broadcast
    first  = gas_leaf_owner_first()
    stride = gas_leaf_owner_stride()
    nblock = cell_block_count(first, gas_nleaf, stride)
    allocate(block_max(nblock), block_sums(2, nblock))
    !$omp parallel do schedule(dynamic, 1) &
    !$omp private(ib, block_first, block_last, il, eps, vol, largest, part)
    do ib = 1, nblock
       call cell_block_limits(first, gas_nleaf, stride, ib, block_first, block_last)
       largest = 0.0_wp;  part = 0.0_wp
       do il = block_first, block_last, stride
          if (gas_nH(il) <= 0.0_wp) cycle
          if (gas_xHII(il) <= 0.0_wp) cycle
          eps = hydrogen_balance_residual(il, gas_Te(il), gas_nH(il), &
                                          gas_xHI(il), gas_xHII(il), gas_ne(il))
          largest = max(largest, eps)
          vol = leaf_volume(il)
          part(1) = part(1) + vol*eps
          part(2) = part(2) + vol
       end do
       block_max(ib) = largest;  block_sums(:,ib) = part
    end do
    !$omp end parallel do
    eps_max = 0.0_wp
    sums = 0.0_wp
    do ib = 1, nblock
       eps_max = max(eps_max, block_max(ib))
       sums = sums + block_sums(:,ib)
    end do
    deallocate(block_max, block_sums)
    call MPI_ALLREDUCE(MPI_IN_PLACE, eps_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, &
                       MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 2, MPI_DOUBLE_PRECISION, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    eps_vol = sums(1) / max(sums(2), tinest)
    call MPI_BCAST(eps_max, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(eps_vol, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  end subroutine hydrogen_balance_residual_grid

  !=========================================================================
  ! The state fraction stored after a solve: (1 - w) old + w new, w =
  ! par%ion_relax.  Without under-relaxation (w = 1) the new value itself: the
  ! compiler may evaluate the sum as old + w (new - old), whose rounding error
  ! belongs to old.  Until 2026-12-23 an x_HII of 2.55e-17 after an x_HII of
  ! order 0.1 was stored as 2^-55 = 2.78e-17, and the n_e of such a leaf could
  ! come out as 5e-18 instead of 4e-12 cm^-3.
  !=========================================================================
  elemental real(kind=wp) function under_relaxed(old, new, w) result(x)
    real(kind=wp), intent(in) :: old, new, w
    if (w >= 1.0_wp) then
       x = new
    else
       x = (1.0_wp - w)*old + w*new
    end if
  end function under_relaxed

  !=========================================================================
  ! Returns both convergence measures (par%conv_crit picks which gates the
  ! iteration): max_dx = max leaf |delta x_HII| (stalls at the front-cell
  ! Monte Carlo noise floor); dx_vol = sum V |delta x_HII| / sum V x_HII
  ! (the larger of the old and the new sum V x_HII, larger_state_sum),
  ! the volume-weighted L1 change of the ionized volume — front jitter
  ! occupies little volume, so this measure converges when the global
  ! solution has.  dhe_vol(2): the same measure for helium
  ! (helium_change_measures); with conv_crit = 'vol' it enters the stopping
  ! test beside dx_vol (main.f90::composition_converged).  drift_vol(3):
  ! the signed counterparts (signed_change_measures).  xhi_counts(3):
  ! MOCASSIN's measure, leaves with gas, leaves whose x_HI converged, leaves
  ! no packet crossed (neutral_hydrogen_convergence_count).
  subroutine gas_equilibrium_update(max_dx, dx_vol, dhe_vol, drift_vol, &
                                    xhi_counts, dx_signed_at_max)
    use mpi
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    use rank_sum_mod, only : largest_change_over_ranks
    implicit none
    real(kind=wp), intent(out) :: max_dx, dx_vol, dhe_vol(2), drift_vol(3)
    integer,       intent(out) :: xhi_counts(3)
    !--- the signed change of x_HII in the cell that holds max_dx (the
    !--- 'cell' floor stop)
    real(kind=wp), intent(out), optional :: dx_signed_at_max
    real(kind=wp) :: dx_signed, w, sums(9)
    integer :: leaf_max
    logical :: caseA
    type(equilibrium_measures_type), allocatable :: blocks(:)
    integer :: first, stride, nblock, ib, block_first, block_last, ierr

    w   = par%ion_relax
    caseA = trim(par%recombination_continuum) /= 'on_the_spot'

    !--- every rank solves its own leaves (gas_state_mod, "Where the cell
    !--- solves run") and stores each one in place once its change measures are
    !--- formed; a cell solve reads the state of its own leaf only.

    dx_signed = 0.0_wp
    leaf_max = 0
    max_dx  = 0.0_wp
    sums    = 0.0_wp
    xhi_counts = 0
    first  = gas_leaf_owner_first()
    stride = gas_leaf_owner_stride()
    nblock = cell_block_count(first, gas_nleaf, stride)
    allocate(blocks(nblock))
    !$omp parallel do schedule(dynamic, 1) private(ib, block_first, block_last)
    do ib = 1, nblock
       call cell_block_limits(first, gas_nleaf, stride, ib, block_first, block_last)
       call equilibrium_solve_leaves(block_first, block_last, stride, caseA, w, blocks(ib))
    end do
    !$omp end parallel do
    do ib = 1, nblock
       if (blocks(ib)%max_change > max_dx) then
          max_dx    = blocks(ib)%max_change
          dx_signed = blocks(ib)%signed_change
          leaf_max  = blocks(ib)%leaf
       end if
       sums       = sums       + blocks(ib)%sums
       xhi_counts = xhi_counts + blocks(ib)%xhi_counts
    end do
    deallocate(blocks)
    !--- the maximum of the grid, and the signed change in its leaf
    call largest_change_over_ranks(max_dx, leaf_max, dx_signed)
    if (present(dx_signed_at_max)) dx_signed_at_max = dx_signed
    call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 9, MPI_DOUBLE_PRECISION, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    !--- an integer sum is exact and the same on every rank whatever the
    !--- reduction order, so the counts need no broadcast from rank 0
    call MPI_ALLREDUCE(MPI_IN_PLACE, xhi_counts, 3, MPI_INTEGER, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)
    call gas_state_update_end(.false.)
    dx_vol  = sums(1) / max(larger_state_sum(sums(2), sums(7)), tinest)
    dhe_vol = helium_change_measures(sums(3:6), sums(8:9))
    drift_vol = signed_change_measures(sums([7, 2, 8, 4, 9, 6]), dhe_vol)
    !--- global rank 0's metrics everywhere, so every rank makes the same
    !--- loop-exit decision
    call MPI_BCAST(max_dx, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(dx_vol, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(dhe_vol, 2, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(drift_vol, 3, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
  end subroutine gas_equilibrium_update

  !=========================================================================
  ! The ionization solve at par%te_fixed of the leaves first, first+stride,
  ! ... <= last, each stored over its old state once its change measures are
  ! added to m.  A leaf's solve reads the state of that leaf only, so several
  ! threads may run this for different leaves at once.
  !=========================================================================
  subroutine equilibrium_solve_leaves(first, last, stride, caseA, w, m)
    use cellinfo_mod, only : leaf_volume
    integer,       intent(in) :: first, last, stride
    logical,       intent(in) :: caseA
    real(kind=wp), intent(in) :: w                    ! par%ion_relax
    type(equilibrium_measures_type), intent(inout) :: m
    real(kind=wp) :: T, yHe, vol, dcell
    real(kind=wp) :: nH, ne, xHI, xHeI, xHeII, xHeIII, xHII
    !--- the new state of the leaf, stored over the old one after its measures
    real(kind=wp) :: xHI_new, xHII_new, xHeI_new, xHeII_new, xHeIII_new, ne_new
    integer :: il

    T   = par%te_fixed
    yHe = par%abund_He
    do il = first, last, stride
       nH = gas_nH(il)
       if (nH <= 0.0_wp) then
          gas_ne(il) = 0.0_wp
          cycle
       end if

       xHI = gas_xHI(il);  xHII = gas_xHII(il)
       xHeI = gas_xHeI(il);  xHeII = gas_xHeII(il);  xHeIII = gas_xHeIII(il)
       call solve_ion_cell(gamma_HI(il), gamma_HeI(il), gamma_HeII(il), &
                           nH, T, caseA, xHI, xHeI, xHeII, ne, il, &
                           xHII=xHII, xHeIII=xHeIII)

       !--- under-relaxation toward the solved state (every fraction, each to
       !--- its own precision).
       xHI_new    = under_relaxed(gas_xHI(il), xHI, w)
       xHII_new   = under_relaxed(gas_xHII(il), xHII, w)
       xHeI_new   = under_relaxed(gas_xHeI(il), xHeI, w)
       xHeII_new  = under_relaxed(gas_xHeII(il), xHeII, w)
       xHeIII_new = under_relaxed(gas_xHeIII(il), xHeIII, w)
       ne_new = nH * (xHII_new + yHe*(xHeII_new + 2.0_wp*xHeIII_new))
       !--- metal electrons in the written state (par%metal_ne), solved
       !--- self-consistently: the stage fractions depend on n_e, so the
       !--- closure has to be iterated at the under-relaxed H/He state, not
       !--- evaluated once at the H/He-only electron density.
       if (par%metal_ne .and. par%use_metals) then
          block
            use species_mod, only : n_elements
            if (n_elements > 0) ne_new = &
               charge_neutrality_ne(il, T, nH, ne_new, xHI_new, xHII_new, ne)
          end block
       end if
       call neutral_hydrogen_convergence_count(gas_xHI(il), xHI_new, &
                                               packet_crossed_leaf(il), &
                                               m%xhi_counts)
       dcell = xHII_new - gas_xHII(il)
       if (abs(dcell) > m%max_change) then
          m%max_change = abs(dcell);  m%signed_change = dcell;  m%leaf = il
       end if
       vol = leaf_volume(il)
       m%sums(1) = m%sums(1) + vol*abs(xHII_new - gas_xHII(il))
       m%sums(2) = m%sums(2) + vol*xHII_new
       m%sums(3) = m%sums(3) + vol*abs(xHeI_new - gas_xHeI(il))
       m%sums(4) = m%sums(4) + vol*(xHeII_new + xHeIII_new)
       m%sums(5) = m%sums(5) + vol*abs(xHeIII_new - gas_xHeIII(il))
       m%sums(6) = m%sums(6) + vol*xHeIII_new
       m%sums(7) = m%sums(7) + vol*(xHII_new - gas_xHII(il))
       m%sums(8) = m%sums(8) + vol*(gas_xHeI(il) - xHeI_new)
       m%sums(9) = m%sums(9) + vol*(xHeIII_new - gas_xHeIII(il))
       !--- the measures of this leaf are formed: its new state replaces the old
       gas_xHI(il) = xHI_new;  gas_xHII(il) = xHII_new
       gas_xHeI(il) = xHeI_new;  gas_xHeII(il) = xHeII_new;  gas_xHeIII(il) = xHeIII_new
       gas_ne(il) = ne_new
    end do
  end subroutine equilibrium_solve_leaves

  !=========================================================================
  ! MOCASSIN's convergence measure of one leaf (MOCASSIN 2.02.73.2,
  ! update_mod.f90 updateCell: lgHit, then the test on deltaXHI after the
  ! T iteration; iteration_mod.f90: the percentage of converged active
  ! cells against minConvergence), added to the counts
  !   counts(1) leaves with gas (n_H > 0; MOCASSIN's active cells),
  !   counts(2) leaves whose neutral hydrogen fraction converged,
  !   counts(3) leaves no packet crossed.
  ! The caller passes only leaves with gas.  A leaf has converged when
  !   |x_HI,new - x_HI,old| / x_HI,old <= par%conv_xHI_tol
  ! (MOCASSIN convLimit, XHILimit), x_HI,old the state before this
  ! iteration's solve and x_HI,new the state the solve writes, i.e. after
  ! the under-relaxation par%ion_relax (MOCASSIN has none), the same step
  ! max_dx and dx_vol measure.  T_e does not enter the test.
  !
  ! No packet.  MOCASSIN sets lgHit when any frequency bin of the cell's
  ! Jste is positive; outside lgDebug Jste carries the stellar and the
  ! diffuse packets over its whole frequency grid, nuMin to nuMax (input
  ! keys; default 1.001e-5 to 15 Ryd, the clumpy comparison model sets
  ! 0.092 to 17 Ryd), and the stellar packets are drawn over that whole
  ! grid, below the Lyman limit too.  A cell with no hit returns before the
  ! test with lgConverged left at 0, and stays in the active-cell
  ! denominator.  MoCHII's counterpart, packet_crossed, is computed by the
  ! caller as ion_score_mod::packet_crossed_leaf(il): true when any segment
  ! was scored in the leaf in this iteration's
  ! transport (score_ion_path: source and diffuse packets, the direct edge
  ! walk and the sampled flights, the ionizing band and, with par%add_fuv,
  ! the FUV band from par%efuv_min to the Lyman limit), on any of the
  ! ranks before the solve.  These are all the bands the gas iteration
  ! transports (the dust infrared band is transported only after it and is
  ! not scored there).  Remaining differences from lgHit: MoCHII has no
  ! packets below par%efuv_min, and with par%add_fuv = .false. none below
  ! par%eion_min, where MOCASSIN's grid reaches nuMin; and the analytic edge
  ! walk scores every leaf a direct flight crosses until e^-tau underflows
  ! (tau_huge), whereas a MOCASSIN packet stops at its sampled absorption
  ! point.
  !
  ! x_HI,old = 0 (MOCASSIN divides by zero there): the leaf has converged
  ! when x_HI,new = 0 too (it has not changed) and a packet crossed it, and
  ! not when x_HI,new > 0.
  !=========================================================================
  pure subroutine neutral_hydrogen_convergence_count(xHI_old, xHI_new, &
                                                     packet_crossed, counts)
    real(kind=wp), intent(in)    :: xHI_old, xHI_new
    logical,       intent(in)    :: packet_crossed
    integer,       intent(inout) :: counts(3)
    logical :: converged
    counts(1) = counts(1) + 1
    if (.not. packet_crossed) then
       counts(3) = counts(3) + 1
       return
    end if
    if (xHI_old > 0.0_wp) then
       converged = abs(xHI_new - xHI_old)/xHI_old <= par%conv_xHI_tol
    else
       converged = .not. (xHI_new > 0.0_wp)
    end if
    if (converged) counts(2) = counts(2) + 1
  end subroutine neutral_hydrogen_convergence_count

  !=========================================================================
  ! Volume-integrated change of the helium state over one iteration, the
  ! helium counterpart of dx_vol, from the sums
  !   s = [sum V |d x_HeI|, sum V (x_HeII + x_HeIII), sum V |d x_HeIII|,
  !        sum V x_HeIII]
  ! (x at the new state) and the net changes
  !   net = [sum V (x_HeI,old - x_HeI,new), sum V (x_HeIII,new - x_HeIII,old)],
  ! which give the same sums at the old state.  Each denominator is the
  ! larger of the old and the new sum (larger_state_sum), D2 and D4:
  !   d(1) = s1/D2, the He0 <-> He+ front, normalized on ionized helium so
  !          that He+ <-> He2+ exchange does not enter it;
  !   d(2) = s3/D4, the He+ <-> He2+ front, set to -1 (not measured) where
  !          He2+ is less than HE3_SHARE of the ionized helium.  Below that
  !          its relative change is Monte Carlo noise on a trace species:
  !          in the HII40 benchmark He2+ fills 1.2e-4 of the volume and this
  !          ratio sits at 5-9e-2 per iteration for 80 iterations, so it
  !          would never pass a stopping test while carrying nothing the
  !          model depends on.
  !=========================================================================
  pure function helium_change_measures(s, net) result(d)
    real(kind=wp), intent(in) :: s(4), net(2)
    real(kind=wp) :: d(2), ionized, doubly
    real(kind=wp), parameter :: HE3_SHARE = 1.0e-2_wp
    ionized = larger_state_sum(s(2), net(1))
    doubly  = larger_state_sum(s(4), net(2))
    d(1) = s(1)/max(ionized, tinest)
    if (doubly > HE3_SHARE*ionized) then
       d(2) = s(3)/doubly
    else
       d(2) = -1.0_wp
    end if
  end function helium_change_measures

  !=========================================================================
  ! Signed counterparts of dx_vol and helium_change_measures, from
  !   s = [sum V (x_HII,new - x_HII,old), sum V x_HII,
  !        sum V (x_HeI,old - x_HeI,new), sum V (x_HeII + x_HeIII),
  !        sum V (x_HeIII,new - x_HeIII,old), sum V x_HeIII]
  ! (sums at the new state; each denominator is the larger of the old and
  ! the new sum, as there): the net change of the ionized volume of each
  ! front over one iteration, positive when it grows, between -1 and 1.  The third is 0 where the He+ <-> He2+ step is not measured
  ! (dhe(2) < 0).  fixed_point_distance_mod uses them to tell a front that
  ! still moves from one fluctuating about its fixed point.
  !=========================================================================
  pure function signed_change_measures(s, dhe) result(d)
    real(kind=wp), intent(in) :: s(6), dhe(2)
    real(kind=wp) :: d(3)
    d(1) = s(1)/max(larger_state_sum(s(2), s(1)), tinest)
    d(2) = s(3)/max(larger_state_sum(s(4), s(3)), tinest)
    if (dhe(2) >= 0.0_wp) then
       d(3) = s(5)/max(larger_state_sum(s(6), s(5)), tinest)
    else
       d(3) = 0.0_wp
    end if
  end function signed_change_measures

  !=========================================================================
  ! The larger of a volume sum at the old and at the new state, from the sum
  ! at the new state and the net change (new - old).  It is the denominator
  ! of every relative change measure, so that a measure is the change over
  ! the larger of the two states: at most 1 for a quantity of one sign
  ! whether the ionized volume grows or collapses.  (Over the new state
  ! alone a collapse to 1/k of the volume would read k - 1.)
  !=========================================================================
  pure function larger_state_sum(sum_new, net_change) result(s)
    real(kind=wp), intent(in) :: sum_new, net_change
    real(kind=wp) :: s
    s = max(sum_new, sum_new - net_change)
  end function larger_state_sum

end module ion_balance_mod
