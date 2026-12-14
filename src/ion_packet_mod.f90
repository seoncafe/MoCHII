module ion_packet_mod
!---------------------------------------------------------------------------
! Packet-local cross sections and the absorption coefficient at a packet's
! exact photon energy.
!
! The cache is built once on entry to ionizing transport: every cross section
! (H I, He I, He II, the active metal stages, dust absorption/scattering and
! the HG asymmetry) is evaluated at photon%energy_eV, the energy the source or
! diffuse sampler actually drew.  ion_packet_opacity then combines that cache
! with the leaf state, so the extinction a packet sees is the physical
! sigma(E) n, not a bin representative.  The dust optics are cached for the
! model's non-PAH and PAH grains apart; ion_packet_dust_optics mixes them in
! the proportion of leaf il (physics_amr_mod::dust_leaf_grain_mix), so the
! absorption, the albedo and the asymmetry follow the leaf's grains.
!---------------------------------------------------------------------------
  use define
  implicit none
  private

  public :: build_ion_packet_physics, ion_packet_opacity, ion_packet_gas_opacity
  public :: ion_packet_absorber_opacities, ion_packet_dust_optics

contains

  subroutine build_ion_packet_physics(photon)
    use photo_xsec,     only : sigma_HI, sigma_HeI, sigma_HeII
    use gas_opacity_mod,only : ion_dust_optics_at
    implicit none
    type(photon_type), intent(inout) :: photon
    real(kind=wp) :: energy

    energy = photon%energy_eV
    photon%ionphys%energy_eV = energy
    photon%ionphys%sigma_HI = sigma_HI(energy)
    photon%ionphys%sigma_HeI = sigma_HeI(energy)
    photon%ionphys%sigma_HeII = sigma_HeII(energy)
    photon%ionphys%n_metal = 0
    photon%ionphys%sigma_metal = 0.0_wp
    photon%ionphys%heat_metal = 0.0_wp
    if (par%use_metals) then
       block
         use species_mod, only : species_packet_cross_sections
         call species_packet_cross_sections(energy, &
              photon%ionphys%sigma_metal, photon%ionphys%n_metal, &
              photon%ionphys%heat_metal)
       end block
    end if
    photon%ionphys%dust_abs = 0.0_wp
    photon%ionphys%dust_sca = 0.0_wp
    photon%ionphys%dust_g = 0.0_wp
    if (par%ion_add_dust) then
       !--- Dust cross sections are evaluated at each packet's exact energy,
       !--- from the same retained extinction table the band-edge diagnostics
       !--- are tabulated from (gas_opacity_mod).
       call ion_dust_optics_at(energy, photon%ionphys%dust_abs, &
            photon%ionphys%dust_sca, photon%ionphys%dust_g)
    end if
  end subroutine build_ion_packet_physics

  subroutine ion_packet_dust_optics(photon, il, sabs, ssca, g)
    !--- Dust absorption and scattering of this packet in leaf il relative to
    !--- the reference extinction (times rhokap: per code length), and the
    !--- HG asymmetry of what scatters there:
    !---   sabs = a s_abs,np + b s_abs,pah,   ssca = a s_sca,np + b s_sca,pah,
    !---   g    = (a s_sca,np g_np + b s_sca,pah g_pah) / ssca,
    !--- with a, b the leaf's non-PAH and PAH grains relative to the model's
    !--- (a = b = 1: the model's own mixture, whose g is the table's).
    use physics_amr_mod, only : dust_leaf_grain_mix
    implicit none
    type(photon_type),       intent(in)  :: photon
    integer,                 intent(in)  :: il
    real(kind=wp),           intent(out) :: sabs
    real(kind=wp), optional, intent(out) :: ssca, g
    real(kind=wp) :: a, b, s

    call dust_leaf_grain_mix(il, a, b)
    sabs = a*photon%ionphys%dust_abs(1) + b*photon%ionphys%dust_abs(2)
    s    = a*photon%ionphys%dust_sca(1) + b*photon%ionphys%dust_sca(2)
    if (present(ssca)) ssca = s
    if (present(g)) then
       if (a == b .or. s <= 0.0_wp) then
          g = photon%ionphys%dust_g(1)
       else
          g = (a*photon%ionphys%dust_sca(1)*photon%ionphys%dust_g(2) &
             + b*photon%ionphys%dust_sca(2)*photon%ionphys%dust_g(3))/s
       end if
    end if
  end subroutine ion_packet_dust_optics

  real(kind=wp) function ion_packet_opacity(photon, il) result(kap)
    !--- Absorption coefficient per CODE LENGTH seen by this packet in leaf il:
    !---   kap = nH [ x_HI sigma_HI(E) + y_He (x_HeI sigma_HeI(E)
    !---              + x_HeII sigma_HeII(E)) + metals ] * distance2cm
    !--- plus the leaf grey dust extinction times the packet's dust absorption
    !--- (and scattering, when interactions are sampled).  Every cross section
    !--- comes from the packet cache at photon%energy_eV.
    use octree_mod,    only : amr_grid
    use gas_state_mod, only : gas_nH, gas_xHI, gas_xHeI, gas_xHeII
    implicit none
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: il
    real(kind=wp) :: metal, sabs, ssca

    metal = 0.0_wp
    if (par%use_metals .and. par%ion_metal_abs) then
       block
         use species_mod, only : species_cached_opacity
         metal = species_cached_opacity(photon%ionphys%sigma_metal, &
                 photon%ionphys%n_metal, il)
       end block
    end if
    kap = gas_nH(il)*( &
         gas_xHI(il)*photon%ionphys%sigma_HI &
       + par%abund_He*(gas_xHeI(il)*photon%ionphys%sigma_HeI &
       + gas_xHeII(il)*photon%ionphys%sigma_HeII) + metal) &
       * par%distance2cm
    if (par%ion_add_dust) then
       call ion_packet_dust_optics(photon, il, sabs, ssca)
       kap = kap + amr_grid%rhokap(il)*sabs
       if (par%ion_dust_scatter) kap = kap + amr_grid%rhokap(il)*ssca
    end if
  end function ion_packet_opacity

  real(kind=wp) function ion_packet_gas_opacity(photon, il) result(kap)
    !--- The gas terms of ion_packet_opacity, per CODE LENGTH, in leaf il:
    !---   kap_gas = nH [ x_HI sigma_HI(E) + y_He (x_HeI sigma_HeI(E)
    !---                  + x_HeII sigma_HeII(E)) + metals ] * distance2cm,
    !--- the same expression with the same switches (the metal stages only
    !--- with par%ion_metal_abs).  The He I 2^3S photoionization is not in
    !--- it, as it is not in the opacity (hei_metastable_mod).  Used by
    !--- par%diffuse_launch = 'absorption_reemission' for the gas share of
    !--- an interaction and for the gas-absorbed power A of every leaf, so
    !--- both rest on one definition; ion_packet_opacity itself is left as it
    !--- is, so the default mode's arithmetic cannot change.
    use gas_state_mod, only : gas_nH, gas_xHI, gas_xHeI, gas_xHeII
    implicit none
    type(photon_type), intent(in) :: photon
    integer,           intent(in) :: il
    real(kind=wp) :: metal

    metal = 0.0_wp
    if (par%use_metals .and. par%ion_metal_abs) then
       block
         use species_mod, only : species_cached_opacity
         metal = species_cached_opacity(photon%ionphys%sigma_metal, &
                 photon%ionphys%n_metal, il)
       end block
    end if
    kap = gas_nH(il)*( &
         gas_xHI(il)*photon%ionphys%sigma_HI &
       + par%abund_He*(gas_xHeI(il)*photon%ionphys%sigma_HeI &
       + gas_xHeII(il)*photon%ionphys%sigma_HeII) + metal) &
       * par%distance2cm
  end function ion_packet_gas_opacity

  subroutine ion_packet_absorber_opacities(photon, il, k)
    !--- The H0, He0 and He+ terms of ion_packet_gas_opacity separately, per
    !--- CODE LENGTH, in leaf il: k(1) = nH x_HI sigma_HI(E) D,
    !--- k(2) = nH y_He x_HeI sigma_HeI(E) D, k(3) = nH y_He x_HeII
    !--- sigma_HeII(E) D (D = distance2cm), the absorbers that re-emit under
    !--- par%diffuse_launch = 'absorption_reemission' (plan Section 12).
    use gas_state_mod, only : gas_nH, gas_xHI, gas_xHeI, gas_xHeII
    implicit none
    type(photon_type), intent(in)  :: photon
    integer,           intent(in)  :: il
    real(kind=wp),     intent(out) :: k(3)
    k(1) = gas_nH(il)*gas_xHI(il)*photon%ionphys%sigma_HI*par%distance2cm
    k(2) = gas_nH(il)*par%abund_He*gas_xHeI(il)*photon%ionphys%sigma_HeI*par%distance2cm
    k(3) = gas_nH(il)*par%abund_He*gas_xHeII(il)*photon%ionphys%sigma_HeII*par%distance2cm
  end subroutine ion_packet_absorber_opacities

end module ion_packet_mod
