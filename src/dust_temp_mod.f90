module dust_temp_mod
!---------------------------------------------------------------------------
! MoCHII: equilibrium dust temperature and IR emission consuming Heat_dust.
!
! The transported band (par%eion_min may be lowered into the FUV, e.g.
! 6 eV — gas cross sections vanish below their thresholds automatically,
! so only dust absorbs there) yields the grain heating rate
! Heat_dust(leaf) [erg s^-1 cm^-3].  Equilibrium MIXTURE temperature:
!     Heat_dust = (rhokap/d_cm) * femit(T_d),
!     femit(T) = 4 pi Int s_abs(nu) B_nu(T) dnu   [erg s^-1 cm^-2]
! with s_abs(nu) = (1-albedo) C_ext(nu)/C_ext(lambda_ref) from the SAME
! optics table gas_opacity_mod transports with -- the par%ion_dust_kext file
! when set, otherwise the SEDust grain model -- integrated over the full
! tabulated range and precomputed on a log-T grid at setup; T_d by
! interpolation.  femit is kept for the model's non-PAH and PAH grains apart,
! and a leaf takes a femit_np + b femit_pah with its own grain mix a, b
! (physics_amr_mod::dust_leaf_grain_mix), the grains whose absorption
! Heat_dust counts.
! This is the single equilibrium mixture temperature — the SEDust
! stochastic/PAH treatment (size- and material-resolved) is the next
! stage; outputs are labeled accordingly.
!
! Outputs: T_dust(leaf) in the rates file (via gas_rates_write hook) and
! '<base>_dustir.txt' — the grid-integrated modified-blackbody IR
! spectrum L_nu = sum_leaf 4 pi n_d C_abs(nu) B_nu(T_d) V, whose
! frequency integral equals sum(Heat_dust V) by construction (energy
! closure check printed).
!---------------------------------------------------------------------------
  use define
  implicit none
  private

  public :: dust_temp_setup, dust_temp_compute, dust_ir_write, t_dust

  integer, parameter :: NT = 61, NLAM_IR = 240
  !--- femit(:,1) non-PAH, femit(:,2) PAH grains; sabs_ir likewise
  real(kind=wp) :: tgrid(NT), femit(NT, 2)
  real(kind=wp), allocatable :: lam_ir(:), sabs_ir(:,:)
  real(kind=wp), allocatable :: t_dust(:)
  logical :: femit_ready = .false.

contains

  !=========================================================================
  subroutine dust_temp_setup()
    use gas_opacity_mod, only : dust_absorption_table, ion_dust_optics_at
    implicit none
    real(kind=wp), allocatable :: lam(:), sabs(:,:)
    real(kind=wp) :: T, nu1, nu2, bnu, sa(2), ss(2), gc(3)
    integer :: n, i, k

    !--- built once: the gas-grain terms need T_dust in every iteration
    !--- (thermal_mod), the output needs it at the end
    if (femit_ready) return
    !--- s_abs of the non-PAH and the PAH grains on the optics table
    !--- (ascending lambda), the same table the transport reads, so the
    !--- absorbed power and the equilibrium T_dust refer to the same grains.
    call dust_absorption_table(lam, sabs)
    n = size(lam)

    !--- IR wavelength grid (1 - 1000 um) with s_abs from the table, as the
    !--- transport interpolates it.
    allocate(lam_ir(NLAM_IR), sabs_ir(NLAM_IR, 2))
    do k = 1, NLAM_IR
       lam_ir(k) = exp(log(1.0_wp) + (log(1000.0_wp) - log(1.0_wp)) &
                   *real(k-1,wp)/real(NLAM_IR-1,wp))
       call ion_dust_optics_at(hc_eVum/lam_ir(k), sa, ss, gc)
       sabs_ir(k, :) = sa
    end do

    !--- femit(T) = 4 pi Int s_abs B_nu dnu over the FULL table range
    !--- (integrated on the table grid itself, trapezoid in nu).
    do i = 1, NT
       tgrid(i) = 10.0_wp**(0.5_wp + 3.0_wp*real(i-1,wp)/real(NT-1,wp))  ! 3.2-3200 K
       T = tgrid(i)
       femit(i, :) = 0.0_wp
       do k = 1, n-1
          nu1 = clight_cgs/(lam(k+1)*1.0e-4_wp)     ! ascending lambda: nu1 < nu2
          nu2 = clight_cgs/(lam(k)*1.0e-4_wp)
          bnu = 0.5_wp*(planck_nu(nu1, T) + planck_nu(nu2, T))
          femit(i, :) = femit(i, :) &
                      + fourpi*0.5_wp*(sabs(k, :) + sabs(k+1, :))*bnu*(nu2 - nu1)
       end do
    end do
    deallocate(lam, sabs)
    femit_ready = .true.
    if (mpar%p_rank == 0) write(*,'(a,es11.4,a)') &
       ' DUST: femit(20 K) = ', femit_of(20.0_wp, 1.0_wp, 1.0_wp), &
       ' erg/s/cm^2 (equilibrium mixture emission function ready)'
  end subroutine dust_temp_setup

  !=========================================================================
  elemental real(kind=wp) function planck_nu(nu, T) result(b)
    real(kind=wp), intent(in) :: nu, T
    real(kind=wp) :: x
    x = h_planck_cgs*nu/(kboltz_cgs*T)
    if (x < 700.0_wp) then
       b = 2.0_wp*h_planck_cgs*nu**3/clight_cgs**2/(exp(x) - 1.0_wp)
    else
       b = 0.0_wp
    end if
  end function planck_nu

  !--- a femit_np(T) + b femit_pah(T), each interpolated log-log in T
  real(kind=wp) function femit_of(T, a, b) result(f)
    real(kind=wp), intent(in) :: T, a, b
    real(kind=wp) :: lt, w, fc(2)
    integer :: i, c
    lt = min(max(log10(T), log10(tgrid(1))), log10(tgrid(NT)))
    i  = min(int((lt - log10(tgrid(1)))/(3.0_wp/real(NT-1,wp))) + 1, NT-1)
    w  = (lt - log10(tgrid(i)))/(log10(tgrid(i+1)) - log10(tgrid(i)))
    do c = 1, 2
       if (femit(i, c) > 0.0_wp .and. femit(i+1, c) > 0.0_wp) then
          fc(c) = exp(log(femit(i, c))*(1.0_wp - w) + log(femit(i+1, c))*w)
       else
          fc(c) = femit(i, c)*(1.0_wp - w) + femit(i+1, c)*w
       end if
    end do
    f = a*fc(1) + b*fc(2)
  end function femit_of

  !=========================================================================
  ! Invert Heat_dust = (rhokap/d_cm) femit(T) per leaf (log bisection).
  !=========================================================================
  ! The leaves are divided among the ranks cyclically, as the cell solves
  ! divide theirs (gas_state_mod); every rank receives all of them.
  subroutine dust_temp_compute(heat_dust)
    use octree_mod,      only : amr_grid
    use physics_amr_mod, only : dust_leaf_grain_mix
    use gas_state_mod,   only : gas_leaf_owner_first, gas_leaf_owner_stride
    use rank_sum_mod,    only : complete_cyclic_elements
    implicit none
    real(kind=wp), intent(in) :: heat_dust(:)
    real(kind=wp) :: kd, target, tlo, thi, tm, a, b
    integer :: il, it, first, stride

    if (.not. allocated(t_dust)) allocate(t_dust(amr_grid%nleaf))
    if (size(t_dust) /= amr_grid%nleaf) then
       deallocate(t_dust);  allocate(t_dust(amr_grid%nleaf))
    end if
    t_dust = 0.0_wp
    first  = gas_leaf_owner_first()
    stride = gas_leaf_owner_stride()
    !$omp parallel do schedule(dynamic, 256) private(il, it, kd, target, tlo, thi, tm, a, b)
    do il = first, amr_grid%nleaf, stride
       kd = amr_grid%rhokap(il)/par%distance2cm     ! n_d C_ext(ref) [cm^-1]
       if (kd <= 0.0_wp .or. heat_dust(il) <= 0.0_wp) cycle
       target = heat_dust(il)/kd
       call dust_leaf_grain_mix(il, a, b)
       tlo = tgrid(1);  thi = tgrid(NT)
       if (femit_of(thi, a, b) <= target) then
          t_dust(il) = thi
          cycle
       end if
       do it = 1, 60
          tm = sqrt(tlo*thi)
          if (femit_of(tm, a, b) < target) then
             tlo = tm
          else
             thi = tm
          end if
          if (thi/tlo - 1.0_wp < 1.0e-5_wp) exit
       end do
       t_dust(il) = sqrt(tlo*thi)
    end do
    !$omp end parallel do
    call complete_cyclic_elements(t_dust)
  end subroutine dust_temp_compute

  !=========================================================================
  subroutine dust_ir_write(heat_dust)
    use octree_mod,      only : amr_grid
    use cellinfo_mod,    only : leaf_volume
    use physics_amr_mod, only : dust_leaf_grain_mix
    use cell_blocks_mod, only : cell_block_count, cell_block_limits
    implicit none
    real(kind=wp), intent(in) :: heat_dust(:)
    real(kind=wp) :: Lnu(NLAM_IR), vol, kd, nu, Lir, Labs, dnu, a, b
    character(len=PATH_LEN) :: outname
    real(kind=wp) :: Lnu_block(NLAM_IR), Labs_block
    integer :: il, k, unit, ic, ib, nblock, block_first, block_last

    if (mpar%p_rank /= 0) return
    Lnu = 0.0_wp;  Labs = 0.0_wp
    nblock = cell_block_count(1, amr_grid%nleaf, 1)
    !$omp parallel do ordered schedule(dynamic, 1) &
    !$omp private(ib, block_first, block_last, il, k, vol, kd, nu, a, b, Lnu_block, Labs_block)
    do ib = 1, nblock
       call cell_block_limits(1, amr_grid%nleaf, 1, ib, block_first, block_last)
       Lnu_block = 0.0_wp;  Labs_block = 0.0_wp
       do il = block_first, block_last
          if (t_dust(il) <= 0.0_wp) cycle
          vol = leaf_volume(il)*par%distance2cm**3
          kd  = amr_grid%rhokap(il)/par%distance2cm
          call dust_leaf_grain_mix(il, a, b)
          Labs_block = Labs_block + heat_dust(il)*vol
          do k = 1, NLAM_IR
             nu = clight_cgs/(lam_ir(k)*1.0e-4_wp)
             Lnu_block(k) = Lnu_block(k) + fourpi*kd*(a*sabs_ir(k, 1) + b*sabs_ir(k, 2)) &
                    * planck_nu(nu, t_dust(il))*vol
          end do
       end do
       !--- the blocks are added in their order, whatever thread formed them
       !$omp ordered
       Lnu = Lnu + Lnu_block;  Labs = Labs + Labs_block
       !$omp end ordered
    end do
    !$omp end parallel do
    !--- energy closure: integrate L_nu over nu (trapezoid, descending nu)
    Lir = 0.0_wp
    do k = 1, NLAM_IR-1
       dnu = clight_cgs/(lam_ir(k)*1.0e-4_wp) - clight_cgs/(lam_ir(k+1)*1.0e-4_wp)
       Lir = Lir + 0.5_wp*(Lnu(k) + Lnu(k+1))*dnu
    end do

    outname = trim(par%base_name)//'_dustir.txt'
    open(newunit=unit, file=trim(outname), status='replace')
    write(unit,'(a)') '# MoCHII equilibrium-mixture dust IR spectrum '// &
       '(single T_d per leaf; the SEDust stochastic/PAH emission is <base>_dustsed.txt)'
    write(unit,'(a,es14.6,a,es14.6,a,es10.3)') '# L_abs(dust) = ', Labs, &
       ' erg/s;  integral L_nu dnu = ', Lir, ';  ratio = ', Lir/max(Labs,tinest)
    write(unit,'(a)') '# lambda[um]   L_nu[erg/s/Hz]'
    do k = 1, NLAM_IR
       write(unit,'(f12.4,es15.6)') lam_ir(k), Lnu(k)
    end do
    close(unit)
    write(*,'(2a)') ' DUST: IR spectrum written to: ', trim(outname)
    write(*,'(a,es10.3,a)') ' DUST: IR/absorbed energy closure = ', &
       Lir/max(Labs,tinest), ' (1-2% from the 1-1000 um grid cut expected)'
  end subroutine dust_ir_write

end module dust_temp_mod
