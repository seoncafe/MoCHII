module nlevel_cooling_mod
!---------------------------------------------------------------------------
! MoCHII: line cooling from level populations at the local electron density.
!
! For an ion the level populations normalized to the ion density depend only
! on (T_e, n_e) (electron collisions + spontaneous decay, optically thin, no
! photo-excitation), so the collisional line cooling COEFFICIENT
!   Lambda_SE(T, ne) = (sum_k emis_k(T, ne)) / ne   [erg cm^3 s^-1, over the
!                       NRAD radiative transitions; the volume cooling is
!                       ne n_ion Lambda_SE, matching cooling_eval]
! is a function of (T, n_e) alone and is tabulated at setup from the n-level
! atom files (data/atomic/excitation/<par%metal_excitation_model>/
! nlevel_<el>_<stage>.txt; H I data/atomic/nlevel_h_1.txt). Absolute Lambda_SE
! values are stored at every grid point (a build that flushes subnormal
! numbers to zero stores zero for those). The
! n_e = 10^-6 cm^-3 column is the numerical low-density reference. Cooling
! need not decrease monotonically with density for every atom and temperature.
!
! Runtime cooling combines the existing low-density fit lam_fit with the
! registered atom. A source-converged atom uses the density ratio
! Lambda = lam_fit * Lambda_SE(T,ne)/Lambda_SE(T,ne_floor) when the reference
! is positive; an exact zero reference uses absolute Lambda_SE(T,ne).
! A partial atom retains the positive low-density residual when lam_fit is
! at least the registered reference, otherwise it scales the registered
! density dependence by lam_fit/reference. The coverage flag requires
! independent source convergence before it is enabled.
! Ions with no n-level model get idx = 0 -> lam_fit returned unchanged.
!
! The table is built here from the SAME solver (nlevel_mod) that produces the
! emergent line diagnostics, so the thermal balance and the line list are one
! physics. Interpolation uses shape-preserving cubic log Lambda in -1/T for
! positive endpoints and log Lambda linear in log n_e between density columns.
! Zero endpoints use nonnegative linear interpolation in log T. Density and
! temperatures below the grid are clamped. A collision strength tabulated in
! temperature is held at its last node above the source temperatures
! (nlevel_mod::nlevel_upsilon).
!---------------------------------------------------------------------------
  use define
  use nlevel_mod, only : nlevel_atom_type, nlevel_load, &
                         nlevel_cooling_prepT, nlevel_cooling_solve, metal_excitation_data_file
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none
  private

  public :: nlevel_cooling_add, nlevel_cooling_apply
  public :: nlevel_cooling_lam_se, nlevel_cooling_report

  !--- (log T, log n_e) grid: log10 T = 2..6 step 0.01 (401 points); log10 n_e
  !--- = -6..10 step 0.1 (161 points).  ne_floor = 10^-6 is the reference
  !--- (low-density) column.  This is finer in T than the initial D4 spec
  !--- (0.05/0.2 dex): the gate G-a criterion (worst 0.5% vs the direct solve)
  !--- is set by the low-T/high-n_e corner where a high-Tx line and a saturated
  !--- low-n_crit line become comparable. Runtime lookup cost is independent
  !--- of the grid size. Full-registry build time depends on atom size.
  integer, parameter :: NT = 401, NNE = 161
  !--- H I plus every stage of the supported metal elements.  Only ions
  !--- with an n-level file allocate their (T, n_e) tables.
  integer, parameter :: MAXION = 1 + MAX_METAL_ELEMENTS*MAX_ION_STAGES
  real(kind=wp), parameter :: T_LO  =  2.0_wp, DT_L  = 0.01_wp
  real(kind=wp), parameter :: NE_LO = -6.0_wp, DNE_L = 0.1_wp

  !--- Absolute cooling arrays are allocated only for ions actually tabulated.
  type cool_table_type
     character(len=16) :: name = ''
     integer :: stage = 0
     integer :: nlev  = 0
     logical :: density_ratio_cooling = .false.
     real(kind=wp), allocatable :: logT(:)
     real(kind=wp), allocatable :: lambda(:,:)
     !--- 1/T of the nodes, ln(lambda) and its derivative with respect to
     !--- -1/T there (0 where lambda = 0, where neither is used)
     real(kind=wp), allocatable :: inverse_T(:), ln_lambda(:,:), slope(:,:)
  end type cool_table_type

  logical :: inited = .false.
  real(kind=wp) :: gT(NT), gne(NNE)
  integer :: nion_reg = 0
  type(cool_table_type) :: reg(MAXION)
  real(kind=wp) :: build_time_total = 0.0_wp

contains

  !=========================================================================
  ! Fill the (log T, log n_e) grid once (lazy, on the first add).
  !=========================================================================
  subroutine nlevel_cooling_init()
    implicit none
    integer :: i, j
    if (inited) return
    do i = 1, NT
       gT(i)  = T_LO  + DT_L *real(i-1, wp)
    end do
    do j = 1, NNE
       gne(j) = NE_LO + DNE_L*real(j-1, wp)
    end do
    inited = .true.
  end subroutine nlevel_cooling_init

  !=========================================================================
  ! Register an ion's cooling table from the selected coherent excitation
  ! model, matching lines_mod and charge-transfer populations. Builds the
  ! absolute cooling table and returns its index.
  ! Returns 0 (no table; caller keeps lam_fit) when the file does not load.
  !=========================================================================
  integer function nlevel_cooling_add(name, stage) result(idx)
    implicit none
    character(len=*), intent(in) :: name
    integer,          intent(in) :: stage
    ! on the heap, as it is read by all threads (see lines_mod::metal_lines_write)
    type(nlevel_atom_type), allocatable :: atom
    character(len=PATH_LEN) :: fname
    logical :: ok
    real(kind=wp), allocatable :: Rcoll(:,:), Rrad(:,:), lam(:,:)
    real(kind=wp) :: Tk, nek, last_logT
    integer(kind=i8b) :: c0, c1, crate
    integer :: i, j, k, ie, nt_ion, first_row, row_stride

    idx = 0
    call nlevel_cooling_init()

    if (trim(name) == 'h') then
       ! Hydrogen uses its common atomic model; the input selector applies
       ! only to metals. cooling_mod registers H I through this same API.
       write(fname,'(a,i0,a)') trim(par%atomic_dir)//'/nlevel_h_',stage,'.txt'
    else
       fname=metal_excitation_data_file('nlevel',name,stage)
    end if
    allocate(atom)
    call nlevel_load(trim(fname), atom, ok)
    if (.not. ok) return

    if (nion_reg >= MAXION) then
       if (mpar%p_rank == 0) write(*,'(a,i0,a)') &
          ' NLCOOL: registry full (MAXION = ', MAXION, '); ion left in the '// &
          'low-density limit.'
       return
    end if

    ie = nion_reg + 1
    ! Rows tabulated in T (version-2 TEMPERATURE_TABLE, ttype 0) hold Upsilon
    ! at their final node above it (nlevel_mod::nlevel_upsilon); report the
    ! atoms whose tables end below te_max, where that hold is in use.
    last_logT = huge(1.0_wp)
    do k = 1, atom%nups
       if (atom%ttype(k) == 0) last_logT = min(last_logT, &
          atom%node_x(atom%offset(k)+atom%nc(k)-1))
    end do
    if (last_logT < log(par%te_max) .and. mpar%p_rank == 0) &
       write(*,'(3a,i0,a,es10.3,a,es10.3,a)') ' NLCOOL: ', trim(name), ' stage ', &
          stage, ': collision table ends at ', exp(last_logT), &
          ' K < te_max = ', par%te_max, ' K; Upsilon held at its final node above it'
    nt_ion = NT
    allocate(reg(ie)%logT(NT))
    reg(ie)%logT = gT
    allocate(Rcoll(atom%nlev,atom%nlev), Rrad(atom%nlev,atom%nlev), lam(nt_ion,NNE))
    call system_clock(c0, crate)
    !--- the temperature rows are divided cyclically over the ranks of
    !--- MPI_COMM_WORLD and summed (one contributor for each row, zeros
    !--- elsewhere, so the sum is exact); without MPI one process builds all.
    !--- The threads of a rank divide its rows.
    call table_row_division(first_row, row_stride)
    lam = 0.0_wp
    !$omp parallel do schedule(dynamic, 1) private(i, j, Tk, nek, Rcoll, Rrad)
    do i = first_row, nt_ion, row_stride
       Tk = 10.0_wp**reg(ie)%logT(i)
       call nlevel_cooling_prepT(atom, Tk, Rcoll, Rrad)
       do j = 1, NNE
          nek = 10.0_wp**gne(j)
          lam(i,j) = nlevel_cooling_solve(atom, Rcoll, Rrad, nek)
       end do
    end do
    !$omp end parallel do
    call table_row_sum(lam)

    nion_reg = ie
    reg(ie)%name  = name
    reg(ie)%stage = stage
    reg(ie)%nlev  = atom%nlev
    reg(ie)%density_ratio_cooling = atom%density_ratio_cooling
    allocate(reg(ie)%lambda(nt_ion, NNE))
    reg(ie)%lambda(:,:) = lam(:,:)
    call cooling_table_logarithms(ie)
    call system_clock(c1)
    build_time_total = build_time_total + real(c1-c0, wp)/real(crate, wp)
    idx = ie

    if (mpar%p_rank == 0) write(*,'(a,a,a,i0,a,i0,a,f8.4)') &
       ' NLCOOL: ', trim(name), ' stage ', stage, &
       ' tabulated (nlev = ', atom%nlev, &
       '), Lambda/Lambda_ref(1e4 K, 1e4 cm^-3) = ', suppression_ratio(ie, 1.0e4_wp, 1.0e4_wp)
  end function nlevel_cooling_add

  !=========================================================================
  ! 1/T of the nodes of table idx, ln(lambda) and its slope in -1/T there:
  ! what the interpolation in T needs of a node (col_cooling,
  ! cooling_temperature_cell), formed once from logT and lambda.
  !=========================================================================
  subroutine cooling_table_logarithms(idx)
    implicit none
    integer, intent(in) :: idx
    integer :: i, j, nt_ion, n_ne
    nt_ion = size(reg(idx)%lambda, 1)
    n_ne   = size(reg(idx)%lambda, 2)
    allocate(reg(idx)%inverse_T(nt_ion), reg(idx)%ln_lambda(nt_ion,n_ne), &
             reg(idx)%slope(nt_ion,n_ne))
    reg(idx)%inverse_T = 10.0_wp**(-reg(idx)%logT)
    reg(idx)%ln_lambda = 0.0_wp
    where (reg(idx)%lambda > 0.0_wp) reg(idx)%ln_lambda = log(reg(idx)%lambda)
    reg(idx)%slope = 0.0_wp
    do j = 1, n_ne
       do i = 1, nt_ion
          if (reg(idx)%lambda(i,j) > 0.0_wp) &
             reg(idx)%slope(i,j) = cooling_log_inverse_temperature_slope(idx, i, j)
       end do
    end do
  end subroutine cooling_table_logarithms

  !=========================================================================
  ! The share of the table rows built by this process: rank r of
  ! MPI_COMM_WORLD builds rows r+1, r+1+nranks, ...  A build without MPI, or
  ! a call before MPI_Init (standalone tests), builds every row.
  !=========================================================================
  subroutine table_row_division(first_row, row_stride)
#ifdef MPI
    use mpi
#endif
    integer, intent(out) :: first_row, row_stride
#ifdef MPI
    logical :: started
    integer :: rank, nranks, ierr
    call MPI_INITIALIZED(started, ierr)
    if (started) then
       call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
       call MPI_COMM_SIZE(MPI_COMM_WORLD, nranks, ierr)
       first_row = rank + 1;  row_stride = nranks
       return
    end if
#endif
    first_row = 1;  row_stride = 1
  end subroutine table_row_division

  subroutine table_row_sum(lam)
#ifdef MPI
    use mpi
#endif
    real(kind=wp), intent(inout) :: lam(:,:)
#ifdef MPI
    logical :: started
    integer :: ierr
    call MPI_INITIALIZED(started, ierr)
    if (started) call MPI_ALLREDUCE(MPI_IN_PLACE, lam, size(lam), &
                                    MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
  end subroutine table_row_sum

  !=========================================================================
  ! Runtime cooling coefficient (the D2 combiner).  idx <= 0 -> lam_fit.
  !=========================================================================
  real(kind=wp) function nlevel_cooling_apply(idx, lam_fit, T, ne) result(lam)
    implicit none
    integer,       intent(in) :: idx
    real(kind=wp), intent(in) :: lam_fit, T, ne
    real(kind=wp) :: lamref, lam_se
    if (idx <= 0) then
       lam = lam_fit
       return
    end if
    lamref = low_density_cooling(idx, T)
    lam_se = cooling_coeff(idx, T, ne)
    ! A complete or source-converged atom supplies the density dependence
    ! of the entire fitted cooling. Fit/interpolation errors cannot be
    ! interpreted as unsuppressed emission from omitted levels. Truncated
    ! models require full-source convergence before setting DENSITY_RATIO.
    ! Current convergence checks cover 1000--100000 K and ne <= 1e10 cm^-3;
    ! table evaluations outside that range do not establish source accuracy.
    if (reg(idx)%density_ratio_cooling) then
       if (lamref > 0.0_wp) then
          lam = density_scaled_cooling(lam_fit, lam_se, lamref)
       else
          lam = lam_se
       end if
       return
    end if
    if (lamref <= lam_fit) then
       lam = lam_se + (lam_fit - lamref)
    else
       lam = density_scaled_cooling(lam_fit, lam_se, lamref)
    end if
  end function nlevel_cooling_apply

  !=========================================================================
  ! lam_fit*lam_se/lamref with no intermediate product outside the normal
  ! range. Under -fp-model fast=2 the compiler may reassociate
  ! lam_fit*(lam_se/lamref) into (lam_fit*lam_se)/lamref; for coefficients
  ! below ~1e-154 (sqrt of tiny), e.g. CHIANTI C V at 1e4 K (4.7e-169), that
  ! product underflows and is flushed to zero although the result is a
  ! representable positive coefficient. The mantissas (in [0.5, 1)) and the
  ! binary exponents are combined separately; scale cannot be reassociated,
  ! and the result is zero only when the coefficient itself is below tiny.
  !=========================================================================
  real(kind=wp) function density_scaled_cooling(lam_fit, lam_se, lamref) result(lam)
    implicit none
    real(kind=wp), intent(in) :: lam_fit, lam_se, lamref
    lam = 0.0_wp
    if (lam_fit == 0.0_wp .or. lam_se == 0.0_wp) return
    lam = scale(fraction(lam_fit)*fraction(lam_se)/fraction(lamref), &
                exponent(lam_fit) + exponent(lam_se) - exponent(lamref))
  end function density_scaled_cooling

  !=========================================================================
  ! Reconstructed cooling coefficient Lambda_SE(T, ne) from the table (the
  ! direct-solve reference is nlevel_mod::nlevel_cooling_at).
  !=========================================================================
  real(kind=wp) function nlevel_cooling_lam_se(idx, T, ne) result(lam)
    implicit none
    integer,       intent(in) :: idx
    real(kind=wp), intent(in) :: T, ne
    if (idx <= 0) then
       lam = 0.0_wp
       return
    end if
    lam = cooling_coeff(idx, T, ne)
  end function nlevel_cooling_lam_se

  !=========================================================================
  ! Cooling coefficient Lambda_SE(T, ne) [erg cm^3 s^-1] by 2-D interpolation
  ! of the stored table. Within a log-T cell: shape-preserving cubic
  ! ln(Lambda) in -1/T, reproducing a linear Boltzmann exponent while retaining
  ! bounded extrema and positive coefficients. Zero endpoints use the
  ! nonnegative linear rule in log T without taking log zero. Then
  ! log-linear in log ne between the two bracketing columns.  Edge clamping:
  ! log ne below the floor -> the floor (reference) column, above the ceiling
  ! -> the last column. T is clamped to the grid at both ends.
  !=========================================================================
  real(kind=wp) function cooling_coeff(idx, T, ne) result(lam)
    implicit none
    integer,       intent(in) :: idx
    real(kind=wp), intent(in) :: T, ne
    real(kind=wp) :: lne, w1, wt, wn, L0, L1
    integer :: it, je
    call cooling_temperature_cell(idx, T, it, w1, wt)
    if (.not. ieee_is_finite(ne)) &
       error stop 'NLCOOL: electron density must be positive and finite'
    if (ne <= 0.0_wp) &
       error stop 'NLCOOL: electron density must be positive and finite'
    lne = log10(ne)
    if (lne <= gne(1)) then
       lam = col_cooling(idx, it, 1, w1, wt)
    else if (lne >= gne(NNE)) then
       lam = col_cooling(idx, it, NNE, w1, wt)
    else
       je = min(int((lne - gne(1))/DNE_L) + 1, NNE-1)
       wn = (lne - gne(je))/(gne(je+1) - gne(je))
       L0 = col_cooling(idx, it, je,   w1, wt)
       L1 = col_cooling(idx, it, je+1, w1, wt)
       if (L0 > 0.0_wp .and. L1 > 0.0_wp) then
          lam = exp(log(L0) + wn*(log(L1) - log(L0)))
       else
          lam = L0*(1.0_wp - wn) + L1*wn
       end if
    end if
  end function cooling_coeff

  !=========================================================================
  ! Cooling coefficient at (T, ne-column j): shape-preserving cubic ln(Lambda)
  ! in -1/T. A constant Boltzmann excitation energy has linear ln(Lambda)
  ! in this coordinate. Linear interpolation alone exceeded the 0.5% density-
  ! ratio criterion for supplied atoms on the 401-temperature grid. Keep
  ! nonnegative linear interpolation in log T when either endpoint is zero.
  !=========================================================================
  real(kind=wp) function col_cooling(idx, it, j, w1, wt) result(val)
    implicit none
    integer,       intent(in) :: idx, it, j
    real(kind=wp), intent(in) :: w1, wt
    real(kind=wp) :: Li, Lip, h, y0, y1, m0, m1, y, w2, w3
    Li  = reg(idx)%lambda(it,j)
    Lip = reg(idx)%lambda(it+1,j)
    if (Li > 0.0_wp .and. Lip > 0.0_wp) then
       y0 = reg(idx)%ln_lambda(it,j); y1 = reg(idx)%ln_lambda(it+1,j)
       h = reg(idx)%inverse_T(it) - reg(idx)%inverse_T(it+1)
       m0 = reg(idx)%slope(it,j)
       m1 = reg(idx)%slope(it+1,j)
       w2 = w1*w1; w3 = w2*w1
       y = (2*w3-3*w2+1)*y0 + (w3-2*w2+w1)*h*m0 &
         + (-2*w3+3*w2)*y1 + (w3-w2)*h*m1
       ! The monotone Hermite polynomial is bounded by its endpoints.
       ! Enforce that bound against floating-point cancellation only.
       y = min(max(y,min(y0,y1)),max(y0,y1))
       val = exp(y)
    else
       val = Li*(1.0_wp - wt) + Lip*wt
    end if
  end function col_cooling

  ! Derivative of ln(Lambda) with respect to -1/T at an existing table node.
  ! Weighted harmonic slopes preserve shape and a linear Boltzmann exponent.
  ! A zero neighboring coefficient restricts the slope to the positive pair;
  ! its logarithm is never evaluated. No additional temperature solves occur.
  real(kind=wp) function cooling_log_inverse_temperature_slope(idx,i,j) result(m)
    integer, intent(in) :: idx,i,j
    integer :: n
    real(kind=wp) :: h0,h1,h2,d0,d1,d2,w0,w1
    n = size(reg(idx)%logT)
    m = 0.0_wp
    if (i == 1) then
       if (reg(idx)%lambda(2,j) <= 0.0_wp) return
       h0 = reg(idx)%inverse_T(1)-reg(idx)%inverse_T(2)
       d0 = (reg(idx)%ln_lambda(2,j)-reg(idx)%ln_lambda(1,j))/h0
       m = d0
       if (n == 2) return
       if (reg(idx)%lambda(3,j) <= 0.0_wp) return
       h1 = reg(idx)%inverse_T(2)-reg(idx)%inverse_T(3)
       d1 = (reg(idx)%ln_lambda(3,j)-reg(idx)%ln_lambda(2,j))/h1
       m = cooling_log_inverse_temperature_end_slope(h0,h1,d0,d1)
    else if (i == n) then
       if (reg(idx)%lambda(n-1,j) <= 0.0_wp) return
       h0 = reg(idx)%inverse_T(n-1)-reg(idx)%inverse_T(n)
       d0 = (reg(idx)%ln_lambda(n,j)-reg(idx)%ln_lambda(n-1,j))/h0
       m = d0
       if (n == 2) return
       if (reg(idx)%lambda(n-2,j) <= 0.0_wp) return
       h1 = reg(idx)%inverse_T(n-2)-reg(idx)%inverse_T(n-1)
       d1 = (reg(idx)%ln_lambda(n-1,j)-reg(idx)%ln_lambda(n-2,j))/h1
       m = cooling_log_inverse_temperature_end_slope(h0,h1,d0,d1)
    else
       h0 = reg(idx)%inverse_T(i-1)-reg(idx)%inverse_T(i)
       h1 = reg(idx)%inverse_T(i)-reg(idx)%inverse_T(i+1)
       if (reg(idx)%lambda(i-1,j) <= 0.0_wp) then
          if (reg(idx)%lambda(i+1,j) <= 0.0_wp) return
          d1 = (reg(idx)%ln_lambda(i+1,j)-reg(idx)%ln_lambda(i,j))/h1
          m = d1
          if (i+2 <= n) then
             if (reg(idx)%lambda(i+2,j) > 0.0_wp) then
                h2 = reg(idx)%inverse_T(i+1)-reg(idx)%inverse_T(i+2)
                d2 = (reg(idx)%ln_lambda(i+2,j)-reg(idx)%ln_lambda(i+1,j))/h2
                m = cooling_log_inverse_temperature_end_slope(h1,h2,d1,d2)
             end if
          end if
          return
       end if
       if (reg(idx)%lambda(i+1,j) <= 0.0_wp) then
          d0 = (reg(idx)%ln_lambda(i,j)-reg(idx)%ln_lambda(i-1,j))/h0
          m = d0
          if (i-2 >= 1) then
             if (reg(idx)%lambda(i-2,j) > 0.0_wp) then
                h2 = reg(idx)%inverse_T(i-2)-reg(idx)%inverse_T(i-1)
                d2 = (reg(idx)%ln_lambda(i-1,j)-reg(idx)%ln_lambda(i-2,j))/h2
                m = cooling_log_inverse_temperature_end_slope(h0,h2,d0,d2)
             end if
          end if
          return
       end if
       d0 = (reg(idx)%ln_lambda(i,j)-reg(idx)%ln_lambda(i-1,j))/h0
       d1 = (reg(idx)%ln_lambda(i+1,j)-reg(idx)%ln_lambda(i,j))/h1
       if (d0 == 0.0_wp .or. d1 == 0.0_wp) return
       if ((d0 > 0.0_wp) .neqv. (d1 > 0.0_wp)) return
       w0 = 2*h1+h0; w1 = h1+2*h0
       m = (w0+w1)/(w0/d0+w1/d1)
    end if
  end function cooling_log_inverse_temperature_slope

  real(kind=wp) function cooling_log_inverse_temperature_end_slope(h0,h1,d0,d1) result(m)
    real(kind=wp), intent(in) :: h0,h1,d0,d1
    m = ((2*h0+h1)*d0-h0*d1)/(h0+h1)
    if ((m > 0.0_wp) .neqv. (d0 > 0.0_wp)) then
       m = 0.0_wp
    else if ((d0 > 0.0_wp) .neqv. (d1 > 0.0_wp)) then
       if (abs(m) > abs(3*d0)) m = 3*d0
    end if
  end function cooling_log_inverse_temperature_end_slope

  !=========================================================================
  ! Low-density reference from the ne-floor column, using the same T rule.
  !=========================================================================
  real(kind=wp) function low_density_cooling(idx, T) result(val)
    implicit none
    integer,       intent(in) :: idx
    real(kind=wp), intent(in) :: T
    real(kind=wp) :: w1, wt
    integer :: it
    call cooling_temperature_cell(idx, T, it, w1, wt)
    val = col_cooling(idx, it, 1, w1, wt)
  end function low_density_cooling

  !=========================================================================
  ! Locate a temperature cell on this ion's log-T grid.
  !=========================================================================
  subroutine cooling_temperature_cell(idx, T, it, w1, wt)
    implicit none
    integer, intent(in) :: idx
    real(kind=wp), intent(in) :: T
    integer, intent(out) :: it
    real(kind=wp), intent(out) :: w1, wt
    real(kind=wp) :: lt
    integer :: ntemp
    if (.not. ieee_is_finite(T)) &
       error stop 'NLCOOL: temperature must be positive and finite'
    if (T <= 0.0_wp) &
       error stop 'NLCOOL: temperature must be positive and finite'
    ntemp = size(reg(idx)%logT)
    lt = min(max(log10(T), reg(idx)%logT(1)), reg(idx)%logT(ntemp))
    it = min(int((lt - T_LO)/DT_L) + 1, ntemp-1)
    w1 = (10.0_wp**(-lt) - reg(idx)%inverse_T(it)) &
       / (reg(idx)%inverse_T(it+1) - reg(idx)%inverse_T(it))
    wt = min(max((lt - reg(idx)%logT(it))/ &
         (reg(idx)%logT(it+1) - reg(idx)%logT(it)), 0.0_wp), 1.0_wp)
  end subroutine cooling_temperature_cell

  !=========================================================================
  ! Cooling ratio for the setup report. A zero reference has no defined ratio.
  !=========================================================================
  real(kind=wp) function suppression_ratio(idx, T, ne) result(S)
    implicit none
    integer,       intent(in) :: idx
    real(kind=wp), intent(in) :: T, ne
    S = low_density_cooling(idx, T)
    if (S > 0.0_wp) then
       S = cooling_coeff(idx, T, ne)/S
    else
       S = 0.0_wp
    end if
  end function suppression_ratio

  !=========================================================================
  ! Rank-0 summary of the table build (ions tabulated + wall-clock).
  !=========================================================================
  subroutine nlevel_cooling_report()
    implicit none
    if (mpar%p_rank /= 0) return
    if (nion_reg == 0) then
       write(*,'(a)') ' NLCOOL: no n-level cooling tables built '// &
          '(all ions in the low-density limit).'
       return
    end if
    write(*,'(a,i0,a,f8.3,a)') ' NLCOOL: ', nion_reg, &
       ' ion cooling tables built in ', build_time_total, ' s.'
  end subroutine nlevel_cooling_report

end module nlevel_cooling_mod
