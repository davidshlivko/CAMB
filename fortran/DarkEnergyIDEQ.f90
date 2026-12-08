    ! Coupled dark fluids in the synchronous, CDM-comoving gauge. Q here is the
    ! cosmic-time source of DE: positive xi transfers energy from CDM into DE.
    module DarkEnergyIDEQ
    use precision
    use classes, only: TCAMBdata, TPythonInterfacedClass
    use config, only: GlobalError, error_darkenergy, global_error_flag
    use DarkEnergyFluid, only: TDarkEnergyFluid
    use DarkEnergyPPF, only: TDarkEnergyPPF
    use results, only: CAMBdata
    use MassiveNu, only: ThermalNuBackground
    use RungeKuttaDP45Module, only: RK45ErrorRelativeFloor, RungeKuttaDP45Settings, TClassRungeKuttaDP45
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    integer, parameter, public :: hd_rho_de = 1, h_rho_de = 2, h_rho_c = 3, hd_rho_c = 4
    character(len=10), parameter :: q_model_names(4) = &
        [character(len=10) :: 'hd_rho_de', 'h_rho_de', 'h_rho_c', 'hd_rho_c']
    integer, parameter :: ppf_perturbations = 1, fluid_perturbations = 2, n_history = 2049
    real(dl), parameter :: log_a_min = log(1.e-12_dl), dlog_a = -log_a_min/(n_history - 1)

    type, extends(TDarkEnergyPPF) :: TIDEQ
        real(dl) :: xi = 0._dl
        integer :: q_model = hd_rho_de
        integer :: perturbations = ppf_perturbations
        real(dl) :: crossing_a = 0._dl
        type(TDarkEnergyFluid), private :: uncoupled_fluid
        real(dl), private :: grhoc0, grhode0, grhor0, grhob0, grhok0
        real(dl), allocatable, private :: nu_grho(:), nu_mass(:), history(:, :), slopes(:, :)
    contains
    procedure :: ReadParams => FluidReadParams
    procedure :: Init => FluidInit
    procedure :: HasCoupledCDM => FluidHasCoupledCDM
    procedure :: UsesExactEarlyExpansion => IDEQUsesExactEarlyExpansion
    procedure :: DECrossingFrom
    procedure :: CDMGrhoa4 => FluidCDMGrhoa4
    procedure :: ExpansionLogSlope => FluidExpansionLogSlope
    procedure :: BackgroundDensityAndPressure => FluidBackgroundDensityAndPressure
    procedure :: grho_de => FluidRelativeDensity
    procedure :: UsesFluidPerturbations
    procedure :: PerturbedStressEnergy => UncoupledStressEnergy
    procedure :: PerturbationEvolve => UncoupledEvolve
    procedure :: diff_rhopi_Add_Term => IDEQDiffRhopi
    procedure :: FluidInitial
    procedure :: CheckPerturbationRange
    procedure :: FluidStressEnergy
    procedure :: FluidDerivatives
    procedure :: CoupledStressEnergy
    procedure :: CDMLossRate
    procedure, nopass :: PythonClass => FluidPythonClass
    procedure, nopass :: SelfPointer => TIDEQ_SelfPointer
    end type

    public :: TIDEQ, SetXi, GetXi, SetQModel, GetQModel, EvaluateTransferLaw, EvaluateTransfer, LinearTransfer
    public :: SetPerturbations, GetPerturbations
    procedure(TClassRungeKuttaDP45) :: RungeKuttaDP45

    contains

    function FluidPythonClass() result(name)
    character(len=:), allocatable :: name
    name = 'IDEQ'
    end function

    subroutine TIDEQ_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TIDEQ), pointer :: obj
    class(TPythonInterfacedClass), pointer :: P
    call c_f_pointer(cptr, obj)
    P => obj
    end subroutine

    ! The base Fortran type contains private splines beyond the Python-visible
    ! prefix. Access these additional input fields using the native type layout.
    subroutine SetXi(this, xi)
    type(TIDEQ), intent(inout) :: this
    real(dl), intent(in) :: xi
    this%xi = xi
    end subroutine

    subroutine GetXi(this, xi)
    type(TIDEQ), intent(in) :: this
    real(dl), intent(out) :: xi
    xi = this%xi
    end subroutine

    subroutine SetQModel(this, index)
    type(TIDEQ), intent(inout) :: this
    integer, intent(in) :: index
    this%q_model = index
    end subroutine

    subroutine GetQModel(this, index)
    type(TIDEQ), intent(in) :: this
    integer, intent(out) :: index
    index = this%q_model
    end subroutine

    subroutine SetPerturbations(this, index)
    type(TIDEQ), intent(inout) :: this
    integer, intent(in) :: index
    this%perturbations = index
    end subroutine

    subroutine GetPerturbations(this, index)
    type(TIDEQ), intent(in) :: this
    integer, intent(out) :: index
    index = this%perturbations
    end subroutine

    logical function UsesFluidPerturbations(this)
    class(TIDEQ), intent(in) :: this
    UsesFluidPerturbations = this%perturbations == fluid_perturbations
    end function

    logical function FluidHasCoupledCDM(this)
    class(TIDEQ), intent(in) :: this
    FluidHasCoupledCDM = this%xi /= 0._dl
    end function

    logical function IDEQUsesExactEarlyExpansion(this)
    class(TIDEQ), intent(in) :: this
    ! For Q proportional to H*rho_c, a^3*rho_c varies as a^(-xi) even during radiation domination.
    IDEQUsesExactEarlyExpansion = this%xi /= 0._dl .and. this%q_model == h_rho_c
    end function

    pure logical function HasCDMDensityWeight(this)
    class(TIDEQ), intent(in) :: this
    HasCDMDensityWeight = this%q_model == h_rho_c .or. this%q_model == hd_rho_c
    end function

    subroutine FluidReadParams(this, Ini)
    use IniObjects
    class(TIDEQ) :: this
    class(TIniFile), intent(in) :: Ini
    character(:), allocatable :: law
    integer :: i

    this%w_lam = Ini%Read_Double('w', -0.9_dl)
    this%wa = Ini%Read_Double('wa', 0._dl)
    this%cs2_lam = Ini%Read_Double('cs2_lam', 1._dl)
    this%xi = Ini%Read_Double('xi', 0._dl)
    this%use_tabulated_w = Ini%Read_Logical('use_tabulated_w', .false.)
    law = Ini%Read_String_Default('ide_q_model', 'hd_rho_de')
    do i = 1, size(q_model_names)
        if (law == q_model_names(i)) exit
    end do
    this%q_model = i
    if (i > size(q_model_names)) then
        call GlobalError('IDEQ: unknown ide_q_model', error_darkenergy)
    end if
    select case (Ini%Read_String_Default('ide_perturbations', 'ppf'))
    case ('ppf')
        this%perturbations = ppf_perturbations
    case ('fluid')
        this%perturbations = fluid_perturbations
    case default
        call GlobalError('IDEQ: ide_perturbations must be ppf or fluid', error_darkenergy)
    end select
    end subroutine

    subroutine FluidInit(this, State)
    class(TIDEQ), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State
    type(RungeKuttaDP45Settings) :: settings
    real(dl) :: loga, target, y(2), work(2, 9)
    integer :: i, ind

    if (allocated(this%history)) deallocate(this%history, this%slopes)
    if (allocated(this%nu_grho)) deallocate(this%nu_grho, this%nu_mass)
    this%crossing_a = 0._dl
    if (.not. all(ieee_is_finite([this%w_lam, this%wa, this%xi])) .or. &
        this%q_model < 1 .or. this%q_model > size(q_model_names) .or. &
        this%use_tabulated_w .or. this%no_perturbations .or. this%w_lam + this%wa > 0._dl) then
        call GlobalError('IDEQ requires finite CPL inputs, w0+wa <= 0, and a supported ide_q_model', error_darkenergy)
        return
    end if
    if (this%xi /= 0._dl .and. this%w_lam == -1._dl .and. this%wa == 0._dl) then
        call GlobalError('IDEQ requires evolving or non-vacuum dark energy when xi is nonzero', error_darkenergy)
        return
    end if
    select case (this%perturbations)
    case (ppf_perturbations)
        call this%TDarkEnergyPPF%Init(State)
        if (global_error_flag /= 0 .or. this%xi == 0._dl) return
        this%is_cosmological_constant = .false.
        this%num_perturb_equations = 1
    case (fluid_perturbations)
        if (.not. ieee_is_finite(this%cs2_lam) .or. this%cs2_lam < 0._dl .or. this%cs2_lam > 1._dl) then
            call GlobalError('IDEQ fluid requires a finite rest-frame cs2 in [0,1]', error_darkenergy)
            return
        end if
        this%is_cosmological_constant = this%w_lam == -1._dl .and. this%wa == 0._dl
        if (this%is_cosmological_constant) then
            this%num_perturb_equations = 0
            return
        end if
        if (min(this%w_lam, this%w_lam + this%wa) <= -1._dl .and. &
            max(this%w_lam, this%w_lam + this%wa) >= -1._dl) then
            call GlobalError('IDEQ fluid requires w to stay strictly on one side of -1; use ide_perturbations = ppf', &
                error_darkenergy)
            return
        end if
        this%num_perturb_equations = 2
        if (this%xi == 0._dl) then
            call this%TDarkEnergyPPF%TDarkEnergyEqnOfState%Init(State)
            if (this%is_cosmological_constant) this%num_perturb_equations = 0
            this%uncoupled_fluid%w_lam = this%w_lam
            this%uncoupled_fluid%wa = this%wa
            this%uncoupled_fluid%cs2_lam = this%cs2_lam
            return
        end if
    case default
        call GlobalError('IDEQ: unknown perturbation closure', error_darkenergy)
        return
    end select
    select type (State)
    class is(CAMBdata)
        this%grhoc0 = State%grhoc
        this%grhode0 = State%grhov
        this%grhok0 = State%grhok
        this%grhor0 = State%grhog + State%grhornomass
        this%grhob0 = State%grhob
        this%nu_grho = State%grhormass
        this%nu_mass = State%nu_masses
    class default
        call GlobalError('IDEQ requires CAMBdata', error_darkenergy)
        return
    end select
    if (min(this%grhoc0, this%grhode0) <= 0._dl) then
        call GlobalError('IDEQ requires positive present-day CDM and DE densities', error_darkenergy)
        return
    end if

    ! Evolve backward from present densities. DE-weighted laws preserve the sign of DE, so store its
    ! logarithm there. A CDM-weighted coupling can drive DE through zero and requires a signed a^3*rho_de.
    allocate(this%history(2, n_history), this%slopes(2, n_history))
    loga = 0._dl
    y = 0._dl
    if (HasCDMDensityWeight(this)) y(2) = 1._dl
    ind = 1
    settings%reuse_first_derivative = .true.
    do i = n_history, 1, -1
        this%history(:, i) = y
        call FluidEvolution(this, 2, loga, y, this%slopes(:, i))
        if (global_error_flag /= 0) return
        if (i == 1) exit
        target = (i - 1 - n_history)*dlog_a
        call RungeKuttaDP45(this, 2, FluidEvolution, loga, y, target, 1.e-10_dl, ind, settings, 2, work)
        if (ind < 0 .or. global_error_flag /= 0) then
            if (global_error_flag == 0) call GlobalError('IDEQ background integration failed', error_darkenergy)
            return
        end if
    end do
    if (HasCDMDensityWeight(this)) call FindDECrossing(this)
    end subroutine

    subroutine ExpansionTerms(this, a, non_dark4, non_dark_enthalpy4)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: non_dark4, non_dark_enthalpy4
    real(dl) :: rhonu, pnu
    integer :: i

    non_dark4 = this%grhor0 + a*this%grhob0 + a*a*this%grhok0
    non_dark_enthalpy4 = 4._dl/3*this%grhor0 + a*this%grhob0 + 2._dl/3*a*a*this%grhok0
    do i = 1, size(this%nu_mass)
        if (this%nu_grho(i) == 0._dl) cycle
        call ThermalNuBackground%rho_P(a*this%nu_mass(i), rhonu, pnu)
        non_dark4 = non_dark4 + this%nu_grho(i)*rhonu
        non_dark_enthalpy4 = non_dark_enthalpy4 + this%nu_grho(i)*(rhonu + pnu)
    end do
    end subroutine

    subroutine FluidEvolution(this, num, loga, y, yprime)
    class(TIDEQ), intent(in) :: this
    integer, intent(in) :: num
    real(dl), intent(in) :: loga, y(num)
    real(dl), intent(out) :: yprime(num)
    real(dl) :: a, c3, de3, other4, enthalpy4, dark4, frequency, transfer, w

    yprime = 0._dl
    if (global_error_flag /= 0) return
    a = exp(loga)
    c3 = this%grhoc0*exp(y(1))
    if (HasCDMDensityWeight(this)) then
        de3 = this%grhode0*y(2)
    else
        de3 = this%grhode0*exp(y(2))
    end if
    dark4 = a*(de3 + c3)
    call ExpansionTerms(this, a, other4, enthalpy4)
    if (.not. all(ieee_is_finite([c3, de3, dark4 + other4])) .or. min(c3, dark4 + other4) <= 0._dl) then
        call GlobalError('IDEQ requires finite densities, positive CDM and positive total Friedmann density', &
            error_darkenergy)
        return
    end if
    if ((this%q_model == hd_rho_de .or. this%q_model == hd_rho_c) .and. dark4 <= 0._dl) then
        call GlobalError('IDEQ: H_d requires positive rho_c + rho_de', error_darkenergy)
        return
    end if
    w = this%w_lam + (1 - a)*this%wa
    if (HasCDMDensityWeight(this)) then
        ! Work in units of H to avoid very large conformal rates below the interpolation table.
        transfer = CouplingRate(this%q_model, this%xi, 1._dl, 3*dark4/(dark4 + other4))
        yprime(1) = -transfer
        yprime(2) = -3*w*y(2) + transfer*c3/this%grhode0
    else
        if (this%q_model == hd_rho_de) then
            frequency = CouplingRate(this%q_model, this%xi, 0._dl, c3/a + de3/a)
            transfer = frequency*a/sqrt((dark4 + other4)/3)
        else
            transfer = this%xi
        end if
        yprime(1) = -transfer*de3/c3
        yprime(2) = -3*w + transfer
    end if
    if (.not. all(ieee_is_finite(yprime))) call GlobalError('IDEQ: singular transfer rate', error_darkenergy)
    end subroutine

    subroutine EvolveSignedTail(this, start, y, target)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: start, target
    real(dl), intent(inout) :: y(2)
    type(RungeKuttaDP45Settings) :: settings
    real(dl) :: x, work(2, 9)
    integer :: ind
    if (start == target) return
    x = start
    ind = 2
    settings%error_control = RK45ErrorRelativeFloor
    settings%error_floor = max(1.e-240_dl, abs(y(2))*1.e-14_dl)
    settings%max_step_size = 0.05_dl
    settings%min_step_size = 8*epsilon(x)*max(abs(start), abs(target), 1._dl)
    call RungeKuttaDP45(this, 2, FluidEvolution, x, y, target, 1.e-10_dl, ind, settings, 2, work)
    if (ind < 0 .and. global_error_flag == 0) call GlobalError('IDEQ: early signed-density evolution failed', &
        error_darkenergy)
    end subroutine

    subroutine DarkDensities(this, a, c3, de3)
    ! Return kappa*a^3*rho_i. Hermite interpolation uses the ODE derivatives in log a.
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: c3, de3
    type(RungeKuttaDP45Settings) :: settings
    integer :: i, ind
    real(dl) :: loga, t, s, y(2), start, work(2, 9)
    loga = log(max(a, tiny(a)))
    if (loga <= log_a_min) then
        if (HasCDMDensityWeight(this)) then
            ! A weak CDM-weighted interaction can have its zero below the cached history.
            y = this%history(:, 1)
            call EvolveSignedTail(this, log_a_min, y, loga)
        else
            y = this%history(:, 1) + (loga - log_a_min)*this%slopes(:, 1)
        end if
    else if (loga >= 0._dl) then
        ! Never extrapolate the present-day slope into the future. Typical
        ! integrations end at a=1; a future query only pays for its own interval.
        y = 0._dl
        if (HasCDMDensityWeight(this)) y(2) = 1._dl
        if (loga > 0._dl) then
            start = 0._dl
            ind = 1
            call RungeKuttaDP45(this, 2, FluidEvolution, start, y, loga, 1.e-10_dl, ind, settings, 2, work)
            if (ind < 0 .and. global_error_flag == 0) then
                call GlobalError('IDEQ: future background integration failed', error_darkenergy)
            end if
        end if
    else
        i = min(n_history - 1, 1 + int((loga - log_a_min)/dlog_a))
        t = (loga - (i - n_history)*dlog_a)/dlog_a
        s = 1 - t
        y = (1 + 2*t)*s**2*this%history(:, i) + (1 + 2*s)*t**2*this%history(:, i + 1) &
            + dlog_a*s*t*(s*this%slopes(:, i) - t*this%slopes(:, i + 1))
    end if
    c3 = this%grhoc0*exp(y(1))
    if (HasCDMDensityWeight(this)) then
        de3 = this%grhode0*y(2)
    else
        de3 = this%grhode0*exp(y(2))
    end if
    end subroutine

    subroutine FindDECrossing(this)
    class(TIDEQ) :: this
    real(dl) :: lo, hi, mid, c3, de3
    integer :: i, it
    ! The signed source has the sign of xi wherever its clock and CDM density are positive.
    ! Every simple zero therefore has the same orientation, so there can be at most one.
    if (this%xi <= 0._dl .or. this%history(2, 1) > 0._dl) return
    do i = 1, n_history - 1
        if (this%history(2, i + 1) >= 0._dl) exit
    end do
    lo = (i - n_history)*dlog_a
    hi = lo + dlog_a
    do it = 1, 48
        mid = (lo + hi)/2
        call DarkDensities(this, exp(mid), c3, de3)
        if (de3 < 0) then
            lo = mid
        else
            hi = mid
        end if
    end do
    this%crossing_a = exp((lo + hi)/2)
    end subroutine

    real(dl) function DECrossingFrom(this, a_start) result(crossing)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a_start
    real(dl) :: lo, hi, mid, upper_state(2), trial(2)
    integer :: it
    crossing = this%crossing_a
    if (crossing > 0._dl .or. .not. HasCDMDensityWeight(this) .or. this%xi <= 0._dl) return
    if (a_start >= exp(log_a_min) .or. a_start <= 0._dl) return
    ! Only search below the cached history when a requested trajectory actually starts there.
    hi = log_a_min
    lo = log(a_start)
    upper_state = this%history(:, 1)
    trial = upper_state
    call EvolveSignedTail(this, hi, trial, lo)
    if (global_error_flag /= 0 .or. trial(2) > 0._dl) return
    do it = 1, 48
        mid = (lo + hi)/2
        trial = upper_state
        call EvolveSignedTail(this, hi, trial, mid)
        if (global_error_flag /= 0) return
        if (trial(2) < 0._dl) then
            lo = mid
        else
            hi = mid
            upper_state = trial
        end if
    end do
    crossing = exp((lo + hi)/2)
    end function

    pure real(dl) function CouplingRate(q_model, xi, adotoa, dark_density) result(rate)
    integer, intent(in) :: q_model
    real(dl), intent(in) :: xi, adotoa, dark_density
    if (q_model == hd_rho_de .or. q_model == hd_rho_c) then
        rate = xi*sqrt(dark_density/3)
    else
        rate = xi*adotoa
    end if
    end function

    real(dl) function FluidCDMGrhoa4(this, a, grhoc0)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a, grhoc0
    real(dl) :: c3, de3
    if (this%xi == 0._dl .or. a <= 0._dl) then
        FluidCDMGrhoa4 = grhoc0*a
    else
        call DarkDensities(this, a, c3, de3)
        FluidCDMGrhoa4 = c3*a
    end if
    end function

    real(dl) function FluidRelativeDensity(this, a)
    class(TIDEQ) :: this
    real(dl), intent(in) :: a
    real(dl) :: c3, de3
    if (this%xi == 0._dl) then
        FluidRelativeDensity = this%TDarkEnergyPPF%grho_de(a)
    else if (a <= 0._dl) then
        FluidRelativeDensity = 0._dl
    else
        call DarkDensities(this, a, c3, de3)
        FluidRelativeDensity = de3*a/this%grhode0
    end if
    end function

    subroutine FluidBackgroundDensityAndPressure(this, grhov, a, grhov_t, w)
    class(TIDEQ), intent(inout) :: this
    real(dl), intent(in) :: grhov, a
    real(dl), intent(out) :: grhov_t
    real(dl), intent(out), optional :: w
    if (this%xi == 0._dl) then
        call this%TDarkEnergyPPF%BackgroundDensityAndPressure(grhov, a, grhov_t, w)
        return
    end if
    grhov_t = 0._dl
    if (a > 0._dl) grhov_t = grhov*this%grho_de(a)/a**2
    if (present(w)) w = this%w_lam + this%wa*(1 - a)
    end subroutine

    real(dl) function FluidExpansionLogSlope(this, a)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a
    real(dl) :: c3, de3, other4, enthalpy4, w
    call DarkDensities(this, a, c3, de3)
    call ExpansionTerms(this, a, other4, enthalpy4)
    w = this%w_lam + (1 - a)*this%wa
    FluidExpansionLogSlope = 1.5_dl*(enthalpy4 + a*(c3 + (1 + w)*de3))/(other4 + a*(c3 + de3))
    end function

    pure subroutine EvaluateTransferLaw(q_model, xi, gc, gde, frequency, power_c, power_de)
    ! Original exported hd_rho_de-only interface, which accepts no full Friedmann H.
    ! The solver uses EvaluateTransfer's absolute density derivatives for all prescriptions.
    integer, intent(in) :: q_model
    real(dl), intent(in) :: xi, gc, gde
    real(dl), intent(out) :: frequency, power_c, power_de
    select case (q_model)
    case (hd_rho_de)
        frequency = CouplingRate(q_model, xi, 0._dl, gc + gde)
        power_c = 0.5_dl*gc/(gc + gde)
        power_de = 1 + 0.5_dl*gde/(gc + gde)
    case default
        frequency = 0
        power_c = 0
        power_de = 0
    end select
    end subroutine

    pure subroutine EvaluateTransfer(q_model, xi, adotoa, gc, gde, gq, dqdc, dqde)
    ! g_i = kappa*a^2*rho_i, gq = kappa*a^3*Q; dqdi are the synchronous partials of gq in g_i.
    ! H(a) is homogeneous on CDM-comoving synchronous slices, whereas H_d depends on both local densities.
    integer, intent(in) :: q_model
    real(dl), intent(in) :: xi, adotoa, gc, gde
    real(dl), intent(out) :: gq, dqdc, dqde
    real(dl) :: rate, clock_gradient
    rate = CouplingRate(q_model, xi, adotoa, gc + gde)
    select case (q_model)
    case (hd_rho_c, h_rho_c)
        gq = gc*rate
        dqdc = rate
        dqde = 0._dl
    case (hd_rho_de, h_rho_de)
        gq = gde*rate
        dqdc = 0._dl
        dqde = rate
    case default
        gq = 0._dl
        dqdc = 0._dl
        dqde = 0._dl
    end select
    if (q_model == hd_rho_de .or. q_model == hd_rho_c) then
        clock_gradient = gq/(2*(gc + gde))
        dqdc = dqdc + clock_gradient
        dqde = dqde + clock_gradient
    end if
    end subroutine

    real(dl) function CDMLossRate(this, grhoc_t, grhov_t, adotoa)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: grhoc_t, grhov_t, adotoa
    real(dl) :: gq, dqdc, dqde
    call EvaluateTransfer(this%q_model, this%xi, adotoa, grhoc_t, grhov_t, gq, dqdc, dqde)
    CDMLossRate = gq/grhoc_t
    end function

    pure subroutine LinearTransfer(gq, gc, dqde, cdm_coefficient, delta_c, de_perturbation, delta_gq, cdm_source)
    real(dl), intent(in) :: gq, gc, dqde, cdm_coefficient, delta_c, de_perturbation
    real(dl), intent(out) :: delta_gq, cdm_source
    delta_gq = dqde*de_perturbation + cdm_coefficient*delta_c
    ! Subtract the coefficients first so h_rho_c cancels exactly, including with fused multiply-add.
    cdm_source = ((gq - cdm_coefficient)*delta_c - dqde*de_perturbation)/gc
    end subroutine

    subroutine UncoupledStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TIDEQ), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix
    if (this%UsesFluidPerturbations()) then
        call this%uncoupled_fluid%PerturbedStressEnergy(dgrhoe, dgqe, a, dgq, dgrho, grho, grhov_t, w, &
            gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    else
        call this%TDarkEnergyPPF%PerturbedStressEnergy(dgrhoe, dgqe, a, dgq, dgrho, grho, grhov_t, w, &
            gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    end if
    end subroutine

    subroutine UncoupledEvolve(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: w, a, adotoa, k, z, y(:)
    integer, intent(in) :: w_ix
    if (this%xi == 0._dl .and. this%UsesFluidPerturbations()) then
        call this%uncoupled_fluid%PerturbationEvolve(ayprime, w, w_ix, a, adotoa, k, z, y)
    end if
    end subroutine

    function IDEQDiffRhopi(this, dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, &
        Kf1, k, grhov_t, z, k2, yprime, y, w_ix) result(ppiedot)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, Kf1, k, grhov_t, z, k2, yprime(:), y(:)
    integer, intent(in) :: w_ix
    real(dl) :: ppiedot
    if (this%UsesFluidPerturbations()) then
        ppiedot = 0._dl
    else
        ppiedot = this%TDarkEnergyPPF%diff_rhopi_Add_Term(dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, &
            Kf1, k, grhov_t, z, k2, yprime, y, w_ix)
    end if
    end function

    subroutine CheckPerturbationRange(this, State, a_start, taustart, tauend)
    class(TIDEQ), intent(in) :: this
    type(CAMBdata), intent(inout) :: State
    real(dl), intent(in) :: a_start, taustart
    real(dl), intent(in), optional :: tauend
    real(dl) :: crossing_a, crossing_tau
    character(len=160) :: message
    if (this%cs2_lam == 0._dl) return
    crossing_a = this%DECrossingFrom(a_start)
    if (crossing_a <= 0._dl) return
    crossing_tau = State%DeltaTime(0._dl, crossing_a, 1.e-10_dl)
    if (crossing_tau < taustart) return
    if (present(tauend)) then
        if (tauend < crossing_tau) return
    end if
    write(message, '(3a,ES12.5,a)') 'IDEQ ', trim(q_model_names(this%q_model)), &
        ': the cs2 > 0 fluid encounters rho_DE = 0 at a = ', crossing_a, '; use ide_perturbations = ppf'
    !$OMP CRITICAL(IDEQCrossingError)
    if (global_error_flag == 0) call GlobalError(trim(message), error_darkenergy)
    !$OMP END CRITICAL(IDEQCrossingError)
    end subroutine

    ! For a pressureless-rest-frame fluid, adiabatic CDM-aligned transfer preserves v_DE=0.
    ! For CDM-weighted Q evolve delta rho_DE / rho_c, which can cross rho_DE=0 smoothly.
    pure logical function UsesAbsoluteDensity(this)
    class(TIDEQ), intent(in) :: this
    UsesAbsoluteDensity = this%cs2_lam == 0._dl .and. (this%q_model == h_rho_c .or. this%q_model == hd_rho_c)
    end function

    subroutine FluidInitial(this, y, a, tau, k, clxc)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(out) :: y(2)
    real(dl), intent(in) :: a, tau, k, clxc
    real(dl) :: w_early, normalization, gc, ge, c3, de3, other4, enthalpy4, hubble, gq, dq_c, dq_e
    real(dl) :: rate, cdm_forcing, rho_slope, m11, m12, m21, m22, rhs, determinant
    w_early = this%w_lam + this%wa
    if (this%q_model == hd_rho_de) then
        ! H_d/H -> 0 for the original DE-weighted law.
        normalization = 2*clxc*(1 + w_early)/(8 + 6*this%cs2_lam - 12*w_early)
        y(1) = normalization*(4 - 3*this%cs2_lam)
        y(2) = normalization*this%cs2_lam*k*tau
        return
    end if
    call DarkDensities(this, a, c3, de3)
    call ExpansionTerms(this, a, other4, enthalpy4)
    gc = c3/a
    ge = de3/a
    hubble = sqrt((other4 + a*(c3 + de3))/3)/a
    call EvaluateTransfer(this%q_model, this%xi, hubble, gc, ge, gq, dq_c, dq_e)
    if (UsesAbsoluteDensity(this)) then
        ! In radiation domination the metric forces delta_c proportional to tau^2.
        ! Split the solution for delta rho_DE/rho_c into a term proportional to
        ! rho_DE/rho_c and a term forced by Q. This avoids division by rho_DE.
        normalization = 2*(1 + w_early)/(2 - 3*w_early)
        if (this%q_model == h_rho_c) then
            if (this%xi == 2._dl .and. normalization /= 1._dl) then
                call GlobalError('IDEQ fluid: resonant cold-fluid radiation-era growing mode', error_darkenergy)
                return
            end if
            cdm_forcing = 0._dl
            if (normalization /= 1._dl) cdm_forcing = (1 - normalization)*this%xi/(2 - this%xi)
        else
            ! aQ/(H_conformal rho_c) scales as a^(1/2) and delta Q/Q -> 3 delta_c/2.
            cdm_forcing = (1.5_dl - normalization)*gq/(2.5_dl*gc*hubble)
        end if
        y(1) = clxc*(normalization*ge/gc + cdm_forcing)
        y(2) = 0._dl
        return
    end if
    ! Match the radiation-era continuity and Euler equations to the forced growing
    ! mode delta_DE=D delta_c, v_DE=V k tau delta_c, retaining the early transfer.
    if (this%q_model == h_rho_de) then
        rate = this%xi
        rhs = 2*(1 + w_early)
    else
        rate = gq/(hubble*ge)
        rhs = 2*(1 + w_early) + dq_c*gc/(hubble*ge)
    end if
    rho_slope = -3*(1 + w_early) + rate
    m11 = 2 + 3*(this%cs2_lam - w_early) + rate - dq_e/hubble
    m12 = 3*(w_early - this%cs2_lam)*rho_slope
    m21 = -this%cs2_lam/(1 + w_early)
    m22 = 4 - 3*this%cs2_lam + (1 + this%cs2_lam)*rate/(1 + w_early)
    if (this%cs2_lam == 0._dl) then
        y(1) = clxc*rhs/m11
        y(2) = 0._dl
        return
    end if
    determinant = m11*m22 - m12*m21
    if (abs(determinant) <= 64*epsilon(1._dl)*max(1._dl, abs(m11*m22), abs(m12*m21))) then
        call GlobalError('IDEQ fluid: resonant radiation-era growing mode; use ide_perturbations = ppf', &
            error_darkenergy)
        return
    end if
    y(1) = clxc*rhs*m22/determinant
    y(2) = -clxc*rhs*m21*(1 + w_early)*k*tau/determinant
    end subroutine

    pure subroutine FluidStressEnergy(this, y, grhoc_t, grhov_t, dgrhoe, dgqe)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: y(2), grhoc_t, grhov_t
    real(dl), intent(out) :: dgrhoe, dgqe
    if (UsesAbsoluteDensity(this)) then
        dgrhoe = grhoc_t*y(1)
        dgqe = 0._dl
    else
        dgrhoe = grhov_t*y(1)
        dgqe = grhov_t*y(2)
    end if
    end subroutine

    subroutine FluidDerivatives(this, a, adotoa, k, z, w, grhoc_t, grhov_t, clxc, y, yprime, cdm_source)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a, adotoa, k, z, w, grhoc_t, grhov_t, clxc, y(2)
    real(dl), intent(out) :: yprime(2), cdm_source
    real(dl) :: frequency, gq, delta_gq, rho_prime_over_rho, wprime, pressure_over_rho
    real(dl) :: dq_c, dq_e, dgrhoe, dgqe

    call EvaluateTransfer(this%q_model, this%xi, adotoa, grhoc_t, grhov_t, gq, dq_c, dq_e)
    call this%FluidStressEnergy(y, grhoc_t, grhov_t, dgrhoe, dgqe)
    call LinearTransfer(gq, grhoc_t, dq_e, dq_c*grhoc_t, clxc, dgrhoe, delta_gq, cdm_source)
    if (UsesAbsoluteDensity(this)) then
        ! y(1) = delta rho_DE/rho_c, delta p_DE = J_DE = 0 on the regular cs2 = 0 mode.
        yprime(1) = -k*z*(1 + w)*grhov_t/grhoc_t + (delta_gq + gq*y(1))/grhoc_t
        yprime(2) = 0._dl
        return
    end if
    if (this%q_model == h_rho_de) then
        frequency = this%xi*adotoa
    else
        frequency = gq/grhov_t
    end if

    ! Transform delta p_rest = cs^2 delta rho_rest into synchronous gauge.
    ! p' - cs^2 rho' stays well defined even when the background rho' vanishes.
    rho_prime_over_rho = -3*adotoa*(1 + w) + frequency
    wprime = -a*adotoa*this%wa
    pressure_over_rho = this%cs2_lam*y(1) + (wprime + (w - this%cs2_lam)*rho_prime_over_rho)*y(2)/((1 + w)*k)
    ! Energy transfer enters the continuity equation with the opposite sign to CDM's.
    ! The spatial transfer is zero in the CDM frame, so (rho_e*u_e)' + 4 H rho_e*u_e = k*delta p_e.
    yprime(1) = -k*(y(2) + (1 + w)*z) - 3*adotoa*(pressure_over_rho - w*y(1))
    ! Q proportional to H(a)*rho_DE gives delta_gq = gq*delta_DE in this gauge.
    if (this%q_model /= h_rho_de) yprime(1) = yprime(1) + delta_gq/grhov_t - frequency*y(1)
    yprime(2) = -(4*adotoa + rho_prime_over_rho)*y(2) + k*pressure_over_rho
    end subroutine

    subroutine CoupledStressEnergy(this, dgrhoe, dgqe, dgrho_de_cdm_source, weyl_correction, &
        a, dgq, dgrho, grho, grhov_t, grhoc_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix, &
        clxc, delta_pT, pTprime, dgpi, tight_pi_coeff, vb)
    ! Li & Zhang (2023), eqs. (4.14),(4.17),(5.17)-(5.21) in CAMB units:
    ! density/pressure/momentum/stress are scaled by kappa*a^2; gQ = kappa*a^3 Q_de.
    ! pTprime is kappa*a^2 times the physical non-DE pressure's conformal-time derivative.
    class(TIDEQ), intent(in) :: this
    integer, intent(in) :: w_ix
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, grhoc_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*), clxc, delta_pT, pTprime, dgpi, tight_pi_coeff, vb
    real(dl), intent(inout) :: ayprime(*)
    real(dl), intent(out) :: dgrhoe, dgqe, dgrho_de_cdm_source, weyl_correction
    real(dl) :: enthalpy, vt, vtprime, gamma, gamma_dot, gq, delta_gq, c2, sigma, lapse
    real(dl) :: dq_c, dq_e, clock_slope, gqprime
    real(dl) :: source, fa, x, k2, xscale, quasi_static_gamma
    real(dl), parameter :: quasi_static_ckh2 = 30._dl

    k2 = k*k
    enthalpy = grho - grhov_t + gpres_noDE
    vt = dgq/enthalpy
    gamma = ay(w_ix)
    call EvaluateTransfer(this%q_model, this%xi, adotoa, grhoc_t, grhov_t, gq, dq_c, dq_e)
    c2 = dq_c*grhoc_t
    clock_slope = 0._dl
    if (this%q_model == h_rho_de .or. this%q_model == h_rho_c) then
        ! The prescribed physical H has delta H_sync=0. In the non-DE-comoving
        ! frame delta H_T/H=-(H'/H) v_T/k, where the background is flat at finite xi.
        clock_slope = -(grho + gpres_noDE + w*grhov_t)/(2*adotoa)
    end if

    ! X is the transfer correction to the synchronous/comoving density transformation.
    x = gq*vt/k
    sigma = ((etak + (dgrho + 3*adotoa*dgq/k + x)/(2*k))/kf1 - k*gamma)/adotoa
    lapse = -(delta_pT - pTprime*vt/k - 2*kf1*(dgpi + tight_pi_coeff*(sigma + vb))/3 + x)/enthalpy
    source = (grhov_t*(1 + w)*k*(vt + sigma) + (3*adotoa*x - gq*lapse &
        - c2*(clxc + (3*adotoa + gq/grhoc_t)*vt/k))/kf1)/(2*k2)
    ! Our source has conformal-time units; native CAMB's S_Gamma divides this by H_conformal.
    source = source + dq_e*gamma + clock_slope*x/(2*k2*kf1)
    xscale = (this%c_Gamma_ppf*k/adotoa)**2
    if (xscale > quasi_static_ckh2) then
        quasi_static_gamma = source/adotoa/(1 + xscale)**2
        gamma_dot = (1 + quasi_static_ckh2)*adotoa*(quasi_static_gamma - gamma)
    else
        gamma_dot = source/(1 + xscale) - (1 + xscale)*adotoa*gamma
    end if
    ayprime(w_ix) = gamma_dot
    fa = 1 + 3*enthalpy/(2*k2*kf1)
    dgqe = -2*k*(source - gamma_dot - adotoa*gamma)/fa + vt*grhov_t*(1 + w)
    dgrhoe = -2*k2*kf1*gamma - 3*adotoa*dgqe/k + x

    ! The native PPF Weyl-derivative formula differentiates -2 k^2 K_1 Gamma.
    ! Coupled comoving DE density also contains X; subtract the DE continuity
    ! source that cancels CDM's opposite source in the total density derivative.
    vtprime = -adotoa*vt - k*lapse
    ! Absolute derivatives are regular at zero DE density. G=κa³Q has both
    ! an explicit clock derivative and the dependence on the two physical densities.
    call LinearTransfer(gq, grhoc_t, dq_e, c2, clxc, dgrhoe, delta_gq, dgrho_de_cdm_source)
    gqprime = (3*adotoa + clock_slope)*gq + dq_e*(gq - 3*adotoa*(1 + w)*grhov_t) &
        - dq_c*(3*adotoa*grhoc_t + gq)
    weyl_correction = ((gqprime - 2*adotoa*gq)*vt/k + gq*vtprime/k - delta_gq)/kf1
    end subroutine

    end module DarkEnergyIDEQ
