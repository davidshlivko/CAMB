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
    use RungeKuttaDP45Module, only: RungeKuttaDP45Settings, TClassRungeKuttaDP45
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private

    integer, parameter :: hd_rho_de = 1, ppf_perturbations = 1, fluid_perturbations = 2, n_history = 2049
    real(dl), parameter :: log_a_min = log(1.e-12_dl), dlog_a = -log_a_min/(n_history - 1)

    type, extends(TDarkEnergyPPF) :: TIDEQ
        real(dl) :: xi = 0._dl
        integer :: q_model = hd_rho_de
        integer :: perturbations = ppf_perturbations
        type(TDarkEnergyFluid), private :: uncoupled_fluid
        real(dl), private :: grhoc0, grhode0, grhor0, grhob0, grhok0
        real(dl), allocatable, private :: nu_grho(:), nu_mass(:), history(:, :), slopes(:, :)
    contains
    procedure :: ReadParams => FluidReadParams
    procedure :: Init => FluidInit
    procedure :: HasCoupledCDM => FluidHasCoupledCDM
    procedure :: CDMGrhoa4 => FluidCDMGrhoa4
    procedure :: ExpansionLogSlope => FluidExpansionLogSlope
    procedure :: BackgroundDensityAndPressure => FluidBackgroundDensityAndPressure
    procedure :: grho_de => FluidRelativeDensity
    procedure :: UsesFluidPerturbations
    procedure :: PerturbedStressEnergy => UncoupledStressEnergy
    procedure :: PerturbationEvolve => UncoupledEvolve
    procedure :: diff_rhopi_Add_Term => IDEQDiffRhopi
    procedure :: FluidInitial
    procedure, nopass :: FluidStressEnergy
    procedure :: FluidDerivatives
    procedure :: CoupledStressEnergy
    procedure :: CDMLossRate
    procedure, nopass :: PythonClass => FluidPythonClass
    procedure, nopass :: SelfPointer => TIDEQ_SelfPointer
    end type

    public :: TIDEQ, SetXi, GetXi, SetQModel, GetQModel, EvaluateTransferLaw, LinearTransfer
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

    subroutine FluidReadParams(this, Ini)
    use IniObjects
    class(TIDEQ) :: this
    class(TIniFile), intent(in) :: Ini

    this%w_lam = Ini%Read_Double('w', -0.9_dl)
    this%wa = Ini%Read_Double('wa', 0._dl)
    this%cs2_lam = Ini%Read_Double('cs2_lam', 1._dl)
    this%xi = Ini%Read_Double('xi', 0._dl)
    this%use_tabulated_w = Ini%Read_Logical('use_tabulated_w', .false.)
    if (Ini%Read_String_Default('ide_q_model', 'hd_rho_de') /= 'hd_rho_de') then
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
    if (.not. all(ieee_is_finite([this%w_lam, this%wa, this%xi])) .or. this%q_model /= hd_rho_de .or. &
        this%use_tabulated_w .or. this%no_perturbations .or. this%w_lam + this%wa > 0._dl) then
        call GlobalError('IDEQ requires finite CPL inputs, w0+wa <= 0, and hd_rho_de', error_darkenergy)
        return
    end if
    if (this%xi /= 0._dl .and. this%w_lam == -1._dl .and. this%wa == 0._dl) then
        call GlobalError('IDEQ: a geodesic interacting vacuum is incompatible with this local Q', &
            error_darkenergy)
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

    ! y = log(a^3 rho_i/rho_i0), with i = CDM,DE. Evolve backward from the measured present densities.
    allocate(this%history(2, n_history), this%slopes(2, n_history))
    loga = 0._dl
    y = 0._dl
    ind = 1
    settings%reuse_first_derivative = .true.
    do i = n_history, 1, -1
        this%history(:, i) = y
        call FluidEvolution(this, 2, loga, y, this%slopes(:, i))
        if (global_error_flag /= 0 .or. i == 1) return
        target = (i - 1 - n_history)*dlog_a
        call RungeKuttaDP45(this, 2, FluidEvolution, loga, y, target, 1.e-10_dl, ind, settings, 2, work)
        if (ind < 0 .or. global_error_flag /= 0) then
            if (global_error_flag == 0) call GlobalError('IDEQ background integration failed', error_darkenergy)
            return
        end if
    end do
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
    real(dl) :: a, c3, de3, other4, enthalpy4, dark4, frequency, power_c, power_de, transfer

    yprime = 0._dl
    if (global_error_flag /= 0) return
    a = exp(loga)
    c3 = this%grhoc0*exp(y(1))
    de3 = this%grhode0*exp(y(2))
    dark4 = a*(de3 + c3)
    call ExpansionTerms(this, a, other4, enthalpy4)
    if (.not. all(ieee_is_finite([c3, de3, dark4 + other4])) .or. min(c3, de3, dark4 + other4) <= 0._dl) then
        call GlobalError('IDEQ: dark densities or Friedmann density left the positive domain', error_darkenergy)
        return
    end if
    call EvaluateTransferLaw(this%q_model, this%xi, c3/a, de3/a, frequency, power_c, power_de)
    transfer = frequency*a/sqrt((dark4 + other4)/3)
    yprime(1) = -transfer*de3/c3
    yprime(2) = -3*(this%w_lam + (1 - a)*this%wa) + transfer
    if (.not. all(ieee_is_finite(yprime))) call GlobalError('IDEQ: singular transfer rate', error_darkenergy)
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
        y = this%history(:, 1) + (loga - log_a_min)*this%slopes(:, 1)
    else if (loga >= 0._dl) then
        ! Never extrapolate the present-day slope into the future. Typical
        ! integrations end at a=1; a future query only pays for its own interval.
        y = 0._dl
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
    de3 = this%grhode0*exp(y(2))
    end subroutine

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
    ! Each local prescription supplies a Q/rho_de times the scale factor and
    ! the logarithmic derivatives of Q with respect to each physical density.
    integer, intent(in) :: q_model
    real(dl), intent(in) :: xi, gc, gde
    real(dl), intent(out) :: frequency, power_c, power_de
    select case (q_model)
    case (hd_rho_de)
        frequency = xi*sqrt((gc + gde)/3)
        power_c = 0.5_dl*gc/(gc + gde)
        power_de = 1 + 0.5_dl*gde/(gc + gde)
    case default
        ! Invalid selectors are rejected by FluidInit before integration.
        frequency = 0
        power_c = 0
        power_de = 0
    end select
    end subroutine

    real(dl) function CDMLossRate(this, grhoc_t, grhov_t)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: grhoc_t, grhov_t
    real(dl) :: frequency, power_c, power_de
    call EvaluateTransferLaw(this%q_model, this%xi, grhoc_t, grhov_t, frequency, power_c, power_de)
    CDMLossRate = frequency*grhov_t/grhoc_t
    end function

    pure subroutine LinearTransfer(gq, gc, c1, c2, delta_c, delta_de, delta_gq, cdm_source)
    real(dl), intent(in) :: gq, gc, c1, c2, delta_c, delta_de
    real(dl), intent(out) :: delta_gq, cdm_source
    delta_gq = c1*delta_de + c2*delta_c
    cdm_source = (gq*delta_c - delta_gq)/gc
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

    subroutine FluidInitial(this, y, tau, k, clxc)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(out) :: y(2)
    real(dl), intent(in) :: tau, k, clxc
    real(dl) :: w_early, normalization
    ! Regular adiabatic radiation-era mode: h = -2*delta_c at leading order,
    ! h proportional to tau^2, H_d/H -> 0. The evolved variables are delta_e and (1+w)*v_e.
    w_early = this%w_lam + this%wa
    normalization = 2*clxc*(1 + w_early)/(8 + 6*this%cs2_lam - 12*w_early)
    y(1) = normalization*(4 - 3*this%cs2_lam)
    y(2) = normalization*this%cs2_lam*k*tau
    end subroutine

    pure subroutine FluidStressEnergy(y, grhov_t, dgrhoe, dgqe)
    real(dl), intent(in) :: y(2), grhov_t
    real(dl), intent(out) :: dgrhoe, dgqe
    dgrhoe = grhov_t*y(1)
    dgqe = grhov_t*y(2)
    end subroutine

    subroutine FluidDerivatives(this, a, adotoa, k, z, w, grhoc_t, grhov_t, clxc, y, yprime, cdm_source)
    class(TIDEQ), intent(in) :: this
    real(dl), intent(in) :: a, adotoa, k, z, w, grhoc_t, grhov_t, clxc, y(2)
    real(dl), intent(out) :: yprime(2), cdm_source
    real(dl) :: frequency, power_c, power_de, gq, delta_gq, rho_prime_over_rho, wprime, pressure_over_rho

    call EvaluateTransferLaw(this%q_model, this%xi, grhoc_t, grhov_t, frequency, power_c, power_de)
    gq = grhov_t*frequency
    call LinearTransfer(gq, grhoc_t, gq*power_de, gq*power_c, clxc, y(1), delta_gq, cdm_source)

    ! Transform delta p_rest = cs^2 delta rho_rest into synchronous gauge.
    ! p' - cs^2 rho' stays well defined even when the background rho' vanishes.
    rho_prime_over_rho = -3*adotoa*(1 + w) + frequency
    wprime = -a*adotoa*this%wa
    pressure_over_rho = this%cs2_lam*y(1) + (wprime + (w - this%cs2_lam)*rho_prime_over_rho)*y(2)/((1 + w)*k)
    ! Energy transfer enters the continuity equation with the opposite sign to CDM's.
    ! The spatial transfer is zero in the CDM frame, so (rho_e*u_e)' + 4 H rho_e*u_e = k*delta p_e.
    yprime(1) = -k*(y(2) + (1 + w)*z) - 3*adotoa*(pressure_over_rho - w*y(1)) &
        + delta_gq/grhov_t - frequency*y(1)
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
    real(dl) :: enthalpy, vt, vtprime, gamma, gamma_dot, gq, delta_gq, c1, c2, sigma, lapse
    real(dl) :: source, fa, x, k2, xscale, dloggq, quasi_static_gamma, local_frequency, power_c, power_de
    real(dl), parameter :: quasi_static_ckh2 = 30._dl

    k2 = k*k
    enthalpy = grho - grhov_t + gpres_noDE
    vt = dgq/enthalpy
    gamma = ay(w_ix)
    call EvaluateTransferLaw(this%q_model, this%xi, grhoc_t, grhov_t, local_frequency, power_c, power_de)
    gq = local_frequency*grhov_t
    c1 = gq*power_de
    c2 = gq*power_c

    ! X is the transfer correction to the synchronous/comoving density transformation.
    x = gq*vt/k
    sigma = ((etak + (dgrho + 3*adotoa*dgq/k + x)/(2*k))/kf1 - k*gamma)/adotoa
    lapse = -(delta_pT - pTprime*vt/k - 2*kf1*(dgpi + tight_pi_coeff*(sigma + vb))/3 + x)/enthalpy
    source = (grhov_t*(1 + w)*k*(vt + sigma) + (3*adotoa*x - gq*lapse &
        - c2*(clxc + (3*adotoa + gq/grhoc_t)*vt/k))/kf1)/(2*k2)
    ! Our source has conformal-time units; native CAMB's S_Gamma divides this by H_conformal.
    source = source + c1/grhov_t*gamma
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
    call LinearTransfer(gq, grhoc_t, c1, c2, clxc, dgrhoe/grhov_t, delta_gq, dgrho_de_cdm_source)

    ! The native PPF Weyl-derivative formula differentiates -2 k^2 K_1 Gamma.
    ! Coupled comoving DE density also contains X; subtract the DE continuity
    ! source that cancels CDM's opposite source in the total density derivative.
    vtprime = -adotoa*vt - k*lapse
    dloggq = 3*adotoa + power_de*(-3*adotoa*(1 + w) + local_frequency) + power_c*(-3*adotoa - gq/grhoc_t)
    weyl_correction = ((dloggq - 2*adotoa)*x + gq*vtprime/k - delta_gq)/kf1
    end subroutine

    end module DarkEnergyIDEQ
