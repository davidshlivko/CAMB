    ! Khoury, Lin & Trodden, arXiv:2607.16191, Eqs. (10), (13), (23)-(25).
    module DarkEnergyIDEQCD
    use precision
    use classes, only: TPythonInterfacedClass
    use DarkEnergyIDEExponential, only: TIDEExponential
    use config, only: GlobalError, error_darkenergy
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public TIDEQCD, GetInputs, SetInputs

    type, extends(TIDEExponential) :: TIDEQCD
        real(dl) :: f_over_mpl = 0.22_dl, theta_i = 1.91_dl, sigma_over_m = 0.032_dl, quark_mass_ratio = 0.8_dl
    contains
    procedure :: MassAndPotential => QCDMassAndPotential
    procedure :: InitialField => QCDInitialField
    procedure :: ReadParams => QCDReadParams
    procedure, nopass :: PythonClass => QCDPythonClass
    procedure, nopass :: SelfPointer => TIDEQCD_SelfPointer
    end type

    contains

    subroutine QCDMassAndPotential(this, phi, mass, alpha, dalpha, v, vp, vpp)
    class(TIDEQCD), intent(in) :: this
    real(dl), intent(in) :: phi
    real(dl), intent(out) :: mass, alpha, dalpha, v, vp, vpp
    real(dl) :: theta, asymmetry, xi, b, bi, bp, bpp, aphi

    theta = phi/this%f_over_mpl
    asymmetry = (1 - this%quark_mass_ratio)/(1 + this%quark_mass_ratio)
    xi = 4*this%quark_mass_ratio/(1 + this%quark_mass_ratio)**2
    b = hypot(cos(theta/2), asymmetry*sin(theta/2))
    bi = hypot(cos(this%theta_i/2), asymmetry*sin(this%theta_i/2))
    bp = -xi*sin(theta)/(4*b*this%f_over_mpl)
    bpp = -xi*cos(theta)/(4*b*this%f_over_mpl**2) - bp**2/b
    aphi = 1 + 2*this%sigma_over_m*b
    mass = aphi/(1 + 2*this%sigma_over_m*bi)
    alpha = 2*this%sigma_over_m*bp/aphi
    dalpha = 2*this%sigma_over_m*bpp/aphi - alpha**2
    ! Algebraically 1-B, including the zero at the vacuum minimum.
    v = xi*sin(theta/2)**2/(1 + b)
    vp = -bp
    vpp = -bpp
    end subroutine

    real(dl) function QCDInitialField(this)
    class(TIDEQCD), intent(in) :: this
    QCDInitialField = this%theta_i*this%f_over_mpl
    end function

    ! The inherited spline arrays have a compiler-dependent native layout.
    subroutine GetInputs(this, values)
    type(TIDEQCD), intent(in) :: this
    real(dl), intent(out) :: values(4)
    values = [this%f_over_mpl, this%theta_i, this%sigma_over_m, this%quark_mass_ratio]
    end subroutine

    subroutine SetInputs(this, values)
    type(TIDEQCD), intent(inout) :: this
    real(dl), intent(in) :: values(4)
    if (.not. all(ieee_is_finite(values)) .or. values(1) <= 0 .or. values(3) < 0 .or. &
        values(4) <= 0 .or. values(4) == 1) then
        call GlobalError('IDEQCD requires finite inputs, f_over_mpl > 0, sigma_over_m >= 0 and unequal positive ' // &
            'quark masses', error_darkenergy)
        return
    end if
    this%f_over_mpl = values(1)
    this%theta_i = values(2)
    this%sigma_over_m = values(3)
    this%quark_mass_ratio = values(4)
    end subroutine

    subroutine QCDReadParams(this, Ini)
    use IniObjects
    class(TIDEQCD) :: this
    class(TIniFile), intent(in) :: Ini
    real(dl) :: inputs(4)
    this%omc_early = Ini%Read_Double('omc_early')
    this%V0_over_rho100 = Ini%Read_Double('V0_over_rho100')
    this%a_init = Ini%Read_Double('a_init', this%a_init)
    this%integrate_tol = Ini%Read_Double('integrate_tol', this%integrate_tol)
    this%history_points = Ini%Read_Int('history_points', this%history_points)
    inputs = [Ini%Read_Double('f_over_mpl'), Ini%Read_Double('theta_i'), Ini%Read_Double('sigma_over_m'), &
        Ini%Read_Double('quark_mass_ratio', 0.8_dl)]
    call SetInputs(this, inputs)
    end subroutine

    function QCDPythonClass()
    character(len=:), allocatable :: QCDPythonClass
    QCDPythonClass = 'IDEQCD'
    end function

    subroutine TIDEQCD_SelfPointer(cptr, P)
    use iso_c_binding, only: c_ptr, c_f_pointer
    type(c_ptr) :: cptr
    type(TIDEQCD), pointer :: instance
    class(TPythonInterfacedClass), pointer :: P
    call c_f_pointer(cptr, instance)
    P => instance
    end subroutine

    end module DarkEnergyIDEQCD
