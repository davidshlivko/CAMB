from ctypes import POINTER, byref, c_bool, c_double, c_int
from typing import ClassVar

from .baseconfig import (
    AllocatableArrayDouble,
    CAMBError,
    CAMBValueError,
    F2003Class,
    f_pointer,
    fortran_class,
    lib_import,
    np,
    numpy_1d,
)


class DarkEnergyModel(F2003Class):
    """
    Abstract base class for dark energy model implementations.
    """

    _fields_ = (("__is_cosmological_constant", c_bool), ("__num_perturb_equations", c_int))

    def validate_params(self) -> None:
        pass

    def write_ini(self, state) -> None:
        raise CAMBValueError(f"write_ini does not support dark energy class {self.__class__.__name__}")


class DarkEnergyEqnOfState(DarkEnergyModel):
    """
    Abstract base class for models using w and wa parameterization with use w(a) = w + (1-a)*wa parameterization,
    or call set_w_a_table to set another tabulated w(a). If tabulated w(a) is used, w and wa are set
    to approximate values at z=0.

    """

    _fortran_class_module_ = "DarkEnergyInterface"
    _fortran_class_name_ = "TDarkEnergyEqnOfState"

    _fields_ = (
        ("w", c_double, "w(0)"),
        ("wa", c_double, "-dw/da(0)"),
        ("cs2", c_double, "fluid rest-frame sound speed squared"),
        ("use_tabulated_w", c_bool, "using an interpolated tabulated w(a) rather than w, wa above"),
        ("__no_perturbations", c_bool, "turn off perturbations (unphysical, so hidden in Python)"),
    )

    _methods_ = (("SetWTable", [numpy_1d, numpy_1d, POINTER(c_int)]),)

    def set_params(self, w=-1.0, wa=0, cs2=1.0, use_tabulated_w=False, wde_a_array=None, wde_w_array=None):
        """
         Set the parameters so that P(a)/rho(a) = w(a) = w + (1-a)*wa

        :param w: w(0)
        :param wa: -dw/da(0)
        :param cs2: fluid rest-frame sound speed squared
        :param use_tabulated_w: whether use interpolated w
        :param wde_a_array: array of scale factors
        :param wde_w_array: array of w(a)
        """
        self.use_tabulated_w = use_tabulated_w
        if self.use_tabulated_w:
            if w != -1.0 or wa != 0:
                raise ValueError("cannot use w, wa as well as use_tabulated_w")
            self.set_w_a_table(wde_a_array, wde_w_array)
        else:
            self.w = w
            self.wa = wa
        self.cs2 = cs2
        self.validate_params()

    def validate_params(self):
        if not self.use_tabulated_w and self.wa + self.w > 0:
            raise CAMBError("dark energy model has w + wa > 0, giving w>0 at high redshift")

    def set_w_a_table(self, a, w) -> "DarkEnergyEqnOfState":
        """
        Set w(a) from numerical values (used as cubic spline). Note this is quite slow.

        :param a: array of scale factors
        :param w: array of w(a)
        :return: self
        """
        a = np.ascontiguousarray(a, dtype=np.float64)
        w = np.ascontiguousarray(w, dtype=np.float64)

        if len(a) != len(w):
            raise ValueError("Dark energy w(a) table non-equal sized arrays")
        if not np.isclose(a[-1], 1):
            raise ValueError("Dark energy w(a) arrays must end at a=1")
        if np.any(a <= 0):
            raise ValueError("Dark energy w(a) table cannot be set for a<=0")

        self.f_SetWTable(a, w, byref(c_int(len(a))))
        return self

    def write_ini(self, state) -> None:
        if self.use_tabulated_w:
            raise CAMBValueError("write_ini cannot serialize tabulated dark energy")
        state.set("dark_energy_model", getattr(self, "_ini_name", self.__class__.__name__))
        state.write_fields(self, names=("w", "wa"))
        state.set("cs2_lam", self.cs2)

    def __getstate__(self):
        if self.use_tabulated_w:
            raise TypeError("Cannot save class with splines")
        return super().__getstate__()


@fortran_class
class DarkEnergyFluid(DarkEnergyEqnOfState):
    """
    Class implementing the w, wa or splined w(a) parameterization using the constant sound-speed single fluid model
    (as for single-field quintessence).

    """

    _fortran_class_module_ = "DarkEnergyFluid"
    _fortran_class_name_ = "TDarkEnergyFluid"
    _ini_name = "fluid"

    def validate_params(self) -> None:
        super().validate_params()
        if not self.use_tabulated_w and self.wa and (self.w < -1 - 1e-6 or 1 + self.w + self.wa < -1e-6):
            raise CAMBError("fluid dark energy model does not support w crossing -1")

    def set_w_a_table(self, a, w) -> "DarkEnergyEqnOfState":
        # Check that the w array does not cross -1.
        if np.sign(1 + np.max(w)) - np.sign(1 + np.min(w)) == 2:
            raise CAMBError("fluid dark energy model does not support w crossing -1")
        return super().set_w_a_table(a, w)


@fortran_class
class DarkEnergyPPF(DarkEnergyEqnOfState):
    """
    Class implementing the w, wa or splined w(a) parameterization in the PPF perturbation approximation
    (`arXiv:0808.3125 <https://arxiv.org/abs/0808.3125>`_)
    Use inherited methods to set parameters or interpolation table.

    Note PPF is not a physical model and just designed to allow crossing -1 in an ad hoc smooth way. For models
    with w>-1 but far from cosmological constant, it can give quite different answers to the fluid model with c_s^2=1.

    """

    # cannot declare c_Gamma_ppf directly here as have not defined all fields in DarkEnergyEqnOfState (TCubicSpline)
    _fortran_class_module_ = "DarkEnergyPPF"
    _fortran_class_name_ = "TDarkEnergyPPF"
    _ini_name = "ppf"


@fortran_class
class IDEQ(DarkEnergyEqnOfState):
    r"""Interacting CDM and CPL dark energy with PPF or rest-frame fluid perturbations.

    The transfer follows the CDM four-velocity, with positive Q transferring energy to DE.
    The `h_` laws use the full Hubble rate, homogeneous in CDM-comoving synchronous gauge.
    The `hd_` laws use :math:`H_d^2=8\pi G(\rho_c+\rho_{\rm de})/3` and perturb both densities.
    Use today's H0 and omch2 as cosmological inputs.
    """

    _fortran_class_module_ = "DarkEnergyIDEQ"
    _fortran_class_name_ = "TIDEQ"
    _ini_name = "IDEQ"
    _q_models: ClassVar[dict[str, int]] = {"hd_rho_de": 1, "h_rho_de": 2, "h_rho_c": 3, "hd_rho_c": 4}
    _closures: ClassVar[dict[str, int]] = {"ppf": 1, "fluid": 2}

    def __init__(self, **kwargs):
        super().__init__()
        self.w = -0.9
        self.set_params(**kwargs)

    @property
    def xi(self):
        value = c_double()
        _ideq_get_xi(byref(self), byref(value))
        return value.value

    @xi.setter
    def xi(self, value):
        _ideq_set_xi(byref(self), byref(c_double(value)))

    @staticmethod
    def _selector_index(key, name, choices):
        if name not in choices:
            raise CAMBValueError(f"Unknown {key} {name!r}. Available choices: {', '.join(choices)}")
        return c_int(choices[name])

    @property
    def ide_q_model(self):
        index = c_int()
        _ideq_get_q_model(byref(self), byref(index))
        return next(name for name, value in self._q_models.items() if value == index.value)

    @ide_q_model.setter
    def ide_q_model(self, name):
        index = self._selector_index("ide_q_model", name, self._q_models)
        _ideq_set_q_model(byref(self), byref(index))

    @property
    def ide_perturbations(self):
        index = c_int()
        _ideq_get_perturbations(byref(self), byref(index))
        return next(name for name, value in self._closures.items() if value == index.value)

    @ide_perturbations.setter
    def ide_perturbations(self, name):
        index = self._selector_index("ide_perturbations", name, self._closures)
        _ideq_set_perturbations(byref(self), byref(index))

    def set_params(self, w=None, wa=None, xi=None, ide_q_model=None, ide_perturbations=None, cs2=None):
        """Update the equation of state, interaction, and perturbation closure.

        :param ide_q_model: "hd_rho_de" (default), "h_rho_de", "h_rho_c", or "hd_rho_c"
        :param ide_perturbations: "ppf" (default) or "fluid"
        :param cs2: DE rest-frame sound speed squared for fluid perturbations (default 1)
        """
        w = self.w if w is None else w
        wa = self.wa if wa is None else wa
        xi = self.xi if xi is None else xi
        cs2 = self.cs2 if cs2 is None else cs2
        closure = self.ide_perturbations if ide_perturbations is None else ide_perturbations
        if not np.all(np.isfinite([w, wa, xi])) or w + wa > 0:
            raise CAMBValueError("IDEQ requires finite w, wa, xi and w + wa <= 0")
        vacuum = w == -1 and wa == 0
        if xi != 0 and vacuum:
            raise CAMBValueError("IDEQ requires evolving or non-vacuum DE for nonzero xi")
        if closure == "ppf" and cs2 != 1:
            raise CAMBValueError("IDEQ uses cs2=1 for the PPF transition scale")
        if closure == "fluid":
            if not np.isfinite(cs2) or not 0 <= cs2 <= 1:
                raise CAMBValueError("IDEQ fluid perturbations require 0 <= cs2 <= 1")
            if not vacuum and min(w, w + wa) <= -1 <= max(w, w + wa):
                raise CAMBValueError(
                    "IDEQ fluid perturbations require w(a) to stay on one side of -1. "
                    "Use ide_perturbations='ppf' for histories touching or crossing -1"
                )
        closure_index = self._selector_index("ide_perturbations", closure, self._closures)
        if ide_q_model is not None:
            self.ide_q_model = ide_q_model
        _ideq_set_perturbations(byref(self), byref(closure_index))
        self.w, self.wa, self.xi, self.cs2 = w, wa, xi, cs2
        return self

    def set_w_a_table(self, a, w):
        raise CAMBValueError("IDEQ uses the CPL equation of state")

    def write_ini(self, state):
        super().write_ini(state)
        state.write_fields(self, names=("xi", "ide_q_model", "ide_perturbations"))

    def __getstate__(self):
        return dict(
            super().__getstate__(), xi=self.xi, ide_q_model=self.ide_q_model, ide_perturbations=self.ide_perturbations
        )


# These fields follow Fortran spline storage omitted from the ctypes parent layout.
_ideq_get_xi = lib_import("DarkEnergyIDEQ", "", "GetXi")
_ideq_set_xi = lib_import("DarkEnergyIDEQ", "", "SetXi")
_ideq_get_q_model = lib_import("DarkEnergyIDEQ", "", "GetQModel")
_ideq_set_q_model = lib_import("DarkEnergyIDEQ", "", "SetQModel")
_ideq_get_perturbations = lib_import("DarkEnergyIDEQ", "", "GetPerturbations")
_ideq_set_perturbations = lib_import("DarkEnergyIDEQ", "", "SetPerturbations")
for _func, _arg in (
    (_ideq_get_xi, c_double),
    (_ideq_set_xi, c_double),
    (_ideq_get_q_model, c_int),
    (_ideq_set_q_model, c_int),
    (_ideq_get_perturbations, c_int),
    (_ideq_set_perturbations, c_int),
):
    _func.argtypes = [POINTER(IDEQ), POINTER(_arg)]
    _func.restype = None


@fortran_class
class AxionEffectiveFluid(DarkEnergyModel):
    """
    Example implementation of a specific (early) dark energy fluid model
    (`arXiv:1806.10608 <https://arxiv.org/abs/1806.10608>`_).
    Not well tested, but should serve to demonstrate how to make your own custom classes.
    """

    _fields_ = (
        ("w_n", c_double, "effective equation of state parameter"),
        ("fde_zc", c_double, "energy density fraction at z=zc"),
        ("zc", c_double, "decay transition redshift (not same as peak of energy density fraction)"),
        ("theta_i", c_double, "initial condition field value"),
    )

    _fortran_class_name_ = "TAxionEffectiveFluid"
    _fortran_class_module_ = "DarkEnergyFluid"

    def set_params(self, w_n, fde_zc, zc, theta_i=None):
        self.w_n = w_n
        self.fde_zc = fde_zc
        self.zc = zc
        if theta_i is not None:
            self.theta_i = theta_i

    def write_ini(self, state) -> None:
        state.set("dark_energy_model", "AxionEffectiveFluid")
        state.write_fields(
            self,
            names=("w_n", "fde_zc", "zc", "theta_i"),
            rename={
                "w_n": "AxionEffectiveFluid_w_n",
                "fde_zc": "AxionEffectiveFluid_fde_zc",
                "zc": "AxionEffectiveFluid_zc",
                "theta_i": "AxionEffectiveFluid_theta_i",
            },
        )


# base class for scalar field quintessence models
class Quintessence(DarkEnergyModel):
    r"""
    Abstract base class for single scalar field quintessence models.

    For each model the field value and derivative are stored and splined at sampled scale factor values.

    To implement a new model, need to define a new derived class in Fortran,
    defining Vofphi and setting up initial conditions and interpolation tables (see TEarlyQuintessence as example).

    """

    _fields_ = (
        ("DebugLevel", c_int),
        ("astart", c_double),
        ("integrate_tol", c_double),
        ("sampled_a", AllocatableArrayDouble),
        ("phi_a", AllocatableArrayDouble),
        ("phidot_a", AllocatableArrayDouble),
        ("__npoints_linear", c_int),
        ("__npoints_log", c_int),
        ("__dloga", c_double),
        ("__da", c_double),
        ("__log_astart", c_double),
        ("__max_a_log", c_double),
        ("__ddphi_a", AllocatableArrayDouble),
        ("__ddphidot_a", AllocatableArrayDouble),
        ("__state", f_pointer),
    )
    _fortran_class_module_ = "Quintessence"

    def write_ini(self, state) -> None:
        raise CAMBValueError(f"write_ini does not support dark energy class {self.__class__.__name__}")

    def __getstate__(self):
        raise TypeError("Cannot save class with splines")


@fortran_class
class EarlyQuintessence(Quintessence):
    r"""
    Example early quintessence (axion-like, as `arXiv:1908.06995 <https://arxiv.org/abs/1908.06995>`_) with potential

     V(\phi) = m^2f^2 (1 - cos(\phi/f))^n + \Lambda_{cosmological constant}

    """

    _fields_ = (
        ("n", c_double, "power index for potential"),
        ("f", c_double, r"f/Mpl (sqrt(8\piG)f); only used for initial search value when use_zc is True"),
        (
            "m",
            c_double,
            "mass parameter in reduced Planck mass units; only used for initial search value when use_zc is True",
        ),
        ("theta_i", c_double, "phi/f initial field value"),
        ("frac_lambda0", c_double, "fraction of dark energy in cosmological constant today (approximated as 1)"),
        ("use_zc", c_bool, "solve for f, m to get specific critical redshift zc and fde_zc"),
        ("zc", c_double, "redshift of peak fractional early dark energy density"),
        ("fde_zc", c_double, "fraction of early dark energy density to total at peak"),
        ("npoints", c_int, "number of points for background integration spacing"),
        ("min_steps_per_osc", c_int, "minimum number of steps per background oscillation scale"),
        (
            "fde",
            AllocatableArrayDouble,
            "after initialized, the calculated background early dark energy fractions at sampled_a",
        ),
        ("__ddfde", AllocatableArrayDouble),
    )
    _fortran_class_name_ = "TEarlyQuintessence"

    def set_params(self, n, f=0.05, m=5e-54, theta_i=0.0, use_zc=True, zc=None, fde_zc=None):
        self.n = n
        self.f = f
        self.m = m
        self.theta_i = theta_i
        self.use_zc = use_zc
        if use_zc:
            if zc is None or fde_zc is None:
                raise ValueError("must set zc and fde_zc if using 'use_zc'")
            self.zc = zc
            self.fde_zc = fde_zc


@fortran_class
class IDEExponential(DarkEnergyModel):
    r"""Scalar field with exponential potential and coupled CDM mass.

    The dimensionless field is :math:`\varphi=\phi/M_{\rm Pl}`,
    :math:`V=V_0 e^{-\lambda\varphi}`, and
    :math:`m_c=m_{c,\mathrm{early}}e^{-\beta\varphi}`. Baryons are uncoupled.
    Set it through :meth:`camb.model.CAMBparams.set_ide_cosmology`. Background
    and adiabatic scalar CMB calculations with RECFAST and linear lensing are
    supported, as are linear matter transfers and :math:`\sigma_8`.
    """

    _fortran_class_module_ = "DarkEnergyIDEExponential"
    _fortran_class_name_ = "TIDEExponential"
    _fields_ = (
        ("V0_over_rho100", c_double, "V0 / rho_crit,100"),
        ("omc_early", c_double, "early CDM density normalization / rho_crit,100"),
        ("beta", c_double, "exponential CDM mass coupling"),
        ("lam", c_double, "exponential potential slope"),
        ("a_init", c_double, "initial scale factor"),
        ("integrate_tol", c_double, "relative tolerance of the forward field solve"),
        ("history_points", c_int, "number of stored history samples"),
    )

    def set_params(
        self,
        *,
        V0_over_rho100,
        omc_early,
        beta,
        lam,
        a_init=1e-10,
        integrate_tol=1e-10,
        history_points=2049,
    ):
        """Set potential, early CDM amplitude, coupling, and integration controls."""
        vals = np.array([V0_over_rho100, omc_early, beta, lam, a_init, integrate_tol], dtype=np.float64)
        if not np.all(np.isfinite(vals)):
            raise CAMBValueError("IDE parameters must be finite")
        if V0_over_rho100 <= 0 or omc_early <= 0:
            raise CAMBValueError("IDE requires V0_over_rho100 > 0 and omc_early > 0")
        if not 0 < a_init < 1 or integrate_tol <= 0:
            raise CAMBValueError("IDE requires 0 < a_init < 1 and integrate_tol > 0")
        if int(history_points) != history_points or history_points < 32:
            raise CAMBValueError("IDE history_points must be an integer >= 32")
        self.V0_over_rho100 = V0_over_rho100
        self.omc_early = omc_early
        self.beta = beta
        self.lam = lam
        self.a_init = a_init
        self.integrate_tol = integrate_tol
        self.history_points = int(history_points)
        return self

    def __getstate__(self):
        raise TypeError("Cannot save IDE model with an initialized background history")


@fortran_class
class IDEQCD(IDEExponential):
    r"""KLT dark axion with field-dependent dark baryon mass (arXiv:2607.16191).

    V0_over_rho100 is Lambda^4 / rho_crit,100. omc_early includes the mass
    factor at the initial field angle. H0 and today's omch2 are derived.
    The scalar evolves with its own adiabatic perturbations.
    """

    _fortran_class_module_ = "DarkEnergyIDEQCD"
    _fortran_class_name_ = "TIDEQCD"

    def _inputs(self):
        values = np.empty(4)
        _qcd_get_inputs(byref(self), values)
        return values

    @property
    def f_over_mpl(self):
        return float(self._inputs()[0])

    @property
    def theta_i(self):
        return float(self._inputs()[1])

    @property
    def sigma_over_m(self):
        return float(self._inputs()[2])

    @property
    def quark_mass_ratio(self):
        return float(self._inputs()[3])

    def set_params(
        self,
        *,
        V0_over_rho100,
        omc_early,
        f_over_mpl,
        theta_i,
        sigma_over_m,
        quark_mass_ratio=0.8,
        a_init=1e-10,
        integrate_tol=1e-10,
        history_points=2049,
    ):
        values = np.array([f_over_mpl, theta_i, sigma_over_m, quark_mass_ratio], dtype=np.float64)
        if not np.all(np.isfinite(values)) or f_over_mpl <= 0 or sigma_over_m < 0:
            raise CAMBValueError("IDEQCD requires finite inputs, f_over_mpl > 0, and sigma_over_m >= 0")
        if quark_mass_ratio <= 0 or quark_mass_ratio == 1:
            raise CAMBValueError(
                "IDEQCD requires positive unequal dark quark masses (the equal-mass potential has a cusp)"
            )
        super().set_params(
            V0_over_rho100=V0_over_rho100,
            omc_early=omc_early,
            beta=0,
            lam=0,
            a_init=a_init,
            integrate_tol=integrate_tol,
            history_points=history_points,
        )
        _qcd_set_inputs(byref(self), values)
        return self

    def __getstate__(self):
        names = (
            "V0_over_rho100",
            "omc_early",
            "f_over_mpl",
            "theta_i",
            "sigma_over_m",
            "quark_mass_ratio",
            "a_init",
            "integrate_tol",
            "history_points",
        )
        return {key: getattr(self, key) for key in names}

    def __setstate__(self, state):
        self.set_params(**state)

    def write_ini(self, state):
        state.set("dark_energy_model", "IDEQCD")
        state.delete_keys(("hubble", "omch2"))
        for key, value in self.__getstate__().items():
            state.set(key, value)


_qcd_get_inputs = lib_import("DarkEnergyIDEQCD", "", "GetInputs")
_qcd_set_inputs = lib_import("DarkEnergyIDEQCD", "", "SetInputs")
for _func in (_qcd_get_inputs, _qcd_set_inputs):
    _func.argtypes = [POINTER(IDEQCD), numpy_1d]
    _func.restype = None


# short names for models that support w/wa
F2003Class._class_names.update({"fluid": DarkEnergyFluid, "ppf": DarkEnergyPPF})
