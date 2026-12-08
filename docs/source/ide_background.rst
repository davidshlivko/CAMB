Interacting dark energy
=======================

Choose the model with ``dark_energy_model`` in Python, Cobaya, or a native CAMB INI.
The microphysical models take the early comoving CDM density ``omc_early``
and potential amplitude ``V0_over_rho100`` as inputs and derive today's
``omch2`` and ``H0``. Each evolves its own scalar and CDM perturbations.

* :class:`~camb.dark_energy.IDEExponential` uses an exponential potential
  and an exponential field dependence for the CDM mass.
* :class:`~camb.dark_energy.IDEQCD` uses the KLT dark axion potential and
  field-dependent dark baryon mass. Its model inputs are ``f_over_mpl``,
  ``theta_i``, ``sigma_over_m``, and ``quark_mass_ratio``.
* :class:`~camb.dark_energy.IDEQ` takes today's ``omch2`` and ``H0``.
  Select the transfer law with ``ide_q_model`` and the DE perturbation
  treatment with ``ide_perturbations``, as described below.

Phenomenological transfer with IDEQ
-----------------------------------

Select ``IDEQ`` to evolve cold dark matter and CPL dark energy. The transfer follows
the CDM four-velocity, :math:`Q^\mu_{\rm de}=Q_{\rm de}u_c^\mu`.
Positive ``xi`` transfers energy from CDM to DE.

.. list-table::
   :header-rows: 1

   * - ``ide_q_model``
     - Background transfer
     - Synchronous-gauge perturbation
   * - ``hd_rho_de`` (default)
     - :math:`\xi H_d\rho_{\rm de}`
     - :math:`\xi(H_d\delta\rho_{\rm de}+\rho_{\rm de}\delta H_d)`
   * - ``h_rho_de``
     - :math:`\xi H\rho_{\rm de}`
     - :math:`\xi H\delta\rho_{\rm de}`
   * - ``h_rho_c``
     - :math:`\xi H\rho_c`
     - :math:`\xi H\delta\rho_c`
   * - ``hd_rho_c``
     - :math:`\xi H_d\rho_c`
     - :math:`\xi(H_d\delta\rho_c+\rho_c\delta H_d)`

The ``h_`` laws use the full Friedmann rate :math:`H(a)`, with :math:`\delta H=0`
in CDM-comoving synchronous gauge. PPF transforms the full rate perturbation
to its non-DE comoving frame, including the time derivative of :math:`H`.
The ``hd_`` laws instead use :math:`H_d^2=8\pi G(\rho_c+\rho_{\rm de})/3`,
so :math:`\delta H_d/H_d=(\delta\rho_c+\delta\rho_{\rm de})/[2(\rho_c+\rho_{\rm de})]`.

Use present-day ``H0`` and ``omch2``. The default equation of state is :math:`w_0=-0.9,\ w_a=0`.
The default ``ide_perturbations="ppf"`` allows a CPL history to cross :math:`-1`.
At nonzero coupling IDEQ requires an evolving or non-vacuum DE component.

.. code-block:: python

   import camb

   pars = camb.set_params(
       dark_energy_model="IDEQ", ide_q_model="hd_rho_de",
       xi=0.05, w=-0.9, wa=0, H0=67.0, ombh2=0.02237, omch2=0.12,
       As=2.1e-9, ns=0.965, tau=0.054, lmax=1500, lens_potential_accuracy=0, nonlinear=False,
   )
   results = camb.get_results(pars)

Set ``ide_perturbations="fluid"`` to evolve the DE density and velocity with
a constant DE rest-frame sound speed squared, :math:`0 \le c_s^2 \le 1`.
Its default is one. In fluid mode, the CPL endpoints :math:`w_0` and
:math:`w_0+w_a` must both lie strictly on the same side of :math:`-1`.
An exact cosmological constant is allowed at zero coupling. Sound speed
affects the perturbations. The background depends on ``w``, ``wa``, and ``xi``.
The fluid equations evolve the DE density and momentum perturbations
in CDM-comoving synchronous gauge. The PPF closure evolves :math:`\Gamma`
and reconstructs the DE density and momentum. It uses ``cs2=1`` and a fixed
transition scale.

For the two CDM-density laws the past DE density can be negative even with
positive present densities. A zero of :math:`\rho_{\rm de}` is distinct from a
crossing of :math:`w=-1`. Background and PPF runs can pass through a density
zero, as can the adiabatic fluid with ``cs2=0``, for which both the DE
momentum and pressure perturbation vanish. A positive-sound-speed fluid run
that crosses zero reports the scale factor and requires a different closure.
Use ``get_time_evolution`` with ``dgrho_de`` and ``dgq_de`` for the absolute
perturbations :math:`8\pi Ga^2\delta\rho_{\rm de}` and
:math:`8\pi Ga^2(\rho_{\rm de}+p_{\rm de})v_{\rm de}`, which remain defined at a zero.

In Cobaya, choose the model, interaction, and closure under ``extra_args``.
The following YAML fragment samples the sound speed in the fluid model.

.. code-block:: yaml

   theory:
     camb:
       extra_args:
         dark_energy_model: IDEQ
         ide_q_model: h_rho_de
         ide_perturbations: fluid
         lens_potential_accuracy: 0
   params:
     xi: 0.04
     w: -0.85
     wa: 0
     cs2:
       prior: {min: 0, max: 1}

To fix the sound speed instead, put a number such as ``cs2: 0.1`` under
``extra_args`` and omit the ``cs2`` prior. CAMB ini files use the same
selectors and the native key ``cs2_lam`` for the sound speed. The numerical
parameters ``xi``, ``w``, and ``wa`` may also be sampled. At finite coupling
use flat geometry, RECFAST, adiabatic scalar modes, and linear matter power
and lensing. With ``xi=0``, each closure has its corresponding uncoupled limit.

In CDM-comoving synchronous gauge, define :math:`f_i=\rho_i/(\rho_c+\rho_{\rm de})`.
The default ``hd_rho_de`` law gives

.. math::

   \delta Q_{\rm de} = \bar Q_{\rm de}
   \left[(1+\tfrac12 f_{\rm de})\delta_{\rm de}+\tfrac12 f_c\delta_c\right],
   \qquad
   \delta_c'=-\tfrac12 h'+
   \frac{a}{\bar\rho_c}(\bar Q_{\rm de}\delta_c-\delta Q_{\rm de}).

For smooth DE in CDM domination the transfer term in units of
:math:`a\bar Q_{\rm de}\delta_c/\bar\rho_c` approaches one-half for
``hd_rho_de``, one for ``h_rho_de``, zero for ``h_rho_c``, and minus
one-half for ``hd_rho_c``. For ``h_rho_c`` the cancellation is exact for any
DE perturbation at every epoch. The same transfer derivatives
enter the PPF source with :math:`c_\Gamma=0.4` and :math:`f_\zeta=0`.
The closure follows `Li & Zhang (2023) <https://arxiv.org/abs/2306.01593>`_.

Exponential scalar field
------------------------

``IDEExponential`` evolves a dimensionless scalar field
:math:`\varphi=\phi/M_{\rm Pl}` with
:math:`V(\varphi)=V_0e^{-\lambda\varphi}`. The mass of every CDM particle
scales as :math:`e^{-\beta\varphi}`; baryons remain uncoupled. The physical
CDM density is

.. math::

   \frac{\rho_c(a)}{\rho_{\mathrm{crit},100}}
   =\omega_{c,\mathrm{early}}a^{-3}e^{-\beta\varphi(a)}.

The field starts at ``a_init`` (default :math:`10^{-10}`) with
:math:`\varphi=d\varphi/d\ln a=0`. Below ``a_init``, the field is frozen and
the CDM density follows its continuous :math:`a^{-3}` continuation. The model
assumes flat geometry and couples all CDM. ``V0_over_rho100`` and
``omc_early`` replace ``H0`` and ``omch2`` as inputs; CAMB derives the latter
two in its Fortran background initialization.

Use ``get_background(..., no_thermo=True)``. The input ``pars.H0`` and
``pars.omch2`` remain unresolved; read ``bg.Params.H0`` and
``bg.Params.omch2`` after calculation. The following example plots the field
and physical CDM density:

.. code-block:: python

   import camb
   import matplotlib.pyplot as plt
   import numpy as np

   pars = camb.CAMBparams()
   pars.set_ide_cosmology(
       V0_over_rho100=0.31,
       omc_early=0.12,
       beta=0.4,
       lam=0.8,
       ombh2=0.0224,
       mnu=0.06,
   )
   bg = camb.get_background(pars, no_thermo=True)
   print(f"H0 = {bg.Params.H0:.4f}, omch2 = {bg.Params.omch2:.6f}")

   a = np.geomspace(1e-8, 1, 400)
   history = bg.get_ide_history(a)
   fig, axes = plt.subplots(2, 1, sharex=True)
   axes[0].semilogx(history["a"], history["phi"])
   axes[0].set_ylabel(r"$\varphi$")
   axes[1].loglog(history["a"], history["rho_c_over_rho100"])
   axes[1].set_ylabel(r"$\rho_c/\rho_{\mathrm{crit},100}$")
   axes[1].set_xlabel("Scale factor a")
   plt.show()

``get_background_densities(a)["cdm"]`` also reflects the coupled density.
Its units are CAMB's :math:`8\pi G\rho_c a^4/c^2` in :math:`\mathrm{Mpc}^{-2}`;
``get_ide_history`` returns :math:`\rho_c/\rho_{\mathrm{crit},100}` instead.
Expansion, time, and distance methods are available. ``get_background(pars)``
also computes the RECFAST thermal and reionization history. For adiabatic
scalar modes, ``get_results(pars)`` computes unlensed and linearly lensed CMB
spectra, and ``get_transfer_functions(pars)`` provides intermediate CMB and
linear matter transfer functions used by Cobaya. For linear matter power and
:math:`\sigma_8`, call ``pars.set_matter_power(redshifts=[0], kmax=5, nonlinear=False)``
before ``get_results``. The default ``Transfer_tot`` includes
CDM, baryons, and massive neutrinos with their IDE background weights. Because
CDM moves in the IDE synchronous gauge, these transfer densities use that gauge
convention; their interpretation on very large scales needs care. Nonlinear
corrections, :math:`f\sigma_8`, source windows, tensors, vectors, isocurvature,
21 cm, and the approximate CosmoMC theta are not validated. The result's
``get_derived_params()`` includes the resolved ``H0`` and ``omch2``.

For example, a linear lensed CMB calculation can be configured through
``camb.set_params``:

.. code-block:: python

   import camb

   pars = camb.set_params(
       dark_energy_model="IDEExponential",
       V0_over_rho100=0.31,
       omc_early=0.12,
       beta=0.02,
       lam=0.3,
       ombh2=0.02237,
       mnu=0.06,
       tau=0.0544,
       As=2.10e-9,
       ns=0.9649,
       lmax=2500,
       lens_potential_accuracy=0,
       max_eta_k=18000,
   )
   results = camb.get_results(pars)
   cls = results.get_cmb_power_spectra(lmax=2500, CMB_unit="muK")
   print(results.get_derived_params()["H0"])

For a Cobaya run, add ``sigma8: {derived: true}`` to ``params``. This requests
linear matter transfers at :math:`z=0`; keep ``lens_potential_accuracy=0`` and
do not request nonlinear corrections.

The numerical settings must be checked for convergence at each coupled point
before interpreting a likelihood or chain. The pilot validation record is in
``analysis/ide_planck_pilot_results.md``.

The synchronous-gauge IDE mode diagnostics ``delta_phi_ide``,
``delta_phi_prime_ide``, ``v_cdm_synch_ide``, ``z_synch_ide``, ``dgq_ide``,
``dgrho_ide``, and ``sigma_synch_ide`` are available through
``CAMBdata.get_time_evolution``. The ``frame`` option for custom symbolic
sources has not been validated for moving CDM and is rejected for IDE.

Scalar perturbation convention
------------------------------

CDM particle number is conserved. Since
:math:`\delta\rho_c/\bar\rho_c=\delta n_c/\bar n_c-\beta\delta\varphi`, its
mass variation contributes to the density contrast even in synchronous
gauge. With CAMB's velocity convention :math:`\theta_c=k v_c` and its metric
variable :math:`z`, number conservation and the particle force law give

.. math::

   \delta_c'=-k(z+v_c)-\beta\delta\varphi',\qquad
   v_c'=-(\mathcal H-\beta\bar\varphi')v_c-\beta k\delta\varphi.

The field equation and its linear perturbation are

.. math::

   \bar\varphi''+2\mathcal H\bar\varphi'+a^2(8\pi G)V_{,\varphi}
   &=\beta(8\pi G)a^2\bar\rho_c,\\
   \delta\varphi''+2\mathcal H\delta\varphi'
   +(k^2+a^2(8\pi G)V_{,\varphi\varphi})\delta\varphi
   +kz\bar\varphi'
   &=\beta(8\pi G)a^2\bar\rho_c\delta_c.

CAMB adds the scalar density and momentum perturbations to the Einstein
sources, and includes :math:`\bar\rho_c v_c` in total momentum. The code
evolves :math:`v_c`, :math:`\delta\varphi`, and
:math:`\delta\varphi'` through every scalar hierarchy switch. Its initial
conditions set these three variables to zero at ``a_init`` while the standard
adiabatic growing mode supplies the other variables.
