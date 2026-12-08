Dark Energy models
==================================

.. autoclass:: camb.dark_energy.DarkEnergyModel
   :members:

.. autoclass:: camb.dark_energy.DarkEnergyEqnOfState
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.DarkEnergyFluid
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.DarkEnergyPPF
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.Quintessence
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.EarlyQuintessence
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.IDEExponential
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.IDEQCD
   :show-inheritance:
   :members:

   The KLT model uses a canonical scalar field and a field-dependent dark baryon mass.
   Set `dark_energy_model="IDEQCD"` with `camb.set_params` or in Cobaya, for example::

       dark_energy_model: IDEQCD
       V0_over_rho100: 0.37399963313
       omc_early: 0.12229114685
       f_over_mpl: 0.22
       theta_i: 1.91
       sigma_over_m: 0.032
       quark_mass_ratio: 0.8

   Here `omc_early` is the initial physical comoving CDM density in units of
   the critical density for H = 100 km/s/Mpc. The initial scalar velocity is zero.
   `V0_over_rho100` is the chiral potential amplitude in the same units.
   The solution gives H0 and today's omch2. See
   `Khoury, Lin & Trodden <https://arxiv.org/abs/2607.16191>`_.

.. autoclass:: camb.dark_energy.IDEQ
   :show-inheritance:
   :members:

.. autoclass:: camb.dark_energy.AxionEffectiveFluid
   :show-inheritance:
   :members:
