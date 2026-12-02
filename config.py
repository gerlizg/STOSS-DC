"""
Settings of a STOSS-DC run.

Edit the two functions below and run ``python main.py``.

* ``user_configurations`` : experimental conditions and numerical settings.
* ``physical_parameters`` : relaxation model of the molecule.

Units: temperatures and energies in kelvin (E/k_B), fields in tesla, times in
seconds.
"""


def user_configurations():
    """Return the experimental conditions and numerical settings of a run.

    Returns
    -------
    dict
        Settings described in the comment next to each entry.
    """
    return {
        # ----------------------------------------------------------------
        # What to simulate
        # ----------------------------------------------------------------
        "mode": "hysteresis",          # "hysteresis" (field sweep) or "decay" (relaxation in a fixed field)
        "temperatures": [2, 25],       # temperatures, K (list, length N_T)
        # Temperatures of the measured loops in Hu et al., Chem 9, 3613 (2023):
        # "temperatures": [1.9, 5, 9, 13, 17, 21, 25, 29],

        # ----------------------------------------------------------------
        # Sample
        # ----------------------------------------------------------------
        "description": "stochastic",   # "stochastic": random flips of number_of_molecules spins
                                       # "bulk": fractions of up spins, no noise (N -> infinity)
        "number_of_molecules": 2e7,    # total number of molecules, shared among the orientations
                                       # (not used by the bulk description)
        "orientations": "powder248",   # "powder248": 248 orientations of data/ (weights and g_eff), v1.0
                                       # "bazant_oh": 21 directions of Bazant and Oh (1986), as in DAISY
                                       # "fibonacci": fibonacci_points directions of a Fibonacci lattice
                                       # "single": one orientation with g_eff = g_single
        "fibonacci_points": 100,       # directions for orientations = "fibonacci"

        # ----------------------------------------------------------------
        # Hysteresis loop (mode = "hysteresis")
        # ----------------------------------------------------------------
        "sweep_rate": 35e-4,           # field sweep rate, T/s (35 Oe/s)
        "field_step": 0.01,            # field change per time step, T (time step = field step / sweep_rate)
        "fine_field_step": 0.001,      # field step for |B| < fine_field_window, where the tunnelling resonances are, T
        "fine_field_window": 0.1,      # T
        "maximum_field": 5.0,          # the loop goes +B_max -> -B_max -> +B_max, T
        "hold_time": 1430.0,           # time at +B_max before the loop, to reach equilibrium, s
        "starting_fraction_up": 0.5,   # fraction of molecules up at the start (0.5 = unmagnetised)

        # ----------------------------------------------------------------
        # Magnetisation decay (mode = "decay")
        # ----------------------------------------------------------------
        "decay_time": 5000.0,          # duration of the decay, s
        "decay_time_step": 2.0,        # time step, s
        "decay_field": 0.0,            # applied field during the decay, T
        "decay_start": "after_sweep",  # "after_sweep": hold at +B_max, sweep to decay_field, then decay (as measured)
                                       # "polarised": all molecules up at t = 0 (MATLAB v1.0)
        "decay_sweep_rate": 35e-4,     # sweep rate from +B_max to decay_field, T/s
        "decay_fraction_up": 1.0,      # fraction of molecules up at t = 0 for decay_start = "polarised"

        # ----------------------------------------------------------------
        # Numerics and output
        # ----------------------------------------------------------------
        "seed": 1,                     # seed of the random number generator
        "save_results": True,          # write CSV files to output_folder
        "output_folder": "results",
        "make_plots": True,            # save a PNG figure of the results
    }


def physical_parameters():
    """Return the parameters of the relaxation model of Dy@C81N.

    The relaxation rate of a molecule with local field B_loc is

        1/tau = C T^n
              + sum_l w_l / tau_QTM / (1 + B_2 (B_loc - H_l)^2)
              + A dE^p coth(dE / 2T),        dE = g_eff mu_B |B_loc|

    and the local field is B_loc = B - b_int * m, with m the reduced
    magnetisation (see ``mean_field``).

    Returns
    -------
    dict
        Parameters described in the comment next to each entry.
    """
    return {
        "mu_B": 0.67171381563,         # Bohr magneton / Boltzmann constant, K/T

        # Raman process
        "C": 2.9e-8,                   # prefactor, s^-1 K^-n
        "n": 3.3,                      # exponent

        # Quantum tunnelling (Lorentzians centred on the resonance fields)
        "tau_QTM": 100.0,              # tunnelling time at the centre of each resonance, s
        "B_2": 500.0,                  # width parameter of each Lorentzian, T^-2
        "H_QTM": [0.0],                # resonance fields, T (list, length N_res), or "hyperfine"
        "w_QTM": [1.0],                # weight of each resonance (list, length N_res); ignored for "hyperfine"
        "hyperfine": {"161Dy": (-1142.0, 0.189),   # (A_z in MHz, natural abundance), Hu et al. 2023
                      "163Dy": (1600.0, 0.249)},
        "qtm_mode": "sum",             # "sum": every molecule feels all the Lorentzians (Hu et al. 2023)
                                       # "split": molecules are split by resonance (nuclear spin state);
                                       #          each one tunnels only at its own resonance
        "qtm_step_average": True,      # True: average the tunnelling rate over each step while the field sweeps
                                       # (needed for resonances narrower than a field step); False: v1.0
        "qtm_field": "local",          # "local": resonance condition on B_loc (v1.0)
                                       # "axial": on the component along the easy axis, B_loc * g_eff / g_z

        # Direct process
        "direct_law": "thesis",        # "thesis": A dE^p coth(dE/2T)
                                       # "v1": A dE^2 coth(dE/T), the form of the MATLAB v1.0 code
        "p": 5,                        # 5 for a Kramers doublet (Dy3+), 3 for a non-Kramers doublet
        "A": 2.4e-7,                   # prefactor, s^-1 K^-p (provisional, see NEWS.md)
        "A_hf": None,                  # None: the same direct process for every molecule. A number:
                                       # prefactor (s^-1 K^-p_hf) for the molecules with a nuclear spin
                                       # (161Dy, 163Dy), whose electron + nuclear spin is not a Kramers
                                       # system; needs H_QTM = "hyperfine" and qtm_mode = "split"
        "p_hf": 3,                     # exponent for those molecules (3: B^2 T at low field)

        # Mean field of the neighbours
        "b_int": 0.25,                 # field shift for a fully magnetised sample, T
        "mean_field": "orientation",   # "orientation": m of the molecule's own orientation (v1.0)
                                       # "sample": m of the whole powder

        # g factors and read-out
        "g_x": 1.8,                    # principal g values of the ground doublet (EPR, Hu et al. 2023)
        "g_y": 4.0,
        "g_z": 14.1,
        "g_single": 6.63,              # g_eff for orientations = "single" (mean of g_x, g_y, g_z)
        "project_moments": False,      # True: each orientation contributes to M in proportion to g_eff
    }
