"""
STOSS-DC: stochastic simulation of dc magnetisation (hysteresis loops and
magnetisation decays) of a powder of two-state molecular nanomagnets.

Each molecule is a two-state spin (up/down along its easy axis). At every time
step each spin flips with a probability set by its relaxation rate and by the
Boltzmann factor of its Zeeman splitting. All molecules of one orientation feel
the same local field, so the simulation only needs the number of up spins of
each orientation; the number of flips per step is drawn from a binomial
distribution, which is statistically identical to flipping every spin
separately and much faster.

Units: temperatures and energies in kelvin (E/k_B), fields in tesla, times in
seconds. Shapes are written as (N_or,) for one value per orientation and
(N_t,) for one value per time step.
"""

from pathlib import Path

import numpy as np

DATA_FOLDER = Path(__file__).resolve().parent / "data"


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def load_orientations(cfg, par):
    """Return the orientations of the powder and their weights.

    Parameters
    ----------
    cfg : dict
        Run settings (uses ``orientations``).
    par : dict
        Physical parameters (uses ``g_single``).

    Returns
    -------
    g_eff : ndarray, shape (N_or,)
        Effective g factor of each orientation (Zeeman splitting
        dE = g_eff mu_B B).
    weights : ndarray, shape (N_or,)
        Weight of each orientation in the powder average (sums to 1).
    """
    if cfg["orientations"] == "single":
        return np.array([par["g_single"]]), np.array([1.0])
    if cfg["orientations"] != "powder":
        raise ValueError("orientations must be 'powder' or 'single'")

    # peso.txt: lines "peso(i)=value"; total_gap.txt: 2 g_eff per line
    # (the first line is a 0 placeholder).
    weights = np.array([float(line.split("=")[1])
                        for line in (DATA_FOLDER / "peso.txt").read_text().splitlines()
                        if line.startswith("peso(")])                    # (N_or,)
    total_gap = np.loadtxt(DATA_FOLDER / "total_gap.txt")[1:]            # (N_or,)
    if len(weights) != len(total_gap):
        raise ValueError("peso.txt and total_gap.txt have different lengths")
    return total_gap / 2, weights / weights.sum()


def field_sweep(cfg):
    """Return the applied field at each time step of a hysteresis loop.

    The field is held at +B_max for ``hold_steps`` steps, swept down to
    -B_max and back up to +B_max in steps of ``field_step``.

    Parameters
    ----------
    cfg : dict
        Run settings (uses ``maximum_field``, ``field_step``, ``hold_steps``).

    Returns
    -------
    field : ndarray, shape (N_t,)
        Applied field at each step, T.
    first_loop_step : int
        Index of the first step after the hold (start of the loop).
    """
    b_max, step = cfg["maximum_field"], cfg["field_step"]
    n_half = int(round(2 * b_max / step))                                 # steps per branch
    hold = np.full(cfg["hold_steps"], b_max)
    down = b_max - step * np.arange(1, n_half + 1)                        # B_max - step ... -B_max
    up = -b_max + step * np.arange(1, n_half + 1)                         # -B_max + step ... B_max
    field = np.round(np.concatenate([hold, down, up]), 10)                # (N_t,)
    return field, cfg["hold_steps"]


# ---------------------------------------------------------------------------
# Physics
# ---------------------------------------------------------------------------
def zeeman_splitting(g_eff, local_field, par):
    """Return the Zeeman splitting dE = g_eff mu_B |B_loc| in kelvin.

    Parameters
    ----------
    g_eff : ndarray, shape (N_or,)
        Effective g factor of each orientation.
    local_field : ndarray, shape (N_or,)
        Local field felt by each orientation, T.
    par : dict
        Physical parameters (uses ``mu_B``).

    Returns
    -------
    ndarray, shape (N_or,)
        Splitting, K.
    """
    return g_eff * par["mu_B"] * np.abs(local_field)


def relaxation_rate(temperature, local_field, splitting, par):
    """Return the relaxation rate 1/tau = Raman + QTM + direct.

    Parameters
    ----------
    temperature : float
        Temperature, K.
    local_field : ndarray, shape (N_or,)
        Local field, T.
    splitting : ndarray, shape (N_or,)
        Zeeman splitting dE, K.
    par : dict
        Physical parameters (C, n, tau_QTM, B_2, H_QTM, w_QTM, direct_law,
        p, A).

    Returns
    -------
    ndarray, shape (N_or,)
        Relaxation rate, s^-1.
    """
    raman = par["C"] * temperature ** par["n"]                            # scalar

    # Sum of Lorentzians centred on the resonance fields H_l.
    h_res = np.asarray(par["H_QTM"], dtype=float)[:, None]               # (N_res, 1)
    w_res = np.asarray(par["w_QTM"], dtype=float)[:, None]               # (N_res, 1)
    qtm = (w_res / par["tau_QTM"]
           / (1 + par["B_2"] * (local_field[None, :] - h_res) ** 2)).sum(axis=0)  # (N_or,)

    # Direct process; it vanishes at zero splitting.
    direct = np.zeros_like(splitting)                                     # (N_or,)
    nonzero = splitting > 0
    de = splitting[nonzero]
    if par["direct_law"] == "thesis":
        direct[nonzero] = par["A"] * de ** par["p"] / np.tanh(de / (2 * temperature))
    elif par["direct_law"] == "v1":
        direct[nonzero] = par["A"] * de ** 2 / np.tanh(de / temperature)
    else:
        raise ValueError("direct_law must be 'thesis' or 'v1'")

    return raman + qtm + direct


def flip_probabilities(rate, splitting, temperature, time_step):
    """Return the probabilities of jumping to the lower and the upper state.

    During a step dt with constant rate, a two-state spin relaxes towards
    equilibrium as 1 - exp(-dt/tau). Splitting this total probability with
    the Boltzmann factor P_B = exp(-dE/T) gives detailed balance:

        p_to_lower = (1 - exp(-dt/tau)) / (1 + P_B)
        p_to_upper = P_B * p_to_lower

    which is the exact solution of the two-state master equation over the step.

    Parameters
    ----------
    rate : ndarray, shape (N_or,)
        Relaxation rate 1/tau, s^-1.
    splitting : ndarray, shape (N_or,)
        Zeeman splitting dE, K.
    temperature : float
        Temperature, K.
    time_step : float
        Time step dt, s.

    Returns
    -------
    p_to_lower, p_to_upper : ndarray, shape (N_or,)
        Probability that a spin in the upper state goes down, and that a spin
        in the lower state goes up, during one step.
    """
    total = -np.expm1(-rate * time_step)                                  # 1 - exp(-dt/tau)
    boltzmann = np.exp(-splitting / temperature)
    p_to_lower = total / (1 + boltzmann)
    return p_to_lower, boltzmann * p_to_lower


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------
def simulate(temperature, field, time_step, starting_fraction_up, cfg, par, rng):
    """Run the stochastic simulation for one temperature.

    Spin "up" is the state favoured by a positive local field. The local field
    of each orientation is B_loc = B - b_int * m, where m is the reduced
    magnetisation (n_up - n_down) / N of the same orientation
    (mean_field = "orientation") or of the whole powder (mean_field = "sample")
    at the previous step.

    Parameters
    ----------
    temperature : float
        Temperature, K.
    field : ndarray, shape (N_t,)
        Applied field at each step, T.
    time_step : float
        Duration of a step, s.
    starting_fraction_up : float
        Fraction of molecules up at the start, between 0 and 1.
    cfg : dict
        Run settings (number_of_molecules, orientations).
    par : dict
        Physical parameters.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    ndarray, shape (N_t,)
        Reduced magnetisation M/M_sat of the powder after each step.
    """
    g_eff, weights = load_orientations(cfg, par)                           # (N_or,), (N_or,)
    n_or = len(g_eff)
    n_per = int(round(cfg["number_of_molecules"] / n_or)) + 1                # molecules per orientation

    # Contribution of each orientation to the measured magnetisation.
    readout = weights * g_eff if par["project_moments"] else weights.copy()  # (N_or,)
    readout = readout / readout.sum()

    n_up = np.full(n_or, int(round(starting_fraction_up * n_per)))           # (N_or,)
    magnetisation = np.empty(len(field))                                    # (N_t,)

    for step, applied in enumerate(field):
        m_or = (2 * n_up - n_per) / n_per                                     # (N_or,)
        if par["mean_field"] == "orientation":
            shift = m_or
        elif par["mean_field"] == "sample":
            shift = np.full(n_or, readout @ m_or)
        else:
            raise ValueError("mean_field must be 'orientation' or 'sample'")
        local_field = applied - par["b_int"] * shift                          # (N_or,)

        splitting = zeeman_splitting(g_eff, local_field, par)                 # (N_or,)
        rate = relaxation_rate(temperature, local_field, splitting, par)      # (N_or,)
        p_lower, p_upper = flip_probabilities(rate, splitting, temperature, time_step)

        # Up is the lower state when B_loc >= 0 (same convention as v1.0).
        up_is_lower = local_field >= 0
        p_up_to_down = np.where(up_is_lower, p_upper, p_lower)                # (N_or,)
        p_down_to_up = np.where(up_is_lower, p_lower, p_upper)                # (N_or,)

        n_up = (n_up - rng.binomial(n_up, p_up_to_down)
                + rng.binomial(n_per - n_up, p_down_to_up))
        magnetisation[step] = readout @ ((2 * n_up - n_per) / n_per)

    return magnetisation


def hysteresis_loop(temperature, cfg, par, rng):
    """Simulate one hysteresis loop.

    Parameters
    ----------
    temperature : float
        Temperature, K.
    cfg, par : dict
        Run settings and physical parameters.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    field : ndarray, shape (N_loop,)
        Applied field along the loop (+B_max -> -B_max -> +B_max), T.
    magnetisation : ndarray, shape (N_loop,)
        Reduced magnetisation M/M_sat.
    """
    field, first = field_sweep(cfg)
    time_step = cfg["field_step"] / cfg["sweep_rate"]
    m = simulate(temperature, field, time_step, cfg["starting_fraction_up"], cfg, par, rng)
    return field[first:], m[first:]


def magnetisation_decay(temperature, cfg, par, rng):
    """Simulate the relaxation of the magnetisation in a fixed field.

    Parameters
    ----------
    temperature : float
        Temperature, K.
    cfg, par : dict
        Run settings and physical parameters.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    time : ndarray, shape (N_t,)
        Time at the end of each step, s.
    magnetisation : ndarray, shape (N_t,)
        Reduced magnetisation M/M_sat.
    """
    n_steps = int(round(cfg["decay_time"] / cfg["decay_time_step"]))
    time = cfg["decay_time_step"] * np.arange(1, n_steps + 1)               # (N_t,)
    field = np.full(n_steps, float(cfg["decay_field"]))                      # (N_t,)
    m = simulate(temperature, field, cfg["decay_time_step"],
                 cfg["decay_fraction_up"], cfg, par, rng)
    return time, m


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------
def coercivity_and_remanence(field, magnetisation):
    """Return the coercive field and the remanence of a loop.

    Both are read on the descending branch (from +B_max to -B_max) by linear
    interpolation.

    Parameters
    ----------
    field : ndarray, shape (N_loop,)
        Applied field along the loop, T.
    magnetisation : ndarray, shape (N_loop,)
        Reduced magnetisation M/M_sat.

    Returns
    -------
    coercive_field : float
        |B| where M crosses zero on the descending branch, T.
    remanence : float
        M/M_sat at B = 0 on the descending branch.
    """
    half = len(field) // 2
    b, m = field[:half], magnetisation[:half]                               # (N_loop/2,), decreasing field
    remanence = float(np.interp(0.0, b[::-1], m[::-1]))
    negative = np.nonzero(m <= 0)[0]
    if len(negative) == 0 or negative[0] == 0:
        return float("nan"), remanence
    i = negative[0]                                                         # first step with M <= 0
    b0 = b[i - 1] - m[i - 1] * (b[i] - b[i - 1]) / (m[i] - m[i - 1])
    return float(abs(b0)), remanence
