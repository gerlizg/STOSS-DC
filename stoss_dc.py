"""
STOSS-DC: stochastic simulation of dc magnetisation (hysteresis loops and
magnetisation decays) of a powder of two-state molecular nanomagnets.

Each molecule is a two-state spin (up/down along its easy axis). At every time
step each spin flips with a probability set by its relaxation rate and by the
Boltzmann factor of its Zeeman splitting. The molecules are grouped into
populations: one per orientation of the powder and, optionally, one per
tunnelling resonance (nuclear spin state). All molecules of a population feel
the same local field, so the simulation only needs the number of up spins of
each population; the number of flips per step is drawn from a binomial
distribution, which is statistically identical to flipping every spin
separately and much faster.

With description = "bulk" the simulation keeps only the fraction of up spins
of each population and replaces the random draws by their average,
s_k = s_(k-1) (1 - p_leave) + (1 - s_(k-1)) p_enter, which is the limit of
the stochastic description for N -> infinity (as the bulk option of DAISY).
The result has no noise and does not depend on the number of molecules.

Units: temperatures and energies in kelvin (E/k_B), fields in tesla, times in
seconds, hyperfine constants in MHz. Shapes are written as (N_or,) for one
value per orientation, (N_res,) per resonance, (N_or, N_res) per population
and (N_t,) per time step.
"""

from pathlib import Path

import numpy as np

DATA_FOLDER = Path(__file__).resolve().parent / "data"
MHZ_TO_K = 4.799243e-5          # h * 1 MHz / k_B, K


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
# Bazant and Oh (1986), 21 directions on a hemisphere: n_x, n_y, n_z, weight
# (the same set as DAISY; row 18 has n_z = +0.467 as in their Table 4).
BAZANT_OH = np.array([
    (0.187592474085, 0, 0.982246946376861, 0.0396825396826),
    (0.794654472292, -0.525731112119, 0.303530999102962, 0.0396825396826),
    (0.794654472292, 0.525731112119, 0.303530999102962, 0.0396825396826),
    (0.187592474085, -0.850650808352, -0.491123473188523, 0.0396825396826),
    (0.794654472292, 0, -0.60706199820638, 0.0396825396826),
    (0.187592474085, 0.850650808352, -0.491123473188523, 0.0396825396826),
    (0.57735026919, -0.309016994375, 0.755761314075863, 0.0507936507936),
    (0.57735026919, 0.309016994375, 0.755761314075863, 0.0507936507936),
    (0.934172358963, 0, 0.356822089772346, 0.0507936507936),
    (0.57735026919, -0.809016994375, -0.110264089705923, 0.0507936507936),
    (0.934172358963, -0.309016994375, -0.178411044884965, 0.0507936507936),
    (0.934172358963, 0.309016994375, -0.178411044884965, 0.0507936507936),
    (0.57735026919, 0.809016994375, -0.110264089705923, 0.0507936507936),
    (0.57735026919, -0.5, -0.645497224367568, 0.0507936507936),
    (0.57735026919, 0.5, -0.645497224367568, 0.0507936507936),
    (0.356822089773, -0.809016994375, 0.467086179481335, 0.0507936507936),
    (0.356822089773, 0, -0.93417235896275, 0.0507936507936),
    (0.356822089773, 0.809016994375, 0.467086179481335, 0.0507936507936),
    (0, -0.5, 0.866025403784439, 0.0507936507936),
    (0, -0.5, -0.866025403784439, 0.0507936507936),
    (0, 1, 0, 0.0507936507936),
])


def fibonacci_hemisphere(n_points):
    """Return N directions on a hemisphere with equal areas (Fibonacci lattice).

    z_i = (i + 1/2) / N and consecutive points are turned by the golden angle.

    Parameters
    ----------
    n_points : int
        Number of directions.

    Returns
    -------
    ndarray, shape (N, 4)
        n_x, n_y, n_z and weight 1/N of each direction.
    """
    i = np.arange(n_points) + 0.5
    z = i / n_points
    r = np.sqrt(1 - z ** 2)
    phi = i * np.pi * (3 - np.sqrt(5))
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z, np.full(n_points, 1.0 / n_points)])


def load_orientations(cfg, par):
    """Return the orientations of the powder and their weights.

    Options (cfg["orientations"]):

    * "powder248": the 248 orientations of data/ (weights and g_eff), as in
      v1.0 ("powder" is accepted as the same);
    * "bazant_oh": 21 directions of Bazant and Oh (1986), as in DAISY;
    * "fibonacci": cfg["fibonacci_points"] directions of a Fibonacci lattice;
    * "single": one orientation with g_eff = par["g_single"].

    For "bazant_oh" and "fibonacci", g_eff = sqrt(sum_k g_k^2 n_k^2) with the
    principal values g_x, g_y, g_z of par.

    Parameters
    ----------
    cfg : dict
        Run settings (orientations, fibonacci_points).
    par : dict
        Physical parameters (g_x, g_y, g_z, g_single).

    Returns
    -------
    g_eff : ndarray, shape (N_or,)
        Effective g factor of each orientation (Zeeman splitting
        dE = g_eff mu_B B).
    weights : ndarray, shape (N_or,)
        Weight of each orientation in the powder average (sums to 1).
    """
    kind = cfg["orientations"]
    if kind == "single":
        return np.array([par["g_single"]]), np.array([1.0])
    if kind in ("bazant_oh", "fibonacci"):
        table = BAZANT_OH if kind == "bazant_oh" else fibonacci_hemisphere(int(cfg["fibonacci_points"]))
        n, weights = table[:, :3], table[:, 3]                             # (N_or, 3), (N_or,)
        g = np.array([par["g_x"], par["g_y"], par["g_z"]])
        return np.sqrt(((g * n) ** 2).sum(axis=1)), weights / weights.sum()
    if kind not in ("powder248", "powder"):
        raise ValueError("orientations must be 'powder248', 'bazant_oh', 'fibonacci' or 'single'")

    # peso.txt: lines "peso(i)=value"; total_gap.txt: 2 g_eff per line
    # (the first line is a 0 placeholder).
    weights = np.array([float(line.split("=")[1])
                        for line in (DATA_FOLDER / "peso.txt").read_text().splitlines()
                        if line.startswith("peso(")])                    # (N_or,)
    total_gap = np.loadtxt(DATA_FOLDER / "total_gap.txt")[1:]            # (N_or,)
    if len(weights) != len(total_gap):
        raise ValueError("peso.txt and total_gap.txt have different lengths")
    return total_gap / 2, weights / weights.sum()


def tunnelling_resonances(par):
    """Return the fields and weights of the tunnelling resonances.

    With ``H_QTM = "hyperfine"`` the resonances are those of a Kramers
    doublet coupled to the nuclear spin I = 5/2 of 161Dy and 163Dy. A molecule
    in nuclear state m_I tunnels when g_z mu_B B + A_hf m_I = 0, so each
    isotope gives six resonances at B = -A_hf m_I / (g_z mu_B), each with
    weight abundance / 6. The isotopes without nuclear spin give one resonance
    at zero field. Otherwise the fields and weights are taken from
    ``H_QTM`` and ``w_QTM``.

    Parameters
    ----------
    par : dict
        Physical parameters (H_QTM, w_QTM, hyperfine, g_z, mu_B).

    Returns
    -------
    fields : ndarray, shape (N_res,)
        Resonance fields, T.
    weights : ndarray, shape (N_res,)
        Weight of each resonance.
    """
    if par["H_QTM"] != "hyperfine":
        return np.asarray(par["H_QTM"], dtype=float), np.asarray(par["w_QTM"], dtype=float)

    fields, weights = [0.0], [1.0 - sum(ab for _, ab in par["hyperfine"].values())]
    for a_mhz, abundance in par["hyperfine"].values():
        for m_i in (-2.5, -1.5, -0.5, 0.5, 1.5, 2.5):
            fields.append(-a_mhz * MHZ_TO_K * m_i / (par["g_z"] * par["mu_B"]))
            weights.append(abundance / 6)
    return np.array(fields), np.array(weights)


def sweep_segment(start, end, cfg):
    """Return the fields of a linear sweep from ``start`` to ``end``.

    Steps are ``fine_field_step`` for |B| < ``fine_field_window`` (where the
    tunnelling resonances are) and ``field_step`` elsewhere.

    Parameters
    ----------
    start, end : float
        First and last field of the sweep, T (``start`` is not included).
    cfg : dict
        Run settings (field_step, fine_field_step, fine_field_window).

    Returns
    -------
    ndarray, shape (N_steps,)
        Field at the end of each step, T.
    """
    window, coarse, fine = cfg["fine_field_window"], cfg["field_step"], cfg["fine_field_step"]
    direction = np.sign(end - start)
    fields, b = [], start
    while direction * (end - b) > 1e-12:
        step = fine if abs(b) < window - 1e-12 or abs(b + direction * coarse) < window - 1e-12 else coarse
        b = b + direction * min(step, abs(end - b))
        fields.append(round(b, 10))
    return np.array(fields)


# ---------------------------------------------------------------------------
# Physics
# ---------------------------------------------------------------------------
def lorentzian_average(x_start, x_end, b_2):
    """Return the average of 1 / (1 + B_2 x^2) as x goes linearly from x_start to x_end.

    The average is (atan(s x_end) - atan(s x_start)) / (s (x_end - x_start))
    with s = sqrt(B_2), so a resonance narrower than one field step still
    gives the right tunnelling probability for the crossing.

    Parameters
    ----------
    x_start, x_end : ndarray (broadcastable)
        Distance to the resonance at the start and at the end of the step, T.
    b_2 : float
        Width parameter of the Lorentzian, T^-2.

    Returns
    -------
    ndarray
        Average value (between 0 and 1).
    """
    s = np.sqrt(b_2)
    dx = x_end - x_start
    moving = np.abs(dx) > 1e-12
    safe_dx = np.where(moving, dx, 1.0)
    swept = (np.arctan(s * x_end) - np.arctan(s * x_start)) / (s * safe_dx)
    return np.where(moving, swept, 1 / (1 + b_2 * x_end ** 2))


def relaxation_rate(temperature, local_field, g_eff, h_res, w_res, par, previous_field=None,
                    zeeman_field=None):
    """Return the relaxation rate 1/tau = Raman + QTM + direct of each population.

    The tunnelling term is averaged over the step, while the local field goes
    linearly from ``previous_field`` to ``local_field``; the Raman and direct
    terms are evaluated at ``zeeman_field`` (by default ``local_field``).

    Parameters
    ----------
    temperature : float
        Temperature, K.
    local_field : ndarray, shape (N_or, 1)
        Local field of each orientation at the end of the step, T.
    g_eff : ndarray, shape (N_or, 1)
        Effective g factor of each orientation.
    h_res, w_res : ndarray, shape (1, N_res)
        Resonance fields (T) and weights of the populations (qtm_mode =
        "split"), or of all the resonances felt by every molecule
        (qtm_mode = "sum").
    par : dict
        Physical parameters.
    previous_field : ndarray, shape (N_or, 1), or None
        Local field at the start of the step, T (None: same as local_field).
    zeeman_field : ndarray, shape (N_or, 1), or None
        Field at which the direct process is evaluated, T (None: local_field;
        see ``step_field`` in ``simulate``).

    Returns
    -------
    ndarray, shape (N_or, N_pop)
        Relaxation rate, s^-1 (N_pop = N_res for "split", 1 for "sum").
    """
    raman = par["C"] * temperature ** par["n"]                            # scalar
    if previous_field is None:
        previous_field = local_field

    # Field that brings the doublet through a tunnelling resonance.
    if par["qtm_field"] == "local":
        scale = 1.0
    elif par["qtm_field"] == "axial":
        scale = g_eff / par["g_z"]                                        # field component along the easy axis
    else:
        raise ValueError("qtm_field must be 'local' or 'axial'")
    lorentz = lorentzian_average(previous_field * scale - h_res, local_field * scale - h_res,
                                 par["B_2"]) / par["tau_QTM"]             # (N_or, N_res)
    if par["qtm_mode"] == "split":
        qtm = lorentz                                                     # each population has its own resonance
    elif par["qtm_mode"] == "sum":
        qtm = (w_res * lorentz).sum(axis=1, keepdims=True)                # every molecule feels all resonances
    else:
        raise ValueError("qtm_mode must be 'split' or 'sum'")

    # Direct process; it vanishes at zero splitting.
    if zeeman_field is None:
        zeeman_field = local_field
    splitting = g_eff * par["mu_B"] * np.abs(zeeman_field)                # (N_or, 1), K
    if par["direct_law"] == "thesis":
        direct = direct_rate(splitting, temperature, par["A"], par["p"])
    elif par["direct_law"] == "v1":
        direct = direct_rate(splitting, temperature, par["A"], 2, coth_factor=1.0)
    else:
        raise ValueError("direct_law must be 'thesis' or 'v1'")

    # With A_hf set, the molecules with a nuclear spin (161Dy, 163Dy) have
    # their own direct process: electron and nuclear spin together have an
    # integer angular momentum, so the doublet is no longer a Kramers doublet
    # and the direct process goes as B^2 T (p_hf = 3) instead of B^4 T (p = 5).
    if par.get("A_hf") is not None:
        if par["qtm_mode"] != "split" or par["H_QTM"] != "hyperfine":
            raise ValueError("A_hf needs qtm_mode = 'split' and H_QTM = 'hyperfine'")
        nuclear = np.arange(h_res.shape[1]) > 0                           # (N_res,), resonance 0 is I = 0
        direct_hf = direct_rate(splitting, temperature, par["A_hf"], par["p_hf"])
        direct = np.where(nuclear[None, :], direct_hf, direct)            # (N_or, N_res)

    return raman + qtm + direct


def direct_rate(splitting, temperature, a, p, coth_factor=0.5):
    """Return the direct-process rate A dE^p coth(coth_factor dE / T).

    Parameters
    ----------
    splitting : ndarray
        Zeeman splitting dE, K.
    temperature : float
        Temperature, K.
    a : float
        Prefactor, s^-1 K^-p.
    p : float
        Exponent of dE (thesis law: p = 5 for a Kramers doublet, B^4 T at low
        field; p = 3 for a non-Kramers one, B^2 T).
    coth_factor : float
        0.5 for the thesis law coth(dE / 2T); 1 for the v1.0 law coth(dE / T).

    Returns
    -------
    ndarray, same shape as ``splitting``
        Rate, s^-1 (zero where dE = 0).
    """
    rate = np.zeros_like(splitting)
    nonzero = splitting > 0
    de = splitting[nonzero]
    rate[nonzero] = a * de ** p / np.tanh(coth_factor * de / temperature)
    return rate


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
    rate : ndarray, shape (N_or, N_pop)
        Relaxation rate 1/tau, s^-1.
    splitting : ndarray, shape (N_or, 1)
        Zeeman splitting dE, K.
    temperature : float
        Temperature, K.
    time_step : float
        Time step dt, s.

    Returns
    -------
    p_to_lower, p_to_upper : ndarray, shape (N_or, N_pop)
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
def simulate(temperature, field, time_steps, starting_fraction_up, cfg, par, rng):
    """Run the simulation (stochastic or bulk) for one temperature.

    Spin "up" is the state favoured by a positive local field. The local field
    of each orientation is B_loc = B - b_int * m, where m is the reduced
    magnetisation (n_up - n_down) / N at the previous step, either of the
    molecule's own orientation (mean_field = "orientation") or of the whole
    powder (mean_field = "sample").

    Parameters
    ----------
    temperature : float
        Temperature, K.
    field : ndarray, shape (N_t,)
        Applied field at each step, T.
    time_steps : ndarray, shape (N_t,)
        Duration of each step, s.
    starting_fraction_up : float
        Fraction of molecules up at the start, between 0 and 1.
    cfg : dict
        Run settings (description, number_of_molecules, orientations).
    par : dict
        Physical parameters.
    rng : numpy.random.Generator
        Random number generator (not used by the bulk description).

    Returns
    -------
    ndarray, shape (N_t,)
        Reduced magnetisation M/M_sat of the powder after each step.
    """
    g_or, w_or = load_orientations(cfg, par)                                  # (N_or,), (N_or,)
    h_res, w_res = tunnelling_resonances(par)                                 # (N_res,), (N_res,)
    if par["qtm_mode"] == "sum":
        w_pop = np.array([1.0])                                               # one population per orientation
    else:
        w_pop = w_res / w_res.sum()                                           # one population per resonance
    g_eff, h_res, w_res = g_or[:, None], h_res[None, :], w_res[None, :]       # (N_or,1), (1,N_res), (1,N_res)

    description = cfg.get("description", "stochastic")
    if description not in ("stochastic", "bulk"):
        raise ValueError("description must be 'stochastic' or 'bulk'")
    # Every population has the same number of molecules; the weights enter
    # through the averages below. The bulk description needs no number.
    n_per = int(round(cfg["number_of_molecules"] / (len(g_or) * len(w_pop)))) + 1

    # Contribution of each population to the measured magnetisation.
    readout = w_or[:, None] * w_pop[None, :]                                  # (N_or, N_pop)
    if par["project_moments"]:
        readout = readout * g_eff
    readout = readout / readout.sum()
    per_orientation = readout / readout.sum(axis=1, keepdims=True)            # weights within an orientation

    if description == "bulk":
        fraction_up = np.full(readout.shape, float(starting_fraction_up))      # (N_or, N_pop)
    else:
        n_up = np.full(readout.shape, int(round(starting_fraction_up * n_per)))  # (N_or, N_pop)
        fraction_up = n_up / n_per
    magnetisation = np.empty(len(field))                                      # (N_t,)

    for step, (applied, dt) in enumerate(zip(field, time_steps)):
        m_pop = 2 * fraction_up - 1                                            # (N_or, N_pop)
        if par["mean_field"] == "orientation":
            shift = (per_orientation * m_pop).sum(axis=1, keepdims=True)       # (N_or, 1)
        elif par["mean_field"] == "sample":
            shift = np.full((len(g_or), 1), (readout * m_pop).sum())
        else:
            raise ValueError("mean_field must be 'orientation' or 'sample'")
        local_field = applied - par["b_int"] * shift                           # (N_or, 1)
        # Local field at the start of the step: previous applied field, same shift.
        start_field = (field[step - 1] if step > 0 else applied) - par["b_int"] * shift

        # Field for the Zeeman splitting, the direct process and the Boltzmann
        # factor: at the end of the step (v1.0) or at its middle (midpoint
        # rule, which also gets the sign right in a step that crosses zero).
        step_field = par.get("step_field", "end")
        if step_field == "middle":
            zeeman_field = (start_field + local_field) / 2                     # (N_or, 1)
        elif step_field == "end":
            zeeman_field = local_field
        else:
            raise ValueError("step_field must be 'end' or 'middle'")

        splitting = g_eff * par["mu_B"] * np.abs(zeeman_field)                 # (N_or, 1), K
        rate = relaxation_rate(temperature, local_field, g_eff, h_res, w_res, par,
                               start_field if par["qtm_step_average"] else None, zeeman_field)
        p_lower, p_upper = flip_probabilities(rate, splitting, temperature, dt)

        # Up is the lower state when the field is >= 0 (same convention as v1.0).
        up_is_lower = zeeman_field >= 0                                        # (N_or, 1)
        p_up_to_down = np.where(up_is_lower, p_upper, p_lower)                 # (N_or, N_pop)
        p_down_to_up = np.where(up_is_lower, p_lower, p_upper)

        if description == "bulk":
            # Molecules that stayed up plus molecules that arrived from down.
            fraction_up = fraction_up * (1 - p_up_to_down) + (1 - fraction_up) * p_down_to_up
        else:
            n_up = (n_up - rng.binomial(n_up, p_up_to_down)
                    + rng.binomial(n_per - n_up, p_down_to_up))
            fraction_up = n_up / n_per
        magnetisation[step] = (readout * (2 * fraction_up - 1)).sum()

    return magnetisation


def hysteresis_loop(temperature, cfg, par, rng):
    """Simulate one hysteresis loop.

    The field is held at +B_max for ``hold_time`` to reach equilibrium, then
    swept to -B_max and back to +B_max at ``sweep_rate``.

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
    b_max = cfg["maximum_field"]
    loop = np.concatenate([sweep_segment(b_max, -b_max, cfg),
                           sweep_segment(-b_max, b_max, cfg)])                 # (N_loop,)
    loop_dt = np.abs(np.diff(loop, prepend=b_max)) / cfg["sweep_rate"]        # (N_loop,)
    n_hold = max(1, int(round(cfg["hold_time"] / (cfg["field_step"] / cfg["sweep_rate"]))))
    hold = np.full(n_hold, b_max)
    hold_dt = np.full(n_hold, cfg["hold_time"] / n_hold)

    m = simulate(temperature, np.concatenate([hold, loop]), np.concatenate([hold_dt, loop_dt]),
                 cfg["starting_fraction_up"], cfg, par, rng)
    return loop, m[n_hold:]


def magnetisation_decay(temperature, cfg, par, rng):
    """Simulate the relaxation of the magnetisation in a fixed field.

    With ``decay_start = "polarised"`` all molecules start up at t = 0. With
    ``decay_start = "after_sweep"`` the sample is first held at +B_max and
    then swept to ``decay_field`` at ``decay_sweep_rate``, as in a
    measurement; t = 0 is the moment the field reaches ``decay_field``.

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
    time = cfg["decay_time_step"] * np.arange(1, n_steps + 1)                 # (N_t,)
    field = np.full(n_steps, float(cfg["decay_field"]))                        # (N_t,)
    dt = np.full(n_steps, float(cfg["decay_time_step"]))                       # (N_t,)

    if cfg["decay_start"] == "polarised":
        m = simulate(temperature, field, dt, cfg["decay_fraction_up"], cfg, par, rng)
        return time, m
    if cfg["decay_start"] != "after_sweep":
        raise ValueError("decay_start must be 'polarised' or 'after_sweep'")

    b_max = cfg["maximum_field"]
    ramp = sweep_segment(b_max, cfg["decay_field"], cfg)                       # (N_ramp,)
    ramp_dt = np.abs(np.diff(ramp, prepend=b_max)) / cfg["decay_sweep_rate"]
    n_hold = max(1, int(round(cfg["hold_time"] / (cfg["field_step"] / cfg["decay_sweep_rate"]))))
    pre_field = np.concatenate([np.full(n_hold, b_max), ramp])
    pre_dt = np.concatenate([np.full(n_hold, cfg["hold_time"] / n_hold), ramp_dt])
    m = simulate(temperature, np.concatenate([pre_field, field]), np.concatenate([pre_dt, dt]),
                 cfg["starting_fraction_up"], cfg, par, rng)
    return np.concatenate([[0.0], time]), m[len(pre_field) - 1:]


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
    half = int(np.argmin(field)) + 1
    b, m = field[:half], magnetisation[:half]                               # decreasing field
    remanence = float(np.interp(0.0, b[::-1], m[::-1]))
    negative = np.nonzero(m <= 0)[0]
    if len(negative) == 0 or negative[0] == 0:
        return float("nan"), remanence
    i = negative[0]                                                         # first step with M <= 0
    b0 = b[i - 1] - m[i - 1] * (b[i] - b[i - 1]) / (m[i] - m[i - 1])
    return float(abs(b0)), remanence
