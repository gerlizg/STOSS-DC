"""
Run STOSS-DC with the settings of config.py.

    python main.py

Results are written to the output folder of config.py:

* hysteresis: ``hysteresis_<T>K.csv`` (field_T, magnetisation) for each
  temperature and ``coercivity_remanence.csv`` (temperature_K,
  coercive_field_T, remanence);
* decay: ``decay_<T>K.csv`` (time_s, magnetisation) for each temperature;
* a PNG figure of all curves if make_plots is True.
"""

import time
from pathlib import Path

import numpy as np

import stoss_dc
from config import physical_parameters, user_configurations


def save_csv(path, columns, header):
    """Write equal-length columns to a CSV file.

    Parameters
    ----------
    path : pathlib.Path
        File to write.
    columns : list of ndarray, each of shape (N,)
        Columns of the file.
    header : str
        Comma-separated column names.
    """
    np.savetxt(path, np.column_stack(columns), delimiter=",", header=header,
               comments="", fmt="%.8g")


def plot_results(curves, cfg, path):
    """Save a figure with one curve per temperature.

    Parameters
    ----------
    curves : list of (float, ndarray, ndarray)
        (temperature in K, x values, M/M_sat) for each temperature.
    cfg : dict
        Run settings (uses ``mode``).
    path : pathlib.Path
        PNG file to write.
    """
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 4.5))
    colours = plt.cm.viridis(np.linspace(0, 0.9, len(curves)))
    for (temperature, x, m), colour in zip(curves, colours):
        ax.plot(x, m, color=colour, label=f"{temperature:g} K")
    ax.set_xlabel("Field (T)" if cfg["mode"] == "hysteresis" else "Time (s)")
    ax.set_ylabel(r"$M/M_\mathrm{sat}$")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    """Run every temperature of config.py and save the results."""
    cfg, par = user_configurations(), physical_parameters()
    rng = np.random.default_rng(cfg["seed"])
    out = Path(cfg["output_folder"])
    if cfg["save_results"] or cfg["make_plots"]:
        out.mkdir(exist_ok=True)

    curves, summary = [], []
    start = time.perf_counter()
    for temperature in cfg["temperatures"]:
        if cfg["mode"] == "hysteresis":
            x, m = stoss_dc.hysteresis_loop(temperature, cfg, par, rng)
            hc, mr = stoss_dc.coercivity_and_remanence(x, m)
            summary.append((temperature, hc, mr))
            print(f"T = {temperature:g} K: H_c = {hc * 1e3:.1f} mT, M_r/M_sat = {mr:.4f}")
            name, header = f"hysteresis_{temperature:g}K.csv", "field_T,magnetisation"
        elif cfg["mode"] == "decay":
            x, m = stoss_dc.magnetisation_decay(temperature, cfg, par, rng)
            print(f"T = {temperature:g} K: M/M_sat at the end = {m[-1]:.4f}")
            name, header = f"decay_{temperature:g}K.csv", "time_s,magnetisation"
        else:
            raise ValueError("mode must be 'hysteresis' or 'decay'")
        curves.append((temperature, x, m))
        if cfg["save_results"]:
            save_csv(out / name, [x, m], header)

    if cfg["save_results"] and summary:
        save_csv(out / "coercivity_remanence.csv", [np.array(c) for c in zip(*summary)],
                 "temperature_K,coercive_field_T,remanence")
    if cfg["make_plots"]:
        plot_results(curves, cfg, out / f"{cfg['mode']}.png")
    print(f"Simulation time: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
