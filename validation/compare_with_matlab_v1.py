"""
Check that the Python code reproduces the MATLAB v1.0 code.

The MATLAB v1.0 loops in this folder (matlab_v1_<T>K.csv) were computed with
the original code and 2 480 000 molecules (10 000 per orientation). This script
runs the Python code with the same physics (direct_law = "v1", A = 2e-4,
mean field per orientation, no projection) and compares the two loops.

    python validation/compare_with_matlab_v1.py
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import stoss_dc  # noqa: E402
from config import physical_parameters, user_configurations  # noqa: E402


def v1_settings():
    """Return the settings and parameters of the MATLAB v1.0 code.

    Returns
    -------
    cfg, par : dict
        Run settings and physical parameters equal to those of v1.0.
    """
    cfg, par = user_configurations(), physical_parameters()
    cfg.update(description="stochastic", number_of_molecules=2480000, orientations="powder248", sweep_rate=35e-4,
               field_step=0.01, fine_field_step=0.01, fine_field_window=0.0,
               maximum_field=5.0, hold_time=500 * 0.01 / 35e-4, starting_fraction_up=0.5)
    par.update(C=2.9e-8, n=3.3, tau_QTM=100.0, B_2=500.0, H_QTM=[0.0], w_QTM=[1.0],
               direct_law="v1", A=2e-4, b_int=0.25, mean_field="orientation",
               qtm_mode="sum", qtm_field="local", qtm_step_average=False,
               step_field="end", A_hf=None, project_moments=False)
    return cfg, par


def branch_difference(field_a, m_a, field_b, m_b):
    """Return the largest difference between two loops, branch by branch.

    Parameters
    ----------
    field_a, m_a : ndarray, shape (N_a,)
        First loop (field in T, M/M_sat).
    field_b, m_b : ndarray, shape (N_b,)
        Second loop.

    Returns
    -------
    float
        Maximum |M_a - M_b| over both branches, after interpolating loop b on
        the fields of loop a.
    """
    worst = 0.0
    for branch in (np.diff(field_a, prepend=np.inf) < 0, np.diff(field_a, prepend=np.inf) > 0):
        sign_b = np.diff(field_b, prepend=np.inf) < 0 if branch[1] else np.diff(field_b, prepend=np.inf) > 0
        fb, mb = field_b[sign_b], m_b[sign_b]
        order = np.argsort(fb)
        interp = np.interp(field_a[branch], fb[order], mb[order])
        worst = max(worst, float(np.max(np.abs(interp - m_a[branch]))))
    return worst


def main():
    """Compare Python and MATLAB loops at 2 K and 25 K and save a figure."""
    import matplotlib.pyplot as plt

    cfg, par = v1_settings()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, temperature in zip(axes, (2, 25)):
        ref = np.loadtxt(HERE / f"matlab_v1_{temperature}K.csv", delimiter=",", skiprows=1)
        hc_ref, mr_ref = stoss_dc.coercivity_and_remanence(ref[1:, 0], ref[1:, 1])
        ax.plot(ref[:, 0], ref[:, 1], color="k", lw=2.5, label="MATLAB v1.0")
        for seed in (1, 2, 3):
            field, m = stoss_dc.hysteresis_loop(temperature, cfg, par, np.random.default_rng(seed))
            hc, mr = stoss_dc.coercivity_and_remanence(field, m)
            diff = branch_difference(field, m, ref[:, 0], ref[:, 1])
            print(f"T = {temperature} K, seed {seed}: max |dM| = {diff:.4f}; "
                  f"H_c = {hc * 1e3:.1f} mT (MATLAB {hc_ref * 1e3:.1f}); "
                  f"M_r = {mr:.4f} (MATLAB {mr_ref:.4f})")
            ax.plot(field, m, lw=1, label=f"Python, seed {seed}")
        ax.set_title(f"{temperature} K")
        ax.set_xlabel("Field (T)")
        ax.set_ylabel(r"$M/M_\mathrm{sat}$")
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "compare_with_matlab_v1.png", dpi=150)


if __name__ == "__main__":
    main()
