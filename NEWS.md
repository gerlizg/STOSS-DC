# News

## Unreleased

* README: b_int depends on the unknown rate of the field ramp before the
  decays; refits with 100 and 300 Oe/s give 0.188 and 0.157 T, with the same
  misfit and almost the same A, τ_QTM and B₂ as the default (35 Oe/s).

## STOSS-DC 2.0.0

STOSS-DC is now written in Python. The MATLAB code used for Hu et al., Chem
**9**, 3613 (2023), is kept under the tag `v1.0`.

### Faster

* v1.0 looped over every molecule at every step, and one loop with 2·10⁷
  molecules took about 80 minutes. Version 2 only keeps the number of up spins
  of each population and draws the number of flips per step from a binomial
  distribution. The statistics are the same, and the same loop takes well under
  a second.

### Bugs fixed

* Every orientation used the same random numbers (`rng(z)` was reset at each
  step), so the noise of the 248 orientations was correlated instead of
  averaging out.
* The decay results were computed but never saved.
* A list of temperatures made the code crash.
* The flip probability 1 − exp(−Δt/τ) was computed with a 25-term series; it
  is now exact.
* The field sweep was read from a fixed file, `B.csv`, and the code needed a
  hard-coded `addpath`. The sweep is now built from the settings.
* A tunnelling resonance narrower than one field step was only felt when a
  step happened to land on it, so the loops depended on the field step. The
  tunnelling rate is now averaged exactly over each step of the sweep.

### Physics

* The direct process is now A·ΔEᵖ·coth(ΔE/2T), with p = 5 for a Kramers
  doublet, the form used in DAISY. v1.0 used A·ΔE²·coth(ΔE/T), which is still
  available as `direct_law = "v1"`.
* New options, all described in `config.py` and the README:
  * `description = "bulk"`: fractions of up spins instead of random draws
    (no noise, the limit N → ∞);
  * `H_QTM = "hyperfine"` and `qtm_mode = "split"`: tunnelling resonances of
    ¹⁶¹Dy and ¹⁶³Dy from their hyperfine constants, with the molecules split
    by nuclear spin state;
  * `qtm_field = "axial"`: resonance condition on the easy-axis component of
    the field, so the resonances depend on the orientation;
  * `step_field = "middle"`: Zeeman splitting, direct process and Boltzmann
    factor at the middle of each step;
  * `mean_field = "sample"` and `project_moments = True`;
  * `orientations = "bazant_oh"` (21 directions, as in DAISY) or
    `"fibonacci"`, besides the 248 orientations of v1.0;
  * `decay_start = "after_sweep"`: decays that start after a sweep from
    +B_max to the decay field, as measured, instead of from a fully polarised
    sample;
  * `A_hf`, `p_hf`: a separate direct process for the molecules with a
    nuclear spin.

### New default parameters

The code and the paper disagreed on several parameters. Version 2 settles them
by fitting the model to measured hysteresis loops (2–40 K, 35 Oe/s) and
zero-field decays (2–30 K) of Dy@C₈₁N:

| Parameter | v1.0 code | Paper | 2.0.0 |
|---|---|---|---|
| Direct process | A·ΔE²·coth(ΔE/T) | | A·ΔE⁵·coth(ΔE/2T), A = 7.19 s⁻¹ K⁻⁵ |
| Tunnelling resonances | 1, at zero field | 6, hyperfine (SI) | 13 (12 hyperfine + zero field), split by nuclear state |
| τ_QTM | 100 s | 25 s | 279 s |
| B₂ | 500 T⁻² | 5·10⁴ T⁻² | 7.41·10⁴ T⁻² |
| b_int | 0.25 T | 0.46 T | 0.220 T |

With these values the times at which the zero-field decays fall to 50 % and
10 % agree with the measured ones within a factor of 1.5 (within 30 % above
10 K), but the loop at 2 K is still twice as wide as the measured one; see the
README.
Results of the paper can be reproduced with the tag `v1.0`, or with version 2
and the settings in `validation/compare_with_matlab_v1.py`.

### Other changes

* All settings are in `config.py`, with units and comments, instead of
  `user_configurations.xlsx`.
* Results are written as CSV files and a PNG figure.
* `validation/` compares version 2 with loops of the MATLAB code.

## STOSS-DC 1.0

MATLAB version used for Z. Hu *et al.*, *High-temperature magnetic blocking
in a monometallic dysprosium azafullerene single-molecule magnet*, Chem **9**,
3613–3622 (2023).
