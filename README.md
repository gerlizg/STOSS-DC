# STOSS-DC: STOchastic Spin Simulator for dc magnetometry

STOSS-DC simulates the dc magnetisation of a powder of single-molecule
magnets: hysteresis loops measured while the field is swept, and decays of the
magnetisation in a fixed field. Each molecule is a two-state spin that relaxes
through Raman, quantum tunnelling (QTM) and direct processes. The default
parameters describe the dysprosium azafullerene Dy@C₈₁N of

> Z. Hu, Y. Wang, A. Ullah, G. M. Gutiérrez-Finol, A. Bedoya-Pinto,
> P. Gargiani, D. Shi, S. Yang, Z. Shi, A. Gaita-Ariño and E. Coronado,
> *High-temperature magnetic blocking in a monometallic dysprosium
> azafullerene single-molecule magnet*, Chem **9**, 3613–3622 (2023).
> https://doi.org/10.1016/j.chempr.2023.08.007

Version 2 is written in Python. The MATLAB code used for that paper is kept
under the tag [`v1.0`](../../tree/v1.0). See [NEWS.md](NEWS.md) for what
changed; the default parameters of version 2 are not those of the paper.

## Installation

You need Python 3.9 or newer with NumPy and Matplotlib:

```
pip install -r requirements.txt
```

## Running a simulation

Edit `config.py` and run

```
python main.py
```

The default run computes hysteresis loops of Dy@C₈₁N at 2, 10 and 30 K
(35 Oe/s, ±5 T) with 2·10⁷ molecules in under two seconds.

## The model

**Relaxation rate.** A molecule in a local field B_loc relaxes with

```
1/τ = C·Tⁿ                                   Raman
    + 1/τ_QTM · L(B_loc − H_l)                 tunnelling at resonance l
    + A·ΔEᵖ·coth(ΔE / 2T)                     direct process
ΔE = g_eff·μ_B·|B_loc|                         (kelvin; μ_B/k_B = 0.6717 K/T)
```

with the Lorentzian L(x) = 1/(1 + B₂x²). For a Kramers doublet such as Dy³⁺
the direct process goes as B⁴T at low field, which is p = 5.

**Tunnelling resonances.** With `H_QTM = "hyperfine"`, a molecule of ¹⁶¹Dy or
¹⁶³Dy (I = 5/2) in nuclear state m_I tunnels when
g_z·μ_B·B + A_hf·m_I = 0, with A_hf = −1142 MHz (¹⁶¹Dy, 18.9 %) and
1600 MHz (¹⁶³Dy, 24.9 %). The isotopes without nuclear spin (56.2 %) tunnel at
zero field. With `qtm_mode = "split"` the molecules are divided into these 13
populations and each one tunnels only at its own resonance; with `"sum"`
every molecule feels all the Lorentzians, weighted by abundance (the form of
Hu et al. 2023). With `qtm_field = "axial"` the resonance condition uses the
field component along the easy axis, B_loc·g_eff/g_z, so it depends on the
orientation of the molecule. While the field is swept, the tunnelling term is
averaged exactly over each step, so a resonance narrower than one field step
still gives the right probability of crossing it.

**Mean field.** B_loc = B − b_int·m, where m is the reduced magnetisation of
the whole sample (`mean_field = "sample"`) or of the molecule's own
orientation (`"orientation"`, as in v1.0).

**Flips.** During a step Δt a molecule changes state with total probability
1 − exp(−Δt/τ), split between the two directions by the Boltzmann factor:

```
p(to the lower state) = (1 − exp(−Δt/τ)) / (1 + exp(−ΔE/T))
p(to the upper state) = exp(−ΔE/T) · p(to the lower state)
```

so the populations relax to thermal equilibrium. With
`step_field = "middle"` the splitting, the direct rate and the Boltzmann
factor are evaluated at the field in the middle of the step.

**Stochastic and bulk descriptions.** All molecules of one population
(orientation and, in split mode, nuclear state) feel the same field. In the
stochastic description (`description = "stochastic"`) the code keeps the
number of up spins of each population and draws the number of flips of each
step from a binomial distribution, which is statistically the same as flipping
every molecule separately. In the bulk description (`"bulk"`) it keeps the
fraction s of up spins and replaces the random draws by their average,

```
s_k = s_(k−1)·(1 − p_leave) + (1 − s_(k−1))·p_enter
```

which is the limit of the stochastic description for N → ∞. Bulk curves have
no noise and do not depend on `number_of_molecules`; use them to fit
parameters, or when the remanence is small (above about 30 K for Dy@C₈₁N) and
the noise of the stochastic run moves the coercive field.

**Powder average.** `orientations` selects the directions of the field in the
molecular frame: the 21 directions of Bažant and Oh (1986), as in DAISY (the
default), a Fibonacci lattice, the 248 orientations of v1.0, or a single
orientation. For the first two, g_eff = √(g_x²n_x² + g_y²n_y² + g_z²n_z²). With
`project_moments = True` each orientation contributes to the measured
magnetisation in proportion to g_eff, that is, by the component of its moment
along the field.

**Experiments.** A hysteresis loop holds the sample at +B_max for `hold_time`
and then sweeps +B_max → −B_max → +B_max at `sweep_rate`, with steps of
`field_step` (finer, `fine_field_step`, for |B| < `fine_field_window`, where
the resonances are). A decay (`mode = "decay"`) follows the measurement: the
sample is held at +B_max, swept to `decay_field`, and left there for
`decay_time`; t = 0 is the moment the field arrives.

## Default parameters

| Parameter | Value | Origin |
|---|---|---|
| C, n | 2.9·10⁻⁸ s⁻¹ K⁻ⁿ, 3.3 | Hu et al. 2023 |
| g_x, g_y, g_z | 1.8, 4.0, 14.1 | EPR, Hu et al. 2023 |
| A_hf (¹⁶¹Dy, ¹⁶³Dy) | −1142, 1600 MHz | Hu et al. 2023 |
| p | 5 | Kramers doublet |
| A | 7.19 s⁻¹ K⁻⁵ | fitted |
| τ_QTM | 279 s | fitted |
| B₂ | 7.41·10⁴ T⁻² | fitted |
| b_int | 0.220 T | fitted |

A, τ_QTM, B₂ and b_int were fitted, in the bulk description and with the other
defaults of `config.py`, to the hysteresis loops of Dy@C₈₁N at 2, 5, 10, 15,
20, 30 and 40 K (35 Oe/s) and to its zero-field decays at 2, 3, 5, 10, 15, 20,
25 and 30 K. The misfit combined the coercive field and the remanence (on a
log scale), the RMS difference of the loops, and the times at which each decay
falls to 50 %, 25 % and 10 % of its starting value (on a log scale). The
values only hold together with those settings.

b_int also depends on how the decays start. In the measurements the field was
brought from 5 T to zero "as fast as possible" before each decay, at a rate
that was not recorded, and the default `decay_sweep_rate` assumes 35 Oe/s.
Refitting with faster ramps gives the same misfit and almost the same A, τ_QTM
and B₂, but a smaller b_int:

| Ramp before the decays | A (s⁻¹ K⁻⁵) | τ_QTM (s) | B₂ (T⁻²) | b_int (T) |
|---|---|---|---|---|
| 35 Oe/s (default) | 7.19 | 279 | 7.41·10⁴ | 0.220 |
| 100 Oe/s | 7.37 | 277 | 7.46·10⁴ | 0.188 |
| 300 Oe/s | 7.47 | 275 | 7.42·10⁴ | 0.157 |

So b_int is only known to lie between about 0.16 and 0.22 T.

The decays are reproduced well, but the loops at low temperature are not:

| T (K) | 2 | 5 | 10 | 15 | 20 | 30 | 40 |
|---|---|---|---|---|---|---|---|
| H_c simulated / measured (mT) | 41 / 21 | 36 / 43 | 33 / 55 | 30 / 48 | 29 / 35 | 27 / 17 | 25 / 9 |
| t₅₀ of the decay, simulated / measured (s) | 260 / 221 | 388 / 265 | 336 / 265 | 302 / 284 | 256 / 261 | 156 / 154 | |

The simulated loop at 2 K is twice as wide as the measured one, and the
maximum of the coercive field near 10 K is missing. We found no set of
parameters, among the options of the code, that gives both the narrow loop at
2 K and the slow zero-field decays.

## Settings

All settings are in `config.py`, with their units and a comment for each:
`user_configurations()` holds the experiment and the numerics, and
`physical_parameters()` the model of the molecule. Options not used by the
defaults:

* `direct_law = "v1"`: the direct process of v1.0, A·ΔE²·coth(ΔE/T);
* `A_hf`, `p_hf`: a separate direct process for the molecules with a nuclear
  spin (needs `qtm_mode = "split"`). For them the electron and nuclear spins
  together form a non-Kramers system, whose direct process goes as B²T
  (p_hf = 3). Fitted to the same data it improved the misfit by 1.5 %, as
  much as letting p vary freely, so it is off by default;
* `qtm_step_average = False`, `step_field = "end"`, `qtm_field = "local"`,
  `mean_field = "orientation"`, `project_moments = False`, `H_QTM = [0.0]`,
  `orientations = "powder248"`: the choices of v1.0.

## Output

In `output_folder`:

* hysteresis: `hysteresis_<T>K.csv` (field in T, M/M_sat) for each
  temperature and `coercivity_remanence.csv` (temperature in K, coercive field
  in T, remanence);
* decay: `decay_<T>K.csv` (time in s, M/M_sat) for each temperature;
* `hysteresis.png` or `decay.png`, if `make_plots` is True.

## Validation

`validation/compare_with_matlab_v1.py` runs version 2 with every setting of
v1.0 and compares its loops at 2 and 25 K with loops of the MATLAB code
stored in the same folder. They agree within the statistical noise:

```
python validation/compare_with_matlab_v1.py
```

## Contact

Gerliz M. Gutiérrez-Finol, Instituto de Ciencia Molecular (ICMol),
Universitat de València. gerliz.gutierrez@uv.es
