# Kuramoto fireflies

How a swarm of fireflies comes to flash in unison, and how artificial light could end a population whose display still looks healthy: simulations and animations of the Kuramoto model of coupled oscillators.

![Animation of a rotating 3D cloud of 35 spheres. At first they flash yellow at random; over time they lock into step and flash together.](figures/03_ensemble_3d.gif)

*Thirty-five of 1,000 simulated oscillators. Each flashes once per cycle, and coupling pulls them into step. [Full-quality video](figures/03_ensemble_3d.mp4).*

## The question and the main result

If fireflies need a synchronized display to find mates, what happens to the population when artificial light weakens that synchrony?

**In this model, a swarm can still flash in unison while its population is dying out.** The light level that ends the population is always lower than the level that ends synchrony, whatever values the model's constants take. With the growth rates chosen here, collapse begins at half the light level that ends synchrony, and simulating whole nights lowers that threshold by about 5%.

![Chart of light intensity against the synchrony a population needs to persist. A curve falls from upper left to lower right. Below it the population persists; above it the population collapses, although synchrony survives up to the dotted line at the right edge.](figures/16_persistence_window.png)

*Across: light intensity, as a fraction of the level that ends synchrony. Up: how much synchrony the population needs to keep growing. In the shaded region the swarm still synchronizes, but the population collapses.*

This is a result about a model, not a measurement of real fireflies. The biological parameters are stated assumptions, not fits to data. The mathematics, numbers and limits are in **[RESULTS.md](RESULTS.md)**.

## What was done

- Animated the Kuramoto model from its exact infinite-population limit up to 1,000 oscillators, checked against closed-form solutions.
- Tested what happens when the usual sine coupling is replaced by a phase-response function from a study of real fireflies (Martin et al., 2026), with parameter values we chose. With the asymmetric version, this model never synchronized. We report that as an open question, not a finding about fireflies.
- Built a two-layer model that links one night's synchrony to population growth over years, and found the range of light where the display survives but the population does not.
- Wrote nine numerical checks against exact results.
- Studied how long synchrony takes to form, then cut that work from the main version. It is kept on the `both-extensions` and `extended` branches.

## How this was made

This began as a group project for a nonlinear dynamics course, with Ryan Flanagan as my partner. The original idea, motivation and direction were mine `[CONFIRM wording with Ryan]`: the firefly question, the 3D flashing swarm, the choice of the firefly phase-response paper, and the idea of treating synchrony as a birth rate, whose equations I proposed.

I worked with AI coding assistants (Google Gemini, then Claude), and we reviewed each other. I asked for critiques before code was written. The assistants wrote much of the code `[CONFIRM]`, challenged the design and caught errors; I caught theirs too. For example, they showed that one of my model's constants could not be told apart from another, so I dropped it. I read the published version line by line, sent back corrections, and cut anything I could not defend myself.

The full record, including what went wrong, is in [docs/PROMPTLOG.md](docs/PROMPTLOG.md).

## Quick start

**Check the numerics first.** This needs only NumPy and SciPy and takes about a minute or less:

```bash
pip install numpy scipy
python validate_closed_form.py
```

It should end with `ALL CHECKS PASSED`.

**Then render the animations.** These need Manim, which the environment file installs:

```bash
conda env create -f environment.yml
conda activate kuramoto_project_env

# fast preview
manim -pql kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter
# full quality: use -pqh instead of -pql
```

`environment.yml` works across platforms. `environment.lock.yml` is the exact Windows package set this was last run with. On Windows, activate the environment rather than calling its `python.exe` directly; [the reason is below](#windows-activate-the-environment).

## The simulations

Each script keeps the solver (`scipy.integrate.solve_ivp`) separate from the scene (`manim`) and runs on its own.

| | What it shows | Script | Scene |
|---|---|---|---|
| 1 | Synchrony growing over time in an infinite population ([video](figures/01_order_parameter_sync.mp4)), and collapsing under weak coupling ([video](figures/02_order_parameter_decay.mp4)) | `kuramoto_ord_par_sim.py` | `InfiniteKuramotoOrderParameter`, `InfiniteKuramotoOrderParameterIncoherence` |
| 2 | The 3D flashing swarm: 1,000 oscillators, 35 drawn ([video](figures/03_ensemble_3d.mp4)). Slow to render | `kuramoto_3d_sync.py` | `Kuramoto3DSynchronization` |
| 3 | Final synchrony against coupling strength, with the threshold $K_c = 2\gamma$ marked ([video](figures/04_pitchfork_bifurcation.mp4)) | `kuramoto_k_bifur_sim.py` | `InfiniteKuramotoBifurcation` |
| 4 | The same diagram for 100 oscillators coupled by the firefly phase-response function, averaged over ten random starts ([video](figures/05_prc_bifurcation.mp4)) | `kuramoto_led_firesync_bifur.py` | `LedFiresyncBifurcation` |
| 5 | Symmetric response, asymmetric response and sine coupling on one set of axes ([video](figures/06_prc_shape_comparison.mp4)) | `kuramoto_led_firesync_bifur.py` | `PRCShapeComparison` |

Scenes 4 and 5 read a cached sweep, `data/firesync_sweep.npz`. To recompute it, run `python kuramoto_led_firesync_bifur.py --compute` (about 5.5 minutes). These two scenes do **not** reproduce the firefly measurements: only the function is borrowed. See [RESULTS.md, section 6](RESULTS.md#6-the-phase-response-experiment) before citing them.

**Things to try.** These are set at the top of each script or in its `construct()`:

- `k_coupling` ($K$): coupling strength. Above the threshold $K_c$ the population synchronizes. In the 3D scene, try `0.5` to see it never lock.
- `gamma` ($\gamma$): the spread of natural frequencies in the infinite-population scripts. Raising it from `1.0` to `1.5` in simulation 3 moves the threshold from 2.0 to 3.0.
- `omega_mean`, `omega_std`: the mean and spread of the natural frequencies in the 3D scene. Its frequencies are Gaussian, so its threshold is about 1.6 times the spread, not $2\gamma$.
- `y0`: the asymmetry of the phase response. At `0` it is symmetric; near `1` it is strongly asymmetric.

## The light and population model

The simulations above ask whether a swarm synchronizes. This part, called extension 2 in the code and in `RESULTS.md`, asks what weak synchrony costs. It has two layers:

- **One night.** Light intensity $I$ weakens the coupling $K$ between fireflies, and the synchrony $r$ is averaged over a 2.5-hour display ([`phase_layer.py`](phase_layer.py)).
- **Many years.** The population follows logistic growth, and the growth rate depends on that average: $g(r) = \beta + \alpha r$ with $\alpha > 0$ and $\beta < 0$ ([`population_model.py`](population_model.py)).

The population shrinks when $r$ falls below $r^\ast = -\beta/\alpha$, which happens before synchrony is lost. The formulas for both thresholds, and the measured numbers, are in [RESULTS.md, section 8](RESULTS.md#8-extension-2-coherence-as-a-demographic-rate).

```bash
python population_model.py             # print the parameters and thresholds
python population_model.py --compute   # rerun every sweep (about 19 minutes)
python plot_population.py              # redraw figures 13, 14 and 16 from the cache
```

## Validation

`validate_closed_form.py` runs nine checks and fails if any tolerance is exceeded:

- **1 to 5:** the simulations against closed-form steady states and thresholds, the fast coupling formula against the full double sum, and duplicated solver code against itself.
- **6:** the population model's copy of the solver against the 3D scene's.
- **7 to 9:** the yearly population step, the threshold formulas, and the simulated collapse threshold against the exact one.

Results are written to [`data/validation_table.md`](data/validation_table.md). [RESULTS.md, section 5](RESULTS.md#5-numerical-validation-against-closed-forms) discusses where the numerics do deviate, close to the threshold.

`check_markdown_math.py` checks that the formulas in these documents display correctly on GitHub. Both scripts run automatically on every push.

## Limits

- Nothing here was fitted to real firefly data. The growth rates were chosen to place the collapse threshold conveniently.
- Every firefly is coupled to every other one. Real fireflies respond to those they can see.
- Parameters come from two species: the phase response from *Photuris frontalis*, the flash timing from *Photinus carolinus*.
- In the model a population either fills its habitat or dies out. Real populations can settle in between.

The full list is in [RESULTS.md, section 11](RESULTS.md#11-limitations).

## Credits

- **Phase-response functions.** `wrap1`, `wrap_half`, `_alpha`, `R_tanh_step`, `Z_from_R` and `make_tanh_prc` in `kuramoto_led_firesync_bifur.py` are **not our original work**. They are taken directly from [`simulation/prc_simulator.py`](https://github.com/peleg-lab/led_firesync/blob/master/simulation/prc_simulator.py) by **Owen Martin, Nataliya Nechyporenko, Kaushik Jayaram and Orit Peleg** (Peleg Lab, University of Colorado Boulder), which accompanies their paper *Excitation–inhibition interactions mediate firefly flash synchronization* (2026). The parameter values and the model around the functions are ours, and they differ from the original work in ways that matter ([details](RESULTS.md#6-the-phase-response-experiment)).
- **Ryan Flanagan**, my partner for the group project, for thoughtful discussion, code review and patience.
- **Theory.** Steven H. Strogatz, *Nonlinear Dynamics and Chaos* (3rd ed., 2024), chapter 14; Strogatz (2000); Acebrón et al. (2005); and Ott & Antonsen (2008) for the exact infinite-population reduction. All sources are in [`KuramotoReferences.bib`](KuramotoReferences.bib).
- **Software.** [Manim Community](https://www.manim.community/), SciPy, NumPy and Matplotlib.

## License

MIT licensed, except the six phase-response functions in `kuramoto_led_firesync_bifur.py`. Those are the work of Martin, Nechyporenko, Jayaram and Peleg ([peleg-lab/led_firesync](https://github.com/peleg-lab/led_firesync)), are used here with credit, and are not covered by this license.

---

## Notes

### Branches

`main` is the reduced version: the results, and the mathematics that can be derived in a few lines each. Two fuller versions are kept.

- **`both-extensions`** adds the first extension, on how long a population takes to synchronize, how that grows with its size, and what artificial light does to it.
- **`extended`** also adds a treatment of noise in the infinite-population limit.

Section and figure numbers on `main` have gaps where that material was, so all three versions agree on what each number means.

### Windows: activate the environment

Run `conda activate` before any script. Calling `<env>/python.exe script.py` directly looks equivalent but is not: activation puts `<env>\Library\bin` on `PATH`, where the MKL and cairo DLLs live. Without it, Python can die with no error message on its first matrix multiplication. To check:

```bash
python -c "import numpy as np; print(np.random.rand(7,7) @ np.random.rand(7,7))"
```

If that kills Python, the environment is not active. The full explanation is in [RESULTS.md, section 9](RESULTS.md#9-environment-hazard-activate-the-environment).

### Still frames

To save the last frame of a scene as a `.png`:

```bash
manim -sqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter
manim -sqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameterIncoherence
manim -sqh kuramoto_k_bifur_sim.py InfiniteKuramotoBifurcation
manim -sqh kuramoto_led_firesync_bifur.py LedFiresyncBifurcation
manim -sqh kuramoto_led_firesync_bifur.py PRCShapeComparison
manim -sqh kuramoto_3d_sync.py Kuramoto3DSynchronization
```

Manim writes to `media/`, which git ignores. The finished versions are copied into [`figures/`](figures/) under fixed names.
