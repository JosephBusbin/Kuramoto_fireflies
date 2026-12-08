# Kuramoto_fireflies
A project stemming from Nonlinear Dynamics that investigates some aspects of using the Kuramoto model to represent the synchronization of firefly bioluminescence.

# Visualizing Synchronization in the Kuramoto Model

Welcome! This repository has **three parts**. The **animations** explore how populations of coupled nonlinear oscillators spontaneously synchronize: starting from the exact analytical continuum limit ($N \to \infty$), working up to 3D visualizations of finite Gaussian populations, and closing by asking what happens when the sinusoidal coupling rule is swapped for a *phase response curve* (PRC) of the kind measured from North American *Photuris frontalis* fireflies. **Extension 1** stops asking *whether* a population synchronizes and asks *how long it takes* &mdash; how that time scales with population size, and what artificial light at night does to it. **Extension 2** makes coherence a demographic rate and asks whether the swarm still exists in thirty years. The two extensions are plotted rather than animated, and the mathematics and the measured numbers for all three parts are in **[`RESULTS.md`](RESULTS.md)**.

Each animation script separates the numerical differential equation solver (`scipy.integrate.solve_ivp`) from the visual scene (`manim`), making it easy to tweak parameters, swap coupling rules, and watch nonlinear dynamics come to life. Some of them include the same solver logic so that each is entirely self contained and a little easier to play with independently from the others.

> **Mathematics and results:** this file is an introduction and an operating manual. For the model statements, the critical thresholds, the numerical validation against closed-form solutions, and a discussion of what the firefly PRC experiment does and does not show, see **[`RESULTS.md`](RESULTS.md)**.

> **This branch is the reduced version.** `main` carries the results and the mathematics that can be derived in a few lines each. A longer treatment &mdash; the circular-moment hierarchy for the noisy $N \to \infty$ limit, the von Mises stationary state, three further figures and three further validator checks &mdash; lives on the **`extended`** branch. Nothing was deleted; the figure numbering here has gaps where those figures used to sit.

For the full mathematical derivations behind these simulations, please see:
* **Foundational Theory & Bifurcations:** Strogatz (2000), Acebrón et al. (2005), and Chapter 14 of Strogatz's *Nonlinear Dynamics and Chaos* (3rd ed., 2024).
* **Exact Continuum Reduction ($N \to \infty$):** Ott & Antonsen (2008).
* **Firefly Phase-Response Model (`led_firesync`):** Martin, Nechyporenko, Jayaram, & Peleg (2026).

---

## Acknowledgments & External Code Attribution

* **Firefly PRC Code (`peleg-lab/led_firesync`):** The phase-wrapping helpers and hyperbolic tangent PRC functions (`wrap1`, `wrap_half`, `_alpha`, `R_tanh_step`, `Z_from_R`, and `make_tanh_prc`) in `kuramoto_led_firesync_bifur.py` are **not our original work**. They are taken directly from [`simulation/prc_simulator.py`](https://github.com/peleg-lab/led_firesync/blob/master/simulation/prc_simulator.py) by **Owen Martin, Nataliya Nechyporenko, Kaushik Jayaram, and Orit Peleg** (Peleg Lab, University of Colorado Boulder) accompanying their paper *Excitation–inhibition interactions mediate firefly flash synchronization* (2026).

  The **parameter values we feed those functions, and the mean-field model we put them inside, are ours, not theirs** — and they differ from the upstream work in ways that matter. See [`RESULTS.md`](RESULTS.md) for the specifics; the short version is that the upstream code is an event-driven *single* oscillator driven by LED pulses, while ours is an all-to-all continuous-time ensemble. Only the PRC function is borrowed.
* **Major Contributors:** Theoretical framing is guided by **Steven H. Strogatz's** *Nonlinear Dynamics and Chaos* (3rd ed., 2024). All animations are powered by **Manim Community** (`manim`), and numerical integrations use **SciPy** (`scipy.integrate.solve_ivp`) and **NumPy**.
Additional thanks goes to **Ryan Flanagan** for thoughtful discussion, code review, and patience as my partner for the group project.

---

## Quick Start & Environment Setup

Activate your Conda environment containing `manim`, `scipy`, and `numpy`, or create the `kuramoto_project_env` from the provided `environment.yml` file and activate it:

```bash
conda env create -f environment.yml
conda activate kuramoto_project_env
```

`environment.yml` is a deliberately loose, cross-platform specification. If you need the exact package set this project was last run with, `environment.lock.yml` is a full pinned export — but it is Windows/`win-64` specific and will not solve elsewhere. An existing environment under a different name works just as well.

> ⚠️ **Actually activate the environment — do not just call the interpreter by path.**
> Running `<env>/python.exe script.py` without `conda activate` looks equivalent but is not: on
> Windows, activation is what puts `<env>\Library\bin` on `PATH`, and that is where the MKL and
> cairo DLLs live. Without it, MKL's threading layer fails to delay-load `libiomp5md.dll` **on the
> first BLAS call**, and the interpreter dies with no traceback — taking down `solve_ivp` and
> Manim's renderer alike, which looks exactly like a bug in those libraries. One-line check:
>
> ```bash
> python -c "import numpy as np; print(np.random.rand(7,7) @ np.random.rand(7,7))"
> ```
>
> If that kills Python, the environment is not activated. (`MKL_THREADING_LAYER=SEQUENTIAL` works
> around it; activating properly is the real fix.) Full write-up, including why this was
> misdiagnosed as a Python 3.14 problem, in
> [`RESULTS.md`](RESULTS.md#9-environment-hazard-activate-the-environment).

Then run any script from your terminal:

```bash
# Fast 480p15 preview render (recommended while experimenting with parameters)
manim -pql <script_name.py> <SceneClassName>

# High-definition 1080p60 render (recommended for final presentations)
manim -pqh <script_name.py> <SceneClassName>

```

Rendering in 480p15 is the easiest way to get started, but I don't think that it has the same effect.

---

## Shared Parameters You Can Tune

Because all four scripts share the same modular solver architecture, you can adjust the physics of the system by editing these variables at the top of each script's `construct()` or solver function:

* **`k_coupling` ($K$) / `k_max`:** The coupling strength between oscillators. Increasing $K$ past the critical threshold $K_c$ triggers a phase transition from random incoherence ($r \approx 0$) to collective synchronization ($r \to 1$).
* **`gamma` ($\gamma$):** The half-width at half-maximum of the Lorentzian (Cauchy) natural frequency distribution used in the $N \to \infty$ models. Sets the critical threshold at $K_c = 2\gamma$.
* **`omega_mean` ($\omega_0$) & `omega_std` ($\sigma$):** The mean and standard deviation of the Gaussian natural frequency distribution $\mathcal{N}(\omega_0, \sigma^2)$ used in the finite $N$ simulations. Larger `omega_std` means more unruly oscillators that require a stronger $K$ to lock.
* **`r0` ($r_0$):** The initial macroscopic order parameter in the infinite $N$ ODE ($0 < r_0 \le 1$). Must be strictly greater than $0$ so the solver isn't trapped on the unstable $r = 0$ equilibrium above $K_c$.
* **`n_total` / `n_oscillators` ($N$) & `n_sample` ($M$):** Total number of simulated oscillators in the ensemble and the smaller subset extracted for 3D rendering.
* **`t_max` & `num_steps`:** The total simulation time horizon and the number of discrete time snapshots passed to Manim.
* **`seeds`:** The list of random seeds used by the PRC sweeps. Each seed is an independent draw of natural frequencies and initial phases; the curves report the mean and standard deviation across them. More seeds means a tighter error band and a longer sweep.
* **`Ymax`, `kappa`, `phi_c`, `y0`:** Shape parameters of the tanh phase response curve — amplitude, steepness, horizontal offset, and vertical offset. `y0` is the important one: at `y0 = 0` the PRC is perfectly odd (symmetric), and as $y_0 \to 1$ it becomes strongly asymmetric. See [`RESULTS.md`](RESULTS.md).

---

## The Simulations

### 1. Infinite N Order Parameter Over Time (`kuramoto_ord_par_sim.py`)

* **What it shows:** Plots two scenes. The first is the time evolution of the macroscopic coherence $r(t)$ in the first quadrant as an infinite population of oscillators transitions from near-incoherence ($r_0 = 0.05$) to a locked steady state under strong coupling ($K = 4 > K_c$). The second uses modified parameters to start from an almost perfectly synchronized population ($r_0 = 0.95$) under *weak* coupling ($K = 1.5 < K_c$) and watch the coherence collapse: on the Ott–Antonsen manifold the incoherent state $r = 0$ is the stable fixed point, and $r$ relaxes to it exponentially at rate $\gamma - K/2$.
  * *A note on what this is not:* this decay is **not** Landau damping. Landau damping is a distinct phase-mixing phenomenon in the full kinetic (continuity) equation, where coherence decays even though no eigenvalue of the linearization has a negative real part. The Ott–Antonsen reduction cannot exhibit it, because it has already restricted the dynamics to a finite-dimensional invariant manifold on which the decay is an ordinary exponential approach to a stable fixed point. See Strogatz (2000) and Acebrón et al. (2005), which draw exactly this distinction.  
* **The Approach:** Uses the **Ott–Antonsen (2008) ansatz** for a Lorentzian frequency distribution, which collapses the infinite-dimensional continuity PDE into a single exact scalar ODE: $\dot{r} = (\frac{K}{2} - \gamma)r - \frac{K}{2}r^3$.
* **How to run:**
The first:
```bash
manim -pqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter

```
The second: 
```bash
manim -pqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameterIncoherence

```


### 2. 3D Rotating Ensemble & Phase Flashing (`kuramoto_3d_sync.py`)

* **What it shows:** Orbits a 3D cloud of blue spheres that flash bright yellow each time their phase passes through zero ($\theta_i \equiv 0 \pmod{2\pi}$). What starts as chaotic sparkling gradually locks into a unified, rhythmic pulse.
* **The Approach:** Simulates a large finite population ($N = 1000$) with Gaussian frequencies in $\mathcal{O}(N)$ time using the mean-field trigonometric identity $\frac{1}{N}\sum_j \sin(\theta_j - \theta_i) = R_y \cos\theta_i - R_x \sin\theta_i$. To keep the 3D scene fast and uncluttered, we slice the first $M = 35$ rows (`solution.y[:n_sample, :]`) so we track the exact same 35 oscillators across every frame.
* **How to run:** Please note that it will take a much longer time than the others to render, but is worth it. Run with -pql to render versions faster, but I still recommend the final be the higher quality rendering.
```bash
manim -pqh kuramoto_3d_sync.py Kuramoto3DSynchronization

```

* **Play around with this:** Adjust `omega_mean` to speed up or slow down the overall flashing cadence, or lower `k_coupling` to `0.5` to see the spheres flash out of sync indefinitely. For a *Gaussian* frequency distribution the threshold is $K_c = 2/(\pi g(0)) = 2\sigma\sqrt{2\pi}/\pi \approx 1.5958\sigma$, so the scene as shipped (`omega_std = 1.0`) has $K_c \approx 1.596$, while the solver's own default (`omega_std = 0.8`) would give $K_c \approx 1.277$. Note that this is *not* the Lorentzian $K_c = 2\gamma$ used by simulations 1 and 3.


### 3. Infinite N Pitchfork Bifurcation Diagram (`kuramoto_k_bifur_sim.py`)

* **What it shows:** Draws the classic steady-state phase transition curve ($r_\infty$ vs. $K$) with a dashed red marker at the critical threshold $K_c = 2\gamma$.
* **The Approach:** Duplicates `kuramoto_oa_ode` and `solve_order_parameter` from Simulation 1 (so the script stands alone) and drives them from a parameter sweep (`sweep_coupling_strength`). For each $K \in [0, 6]$, it integrates the ODE out to $t_{\max} = 120$ (long enough to overcome critical slowing down right near $K_c$) and records the final converged value `r_trajectory[-1]`. `validate_closed_form.py` checks that the two copies of the solver still agree, and that this swept curve matches the closed form $r_\infty = \sqrt{1 - 2\gamma/K}$.
* **How to run:**
```bash
manim -pqh kuramoto_k_bifur_sim.py InfiniteKuramotoBifurcation

```


* **Try this:** Change `gamma` from `1.0` to `1.5` in `construct()` to watch the critical threshold $K_c$ shift rightward to $3.0$.

### 4. Firefly PRC Bifurcation Diagram (`kuramoto_led_firesync_bifur.py`)

* **What it shows:** An $r$ vs. $K$ bifurcation diagram for $N = 100$ Gaussian oscillators coupled through a *phase response curve* instead of the usual sine, with a shaded $\pm 1$ SD band showing the spread across independent random realizations.
* **The Approach:** Takes the Peleg Lab's `make_tanh_prc` factory from `prc_simulator.py` and drives it through a vectorized $100 \times 100$ pairwise interaction matrix. Pairwise radian differences are converted into half-wrapped unit-cycle phases $\phi_{\text{eval}} \in (-0.5, 0.5]$ at each step. Because $N = 100$ carries finite-size jitter of order $\mathcal{O}(1/\sqrt{N})$, each realization averages $r(t)$ over the final 25% of its trajectory, and the sweep is then repeated over many seeds so the curve carries an honest error estimate rather than being one lucky draw.
* **Important caveat:** this is **not** a reproduction of the firefly measurements. The PRC *function* is theirs; the parameter values are ours, and the surrounding mean-field model is ours. Read [`RESULTS.md`](RESULTS.md) before citing anything from this figure.
* **How to run:**
```bash
# compute the sweep once and cache it (this is the slow part)
python kuramoto_led_firesync_bifur.py --compute

# then render as often as you like, straight from the cache
manim -pqh kuramoto_led_firesync_bifur.py LedFiresyncBifurcation
```

### 5. Does The Shape Of The Phase Response Matter? (`kuramoto_led_firesync_bifur.py`)

* **What it shows:** The same $r$ vs. $K$ sweep for three different coupling rules on one set of axes — a symmetric (odd) tanh PRC, an asymmetric tanh PRC in the regime the upstream paper's own parameter search actually explores, and plain sinusoidal Kuramoto coupling — each with its own $\pm 1$ SD band.
* **Why:** the excitation–inhibition *asymmetry* of the phase response is the whole point of the firefly paper, and it is exactly the feature a sine coupling cannot have. This scene asks whether that asymmetry changes the character of the transition. It is posed as an open question, not an answer.
* **The Approach:** all three couplings are normalized to unit peak amplitude, so that a given $K$ means the same coupling strength on every curve. Without that normalization the comparison would be meaningless — see [`RESULTS.md`](RESULTS.md).
* **How to run:**
```bash
python kuramoto_led_firesync_bifur.py --compute
manim -pqh kuramoto_led_firesync_bifur.py PRCShapeComparison
```

---

## Extension 1: How Long Does Synchronization Take?

Simulations 1&ndash;5 ask *whether* a population synchronizes. This extension asks *how long it takes*, and what artificial light at night does to that time. It is plotted rather than animated &mdash; the results are quantitative (error bars, log axes, fitted slopes) and the figures are wanted as vector PDFs, so `matplotlib` writes them straight into `figures/` and `make_figures.py` is not involved.

* **What it shows:**
  * **Part A** &mdash; time to synchronization across a log-spaced ladder of population sizes, $N = 5$ to $10^5$, with no noise. The $N \to \infty$ case is not simulated at all: the Ott&ndash;Antonsen ODE is a Bernoulli equation, so its transient and its synchronization time are both known in closed form, and the finite $N$ measurements are checked against them.
  * **Part B** &mdash; the same ladder with independent white noise on every oscillator. Noise moves the threshold to $K_c = 2(\gamma + D)$ (Sakaguchi 1988; Acebr&oacute;n et al. 2005 &sect;III eq. 23), which is quoted here rather than derived: the Ott&ndash;Antonsen manifold is not invariant under noise, so the $N \to \infty$ noisy limit needs a moment hierarchy and that is on the `extended` branch. The noisy case is measured at finite $N$ instead.
  * **Artificial light** &mdash; masking lowers the effective coupling and spurious flash cues raise the noise, and both act on the single ratio $\hat K = K_{\mathrm{eff}}/2(\gamma + D)$.
* **The headline:** synchronization time grows like $\ln N$. Small populations are *faster*, not slower, because a random incoherent start has $r_0 \approx 0.886/\sqrt N$, so a small ensemble begins much closer to synchrony by chance and skips most of the slow escape from incoherence.
* **The control parameter is $\hat K$, never $K$.** Noise raises the threshold by exactly as much as frequency spread does, so holding $K$ fixed while adding noise walks the system toward threshold and confuses "noise adds jitter" with "noise approaches the critical point." Every sweep holds $\hat K$ fixed and rescales $K$.
* **How to run:**
```bash
# compute the sweeps once and cache them (the slow part; ~16 min, timed on completion)
python sync_time.py --compute

# render figures 07, 09 and 11 straight into figures/, from the cache
python plot_sync_time.py --show
```
`python sync_time.py` alone prints the parameter set and `--time` times one run of each part. `--quick` gives `--compute` a coarse grid for a smoke test.

The mathematics, the measured numbers and the discussion are in [`RESULTS.md`](RESULTS.md#7-extension-1-how-long-synchronization-takes).

---

## Extension 2: Coherence As A Demographic Rate

Extension 1 asks *how long* a swarm takes to synchronize. It never asks what being late or weak **costs**. This extension makes coherence a rate: if finding a mate depends on a coherent display, then `r` is a per-capita birth rate, and the question becomes whether the population still exists in thirty years. It is deliberately smaller than extension 1 &mdash; no new closure, no new solver, no stochastic layer.

* **The two layers:**
  * **Phase**, on the scale of a night. Extension 1's integrator with light entering as a coupling loss, $\dot\Theta_i = \omega_i + (K-I)r\sin(\psi-\Theta_i)$, run over one 2.5-hour display window per intensity. The night-averaged coherence is the only thing that crosses between the layers.
  * **Population**, on the scale of a generation. Logistic growth whose per-capita rate is last season's coherence, $g(r) = \beta + \alpha r$ with $\alpha > 0$ and $\beta < 0$.
* **The headline:** the two thresholds are not the same. Synchrony disappears at $I_{\max} = K - K_c$; the population collapses at $I_c = K - K_c/(1 - r^{*2})$, and the gap $K_c r^{*2}/(1-r^{*2})$ is strictly positive for *every* admissible choice of the constants. There is always a band of light intensity in which the display is still visibly synchronous and the population is going extinct. Simulating real nights rather than idealized plateaux widens that band by a further 5%.
* **One effective parameter.** $K$ and $I$ enter the phase layer only through $K - I$, so a two-dimensional sweep collapses to one dimension. Three couplings are run to demonstrate it rather than to assume it.
* **The yearly map is the logistic solved, not Euler-stepped.** This is not fastidiousness: an Euler step from inside $[0, N_{\max}]$ leaves the interval exactly when $|g| > 1$, and with $g < 0$ beyond $N_{\max}$ the population *diverges in finite time* instead of going extinct. The runs here reach $|g| = 0.86$, so the margin is 16%, and the exact map removes the failure mode entirely while leaving the model untouched.
* **How to run:**
```bash
# compute all three sweeps once and cache them (~19 min, timed on completion)
python population_model.py --compute

# render figures 13, 14 and 16 straight into figures/, from the cache
python plot_population.py
```
`python population_model.py` alone prints the parameter set and the closed-form thresholds, `--demo` runs a single intensity end to end, and `--quick` gives `--compute` a coarse grid for a smoke test.

The mathematics, the measured numbers and the discussion are in [`RESULTS.md`](RESULTS.md#8-extension-2-coherence-as-a-demographic-rate).

---

## Numerical Validation

The animations are only worth as much as the numerics behind them, so the solvers are checked against exact results:

```bash
python validate_closed_form.py
```

Thirteen checks, each against an exact result. The first five cover simulations 1&ndash;5: the swept order parameter against the closed form $r_\infty = \sqrt{1 - 2\gamma/K}$, the $\mathcal{O}(N)$ mean-field shortcut against the brute-force $\mathcal{O}(N^2)$ double sum, the two duplicated copies of the solver against each other, the Gaussian threshold formula, and the grid resampling. Checks 6&ndash;10 cover extension 1: the extension's drift against the 3D scene's, the exact Bernoulli transient, the synchronization criterion recovering its own closed-form answer when fed an exact trajectory, the constructed common $r_0$ initial condition, and the stochastic integrator against $\mathrm{Var}(\theta) = 2Dt$ and the incoherent floor $\mathbb{E}[r^2] = 1/N$.

There is a second, much smaller checker:

```bash
python check_markdown_math.py
```

It reads every tracked markdown file and exits non-zero on the seven ways LaTeX in markdown is
known to break on GitHub &mdash; an inline span opening against anything but whitespace, a line
start, `(` or `**`, which is what makes `finite-$N$`, `yr$^{-1}$` and `$0.86$`&ndash;`$0.89$`
fail where `finite $N$` works; a span closing against a letter or a digit; a span crossing a line
break, which is what odd dollar parity on a line catches; the spacing macros, which render as
literal punctuation; the percent macro, which is dropped silently; single-asterisk emphasis
wrapped around math, which renders none of it; and an unescaped `|` inside math or inside a code
span in a table row, which splits the cell and quietly stops the whole table being a table. Four
rounds of rendering faults on this branch went into it, each with a cause the previous round's
check could not see, and two more rules came from repairing the `extended` branch. Every rule was
confirmed against GitHub's own renderer rather than reasoned about from the source.

Checks 11&ndash;13 cover extension 2: the yearly map against `solve_ivp` on the same ODE, including that it keeps $N$ inside $[0, N_{\max}]$ for *either* sign of $g$; the threshold identities and the exactness of the $K-I$ degeneracy; and the simulated collapse threshold against the closed-form $I_c$.

Check 13 is the only one that compares two independent codepaths with *each other* rather than against a formula, which makes it the one that would catch the two layers of extension 2 disagreeing about $K - I$. Check 11 was verified to be load-bearing rather than assumed: swapping the exact map back for an Euler step makes it fail on both of its criteria.

It exits nonzero if any tolerance is breached, and writes its results table to `data/validation_table.md`. The table and a discussion of where the numerics *do* deviate (right at the critical point) are in [`RESULTS.md`](RESULTS.md).

---

## Appendix: Commands To Generate .png Files Of Ending Frames

```bash
# general form
manim -sqh <script_name.py> <SceneClassName>
# for each scene
manim -sqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter

manim -sqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameterIncoherence

manim -sqh kuramoto_k_bifur_sim.py InfiniteKuramotoBifurcation

manim -sqh kuramoto_led_firesync_bifur.py LedFiresyncBifurcation

manim -sqh kuramoto_led_firesync_bifur.py PRCShapeComparison

manim -sqh kuramoto_3d_sync.py Kuramoto3DSynchronization
```

Manim writes these under `media/`, which is treated as scratch space and is not tracked by git. The final renders that this project ships are copied into [`figures/`](figures/) under stable filenames — Manim stamps its own output names with its version number, which would otherwise break every link here on the next upgrade.
