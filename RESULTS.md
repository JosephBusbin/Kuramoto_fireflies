# Mathematics and Results

This document is the summary of what the project computes and what came out of it.
[`README.md`](README.md) is the introduction and the operating manual; this file is the
substance. Derivations are stated rather than worked through — for the full treatment see the
sources in [`KuramotoReferences.bib`](KuramotoReferences.bib), particularly Strogatz (2000),
Acebrón et al. (2005) and Ott & Antonsen (2008).

---

## 1. The model and the order parameter

$N$ phase oscillators, each with its own natural frequency $\omega_i$ drawn from a distribution
$g(\omega)$, coupled all-to-all:

$$\dot{\theta}_i = \omega_i + \frac{K}{N}\sum_{j=1}^{N}\sin(\theta_j - \theta_i),
\qquad i = 1, \dots, N.$$

Collective behaviour is summarized by the complex order parameter

$$r e^{i\psi} = \frac{1}{N}\sum_{j=1}^{N} e^{i\theta_j},$$

so $r = 0$ means phases are scattered uniformly and $r = 1$ means they coincide. Everything
below is a statement about $r$.

Two cautions about $r$ that matter for reading the figures:

- **$r$ is not zero for a finite incoherent population.** For $N$ independent uniform phases
  $\mathbb{E}[r] \approx 0.886/\sqrt{N}$, so at $N = 100$ the incoherent state sits at
  $r \approx 0.089$, not $0$. Every threshold estimate in this project is measured against that
  floor rather than against zero.
- **$r$ measures phase alignment, not frequency locking.** A population can be partially
  entrained with $r$ well below $1$.

---

## 2. Finite $N$: the $\mathcal{O}(N)$ reduction

Evaluated literally, the coupling sum costs $\mathcal{O}(N^2)$ per time step. Writing
$R_x = \frac{1}{N}\sum_j \cos\theta_j$ and $R_y = \frac{1}{N}\sum_j \sin\theta_j$ and expanding
the sine turns it into

$$\frac{1}{N}\sum_j \sin(\theta_j - \theta_i) = R_y\cos\theta_i - R_x\sin\theta_i,$$

which costs $\mathcal{O}(N)$. This is an algebraic identity, not an approximation, which is
worth confirming rather than asserting: §5 check 2 compares the two forms directly and finds
them equal to $8.9\times10^{-16}$, i.e. floating-point noise. That is what makes the
$N = 1000$ ensemble in the 3D scene cheap enough to animate.

---

## 3. Infinite $N$: the Ott–Antonsen reduction

For a **Lorentzian** (Cauchy) frequency distribution of half-width $\gamma$ centred on
$\omega_0$,

$$g(\omega) = \frac{\gamma}{\pi\left[(\omega - \omega_0)^2 + \gamma^2\right]},$$

the Ott–Antonsen ansatz collapses the infinite-dimensional continuity equation onto a
one-dimensional invariant manifold, on which the order parameter obeys a single exact scalar
ODE:

$$\dot{r} = \left(\frac{K}{2} - \gamma\right) r - \frac{K}{2} r^3.$$

This is a supercritical pitchfork in $r$:

| | fixed points | stability |
|---|---|---|
| $K < K_c$ | $r = 0$ | stable |
| $K > K_c$ | $r = 0$, $\;r_\infty = \sqrt{1 - 2\gamma/K}$ | $r = 0$ unstable, $r_\infty$ stable |

with

$$K_c = 2\gamma, \qquad r_\infty = \sqrt{1 - \frac{2\gamma}{K}} \quad (K > K_c).$$

Near threshold $r_\infty \sim \sqrt{(K - K_c)/K_c}$ — the square-root growth characteristic of a
pitchfork, and the reason the bifurcation figure rises so steeply just past $K_c$.

### Relaxation below threshold, and what it is not

Linearizing about $r = 0$ gives growth rate $K/2 - \gamma$. For $K < K_c$ this is negative, so a
coherent initial condition decays **exponentially at rate $\gamma - K/2$** to the incoherent
state. The second scene of simulation 1 shows exactly this: $K = 1.5$, $\gamma = 1$, so
$r$ decays at rate $0.25$ from $r_0 = 0.95$.

This decay is **not Landau damping**, and an earlier version of this project's documentation
mislabelled it as such. Landau damping is a phase-mixing phenomenon in the full kinetic
equation, in which coherence decays even though the linearization has no eigenvalue with
negative real part — the decay comes from continuous-spectrum mixing rather than from a stable
eigenvalue. The Ott–Antonsen reduction **cannot** exhibit it, because it has already restricted
the dynamics to a finite-dimensional invariant manifold on which the approach to $r = 0$ is an
ordinary exponential. Acebrón et al. (2005) and Strogatz (2000) draw the distinction carefully;
seeing genuine Landau damping requires working with the continuity equation itself.

---

## 4. The Gaussian threshold is a different number

Simulations 1 and 3 use a Lorentzian, where $K_c = 2\gamma$. The 3D ensemble (simulation 2) and
the phase-response sweeps use a **Gaussian** spread, and the threshold is not the same formula.
In general $K_c = 2/(\pi g(0))$, so for $g$ Gaussian with standard deviation $\sigma$:

$$K_c = \frac{2}{\pi g(0)} = \frac{2\sigma\sqrt{2\pi}}{\pi} \approx 1.5958\,\sigma.$$

| $\sigma$ | $K_c$ |
|---|---|
| $0.8$ (the solver's default) | $1.277$ |
| $1.0$ (**what the 3D scene actually runs**) | $1.596$ |
| $1.5$ | $2.394$ |

The distinction is easy to get wrong — an earlier version of the README quoted $1.28$ for a
scene that runs at $\sigma = 1.0$, i.e. it reported the threshold for a population the scene
does not simulate. §5 check 4 now verifies the formula and then confirms it by simulation,
which is what caught it.

---

## 5. Numerical validation against closed forms

This is the part worth dwelling on: wherever an exact answer exists, the code is checked
against it. [`validate_closed_form.py`](validate_closed_form.py) runs five independent checks
and exits non-zero if any tolerance is breached, so it doubles as a regression test.

```bash
python validate_closed_form.py
```

The full generated table lives at [`data/validation_table.md`](data/validation_table.md). The
headline numbers:

| check | what it compares | worst error |
|---|---|---|
| 1 | swept $r_\infty$ vs. $\sqrt{1 - 2\gamma/K}$, away from $K_c$ | $6.6\times10^{-4}$ |
| 1 | the same, within $0.15$ of $K_c$ | $3.8\times10^{-2}$ |
| 2 | $\mathcal{O}(N)$ coupling vs. $\mathcal{O}(N^2)$ double sum | $8.9\times10^{-16}$ |
| 3 | the two duplicated copies of the solver | $0$ (exactly) |
| 4 | $2/(\pi g(0))$ vs. $2\sigma\sqrt{2\pi}/\pi$ | $0$ (exactly) |
| 5 | $N = 200$ phases at $K = 0$ vs. $\theta_i(0) + \omega_i t$ | $6.4\times10^{-13}$ rad |

Checks 2, 3 and 5 are exact identities and come out at machine precision. Check 1 is the
interesting one.

### Where the numerics genuinely deviate, and why

Away from the critical point the swept curve tracks the closed form to about four decimal
places. Immediately above $K_c$ it does not:

| $K$ | numeric $r_\infty$ | exact $r_\infty$ | abs. error |
|---|---|---|---|
| $1.975$ | $0.002182$ | $0.000000$ | $2.2\times10^{-3}$ |
| $\mathbf{2.051}$ | $\mathbf{0.125650}$ | $\mathbf{0.157135}$ | $\mathbf{3.2\times10^{-2}}$ |
| $2.127$ | $0.243948$ | $0.243975$ | $2.7\times10^{-5}$ |
| $2.506$ | $0.449405$ | $0.449467$ | $6.1\times10^{-5}$ |

($\gamma = 1$, so $K_c = 2$.) The error spikes by three orders of magnitude in a single grid
cell and then recovers. This is **critical slowing down**, not a solver defect: the linear
growth rate just above threshold is $K/2 - \gamma \to 0^+$, so a trajectory launched from
$r_0 = 0.01$ has not finished converging within $t_{\max} = 120$. The sweep is reporting
$r(120)$, which is genuinely still climbing, rather than $r_\infty$.

This is worth stating plainly because it is a real limitation of reading a bifurcation diagram
off finite-time integrations, and because the fix is specific: integrate longer near $K_c$.
Tightening solver tolerances does nothing, because the error is not a discretization error.
The validator encodes this understanding by holding the near-threshold window to a separate,
explicitly looser tolerance rather than quietly loosening the global one.

---

## 6. The phase-response experiment

### 6.1 What is borrowed and what is not

The tanh phase-response functions in
[`kuramoto_led_firesync_bifur.py`](kuramoto_led_firesync_bifur.py) — `wrap1`, `wrap_half`,
`_alpha`, `R_tanh_step`, `Z_from_R`, `make_tanh_prc` — are taken verbatim from
[`peleg-lab/led_firesync`](https://github.com/peleg-lab/led_firesync/blob/master/simulation/prc_simulator.py)
(Martin, Nechyporenko, Jayaram & Peleg, 2026). They are not our work.

Three things about how we use them need stating, because each one weakens any claim that this
reproduces the firefly measurements.

**Upstream these parameters have no defaults.** `make_tanh_prc(Ymax, kappa, phi_c, y0, ...)`
requires all four from the caller, and upstream's own parameter search explores

$$\kappa \in \{6, 10, 14\}, \quad \phi_c \in \{-0.05, -0.02, 0, 0.02, 0.05\},
\quad Y_{\max} \in \{0.30, 0.50, 0.80\}, \quad y_0 \in \{0.96, 0.98, 1.00\}.$$

This project's original values, $Y_{\max} = 0.25$, $\kappa = 5$, $\phi_c = 0$, $y_0 = 0$, lie
outside that grid on three of four axes, and $y_0 = 0$ is far outside a range whose minimum is
$0.96$. They are a choice, not a fit.

**$y_0 = 0$ switches off the asymmetry.** This is the consequential one. Measuring the resulting
$Z(\phi)$ on a fine grid over $(-0.5, 0.5)$:

| parameters | $Z(0)$ | $\max_\phi\lvert Z(\phi)+Z(-\phi)\rvert$ | jump at $\phi = \pm 0.5$ |
|---|---|---|---|
| **this project, original** $Y_{\max}=0.25,\ \kappa=5,\ \phi_c=0,\ y_0=0$ | $+0.0000$ | $\mathbf{0.0000}$ | $\mathbf{0.5000}$ |
| upstream grid $Y_{\max}=0.50,\ \kappa=10,\ \phi_c=0,\ y_0=0.98$ | $-0.4900$ | $0.9801$ | $0.0000$ |
| upstream grid $Y_{\max}=0.30,\ \kappa=6,\ \phi_c=-0.02,\ y_0=0.96$ | $+0.2745$ | $0.5495$ | $0.0000$ |
| upstream grid $Y_{\max}=0.80,\ \kappa=14,\ \phi_c=0.05,\ y_0=1.00$ | $-0.3165$ | $0.8916$ | $0.0000$ |

A second column of exactly $0.0000$ means $Z(-\phi) = -Z(\phi)$: the curve is **perfectly odd**.
Odd is precisely the case with no excitation–inhibition asymmetry — which is the effect the
upstream paper is named after. Setting $y_0 = 0$ therefore removes the feature that motivated
using their PRC in the first place.

It also moves a discontinuity. $Z$ has a jump of size $2Y_{\max}$ wherever `wrap1` wraps. At
$y_0 \approx 1$ that jump sits at $\phi \approx 0$, where it has a clean physical reading — a
flash arriving just *before* versus just *after* your own has an opposite effect. At $y_0 = 0$
the jump relocates to $\phi = \pm 0.5$, the antipode, where it has no such interpretation. The
two regimes are not variations on each other; they are qualitatively different couplings.

**The surrounding model is ours, not theirs.** Upstream is an **event-driven single
oscillator**: one firefly driven by discrete LED onsets, with $Z$ applied as an additive phase
jump at each onset (`phi_post = phi + dphi`), free-running between events, and periods sampled
from empirical data. There is no pairwise coupling and no ODE solver anywhere in it. What this
project builds is an all-to-all continuous-time mean-field ensemble. Only the PRC function
crosses over.

So this is not a replication. It is a question asked with a borrowed function, which is the
spirit the rest of this section is written in.

### 6.2 A latent bug the asymmetric case exposed

The pairwise coupling term averaged $Z$ over **all** $N$ oscillators, the self-term $j = i$
included. At $y_0 = 0$ that term is $Z(0) = 0$ exactly, so it did no harm and was invisible.
At any realistic $y_0$ it is $Z(0) \approx \pm 0.3\text{–}0.5$, and it injects a uniform
spurious frequency offset into every oscillator. The self-term is now excluded and the average
is over $N - 1$ neighbours. Worth recording as a reminder that a term which vanishes in a
special case is not the same as a term that is correct.

### 6.3 Threshold estimation without a magic number

The original criterion was *the first $K$ with $r > 0.25$*. That works, but $0.25$ is
unexplained: at $N = 100$ the incoherent floor is already $\approx 0.089$, so $0.25$ simply
means "comfortably above the noise".

The criterion is now stated and measured. The floor is taken from the sweep's own $K = 0$ point,
and $K_c$ is the first $K$ whose mean $r$ exceeds $\text{floor} + 3\,\text{SD}$, linearly
interpolated between grid points. It remains an estimate of where coherence becomes detectable
above finite-size noise, not an exact bifurcation point, and the figures say so.

The floor itself is a small independent confirmation that the setup is sound. Measured over 10
seeds at $K = 0$, $N = 100$, the tail-averaged order parameter comes out at

$$r_{\text{floor}} = 0.0893 \pm 0.0372,$$

against the prediction $0.886/\sqrt{N} = 0.0886$ — agreement to three decimal places. It is
identical across all four coupling rules, as it must be, since at $K = 0$ there is no coupling
left for them to differ by. The resulting threshold is
$0.0893 + 3(0.0372) = 0.201$, which lands near the old hand-picked $0.25$ — the original number
was a reasonable guess, it simply was not derived from anything.

Applying it to the cached sweeps:

| coupling | $K_c$ estimate | max $r$ reached |
|---|---|---|
| physical PRC ($2\pi K$ scaling) | $0.508$ | $0.993$ |
| symmetric PRC, normalized | $0.800$ | $0.968$ |
| sine, normalized | $0.685$ | $0.980$ |
| **asymmetric PRC, normalized** | **none detected** | **$0.094$** |

### 6.4 Does the shape of the phase response matter?

This is the question worth asking, and the one the comparison scene is built for. Three coupling
rules, all **normalized to unit peak amplitude** so that a given $K$ means the same coupling
strength in each case:

1. the symmetric (odd) PRC, $y_0 = 0$;
2. an asymmetric PRC in upstream's own regime, $y_0 = 0.98$, $\kappa = 10$, $Y_{\max} = 0.50$;
3. plain sinusoidal Kuramoto coupling.

The normalization is a choice and it is load-bearing. The PRC enters the physical model as
$2\pi K\langle Z\rangle$, which is dimensionally sensible — $Z$ is a phase shift in cycles, $K$
is an interaction rate — but $\lvert Z\rvert \le Y_{\max}$, so comparing a PRC against a sine at
equal $K$ would silently compare different coupling strengths. Dividing each rule by its own
sup-norm fixes that. Note that normalizing instead by the **first Fourier sine coefficient**
would align the thresholds by construction and hide the very effect we are looking for, which is
why it was not used.

The result is stark. At matched peak amplitude, the symmetric PRC and the sine coupling both
synchronize, while **the asymmetric PRC does not synchronize at all.** Mean $\pm$ 1 SD over 10
independent realizations:

| $K$ | symmetric PRC | asymmetric PRC | sine |
|---|---|---|---|
| $0.00$ | $0.089 \pm 0.037$ | $0.089 \pm 0.037$ | $0.089 \pm 0.037$ |
| $0.79$ | $0.190 \pm 0.087$ | $0.087 \pm 0.037$ | $0.249 \pm 0.121$ |
| $1.58$ | $0.825 \pm 0.040$ | $0.086 \pm 0.036$ | $0.900 \pm 0.026$ |
| $2.37$ | $0.943 \pm 0.012$ | $0.091 \pm 0.039$ | $0.967 \pm 0.006$ |
| $3.00$ | $0.968 \pm 0.006$ | $0.094 \pm 0.042$ | $0.980 \pm 0.003$ |

The symmetric PRC and the sine track each other closely and both saturate near $r = 1$. The
asymmetric PRC never leaves the finite-size noise floor — its maximum over the whole sweep is
$0.094$, against a floor of $0.089$. Probing well past the plotted range, at $K = 3, 5, 8, 12$
over independent seeds, it stays within $0.06$–$0.23$: a $4\times$ wider coupling range than the
figure shows, still with no transition.

**The normalization checks out against theory.** This matters, because if the peak-amplitude
normalization were wrong by a constant factor the whole comparison would be meaningless. The
normalized sine coupling reduces to standard Kuramoto, for which §4 predicts
$K_c = 2\sigma\sqrt{2\pi}/\pi = 0.957$ at this project's $\sigma = 0.6$. Reading the measured
sine curve at multiples of that prediction:

| $K/K_c$ | $0.5$ | $0.8$ | $1.0$ | $1.5$ | $2.0$ | $3.0$ |
|---|---|---|---|---|---|---|
| sine $r$ | $0.151$ | $0.238$ | $0.420$ | $0.865$ | $0.944$ | $0.978$ |

The rise is centred on the predicted threshold — $r$ is still near the floor at half $K_c$, climbing
steeply through $K_c$ itself, and saturated by $1.5\,K_c$. A wrong normalization would have shifted
this. Note also that the detectability estimate for the sine, $K_c \approx 0.685$, comes in *below*
the asymptotic $0.957$; that is the expected finite-$N$ smearing, where partial coherence becomes
measurable before the true transition, and a reminder that the $K_c$ column above is a
detectability threshold rather than a bifurcation point.

The error bands are worth reading too. They are widest exactly where the transition happens
($\pm 0.12$ for the sine at $K = 0.79$) and tightest once synchronized ($\pm 0.003$ at
$K = 3$), which is the expected signature of a finite population near a critical point. It also
settles a numerical question: the seed-to-seed spread near threshold is roughly $4\times$ larger
than the step-size sensitivity discussed in §6.5, so the realization-to-realization variation —
not the integrator — is what limits how sharply the threshold can be located here.

That is a genuinely interesting negative result, and the honest reading is a question rather
than a conclusion: **is the asymmetry suppressing synchronization, or is the continuous-time
mean-field model simply the wrong frame for an asymmetric PRC?** There is a concrete reason to
suspect the latter. Upstream's asymmetric $Z$ carries its discontinuity at $\phi \approx 0$ and
is applied at *discrete flash events*; averaging such a function continuously over all pairs
smears exactly the near-zero structure that makes it work. A pulse-coupled, event-driven model
might synchronize where this one cannot.

Settling that is out of scope here, and deliberately so. Resolving it would need upstream's
fitted parameters — which live in `simulation/all_tanh_prc_params_scores_histograms.csv`, a file
large enough that we were unable to retrieve it — together with an event-driven integrator
rather than a mean-field ODE. See §9.

### 6.5 Why the sweep is cached, and why it is slower than it looks

The sweep is $4$ coupling rules $\times$ $10$ seeds $\times$ $20$–$25$ coupling values, i.e. 850
integrations of a $100$-oscillator system with an $N \times N$ coupling evaluation per
right-hand-side call. That is why it is computed once by `--compute` and cached to
`data/firesync_sweep.npz` rather than recomputed inside `construct()` on every render.

The per-solve cost is **heavy-tailed**, which is worth flagging because it makes the total
runtime hard to predict from spot checks. A typical solve takes about $0.25$ s, but individual
$(K, \text{seed})$ combinations near the transition take more than ten times that — the
asymmetric PRC at $K = 1$ was measured at $3.2$ s, with the adaptive solver emitting $4\times$
as many steps as usual. The cause is the jump discontinuity in $Z$: RK45's error controller has
no good step size across a discontinuity, so it repeatedly rejects and retries wherever pairwise
phase differences happen to concentrate near the jump. Estimating the sweep's cost from a handful
of sample points therefore underestimates it badly, by roughly an order of magnitude in our case.

Two things were tried and rejected on measurement rather than principle:

- **Fixed-step RK4**, on the theory that removing step rejection would help. It is $20\times$
  *slower* at comparable accuracy, because it has to use a small step everywhere rather than only
  near the discontinuity.
- **A Fourier-truncated coupling**, generalizing the $\mathcal{O}(N)$ trick of §2 to replace the
  $\mathcal{O}(N^2)$ matrix with $\mathcal{O}(NM)$ harmonics. This fails for a principled reason:
  $Z$ genuinely has a jump, so its Fourier coefficients decay only as $1/m$ and the truncation
  rings. Even at $M = 128$ harmonics the relative error in the right-hand side was still $18\%$,
  for no speed advantage over the direct matrix. Gibbs phenomenon, behaving exactly as advertised.

---

## 7. Environment hazard: activate the environment

Worth recording, because it stopped the project running at all, cost real time, and was
**misdiagnosed twice before the actual cause turned up**.

### The symptom

Any script touching a real matrix product died instantly, with no Python traceback and no error
message — just a dead interpreter. It looked like a segfault deep inside a compiled extension,
and it struck in two apparently unrelated places:

* `scipy.integrate.solve_ivp`, but only when asked for an interpolated output grid
  (`t_eval=...` or `dense_output=True`) **and** only for systems of dimension $\ge 2$. The
  scalar Ott–Antonsen ODE was fine, which made the failure look intermittent.
* Manim's cairo renderer, part-way through the first animation, for a scene as trivial as
  drawing a circle, with no scipy involved at all.

### The cause

Neither library is at fault, and neither is the Python version. The Windows Application event
log recorded the exception code as **`0xC06D007F`**, which is not a general access violation but
the specific MSVC *delay-load failure* code (`ERROR_MOD_NOT_FOUND`): a DLL that could not be
found.

This environment's BLAS is MKL. MKL's default threading layer, `mkl_intel_thread.3.dll`,
delay-loads the Intel OpenMP runtime `libiomp5md.dll` **on the first BLAS call rather than at
import time**. That DLL lives in `<env>/Library/bin`, which is placed on `PATH` by
`conda activate` — and by nothing else.

The scripts were being run as `<env>/python.exe script.py`, by absolute path, without activating
the environment. numpy and scipy therefore imported cleanly, elementwise arithmetic worked, and
the process died the instant anything dispatched a genuine `gemm`. That is exactly the observed
pattern:

* `solve_ivp`'s dense-output interpolant forms $K^{\mathsf{T}}P$, a matrix–matrix product, so
  it dies at dimension $\ge 2$ and survives at $n = 1$, where no `gemm` is dispatched.
* Manim's renderer hits BLAS through its own transform machinery during the first animation.

Reduced to one line, inside the unactivated environment:

```python
import numpy as np
np.random.rand(7, 7) @ np.random.rand(7, 7)   # interpreter dies, 0xC06D007F
```

and the dispatch can be confirmed directly:

| setting | result |
|---|---|
| `MKL_THREADING_LAYER` unset (default: `INTEL`) | **crashes** |
| `MKL_THREADING_LAYER=INTEL` | **crashes** |
| `MKL_THREADING_LAYER=SEQUENTIAL` | works |
| `MKL_THREADING_LAYER=TBB` | works |
| `<env>/Library/bin` prepended to `PATH` | works |

`MKL_ENABLE_INSTRUCTIONS` makes no difference at any value, ruling out the CPU-kernel dispatch;
only the threading layer matters.

### What was wrong in the first diagnosis, and why it is recorded here

The original reading of this was "scipy's interpolation and manim's renderer are both broken on
the Python 3.14 binary stack", and `environment.yml` was given a `python <3.14` pin on that
basis. **That was wrong on every count.** Python 3.14.10 with numpy 2.5.4, scipy 1.18.1 and
manim 0.22.1 renders all six scenes without complaint once the environment is activated; the pin
has been removed. A second guess, that an antivirus engine was quarantining a DLL, was also
wrong — the DLL was present the whole time, merely unreachable.

Two things made this hard to see, and both are worth knowing about in general:

1. **A delay-load failure is not reported where it happens.** The crash surfaces at the first
   BLAS call, arbitrarily far from the import that set it up, and the process dies without
   raising anything Python can catch or print.
2. **Running an interpreter by absolute path is not equivalent to activating its environment.**
   On Windows the difference is `PATH`, and therefore the DLL search path. Everything that does
   not need those DLLs behaves identically, so the setup looks correct right up until it is not.

The tell is an exit with **no traceback at all**. A Python-level bug leaves a traceback; a
missing DLL leaves the Windows event log. Check `Get-WinEvent` before theorising.

### Consequence for this project

None, in the end — no project code was ever at fault. The scripts do still integrate adaptively
and resample onto a uniform grid with `np.interp` rather than handing scipy a `t_eval` grid. That
was originally introduced as a workaround for the imagined scipy bug, and has been kept on its
own merits: the interpolation step is explicit rather than hidden in the solver, and `max_step`
then becomes an honest accuracy/cost control, which §6.5 relies on for the PRC sweep. Check 5 of
the validator measures the resulting sampling error at $6.4	imes10^{-13}$ rad.

---

## 8. Figures

Rendered output is tracked in [`figures/`](figures/), copied there from Manim's scratch
directory by [`make_figures.py`](make_figures.py) under stable filenames:

```bash
python make_figures.py --check   # report what is missing or stale
python make_figures.py           # copy the current renders into figures/
```

`make_figures.py` refuses to copy a render that is older than the script which produced it. That
guard matters here rather than being housekeeping: the PRC scenes changed model *and* changed
what the $K$ axis means, so an older render carrying the same scene name is not merely out of
date, it is wrong. Every figure in `figures/` was rendered against the code as it stands in
this revision.

| figure | scene |
|---|---|
| `01_order_parameter_sync` | $r(t)$ rising to the coherent state, $K = 4 > K_c$ |
| `02_order_parameter_decay` | $r(t)$ decaying from $r_0 = 0.95$, $K = 1.5 < K_c$ |
| `03_ensemble_3d` | $N = 1000$ Gaussian ensemble, 35 tracked oscillators flashing |
| `04_pitchfork_bifurcation` | $r_\infty$ vs. $K$ with $K_c = 2\gamma$ marked |
| `05_prc_bifurcation` | PRC sweep, mean over seeds with $\pm 1$ SD band |
| `06_prc_shape_comparison` | symmetric PRC vs. asymmetric PRC vs. sine |

---

## 9. Limitations and future directions

**What this project establishes.** The Ott–Antonsen reduction and its closed-form steady state,
verified numerically; the $\mathcal{O}(N)$ mean-field identity, verified exactly; the Lorentzian
and Gaussian thresholds, verified by formula and by simulation; and a finite-$N$ PRC sweep with
honest error bars.

**What it does not.** It does not reproduce any firefly measurement, and it does not settle
whether phase-response asymmetry helps or hinders synchronization.

Open directions, roughly in order of how much they would add:

1. **Event-driven coupling.** The negative result in §6.4 is most likely a statement about
   mean-field continuous coupling rather than about asymmetry. A pulse-coupled integrator, with
   $Z$ applied at discrete flash events as upstream does, is the right test and would make the
   comparison meaningful.
2. **Upstream's fitted parameters.** Everything in §6 uses chosen parameters. Reading the fitted
   values out of `all_tanh_prc_params_scores_histograms.csv` would let the sweep be run at
   parameters that actually describe *Photuris frontalis*.
3. **Finite-size scaling.** Sweep $N$ and check that the apparent threshold converges, and that
   the incoherent floor really falls as $0.886/\sqrt{N}$.
4. **Noise.** Adding a diffusion term $D$ regularizes the continuous spectrum and is the setting
   in which the stability results cited here are cleanest (Crawford 1994; Strogatz 2000).
5. **Bimodal and non-unimodal $g(\omega)$**, where the pitchfork is no longer the whole story.
6. **Beyond all-to-all coupling** — fireflies see neighbours, not the entire population.

---

## 10. References

All sources are in [`KuramotoReferences.bib`](KuramotoReferences.bib). The ones this document
leans on most:

- Strogatz, *From Kuramoto to Crawford* (2000) — the review that frames the stability questions.
- Acebrón et al., *The Kuramoto model: a simple paradigm for synchronization phenomena* (2005) —
  the theoretical baseline, including the Landau damping distinction in §3.
- Ott & Antonsen (2008) — the exact continuum reduction used throughout.
- Strogatz, *Nonlinear Dynamics and Chaos*, 3rd ed. (2024), ch. 14.
- Martin, Nechyporenko, Jayaram & Peleg (2026) and the accompanying
  [`led_firesync`](https://github.com/peleg-lab/led_firesync) code — source of the PRC functions
  in §6.
