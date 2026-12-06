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
against it. [`validate_closed_form.py`](validate_closed_form.py) runs sixteen independent
checks and exits non-zero if any tolerance is breached, so it doubles as a regression
test. Checks 1&ndash;5 cover the three models of §§1&ndash;6; checks 6&ndash;13 were
added with extension 1 (§7) and checks 14&ndash;16 with extension 2 (§8).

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
| 6 | the extension's drift vs. `kuramoto_3d_sync`'s | $0$ (exactly) |
| 7 | integrated $r(t)$ vs. the exact Bernoulli transient | $7.2\times10^{-6}$ |
| 8 | the $(m,h)$ criterion vs. the inverted $t_\epsilon$ | $3.6\times10^{-4}$ rel. |
| 9 | the constructed common-$r_0$ start vs. its target | $2.2\times10^{-16}$ |
| 10 | hierarchy vs. von Mises $I_n(\kappa)/I_0(\kappa)$, mode by mode | $2.6\times10^{-12}$ |
| 11 | halving $M$ or $N_\omega$; the $\tan$ quadrature | $4.6\times10^{-6}$; $2.2\times10^{-16}$ |
| 12 | Euler&ndash;Maruyama vs. $\mathrm{Var}\,\theta = 2Dt$ and $\mathbb{E}[r^2] = 1/N$ | $5.7\times10^{-3}$ rel. |
| 13 | finite-$N$ ensemble vs. infinite-$N$ hierarchy | $1.2\times10^{-2}$ rel. |
| 14 | the yearly map vs. `solve_ivp` on the same ODE | $3.8\times10^{-12}$ rel. |
| 15 | the $I_c$, $I_{\max}$ identities; the $K-I$ drift degeneracy | $4.7\times10^{-16}$; $1.4\times10^{-17}$ |
| 16 | simulated collapse threshold vs. the closed-form $I_c$ | $0.014$ in $I/I_{\max}$ |

Checks 2, 3, 5, 6, 9 and 15 are exact identities and come out at machine precision, as
does check 10 above threshold. Checks 12, 13 and 16 are the loosest because both sides
carry sampling noise: check 13 compares a $5000$-oscillator stochastic ensemble against a
continuum solution, so agreement to one percent is the expected outcome rather than a weak
one. Checks 13 and 16 are also the only ones that test two codepaths against each other
rather than against theory, which is what would catch a normalization mismatch between the
two halves of §7.4 that the results compare, or between the two layers of §8.

Check 14 is the load-bearing one for extension 2, and it was verified to be so rather than
assumed: swapping the exact yearly map for an Euler step of the same ODE makes it fail on
both of its criteria &mdash; $20$ relative error against `solve_ivp`, and escape from
$[0,N_{\max}]$ at $|g| = 2$. Check 16 was tightened after the fact for the opposite reason.
As first written it asserted $g \le 0$ at $I = 0.5\,I_{\max}$, which measures
$-0.0029$ against a three-seed standard error of $0.012$ &mdash; a quarter of a standard
error from failing on seed luck alone. It now reports the interpolated crossing against a
tolerance set from the finite-$N$ shift §8.6 measures. Check 1 is the interesting one.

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
rather than a mean-field ODE. See §11.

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

## 7. Extension 1: how long synchronization takes

Sections 1&ndash;6 answer *whether* a population synchronizes. This section asks *how long it
takes*, how that time scales with the size of the population, what independent phase noise does
to it, and at what level of artificial light at night the answer stops mattering. Three new
files: [`sync_time.py`](sync_time.py) for the finite-$N$ measurements,
[`noisy_mean_field.py`](noisy_mean_field.py) for the infinite-$N$ noisy case, and
[`plot_sync_time.py`](plot_sync_time.py) for figures 07&ndash;12. Both sweeps cache to `data/`,
as in §6.5.

```bash
python sync_time.py --compute          # writes data/sync_time.npz
python noisy_mean_field.py --compute   # writes data/noisy_mean_field.npz
python plot_sync_time.py --show        # figures 07-12, no re-solve
```

Both caching steps report their own elapsed time and record it in the cache metadata; the
sweep above took $16.1$ min on the machine used here, and the hierarchy is the slower of
the two. Plotting re-reads the caches and never re-solves.

### 7.1 Putting a clock on it

Everything above is dimensionless. To ask how long synchronization takes, the model needs a unit,
so the parameters are set from *Photinus carolinus*, the synchronous firefly of the southern
Appalachians, whose flash bursts repeat about every $12$ s:

| quantity | value | where it comes from |
|---|---|---|
| burst period $T$ | $12$ s | *P. carolinus* field observation |
| $\omega_0 = 2\pi/T$ | $0.5236$ rad/s | definition |
| $\gamma$ | $0.05236$ rad/s $= 0.1\,\omega_0$ | a stated $10\%$ spread in period, **not** a measurement |
| $K_c = 2(\gamma + D)$ | $0.10472$ rad/s at $D=0$ | §3, shifted by noise &mdash; see §7.4 |
| $\hat K = K_{\mathrm{eff}}/K_c$ | $2$ for the main ladder | the one control parameter |
| $\tau = 1/(K - K_c)$ | $9.549$ s $= 0.80$ burst periods | relaxation time at $\hat K = 2$ |
| nightly display window | $2.5$ h $= 150$ min | the biological deadline |

$\gamma$ is an assumption, not data, and every result below that is quoted in seconds inherits
that assumption. Results quoted in units of $\tau$ do not.

### 7.2 The infinite-$N$ case is solved, not simulated

On the Ott&ndash;Antonsen manifold $\dot r = \lambda r - (K/2)r^3$ with $\lambda = (K-K_c)/2$ is a
Bernoulli equation. The substitution $u = r^{-2}$ linearizes it, giving the exact transient

$$r(t) = \frac{r_0\,r_\infty}{\sqrt{r_0^2 + (r_\infty^2 - r_0^2)\,e^{-2\lambda t}}},
\qquad r_\infty = \sqrt{1 - 1/\hat K},$$

and inverting it gives the time to reach $r = (1-\epsilon)r_\infty$:

$$t_\epsilon = \frac{1}{2\lambda}\,
\ln\!\left[\frac{r_\infty^2/r_0^2 - 1}{(1-\epsilon)^{-2} - 1}\right].$$

So the infinite-$N$ case needs no solver at all, and becomes the benchmark the finite-$N$
measurements are judged against. The algebraic form above is used in preference to the textbook
$r_\infty\big(1 + (r_\infty^2/r_0^2 - 1)e^{-2\lambda t}\big)^{-1/2}$ because the latter overflows
in floating point for the small $r_0$ this study needs.

### 7.3 The headline: synchronization gets *slower* as the population grows

![time to synchronize against population size](figures/07_sync_time_lnN.png)

The initial expectation was the opposite &mdash; more oscillators, more coupling, faster
agreement. It is wrong, and the reason is the initial condition. $N$ phases drawn at random are
not perfectly incoherent: they have an expected order parameter
$\mathbb{E}[r] = \Gamma(3/2)/\sqrt{N} \approx 0.886/\sqrt{N}$, so a small ensemble *starts*
closer to synchrony and skips the slow exponential escape from $r \approx 0$. At $\hat K = 2$,
from a random start, with $m = 3$, $h = 5$:

| $N$ | $t_{\mathrm{sync}}$ (s) | closed form (s) | $\epsilon_{\mathrm{eff}}$ | censored | control $t_{\mathrm{sync}}$ (s) | control closed form (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 22.8 | &mdash; | 0.522 | 0.55 | 27.8 | 39.8 |
| 10 | 13.4 | 8.3 | 0.445 | 0.23 | 22.0 | 44.1 |
| 20 | 29.2 | 20.4 | 0.352 | 0.07 | 28.5 | 47.2 |
| 50 | 41.7 | 38.6 | 0.195 | 0.03 | 42.7 | 55.3 |
| 100 | 46.0 | 50.0 | 0.134 | 0.05 | 64.2 | 60.6 |
| 200 | 59.4 | 60.6 | 0.096 | 0.05 | 70.9 | 66.0 |
| 500 | 74.5 | 74.7 | 0.058 | 0.00 | 66.6 | 70.0 |
| 1000 | 80.7 | 84.2 | 0.044 | 0.00 | 72.3 | 72.2 |
| 2000 | 88.6 | 93.9 | 0.033 | 0.00 | 86.4 | 76.8 |
| 5000 | 115.7 | 108.3 | 0.018 | 0.00 | 92.2 | 81.8 |
| 10000 | 119.0 | 117.3 | 0.014 | 0.00 | 92.2 | 83.9 |
| 100000 | 136.9 | 142.8 | 0.010 | 0.00 | 87.1 | 87.8 |

Fitted over the ladder, the random-start slope is $13.65$ s per unit $\ln N$, or $1.43\,\tau$.

The predicted slope is $\tfrac32\tau$, and the $\tfrac32$ is worth spelling out because the
obvious guess is $1$. Two things shrink as $N^{-1/2}$, not one. Substituting
$r_0 \propto N^{-1/2}$ into $t_\epsilon$ contributes $\tau\ln N$; but the tolerance is
self-calibrating &mdash; the band is $m\hat\sigma_\infty$ and the finite-$N$ fluctuations
$\hat\sigma_\infty$ also fall as $N^{-1/2}$ &mdash; so $\epsilon \propto N^{-1/2}$ contributes a
further $\tfrac12\tau\ln N$. A larger population is asked to meet a stricter target, and
$\tfrac32\tau = 14.32$ s.

The measured $1.43\,\tau$ falls a little short of $1.5\,\tau$ for a reason visible in the
$\epsilon_{\mathrm{eff}}$ column: the band is $\max(m\hat\sigma_\infty,\ 0.01\,\hat r_\infty)$,
and past $N \approx 10^4$ the $1\%$ floor takes over, so $\epsilon$ stops shrinking and the curve
flattens at the top. The $\tfrac32$ is the slope of the unfloored law.

The constructed-$r_0$ control is the check on that argument. Holding $r_0 = 0.05$ fixed at every
$N$ removes the first mechanism and leaves only the tolerance, so the predicted slope is
$\tfrac12\tau = 4.77$ s; measured, $5.69$ s $= 0.60\,\tau$. From $N = 500$ to $N = 10^5$ the
control climbs by $21$ s where the random start climbs by $62$ s, over the same two and a half
decades. The decomposition holds in the right direction and roughly the right proportion: the
predicted split between the two mechanisms is $2\!:\!1$, and the measured slopes give
$1.43\,\tau$ against $0.60\,\tau$, nearer $3\!:\!2$. The two deviations run in opposite
directions &mdash; the random slope falls short of $1.5\,\tau$, the control overshoots
$0.5\,\tau$ &mdash; so they are not one common cause. The shortfall is the $\epsilon$ floor,
visible in the table. The overshoot is not explained here: between $N = 2000$ and $N = 10^4$
the control's measured times run $8$&ndash;$10$ s above its own closed form before closing to
within a second again at $N = 10^5$, which is a finite-$N$ effect the infinite-$N$ benchmark
has no term for.

Against the closed form, agreement is close everywhere the measurement is resolvable &mdash;
within a few percent from $N = 100$ to $N = 10^5$, which is three decades. The infinite-$N$
solution of §7.2, evaluated at each case's own $r_0$ and $\epsilon$, predicts finite-$N$
synchronization times. In absolute terms, $N = 10^4$ fireflies at $\hat K = 2$ synchronize in
$119$ s, about $2$ minutes, or $1.3\%$ of the night.

### 7.4 Noise does not add a mechanism; it moves the threshold

![collapse test](figures/08_sync_time_collapse.png)

Adding independent white noise of strength $D$ to each oscillator (Acebrón et al. 2005, Eq. 23)
shifts the threshold to $K_c = 2(\gamma + D)$. Holding $\hat K = 2$ fixed while raising $D$
therefore *raises* $K$, and the left panel shows the consequence: at $N = 10^5$ the measured
synchronization time falls from $139$ s to $44$ s as $D$ goes from $0$ to $2\gamma$. Noisier
populations synchronize faster, in seconds.

This is a trap, not a finding. The question "does noise slow synchronization down?" has no answer
until one says what is being held fixed. Rescaling by each system's own relaxation rate
$2\lambda = 2(\gamma + D)(\hat K - 1)$:

| $D/\gamma$ | $K$ (rad/s) | $\tau$ (s) | measured $r_\infty$ | hierarchy $r_\infty$ | $t_{\mathrm{sync}}$ at $N=10^5$ (s) | $2\lambda t_{\mathrm{sync}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.2094 | 9.549 | 0.706 | 0.70711 | 138.9 | 14.54 |
| 0.25 | 0.2618 | 7.639 | 0.730 | 0.73098 | 118.8 | 15.55 |
| 0.5 | 0.3142 | 6.366 | 0.746 | 0.74723 | 94.4 | 14.83 |
| 1 | 0.4189 | 4.775 | 0.766 | 0.76789 | 68.2 | 14.28 |
| 2 | 0.6283 | 3.183 | 0.787 | 0.78889 | 44.1 | 13.86 |

The last column spans $13.9$ to $15.6$, a spread of $\pm 6\%$ across a factor of $3$ in the raw
time, and the right panel of figure 08 shows the five curves lying on one line against $\ln N$.
**The collapse succeeds.** Within this model, noise has no separate effect on the timing of
synchronization: everything it does is already contained in where it puts $K_c$. That is a
negative result, and it is reported as one &mdash; the collapse was set up as a test that could
have failed.

The $r_\infty$ columns carry a second result. At matched $\hat K$, noise is *gentler* on
coherence than frequency spread: $0.707$ for pure spread, rising monotonically to $0.789$ as the
mix shifts toward noise, and $0.831$ for pure noise ($\gamma = 0$, §7.6). The mechanism is the
Lorentzian's tails. Frequency spread permanently excludes the far-detuned oscillators from the
locked group, whereas every oscillator under noise is pulled back toward the mean phase and only
diffuses away from it. The two columns were computed by completely independent codepaths &mdash;
a finite-$N$ Euler&ndash;Maruyama ensemble and an infinite-$N$ moment hierarchy &mdash; and agree
to three decimals.

### 7.5 Below about fifty oscillators, "when" is the wrong question

![duty cycle and censoring](figures/09_duty_cycle.png)

At $N = 5$ roughly half the realizations never satisfy the criterion at all, and the duty cycle
&mdash; the fraction of the second half of the run spent above the midpoint between the
incoherent floor and $\hat r_\infty$ &mdash; sits at $0.86$&ndash;$0.89$ rather than $1$. Small
ensembles synchronize, fall apart and resynchronize. A first-passage time is not a meaningful
summary of that behaviour, so the measurement reports it as censored rather than inventing a
number. By $N = 50$ the duty cycle is $\ge 0.99$ and censoring has essentially vanished; the
$\ln N$ law of §7.3 should be read as applying above that.

### 7.6 Ott&ndash;Antonsen fails under noise, and what replaces it

![moment spectrum and the noisy transition](figures/12_hierarchy.png)

The infinite-$N$ noisy case cannot reuse §3. Writing the density as a Fourier series in phase
with coefficients $a_n$, the nonlinear Fokker&ndash;Planck equation gives

$$\dot a_n = \big(in\omega - n^2 D\big)a_n + \frac{nK}{2}\big(Z a_{n-1} - \bar{Z}a_{n+1}\big),
\qquad a_0 = 1,\quad Z = \langle a_1\rangle .$$

Substituting the Ott&ndash;Antonsen ansatz $a_n = \alpha^n$ gives
$\dot\alpha = (i\omega - nD)\alpha + \tfrac{K}{2}(Z - \bar Z\alpha^2)$. The $nD$ term is the
whole story: every other term is proportional to $n$ and so is consistent with a single equation
for $\alpha$, but the diffusion term is proportional to $n^2$, leaves an $n$ behind, and
therefore makes different modes demand different $\dot\alpha$. The geometric manifold is not
invariant unless $D = 0$. Two variables will not do, and the hierarchy must be integrated.

Truncating it is safe for a reason stronger than "the tail is small". The stationary state is von
Mises, $a_n = I_n(\kappa)/I_0(\kappa)$ with $\kappa = Kr/D$, whose ratio
$a_{n+1}/a_n \approx \kappa/2n$ falls with $n$: the decay is *factorial*,
$a_n \sim (\kappa/2)^n/n!$, faster than any geometric rate. The left panel of figure 12 shows it
over fifteen decades, with decay setting in at $n \approx \kappa/2$ exactly as the ratio
predicts. Truncating at $M \gtrsim 2\kappa$ therefore discards modes already below machine
precision; $M = 16$ sufficed everywhere here.

Frequency spread is added through the substitution $\omega = \omega_0 + \gamma\tan u$, which maps
the Lorentzian onto a *uniform* density in $u$, so an open midpoint rule with equal weights
integrates against it with no tail truncation whatsoever. $N_\omega = 100$ nodes suffice. These
are quadrature nodes carrying continuum sub-populations, not oscillators.

Accuracy, from checks 10 and 11 of the validator: above threshold the integrated hierarchy
matches the exact von Mises self-consistency to $9.8\times10^{-15}$ in $r$ and
$2.6\times10^{-12}$ mode by mode, the exact state is a fixed point to $1.1\times10^{-16}$,
halving either discretization moves the answer by at most $4.6\times10^{-6}$, and the $\tan$
quadrature reproduces an analytically integrable test case to $2.2\times10^{-16}$. At and below
threshold the exact stationary state is $r = 0$ and the approach to it is not exponential &mdash;
at $\hat K = 1$ exactly it is algebraic &mdash; so a finite integration window leaves a residue
of $0.048$. That residue is critical slowing down, not solver error, and the diagnostic reports
it separately rather than folding it into the accuracy figure.

### 7.7 Critical slowing down

![critical slowing down](figures/10_critical_slowing.png)

| $\hat K - 1$ | $t_{\mathrm{sync}}$ at $N = 10^4$ (s) | closed form (s) |
|---:|---:|---:|
| 0.05 | 981.5 | 1254.2 |
| 0.10 | 859.4 | 836.0 |
| 0.20 | 439.3 | 474.8 |
| 0.50 | 226.0 | 218.1 |
| 1.00 | 128.1 | 118.8 |
| 2.00 | 61.2 | 61.6 |
| 4.00 | 31.3 | 31.3 |

From $16$ minutes to $31$ seconds across the range. The divergence is $\tau \propto
(\hat K - 1)^{-1}$ multiplied by a logarithm that *shrinks* as threshold is approached (because
$r_\infty \to 0$ shortens the climb), which is why the measured curves in figure 10 are
systematically flatter than the $(\hat K - 1)^{-1}$ reference. Missing points at $N = 100$ are
not a plotting gap: near threshold at small $N$ the $3\hat\sigma$ band grows comparable to
$r_\infty$ itself and is no longer separated from the incoherent floor $0.886/\sqrt N$. The
criterion refuses to return a number there, which is the honest answer &mdash; at that point
"synchronized" is not distinguishable from chance.

### 7.8 Artificial light at night, as one parameter

![artificial light threshold](figures/11_alan_threshold.png)

Artificial light acts through two channels at once. Masking raises the threshold a flash must
exceed to be seen, lowering the effective coupling; and stray light sources deliver spurious
flash-like stimuli, which through the project's own phase-response curve (§6) become a diffusion
term &mdash; Poisson stimuli at rate $\lambda_s$ give drift $\lambda_s\langle Z\rangle$ and
$D = \tfrac{\lambda_s}{2}\langle Z^2\rangle$ in the diffusion limit, so $D$ is derived here
rather than posited. With one intensity $A \in [0,1]$,

$$K_{\mathrm{eff}} = K_0(1 - A),\qquad D = D_{\max}A,\qquad
\hat K(A) = \frac{K_0(1-A)}{2(\gamma + D_{\max}A)},\qquad
A_c = \frac{K_0 - 2\gamma}{K_0 + 2D_{\max}} .$$

Both channels push the same single parameter $\hat K$ downward, which is what makes a
one-parameter picture possible. With $K_0$ set to the $\hat K = 2$ value and
$D_{\max} = 2\gamma$, the formula gives $A_c = 0.2500$ exactly, confirmed numerically. At
$N = 500$:

| $A$ | $A/A_c$ | $\hat K$ | $t_{\mathrm{sync}}$ (min) | duty cycle $S$ | censored | resolvable |
|---:|---:|---:|---:|---:|---:|---:|
| 0.000 | 0.00 | 2.000 | 1.40 | 1.000 | 0.05 | 1.00 |
| 0.050 | 0.20 | 1.727 | 1.58 | 1.000 | 0.00 | 1.00 |
| 0.100 | 0.40 | 1.500 | 2.54 | 1.000 | 0.05 | 1.00 |
| 0.150 | 0.60 | 1.308 | 2.41 | 0.998 | 0.00 | 1.00 |
| 0.188 | 0.75 | 1.182 | 2.33 | 0.978 | 0.15 | 0.90 |
| 0.213 | 0.85 | 1.105 | 4.03 | 0.963 | 0.30 | 0.80 |
| 0.230 | 0.92 | 1.055 | 7.75 | 0.858 | 0.40 | 0.65 |
| 0.240 | 0.96 | 1.027 | 6.83 | 0.835 | 0.75 | 0.25 |
| 0.245 | 0.98 | 1.013 | 22.38 | 0.827 | 0.85 | 0.15 |

The expected result was that $t_{\mathrm{sync}}$ would cross the length of the night at some
$A_{\mathrm{night}} < A_c$, and that gap would be the finding. **It does not happen.** Even at
$A = 0.98\,A_c$ the nights that synchronize at all do so in $22$ minutes, well inside a $2.5$ h
window. The population fails a different way, and the last three columns are where it shows:
beyond $A \approx 0.92\,A_c$ the majority of realizations produce coherence that cannot be
separated from the finite-$N$ chance level $0.886/\sqrt{500} = 0.040$, and the duty cycle falls
to $0.83$ &mdash; a sixth of the night spent out of the coherent band even on nights that do
qualify. So the operational threshold sits at $A_{\mathrm{night}} \approx 0.23$&ndash;$0.24$,
below $A_c = 0.25$ but not far below, and the failure mode is not lateness but *absence*: the
swarm has no detectable collective rhythm, on most nights, while $K > K_c$ still holds
mathematically.

Two cautions on that table. The $t_{\mathrm{sync}}$ column is a median over the realizations that
did resolve, so at $A/A_c \ge 0.96$ it is a median over three of twenty and is biased low by
selection &mdash; figure 11 marks those two points with crosses rather than plotting them as
measurements. And "not resolvable" is a statement about an $N = 500$ population specifically;
the chance floor falls as $N^{-1/2}$, so a larger swarm would resolve coherence closer to $A_c$.

### 7.9 What the measurement cost, and how far to trust it

Defining "synchronized" turned out to be the hardest part of this extension, and three defects in
the criterion were found and fixed before any of the numbers above were believed.

1. **The comparison to the closed form was initially meaningless.** The measurement used a
   $3\hat\sigma$ band while the prediction used a fixed $\epsilon = 0.01$; they were different
   targets. The measured band is now converted to an effective
   $\epsilon = \mathrm{band}/\hat r_\infty$ and the prediction evaluated at it, which is why the
   $\epsilon_{\mathrm{eff}}$ column appears in §7.3 at all.
2. **The $\hat K$ sweep came out non-monotone** &mdash; at $N = 100$, synchronization appeared to
   take longer at $\hat K = 1.5$ than at $\hat K = 1.1$, which is backwards. Near threshold at
   small $N$ the band had grown comparable to $r_\infty$ and was swallowing the whole transient.
   The resolvability guard of §7.7 was added in response, and both the $\hat K$ sweep and the
   ALAN sweep became monotone.
3. **The duty cycle read $\approx 0.99$ everywhere**, because it was measured against a band
   estimated from the same tail and so was satisfied by construction. It was redefined against a
   band-independent midpoint between the incoherent floor and $\hat r_\infty$.

On the numerics themselves: halving the Euler&ndash;Maruyama step at $N = 1000$, $\hat K = 2$,
$D = 0.5\gamma$ over $60$ seeds moves the median by $0.16$ s against an estimator standard error
of $2.8$ s, and moves $\hat r_\infty$ by $6\times10^{-5}$. Applying the criterion to the fine run
subsampled back onto the coarse grid separates integration error ($0.06$ SE) from the criterion's
own sampling rate ($0.01$ SE); neither matters. An earlier version of this check used $20$ seeds
and showed an apparent $10$ s shift, which was realization noise, not discretization &mdash; a
useful reminder that the ladder points computed with $8$&ndash;$20$ seeds carry several seconds
of estimator noise, and that differences smaller than the plotted interquartile bars should not
be read as real.

The validator now runs thirteen checks rather than five (§5), of which check 13 is the only one
comparing two codepaths against each other rather than against theory.

---

## 8. Extension 2: coherence as a demographic rate

Extension 1 asked *when* a swarm synchronizes. It never asked what being late or being weak
**costs**. This extension closes that gap by making coherence a rate: if finding a mate depends
on a coherent display, then $r$ is not only an order parameter, it is a per-capita birth rate.
The question changes from "does the swarm synchronize tonight" to "does the population still
exist in thirty years."

It is deliberately smaller than extension 1 &mdash; no new closure, no new solver, no stochastic
layer. The phase layer is extension 1's integrator run over one display window; the population
layer is three lines of algebra. What it buys is a result that the algebra alone predicts and the
simulation then shifts: **there is a band of light intensity in which the display is still
visibly synchronous and the population is nonetheless going extinct.**

### 8.1 The model, and the one constant that was removed

Light enters as a reduction of the effective coupling, which is where the documented mechanisms
act &mdash; masking of the bioluminescent signal and suppression of flashing both degrade how
strongly one firefly is driven by the others:

$$\frac{d\Theta_i}{dt} = \omega_i + (K-I)\,r\sin(\psi-\Theta_i),
\qquad 0 \le I \le K .$$

The upper limit is a modelling boundary, not a technicality: above $I = K$ the coupling changes
sign and this becomes a *repulsive* Kuramoto model, in which incoherence is actively stabilized.
That is a different model, not a stronger version of this one.

On the yearly scale, logistic growth whose per-capita rate is last season's coherence:

$$\frac{dN}{dt} = g(r)\,N\left(1-\frac{N}{N_{\max}}\right),
\qquad g(r) = \beta + \alpha r, \qquad \alpha > 0,\ \beta < 0 .$$

An earlier version of this carried a third constant, an additive baseline $\nu \le 0$ for the
natural difficulty of synchronizing, so that $g = \beta + \nu + \alpha r$. It was removed, and
the reason is worth stating rather than hiding: $\beta$ and $\nu$ appear **only** in the sum
$\beta + \nu$. No measurement of $N(t)$ or $r(t)$ can separate them, and carrying both invites
fitting two numbers to one piece of information. The removal is exact, not an approximation; the
model lost no expressive power.

The growth rate is written $g$ and not $\gamma$ on purpose. $\gamma$ is the Lorentzian half-width
on nearly every page above, where $K_c = 2(\gamma+D)$; reusing it here would put $K_c = 2\gamma$
and $g(r)$ in the same equation.

**One intensity absorbs both light channels.** Extension 1 carried two: masking lowers
$K_{\mathrm{eff}}$, phase noise raises $K_c$. This extension carries one, and the justification
is algebra rather than convenience. Since $K_c = 2(\gamma+D)$, the systems $(K,\gamma,D)$ and
$(K-2D,\gamma,0)$ share both $K_c$ and the linear growth rate $\lambda$, so

$$I \longleftrightarrow I_{\mathrm{mask}} + 2D$$

is **exact at linear order** &mdash; it reproduces the threshold and the timescale, which is more
than a dimensional argument would give. Where it stops being exact is the plateau height, and
that is the weakest joint in this extension, so it is stated plainly. §7.4 measured
$r_\infty = 0.707$ for pure frequency spread against $0.831$ for pure noise at matched $\hat K$:
noise is *gentler* on coherence. Folding $D$ into $I$ therefore swaps a gentle channel for a
harsh one and **understates** coherence, by about $15\%$ at $\hat K = 2$ (the ratio
$0.707/0.831$), with the discrepancy vanishing at both ends since $r_\infty \to 0$ as
$\hat K \to 1$ and $r_\infty \to 1$ as $\hat K \to \infty$. Understating coherence overstates the
harm, so every threshold below is conservative *in a known direction*. A simplification whose
error has a sign is defensible; one whose error has no sign is not.

### 8.2 What the model gives before any simulation

The point of writing these down first is that the simulation then has something to be checked
against rather than merely explored.

**A persistence threshold.** $g(r) > 0$ exactly when $r > r^\ast \equiv -\beta/\alpha$. Only the
*ratio* matters, so $\alpha$ and $\beta$ are not independently meaningful for any threshold.

**Two critical intensities, and they are not equal.** With $r_\infty = \sqrt{1-K_c/(K-I)}$,

$$I_{\max} = K - K_c \quad (\text{synchrony disappears}), \qquad
I_c = K - \frac{K_c}{1-r^{\ast 2}} \quad (\text{the population collapses}),$$

$$I_{\max} - I_c = K_c\,\frac{r^{\ast 2}}{1-r^{\ast 2}} \;>\; 0$$

for **every** $r^\ast \in (0,1)$. The gap is not a feature of the parameters chosen below; it is a
property of the model. There is always a band of light in which the swarm still synchronizes,
measurably and visibly, and the population still declines to extinction.

This is the same shape as extension 1's finding that the operative threshold $A_{\mathrm{night}}$
sits strictly below the mathematical one $A_c$ (§7.8). In both extensions the system fails before
the bifurcation, and in both it fails for a reason the bifurcation analysis cannot see &mdash;
there, detectability at finite $N$; here, demography.

Reading $I_c$ the other way: it *falls* as $r^\ast$ rises and reaches zero at
$r^\ast = \sqrt{1-K_c/K}$, the unlit plateau. A population demanding more coherence than its own
best night can supply is doomed at $I = 0$.

**The equilibrium carries one bit.** Because $g$ multiplies the entire right-hand side it sets
the sign of the flow, not its destination: $N^\ast = N_{\max}$ when $g>0$ and $N^\ast = 0$ when
$g<0$, independently of $|g|$. A plot of equilibrium population against light intensity is a step
function. **All the content is in the transient**, so the observable reported below is the time
to collapse, not the final population. That was forced by the algebra, not chosen for looks.

**The collapse time, exactly.** Setting $N(t) = fN_{\max}$ in the closed-form logistic and
solving gives, with $A \equiv N_0/N_{\max}$,

$$|g|\,t_{\mathrm{collapse}} \;=\; C \;\equiv\; \ln\!\left[\frac{A(1-f)}{f(1-A)}\right]
\qquad\text{(exact; } C = \ln 19 = 2.9444 \text{ here)} .$$

No linearization, no small-$N$ limit. The familiar $\ln(N_0/fN_{\max})$ is its $A \to 0$ limit and
is $22\%$ low at $A = \tfrac12$. Linearizing $r_\infty(I)$ about $I_c$ then gives the asymptotic
consequence,

$$t_{\mathrm{collapse}} \simeq
\frac{2r^\ast K_c\,C}{\alpha\,(1-r^{\ast 2})^{2}}\cdot\frac{1}{I-I_c},$$

the same $(\cdot)^{-1}$ critical slowing, with the same exponent and for the same reason, as
§7.7's $t_{\mathrm{sync}} \propto 1/(K-K_c)$. Two observables, two timescales, one eigenvalue
passing through zero.

### 8.3 The yearly map is the logistic solved, not stepped

Euler-stepping the population layer is not merely inaccurate here, it is qualitatively wrong. If
a step overshoots $N_{\max}$ while $g<0$, both $N$ and $(1-N/N_{\max})$ carry the signs that make
$\dot N > 0$, so the iteration turns around and **diverges in finite time**: the population blows
up instead of going extinct. The criterion is exact. An Euler step from inside $[0,N_{\max}]$ is
$N\left[1+g(1-N/N_{\max})\right]$, and since $0 \le 1-N/N_{\max} \le 1$ the bracket changes sign
if and only if $|g| > 1$ per step. So the integrator is replaced, not the model:

$$N_{n+1} = \frac{N_{\max}N_n e^{g_n}}{N_{\max}+N_n\!\left(e^{g_n}-1\right)},
\qquad g_n = \beta + \alpha\langle r\rangle_n,$$

which is the agreed ODE **solved**, maps $[0,N_{\max}]$ into itself for either sign of $g$, and
admits none of the spurious period-doubling of the discrete logistic. The $e^{g}-1$ is evaluated
as `expm1` so the small-$|g|$ limit does not lose digits.

Honesty about how much that argument is worth: across every realization in the sweep,
$g \in [-0.863, +0.264]$, so these runs would not in fact have blown up. But the margin to the
$|g|>1$ criterion is a factor of $1.16$, not orders of magnitude, and it closes entirely in the
$N \to \infty$ limit, where the chance floor vanishes, $r \to 0$ at $I_{\max}$, and
$g \to \beta = -1$ exactly at the boundary. The exact map removes a failure mode the parameters
sit *close* to, rather than one they were in. Check 14 confirms the criterion by failing &mdash;
on both accuracy and interval invariance &mdash; when the map is swapped back for Euler.

One more trap worth recording, because it cost a run: $N_0 = N_{\max}$ is a fixed point of the
logistic for **either** sign of $g$, so starting at carrying capacity gives a population that
never moves. The runs start at $N_0 = N_{\max}/2$.

| symbol | value | note |
|---|---|---|
| $K_c = 2\gamma$ | $0.10472$ rad/s | inherited from extension 1 |
| $K$ | $2K_c$ (main); $1.5K_c, 2K_c, 3K_c$ | $\hat K = 2$ is extension 1's working point |
| display window | $2.5$ h | inherited |
| $N$, seeds | $1000$, $8$ per intensity | chance floor $0.886/\sqrt N = 0.028$ |
| $I$ | $0 \to 0.98\,I_{\max}$, 20 values | dense near $I_c$ |
| $r^\ast$ | $1/\sqrt3 = 0.5774$ | **chosen**, to put $I_c$ at exactly $\tfrac12 I_{\max}$ |
| $\beta$ | $-1.0$ yr$^{-1}$ | one-year e-folding with no display |
| $\alpha$ | $\sqrt3 = 1.7321$ yr$^{-1}$ | **derived** as $-\beta/r^\ast$, not chosen |
| $N_{\max}$, $N_0$ | $10^4$, $N_{\max}/2$ | |
| collapse | $N < 0.05\,N_{\max}$ | over a 300-year run |

Total compute: $18.6$ minutes for all three sweeps.

### 8.4 The phase layer has one effective parameter

![coherence against light](figures/13_coherence_vs_light.png)

$K$ and $I$ enter the phase layer only through the difference $K-I$, so a two-dimensional sweep
collapses to one dimension. This is a result, not bookkeeping, and panel (b) is the test: three
couplings, $1.5K_c$, $2K_c$ and $3K_c$, each swept in $I$, fall on one curve.

The sweep contains an exact instance of it. $(K-I)/K_c = 1.500$ occurs **twice** &mdash; once as
$K = 1.5K_c$ unlit, once as $K = 3K_c$ at half its maximum intensity &mdash; and both give
$\langle r\rangle = 0.5798$. Check 15 confirms the degeneracy at the level of the drift itself:
two different $(K,I)$ pairs with the same difference agree to $1.4\times10^{-17}$.

Every one of the 24 points agrees with the closed form to within $0.010$ in $r$, except the
single near-threshold point at $\hat K = 1.02$, which sits $+0.041$ high for the reason given in
§8.5.

This was a test that could have failed: a sign error or a mismatched parameterization between the
two layers would have shown up here as three separate curves. What it buys for interpretation is
that there is no separate "bright site" and "weakly coupled site" &mdash; reducing coupling by
habitat fragmentation and reducing it by floodlighting are the same perturbation of this model.

### 8.5 Two finite-$N$ deficits, and they are not the same thing

The residual strip under panel (a) is where the threshold shift comes from, and it contains two
effects that are tempting to merge and should not be.

**The night average sits below its own plateau**, at all 20 intensities, by $0.5$ to $1.8\%$.
This one is structural: the average runs over the whole display window and so includes the climb
out of incoherence, while the plateau is read from the final quarter. Because both come from the
same realizations the comparison is paired, so it is resolved at every point. **This is extension
1's $t_{\mathrm{sync}}$ result appearing as a demographic quantity** &mdash; a night that takes
longer to synchronize has a lower average even though its plateau is unchanged.

**The plateau sits below the closed-form $r_\infty$** at all 15 points with $\hat K > 1.3$,
averaging $-0.82\%$. This one is an ordinary $\mathcal{O}(N^{-1/2})$ finite-size effect and owes
nothing to extension 1. It is worth being careful about how it is established: each point's
deficit is *smaller than that point's own standard error*. What resolves it is that all fifteen
fall on the same side, which as a sign test is $p \approx 3\times10^{-5}$ &mdash; not any single
measurement.

**And the sign reverses.** Inside the finite-size critical region the plateau turns sharply
*above* $r_\infty$: $+11\%$ at $\hat K = 1.05$ and $+48\%$ at $\hat K = 1.02$, where the scaling
variable $\sqrt N(\hat K-1) = 0.63$ is of order one. This is critical rounding &mdash; $r$ is a
non-negative quantity whose fluctuations at finite $N$ do not vanish when its mean does &mdash;
and it is why the conclusions below are drawn away from $I_{\max}$ rather than at it. It also
resolves what looked like a contradiction between two validation checks: check 13 (noisy,
$N = 5000$, $\hat K = 1.5$ and $2.0$) finds the ensemble below the continuum, check 16 (noiseless,
$N = 1000$, three seeds) found it marginally above. They are not in conflict; they sample
different sides of a crossover, and at three seeds the deficit is in any case smaller than the
scatter. Check 16 now bounds that offset's magnitude and declines to assert its sign.

### 8.6 The threshold moves, and by about five percent

A threshold shift is a deficit divided by a slope, so both deficits of §8.5 contribute. Following
the crossing of $r^\ast = 0.5774$ through each curve in turn:

| coherence measure | $I_c / I_{\max}$ | shift |
|---|---:|---:|
| closed form $r_\infty$ | $0.5000$ | &mdash; |
| measured plateau $\hat r_\infty$ | $0.4864$ | $-0.0136$ |
| night average $\langle r\rangle$ | $0.4746$ | $-0.0254$ |

So the measured collapse threshold lands **below** the closed form, by $0.025\,I_{\max}$ or
$5.1\%$ of $I_c$, and the two causes are close to equal: $54\%$ finite-$N$ plateau deficit,
$46\%$ night averaging. Feeding the model a realistic night rather than an idealized plateau
makes the population fail *earlier* than the algebra predicts, so the closed-form $I_c$ is an
optimistic bound.

The direction matters and would have been reported either way. Extension 1 predicts a downward
shift; had it come out upward, the two-layer model would have been inconsistent with extension 1
and that is what the result would have said.

The lethal window widens accordingly, from $0.500\,I_{\max}$ to $0.525\,I_{\max}$. Throughout it
the swarm is nowhere near undetectable: the night average at the measured $I_c$ is $0.577$,
**twenty times** the chance floor of $0.028$, and even at $0.98\,I_{\max}$ it is still $7.3$
times the floor.

### 8.7 The population is binary; the transient is not

![population trajectories](figures/14_population_trajectories.png)

| $I/I_{\max}$ | $\langle r\rangle$ | $g$ (yr$^{-1}$) | collapse | predicted $C/\lvert g\rvert$ |
|---:|---:|---:|---:|---:|
| 0.00 | 0.6999 | $+0.2122$ | &mdash; | &mdash; |
| 0.30 | 0.6340 | $+0.0981$ | &mdash; | &mdash; |
| 0.45 | 0.5867 | $+0.0163$ | &mdash; | &mdash; |
| 0.49 | 0.5711 | $-0.0109$ | 271 yr | 270 yr |
| 0.53 | 0.5548 | $-0.0390$ | 76 yr | 75 yr |
| 0.60 | 0.5235 | $-0.0932$ | 32 yr | 32 yr |
| 0.80 | 0.3895 | $-0.3253$ | 10 yr | 9 yr |

The curves do not settle anywhere intermediate &mdash; that is the binary equilibrium, visible.
What justifies plotting the transient at all is the fourth row: an intensity only $2\%$ past the
measured threshold takes **271 years** to resolve its fate, five times any conservation planning
horizon. The binary equilibrium is reached only in principle.

One step of the map is taken to be one generation and one generation to be one year;
*Photinus carolinus* larval development takes about two. Every time above should therefore be
read as a lower bound on calendar time, by roughly a factor of two. It moves no threshold,
because thresholds depend on the sign of $g$ and not its size.

Across all 20 intensities, 8 seeds and 300 years, every $N_n$ stayed inside $[0, N_{\max}]$.

### 8.8 Collapse time: an exact law, and an asymptotic one that does not quite hold

![years to collapse](figures/15_years_to_collapse.png)

Panel (b) is the sharp test, and it uses all 82 collapsing realizations rather than only the
intensities where every seed is doomed. The prediction $|g|\,t = C = 2.9444$ carries no
asymptotics at all, so there is nothing to excuse:

| | $|g|\,t$ | vs. $C = 2.9444$ |
|---|---:|---:|
| raw, 82 realizations | $3.0690 \pm 0.1469$ | $+4.23\%$ |
| whole-year rounding predicts | | $+4.43\%$ |
| after subtracting half a step | $2.9386$ | $-0.20\%$ |

The residual is not a tolerance, it is a **bracket**. The map records collapse at the first whole
year past the true crossing, so $t$ is late by between zero and one step and $|g|t$ must lie in
$[C,\,C+|g|]$. All 82 runs do, and their position within the bracket spans $0.008$ to $0.991$
with mean $0.478$ &mdash; uniform, as rounding requires. The shaded wedge in panel (b) is that
prediction, not a fit.

Panel (a) is the asymptotic law, and it is the weaker of the two. The fitted log&ndash;log slope
is $-1.32$ against the closed-form $I_c$ and $-1.48$ against the measured one, where
$(I-I_c)^{-1}$ predicts $-1$. **The exponent is not recovered, and the reason is locatable.** The
intensities at which all eight seeds collapse &mdash; the only ones where the median is over a
complete sample &mdash; lie far from $I_c$, and out there the curvature of $r_\infty(I)$, which
approaches $I_{\max}$ like a square root, steepens the decline past the linear term. Panel (b) is
what licenses that attribution: the population layer is exact to $0.2\%$, so the discrepancy
belongs to the linearization of the phase layer and not to the demography.

The hollow markers are the near-threshold intensities where only some seeds collapse. There the
median is taken over the unluckiest draws only and is biased downward, so those points are
excluded from the fit &mdash; but shown, because the bias is itself the story: at the edge of the
window a population's fate is set by its own fluctuations rather than by the light level.

### 8.9 The window where synchrony and survival disagree

![the persistence window](figures/16_persistence_window.png)

This is the result the extension exists to produce. The plane is light intensity against the
persistence threshold $r^\ast$; the black curve is $I_c(r^\ast)$ from the algebra, the orange
curve is the same boundary measured from simulated nights, and everything between the boundary
and $I_{\max}$ is the window.

The simulated boundary lies to the **left** of the analytic one over most of the plane &mdash; at
17 of the 23 rows where the analytic boundary is inside the grid, which is every
$r^\ast \gtrsim 0.30$ &mdash; and the offset is not constant: it deepens from $-0.022\,I_{\max}$
at $r^\ast = 0.45$ to $-0.039\,I_{\max}$ at $r^\ast = 0.70$. At small $r^\ast$ it reverses, to at
most $+0.015\,I_{\max}$. That reversal is not noise and not a separate finding: a boundary at
small $r^\ast$ is crossed close to $I_{\max}$, which is exactly where the critical rounding of
§8.5 lifts measured coherence above $r_\infty$. One mechanism, visible twice.

The boundary reaches $I = 0$ at $r^\ast = \sqrt{1-K_c/K} = 0.707$ in closed form and at $0.700$
in simulation &mdash; which is simply the unlit night average. Above that, no light level permits
persistence.

What the figure is for is the sentence it supports. **Inside the window, the one observable a
field survey can cheaply collect &mdash; is the display synchronous? &mdash; returns the healthy
answer while the population declines.** A swarm observed to flash in unison is consistent with a
population on its way out, and the gap formula says how far wrong that cheap observable can be.

### 8.10 What this extension does not model

**The binary equilibrium is a property of the model, not of fireflies.** Real populations settle
at reduced densities; $g$ multiplying the whole logistic cannot select an interior equilibrium.
Producing one would need light to enter $N_{\max}$ as well as $g$, or a density dependence in $g$
itself.

**There is no $N \to r$ feedback.** A declining population should find synchrony harder, which
would accelerate the collapse; here $r$ is independent of $N$. The justification is extension 1's
own measurements rather than an assertion. In the mean-field limit $r_\infty$ is $N$-independent
altogether &mdash; $N$ enters extension 1 through $t_{\mathrm{sync}}$ and the duty cycle, not the
plateau. Coherence stays resolvable above the chance floor for $N \gtrsim (0.886/r^\ast)^2
\approx 2$. And §7.5 measured a duty cycle $\ge 0.99$ for $N \ge 50$, so intermittency &mdash;
the mechanism by which a small swarm would actually lose coherence &mdash; does not switch on
until the population is two orders of magnitude below $N_{\max}$.

The limit is that the decoupling fails in precisely the regime the model has already declared
collapsed. Below $N \approx 50$ the feedback would be real, so the *final* approach to extinction
is faster than §8.7 shows, while $I_c$ &mdash; which is set at $N \approx N_{\max}$, where the
decoupling is excellent &mdash; is unaffected. The omission biases collapse times long and leaves
the thresholds alone, which is the direction a conservative model should err in.

**Light is a rate, not a habitat.** $I$ enters only through $g$; $N_{\max}$ is independent of
light. That is defensible for a light source that degrades signalling without removing habitat,
and wrong for development that does both.

**Identifiability.** Only $r^\ast = -\beta/\alpha$ affects any threshold, so a field programme
could estimate $r^\ast$ from the intensity at which populations begin to decline without ever
separating $\alpha$ from $\beta$. Separating them needs a *rate* &mdash; how fast a declining
population declines &mdash; which is the quantity most sensitive to the one-year-per-generation
approximation.

**What extension 2 inherits, and what it does not.** It takes $\hat K$ as its single phase-layer
parameter and $r_\infty(\hat K)$ as its closed form, and it takes extension 1's
$t_{\mathrm{sync}}$ result in the form of the night-average deficit. It does *not* inherit the
noise channel as a separate mechanism, which was folded into $I$, nor the moment hierarchy, which
it never needs because its phase layer is noiseless by construction. The hierarchy would be
needed the moment one wanted the true plateau under noise instead of the conservative substitute
&mdash; which is the cleanest single improvement available here, and would narrow the window
rather than widen it.

---

## 9. Environment hazard: activate the environment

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
the validator measures the resulting sampling error at $6.4\times10^{-13}$ rad.

---

## 10. Figures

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

Figures 07&ndash;12 belong to the extension of §7 and are **not** Manim renders, so
`make_figures.py` does not know about them. They are written straight into `figures/` by
[`plot_sync_time.py`](plot_sync_time.py), as `.pdf` for typesetting and `.png` for this
document, and regenerate from the cached sweeps without a re-solve:

```bash
python plot_sync_time.py --show
```

| figure | content |
|---|---|
| `07_sync_time_lnN` | $t_{\mathrm{sync}}$ vs. $N$, both initial-condition protocols, against the exact closed form |
| `08_sync_time_collapse` | raw sync time, and $2\lambda t_{\mathrm{sync}}$, across five noise levels |
| `09_duty_cycle` | duty cycle $S$ and censored fraction vs. $N$ &mdash; where intermittency appears |
| `10_critical_slowing` | $t_{\mathrm{sync}}$ vs. $\hat K - 1$, log&ndash;log, with the $(\hat K-1)^{-1}$ reference |
| `11_alan_threshold` | sync time vs. artificial-light intensity, against the length of the night |
| `12_hierarchy` | the moment spectrum against $I_n/I_0$, and the noisy transition curve |

Figures 13&ndash;16 belong to extension 2 (&sect;8) and are written by
[`plot_population.py`](plot_population.py), which imports the palette and the save
helper from `plot_sync_time.py` so the two extensions' figures are one visual
system. They also regenerate from a cache without a re-solve:

```bash
python plot_population.py
```

| figure | content |
|---|---|
| `13_coherence_vs_light` | night-averaged and plateau coherence vs. $I$, with $r^\ast$, $I_c$ and $I_{\max}$ marked; and the $K-I$ collapse across three couplings |
| `14_population_trajectories` | $N_n$ vs. year for a ladder of intensities, under the exact yearly logistic map |
| `15_years_to_collapse` | median years to collapse vs. $I - I_c$, log&ndash;log, against the predicted $(I-I_c)^{-1}$ |
| `16_persistence_window` | the $(I, r^\ast)$ plane: where synchrony survives the light and the population does not |

---

## 11. Limitations and future directions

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

## 12. References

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
