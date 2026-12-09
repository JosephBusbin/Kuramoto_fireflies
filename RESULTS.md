# Mathematics and Results

This document is the summary of what the project computes and what came out of it.
[`README.md`](README.md) is the introduction and the operating manual; this file is the
substance.

Derivations are stated rather than worked through. Where a result is quoted from the literature
rather than derived here, it is cited in the form [Author Year] and the full entry is in
[`KuramotoReferences.bib`](KuramotoReferences.bib). The three the whole document rests on are
[Kuramoto 1975], [Strogatz 2000] and [Ott & Antonsen 2008].

---

## 1. The model and the order parameter

$N$ phase oscillators, each with its own natural frequency $\omega_i$ drawn from a distribution
$g(\omega)$, coupled all-to-all [Kuramoto 1975; Kuramoto 1984]:

$$\dot{\theta}_i = \omega_i + \frac{K}{N}\sum_{j=1}^{N}\sin(\theta_j - \theta_i),
\qquad i = 1, \dots, N.$$

Collective behaviour is summarized by the complex order parameter

$$r e^{i\psi} = \frac{1}{N}\sum_{j=1}^{N} e^{i\theta_j},$$

so $r = 0$ means phases are scattered uniformly and $r = 1$ means they coincide. Everything
below is a statement about $r$.

Two cautions about $r$ that matter for reading every figure:

- **$r$ is not zero for a finite incoherent population.** For $N$ independent uniform phases the
  modulus of the sum of $N$ unit vectors is Rayleigh-distributed, giving
  $\mathbb{E}[r] = \Gamma(3/2)/\sqrt{N} \approx 0.886/\sqrt{N}$. At $N = 100$ the incoherent
  state sits at $r \approx 0.089$, not $0$. Every threshold in this project is measured against
  that **chance floor** rather than against zero.
- **$r$ measures phase alignment, not frequency locking.** A population can be partially
  entrained with $r$ well below $1$.

### Notation

One table for the whole document. $\omega$ is reserved for frequency throughout, and the
per-capita growth rate of §8 is written $g$, never $\gamma$, and $\lambda$ is always the
linear growth rate.

| symbol | meaning |
|---|---|
| $\theta_i$, $\omega_i$ | phase and natural frequency of oscillator $i$ |
| $\omega_0$, $T = 2\pi/\omega_0$ | mean frequency, flash period |
| $\gamma$ | half-width at half-maximum of $g(\omega)$ |
| $D$ | intensity of the independent phase noise |
| $K$, $K_{\mathrm{eff}}$ | coupling strength; coupling after masking |
| $K_c = 2(\gamma + D)$ | critical coupling |
| $\hat K = K_{\mathrm{eff}}/K_c$ | **the control parameter** |
| $\lambda = (K - K_c)/2$, $\tau = 1/2\lambda$ | linear growth rate, relaxation time |
| $r$, $\psi$ | order parameter magnitude and mean phase |
| $r_0$, $r_\infty$ | initial and asymptotic order parameter |
| $\hat r_\infty$ | the *measured* plateau, as against the closed-form $r_\infty$ |
| $Z(\phi)$ | the phase response to one stimulus |
| $N$ | population size in oscillators |
| | *extension 2* |
| $\Theta_i$ | phase of oscillator $i$ in the two-layer model |
| $I$, $I_{\mathrm{mask}}$ | light intensity as coupling loss; its masking part |
| $I_{\max} = K - K_c$ | intensity at which synchrony disappears |
| $I_c = K - K_c/(1 - r^{\ast 2})$ | intensity at which the population collapses |
| $\langle r\rangle$ | coherence averaged over one display window |
| $N(t)$, $N_n$ | population; its value after $n$ yearly steps |
| $N_{\max}$, $N_0$ | carrying capacity; initial population |
| $g(r) = \beta + \alpha r$ | **per-capita net growth rate** (not $\gamma$) |
| $\alpha$, $\beta$ | coherence-driven recruitment; baseline mortality |
| $r^\ast = -\beta/\alpha$ | persistence threshold in coherence |
| $f$, $t_{\mathrm{collapse}}$ | collapse fraction of $N_{\max}$; time to reach it |

Four symbols in section 6 are not listed above: $Y_{\max}$, $\kappa$, $\phi_c$ and $y_0$ are
arguments of the borrowed phase-response function, not part of this project's model, and are
defined where they are used.

---

## 2. Finite N: the order-N reduction

Evaluated literally, the coupling sum costs $\mathcal{O}(N^2)$ per time step. Writing
$R_x = \frac{1}{N}\sum_j \cos\theta_j$ and $R_y = \frac{1}{N}\sum_j \sin\theta_j$ and expanding
the sine turns it into

$$\frac{1}{N}\sum_j \sin(\theta_j - \theta_i) = R_y\cos\theta_i - R_x\sin\theta_i,$$

which costs $\mathcal{O}(N)$. This is an algebraic identity, not an approximation, which is
worth confirming rather than asserting: §5 check 2 compares the two forms directly and finds
them equal to $8.9\times10^{-16}$, i.e. floating-point noise. That is what makes the
$N = 1000$ ensemble in the 3D scene cheap enough to animate, and the twenty light intensities
of §8, eight seeds each at $N = 1000$, cheap enough to sweep.

---

## 3. Infinite N: the Ott-Antonsen reduction

For a **Lorentzian** (Cauchy) frequency distribution of half-width $\gamma$ centred on
$\omega_0$,

$$g(\omega) = \frac{\gamma}{\pi\left[(\omega - \omega_0)^2 + \gamma^2\right]},$$

the Ott-Antonsen ansatz collapses the infinite-dimensional continuity equation onto a
one-dimensional invariant manifold, on which the order parameter obeys a single exact scalar
ODE [Ott & Antonsen 2008]:

$$\dot{r} = \left(\frac{K}{2} - \gamma\right) r - \frac{K}{2} r^3.$$

This is a supercritical pitchfork in $r$:

| | fixed points | stability |
|---|---|---|
| $K < K_c$ | $r = 0$ | stable |
| $K > K_c$ | $r = 0$, $r_\infty = \sqrt{1 - 2\gamma/K}$ | $r = 0$ unstable, $r_\infty$ stable |

with

$$K_c = 2\gamma, \qquad r_\infty = \sqrt{1 - \frac{2\gamma}{K}} \quad (K > K_c).$$

Near threshold $r_\infty \sim \sqrt{(K - K_c)/K_c}$ — the square-root growth characteristic of a
pitchfork, and the reason the bifurcation figure rises so steeply just past $K_c$.

**Noise shifts the threshold and breaks the ansatz.** Adding independent white noise of
intensity $D$ to each oscillator moves the critical coupling to $K_c = 2(\gamma + D)$
[Sakaguchi 1988; Acebrón et al. 2005]. The Ott-Antonsen manifold is *not* invariant once
$D > 0$, because the diffusion term enters the $n$-th circular moment as $-n^2 D$ while every
other term is proportional to $n$, so no single equation for one variable can reproduce all
modes. This document therefore uses the noisy threshold as a quoted result rather than deriving
it, and it does not measure the noisy case either: the finite $N$ sweeps that do are on the
`both-extensions` branch, and §8.1 cites one of them.

### Relaxation below threshold, and what it is not

Linearizing about $r = 0$ gives growth rate $K/2 - \gamma$. For $K < K_c$ this is negative, so a
coherent initial condition decays **exponentially at rate $\gamma - K/2$** to the incoherent
state. The second scene of simulation 1 shows exactly this: $K = 1.5$, $\gamma = 1$, so
$r$ decays at rate $0.25$ from $r_0 = 0.95$.

This decay is **not Landau damping**, and an earlier version of this documentation mislabelled
it as such. Landau damping is a phase-mixing phenomenon in the full kinetic equation, in which
coherence decays even though the linearization has no eigenvalue with negative real part. The
Ott-Antonsen reduction cannot exhibit it, because it has already restricted the dynamics to a
finite-dimensional invariant manifold on which the approach to $r = 0$ is an ordinary
exponential. [Acebrón et al. 2005] and [Strogatz 2000] draw the distinction carefully.

---

## 4. The Gaussian threshold is a different number

Simulations 1 and 3 use a Lorentzian, where $K_c = 2\gamma$. The 3D ensemble (simulation 2) and
the phase-response sweeps use a **Gaussian** spread, and the threshold is not the same formula.
In general $K_c = 2/(\pi g(0))$ [Kuramoto 1984; Strogatz 2000], so for $g$ Gaussian with
standard deviation $\sigma$:

$$K_c = \frac{2}{\pi g(0)} = \frac{2\sigma\sqrt{2\pi}}{\pi} \approx 1.5958\sigma.$$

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

Wherever an exact answer exists, the code is checked against it.
[`validate_closed_form.py`](validate_closed_form.py) runs nine independent checks and exits
non-zero if any tolerance is breached, so it doubles as a regression test. Checks 1–5 cover the
three models of §§1–6, check 6 guards a duplication of the mean-field right-hand side that is
deliberate, and checks 7–9 cover extension 2 (§8).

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
| 6 | the phase layer's drift vs. `kuramoto_3d_sync`'s | $0$ (exactly) |
| 7 | the yearly map vs. `solve_ivp` on the same ODE | $3.8\times10^{-12}$ rel. |
| 8 | the $I_c$, $I_{\max}$ identities; the $K-I$ drift degeneracy | $4.7\times10^{-16}$; $1.4\times10^{-17}$ |
| 9 | simulated collapse threshold vs. the closed-form $I_c$ | $0.014$ in $I/I_{\max}$ |

Checks 2, 3, 5, 6 and 8 are exact identities and come out at machine precision. Check 9 is the
loosest, because its simulated side carries sampling noise, and it is the only one that puts a
particle simulation on one side rather than comparing two evaluations of formulas — which is what
would catch a parameterization mismatch between the two layers of §8. Checks 3 and 6 compare two
codepaths against each other too, but both sides are copies of one formula, so what they catch is
copy drift rather than a modelling error.

Two of the checks were themselves corrected, which is worth recording.

**Check 7 is the load-bearing one for extension 2, and it was verified to be so rather than
assumed:** swapping the exact yearly map for an Euler step of the same ODE makes it fail on both
of its criteria — $20$ relative error against `solve_ivp`, and escape from $[0, N_{\max}]$ at
$|g| = 2$.

**Check 9 was tightened for the opposite reason.** As first written it asserted $g \le 0$ at
$I = 0.5I_{\max}$, which measures $-0.0029$ against a three-seed standard error of $0.012$ —
a quarter of a standard error from failing on seed luck alone. It now reports the interpolated
crossing against a tolerance set from the finite $N$ shift that §8.5 measures.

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

The fix is specific — integrate longer near $K_c$ — and tightening solver tolerances does
nothing, because the error is not a discretization error. The validator encodes this by holding
the near-threshold window to a separate, explicitly looser tolerance rather than quietly
loosening the global one.

---

## 6. The phase-response experiment

This section is **exploratory**. It asks a question with a borrowed function and reports what
came out; it does not reproduce any firefly measurement and it does not settle the question it
raises.

**What is borrowed.** The tanh phase-response functions in
[`kuramoto_led_firesync_bifur.py`](kuramoto_led_firesync_bifur.py) — `wrap1`, `wrap_half`,
`_alpha`, `R_tanh_step`, `Z_from_R`, `make_tanh_prc` — are taken verbatim from
[`peleg-lab/led_firesync`](https://github.com/peleg-lab/led_firesync/blob/master/simulation/prc_simulator.py)
[Martin et al. 2026]. They are not our work. Everything around them is: upstream is an
event-driven *single* oscillator driven by discrete LED onsets, with no pairwise coupling and no
ODE solver, whereas this project builds an all-to-all continuous-time mean-field ensemble. Only
the PRC function crosses over, so this is not a replication. Earlier work on firefly synchrony
as a mathematical problem is [Mirollo & Strogatz 1990] and [Ermentrout 1991].

**The parameters are a choice, not a fit.** `make_tanh_prc(Ymax, kappa, phi_c, y0, ...)` has no
defaults upstream, and this project's values $Y_{\max} = 0.25$, $\kappa = 5$, $\phi_c = 0$,
$y_0 = 0$ lie outside upstream's own search grid on three of four axes. The consequential one is
$y_0 = 0$, which makes $Z(-\phi) = -Z(\phi)$ exactly — a **perfectly odd** PRC, which is
precisely the case with no excitation–inhibition asymmetry, the effect the upstream paper is
named after. It also moves the jump discontinuity in $Z$ from $\phi \approx 0$, where it has a
clean reading, to the antipode $\phi = \pm 0.5$, where it has none. The two regimes are
qualitatively different couplings, not variations on each other.

**A threshold without a magic number.** The original criterion was the first $K$ with
$r > 0.25$, and the $0.25$ was unexplained. It is now measured: the floor is taken from the
sweep's own $K = 0$ point and $K_c$ is the first $K$ whose mean $r$ exceeds
$\text{floor} + 3\text{SD}$, interpolated between grid points. Over 10 seeds at $K = 0$,
$N = 100$,

$$r_{\text{floor}} = 0.0893 \pm 0.0372,$$

against the prediction $0.886/\sqrt{N} = 0.0886$ — agreement to three decimal places, and a
small independent confirmation that the setup is sound. The resulting threshold is
$0.0893 + 3(0.0372) = 0.201$, which lands near the old hand-picked $0.25$; the original number
was a reasonable guess that simply was not derived from anything.

**Does the shape of the phase response matter?** Three coupling rules, all normalized to unit
peak amplitude so that a given $K$ means the same coupling strength in each case: the symmetric
(odd) PRC at $y_0 = 0$; an asymmetric PRC in upstream's own regime ($y_0 = 0.98$, $\kappa = 10$,
$Y_{\max} = 0.50$); and plain sinusoidal Kuramoto coupling. Mean $\pm$ 1 SD over 10 realizations:

| $K$ | symmetric PRC | asymmetric PRC | sine |
|---|---|---|---|
| $0.00$ | $0.089 \pm 0.037$ | $0.089 \pm 0.037$ | $0.089 \pm 0.037$ |
| $0.79$ | $0.190 \pm 0.087$ | $0.087 \pm 0.037$ | $0.249 \pm 0.121$ |
| $1.58$ | $0.825 \pm 0.040$ | $0.086 \pm 0.036$ | $0.900 \pm 0.026$ |
| $2.37$ | $0.943 \pm 0.012$ | $0.091 \pm 0.039$ | $0.967 \pm 0.006$ |
| $3.00$ | $0.968 \pm 0.006$ | $0.094 \pm 0.042$ | $0.980 \pm 0.003$ |

| coupling | $K_c$ estimate | max $r$ reached |
|---|---|---|
| physical PRC ($2\pi K$ scaling) | $0.508$ | $0.993$ |
| symmetric PRC, normalized | $0.800$ | $0.968$ |
| sine, normalized | $0.685$ | $0.980$ |
| **asymmetric PRC, normalized** | **none detected** | **$0.094$** |

At matched peak amplitude the symmetric PRC and the sine track each other and both saturate near
$r = 1$, while **the asymmetric PRC never leaves the finite-size noise floor** — its maximum
over the whole sweep is $0.094$ against a floor of $0.089$, and probing out to $K = 12$, four
times the plotted range, still shows no transition.

The normalization is load-bearing and it checks out: the normalized sine reduces to standard
Kuramoto, for which §4 predicts $K_c = 0.957$ at this project's $\sigma = 0.6$, and the measured
sine curve rises through exactly that. Normalizing instead by the first Fourier sine coefficient
would have aligned the thresholds by construction and hidden the effect being looked for.

**The honest reading is a question, not a conclusion:** is the asymmetry suppressing
synchronization, or is a continuous-time mean-field model simply the wrong frame for an
asymmetric PRC? There is a concrete reason to suspect the latter — upstream's asymmetric $Z$
carries its discontinuity at $\phi \approx 0$ and is applied at *discrete* flash events, and
averaging such a function continuously over all pairs smears exactly the near-zero structure
that makes it work. A pulse-coupled, event-driven model [Mirollo & Strogatz 1990] might
synchronize where this one cannot. Settling it is out of scope; see §11.

---

**§7 is deliberately absent, and the numbering is left with the gap.** It held extension 1:
the time a swarm takes to synchronize, how that time grows with the population, and artificial
light at night acting on that clock. This version does not carry it. That work lives whole on
the `both-extensions` branch — two modules, their cached sweeps, and figures 07, 09 and 11 —
and the number was left standing rather than closed up, so that the two versions agree about
what each section is. The figure numbering has gaps for the same reason (§10).

---

## 8. Extension 2: coherence as a demographic rate

Everything above asks *whether* a swarm synchronizes. None of it asks what being weakly
synchronized **costs**. This extension closes that gap by making coherence a rate: if finding a
mate depends on a coherent display, then $r$ is not only an order parameter, it is a per-capita
birth rate. The question changes from "does the swarm synchronize tonight" to "does the
population still exist in thirty years".

It is deliberately small — no new closure, no new solver, no stochastic layer. The phase layer is
[`phase_layer.py`](phase_layer.py), this repository's finite $N$ integrator, run over one display
window; the population layer is three lines of algebra. What it buys is a result the algebra
predicts and the simulation then shifts: **there is a band of light intensity in which the
display is still visibly synchronous and the population is nonetheless going extinct.**

```bash
python population_model.py --compute   # writes data/population_model.npz
python plot_population.py              # figures 13, 14, 16, no re-solve
```

### 8.1 The model, and the one constant that was removed

Light enters as a reduction of the effective coupling, which is where the documented mechanisms
act — masking of the bioluminescent signal and suppression of flashing both degrade how strongly
one firefly is driven by the others [Owens & Lewis 2018]:

$$\frac{d\Theta_i}{dt} = \omega_i + (K-I)r\sin(\psi-\Theta_i),
\qquad 0 \le I \le K .$$

The upper limit is a modelling boundary, not a technicality: above $I = K$ the coupling changes
sign and this becomes a *repulsive* Kuramoto model, in which incoherence is actively stabilized.
That is a different model, not a stronger version of this one.

On the yearly scale, logistic growth [Verhulst 1838] whose per-capita rate is last season's
coherence:

$$\frac{dN}{dt} = g(r)N\left(1-\frac{N}{N_{\max}}\right),
\qquad g(r) = \beta + \alpha r, \qquad \alpha > 0,\ \beta < 0 .$$

An earlier version carried a third constant, an additive baseline $\nu \le 0$ for the natural
difficulty of synchronizing, so that $g = \beta + \nu + \alpha r$. It was removed, and the reason
is worth stating rather than hiding: $\beta$ and $\nu$ appear **only** in the sum $\beta + \nu$,
so no measurement of $N(t)$ or $r(t)$ can separate them. The removal is exact; the model lost no
expressive power.

The growth rate is written $g$ and not $\gamma$ on purpose — $\gamma$ is the Lorentzian
half-width everywhere above, and reusing it would put $K_c = 2\gamma$ and $g(r)$ in the same
equation.

**One intensity absorbs both light channels.** Light acts on a swarm two ways: masking lowers
$K_{\mathrm{eff}}$, and the phase noise of spurious stimuli raises $K_c$. This extension carries
one intensity for both, and the justification
is algebra rather than convenience. Since $K_c = 2(\gamma+D)$, the systems $(K,\gamma,D)$ and
$(K-2D,\gamma,0)$ share both $K_c$ and the linear growth rate $\lambda$, so

$$I \longleftrightarrow I_{\mathrm{mask}} + 2D$$

is **exact at linear order** — it reproduces the threshold and the timescale, which is more than
a dimensional argument would give. Where it stops being exact is the plateau height, and that is
the weakest joint in this extension, so it is stated plainly. A noise sweep at matched $\hat K$
measured the plateau rising from $0.706$ at pure frequency spread to $0.787$ at $D = 2\gamma$:
noise is *gentler* on coherence. That measurement is not reproduced here — it belongs to the
sweeps on the `both-extensions` branch — but it is what gives the simplification below its sign,
so it is cited rather than assumed.
Folding $D$ into $I$ therefore swaps a gentle channel for a harsh one and **understates**
coherence, by about 10% across the range measured here and by more in the pure-noise limit.
Understating coherence overstates the harm, so every threshold below is conservative *in a known
direction*. A simplification whose error has a sign is defensible; one whose error has no sign is
not.

### 8.2 What the model gives before any simulation

The point of writing these down first is that the simulation then has something to be checked
against rather than merely explored.

**A persistence threshold.** $g(r) > 0$ exactly when $r > r^\ast \equiv -\beta/\alpha$. Only the
*ratio* matters, so $\alpha$ and $\beta$ are not independently meaningful for any threshold.

**Two critical intensities, and they are not equal.** With $r_\infty = \sqrt{1-K_c/(K-I)}$,

$$I_{\max} = K - K_c \quad (\text{synchrony disappears}), \qquad
I_c = K - \frac{K_c}{1-r^{\ast 2}} \quad (\text{the population collapses}),$$

$$I_{\max} - I_c = K_c\frac{r^{\ast 2}}{1-r^{\ast 2}} > 0$$

for **every** $r^\ast \in (0,1)$. The gap is not a feature of the parameters chosen below; it is a
property of the model. There is always a band of light in which the swarm still synchronizes,
measurably and visibly, and the population still declines to extinction.

The same shape turns up in the light sweep on the `both-extensions` branch, where the intensity
at which a swarm stops producing a *detectable* rhythm, about $0.23$ to $0.24$, sits strictly
below the intensity $0.25$ at which synchrony is mathematically lost. In both cases the system
fails before the bifurcation, and for a reason the bifurcation analysis cannot see — there,
detectability at finite $N$; here, demography.

Reading $I_c$ the other way: it *falls* as $r^\ast$ rises and reaches zero at
$r^\ast = \sqrt{1-K_c/K}$, the unlit plateau. A population demanding more coherence than its own
best night can supply is doomed at $I = 0$.

**The equilibrium carries one bit.** Because $g$ multiplies the entire right-hand side it sets
the sign of the flow, not its destination: $N^\ast = N_{\max}$ when $g>0$ and $N^\ast = 0$ when
$g<0$, independently of $|g|$. A plot of equilibrium population against light intensity is a step
function, so **all the content is in the transient** and the observable reported below is the
time to collapse. That was forced by the algebra, not chosen for looks.

**The collapse time, exactly.** Setting $N(t) = fN_{\max}$ in the closed-form logistic and
solving gives, with $A \equiv N_0/N_{\max}$,

$$|g|t_{\mathrm{collapse}} = C \equiv \ln\left[\frac{A(1-f)}{f(1-A)}\right]
\qquad\text{(exact; } C = \ln 19 = 2.9444 \text{ here)} .$$

No linearization and no small $N$ limit. The familiar $\ln(N_0/fN_{\max})$ is its $A \to 0$ limit
and is 22% low at $A = \tfrac12$. This is the sharpest prediction in the extension, and §8.6
tests it.

### 8.3 The yearly map is the logistic solved, not stepped

Euler-stepping the population layer is not merely inaccurate here, it is qualitatively wrong. If
a step overshoots $N_{\max}$ while $g<0$, both $N$ and $(1-N/N_{\max})$ carry the signs that make
$\dot N > 0$, so the iteration turns around and **diverges in finite time**: the population blows
up instead of going extinct. The criterion is exact — an Euler step from inside $[0,N_{\max}]$ is
$N\left[1+g(1-N/N_{\max})\right]$, and since $0 \le 1-N/N_{\max} \le 1$ the bracket changes sign
if and only if $|g| > 1$ per step. So the integrator is replaced, not the model:

$$N_{n+1} = \frac{N_{\max}N_n e^{g_n}}{N_{\max}+N_n\left(e^{g_n}-1\right)},
\qquad g_n = \beta + \alpha\langle r\rangle_n,$$

which is the same ODE **solved**, maps $[0,N_{\max}]$ into itself for either sign of $g$, and
admits none of the spurious period-doubling of the discrete logistic. The $e^{g}-1$ is evaluated
as `expm1` so the small $|g|$ limit does not lose digits.

Across the sweep $g \in [-0.863, +0.264]$, so these runs would not in fact have blown up — but
the margin to $|g|>1$ is a factor of $1.16$, not orders of magnitude, and it closes entirely as
$N \to \infty$, where $g \to \beta = -1$ at the boundary. Check 7 confirms the criterion by
failing, on both accuracy and interval invariance, when the map is swapped back for Euler.

One more trap, because it cost a run: $N_0 = N_{\max}$ is a fixed point of the logistic for
**either** sign of $g$, so starting at carrying capacity gives a population that never moves. The
runs start at $N_0 = N_{\max}/2$.

| symbol | value | note |
|---|---|---|
| $K_c = 2\gamma$ | $0.10472$ rad/s | from the $12$ s *P. carolinus* burst period [Moiseff & Copeland 2010] and a stated $10$% spread in period |
| $K$ | $2K_c$ (main); $1.5K_c, 2K_c, 3K_c$ | $\hat K = 2$: comfortably synchronous, clear of the critical rounding |
| display window | $2.5$ h | the length of a night's display — a modelling choice, not a measurement |
| $N$, seeds | $1000$, $8$ per intensity | chance floor $0.886/\sqrt N = 0.028$ |
| $I$ | $0 \to 0.98I_{\max}$, 20 values | dense near $I_c$ |
| $r^\ast$ | $1/\sqrt3 = 0.5774$ | **chosen**, to put $I_c$ at exactly $\tfrac12 I_{\max}$ |
| $\beta$ | $-1.0$ per year | one-year e-folding with no display |
| $\alpha$ | $\sqrt3 = 1.7321$ per year | **derived** as $-\beta/r^\ast$, not chosen |
| $N_{\max}$, $N_0$ | $10^4$, $N_{\max}/2$ | |
| collapse | $N < 0.05N_{\max}$ | over a 300-year run |

Total compute: $18.6$ minutes for all three sweeps.

### 8.4 The phase layer has one effective parameter

![coherence against light](figures/13_coherence_vs_light.png)

$K$ and $I$ enter the phase layer only through the difference $K-I$, so a two-dimensional sweep
collapses to one dimension. This is a result, not bookkeeping, and panel (b) is the test: three
couplings, $1.5K_c$, $2K_c$ and $3K_c$, each swept in $I$, fall on one curve.

The sweep contains an exact instance of it. $(K-I)/K_c = 1.500$ occurs **twice** — once as
$K = 1.5K_c$ unlit, once as $K = 3K_c$ at half its maximum intensity — and both give
$\langle r\rangle = 0.5798$. Check 8 confirms the degeneracy at the level of the drift itself:
two different $(K,I)$ pairs with the same difference agree to $1.4\times10^{-17}$.

Twenty-one of the 24 points agree with the closed form to within $0.010$ in $r$. The three
nearest threshold do not, and all three miss it upward: $\hat K = 1.08$ by $+0.010$,
$\hat K = 1.04$ by $+0.027$, and $\hat K = 1.02$ by $+0.041$. That is finite-size
**critical rounding** — $r$ is a non-negative quantity whose fluctuations at finite $N$ do not
vanish when its mean does, so the measured plateau is lifted above $r_\infty$ inside the critical
region [Hong et al. 2015] — and it is why every conclusion below is drawn away from $I_{\max}$
rather than at it.

This was a test that could have failed: a sign error or a mismatched parameterization between the
two layers would have shown up here as three separate curves. What it buys for interpretation is
that there is no separate "bright site" and "weakly coupled site" — reducing coupling by habitat
fragmentation and reducing it by floodlighting are the same perturbation of this model.

### 8.5 The threshold moves, and by about five percent

The residual strip under panel (a) shows two small deficits, and both push the collapse threshold
the same way. The **night average sits below its own plateau** at all 20 intensities, by $0.5$ to
1.8%, because the average runs over the whole display window and so includes the climb out of
incoherence while the plateau is read from the final quarter — the time a swarm spends getting
coherent, reappearing as a demographic quantity. And the **plateau itself sits
below the closed-form $r_\infty$** away from threshold, by $-0.82$% on average, an ordinary
finite-size effect. Following the crossing of $r^\ast = 0.5774$ through each curve in turn:

| coherence measure | $I_c / I_{\max}$ | shift |
|---|---:|---:|
| closed form $r_\infty$ | $0.5000$ | — |
| measured plateau $\hat r_\infty$ | $0.4864$ | $-0.0136$ |
| night average $\langle r\rangle$ | $0.4746$ | $-0.0254$ |

So the measured collapse threshold lands **below** the closed form, by $0.025I_{\max}$ or
5.1% of $I_c$, and the two causes are close to equal: 54% finite $N$ plateau deficit,
46% night averaging. Feeding the model a realistic night rather than an idealized plateau
makes the population fail *earlier* than the algebra predicts, so the closed-form $I_c$ is an
optimistic bound.

The direction matters and would have been reported either way. Both deficits are downward by
construction — one is an average over a window that includes the climb, the other a finite-size
offset away from threshold — so a shift coming out *upward* would have meant the two layers were
parameterized inconsistently, and that is what the result would have said.

The lethal window widens accordingly, from $0.500I_{\max}$ to $0.525I_{\max}$. Throughout it
the swarm is nowhere near undetectable: the night average at the measured $I_c$ is $0.577$,
**twenty times** the chance floor of $0.028$, and even at $0.98I_{\max}$ it is still $7.3$
times the floor.

### 8.6 The population is binary; the transient is not

![population trajectories](figures/14_population_trajectories.png)

| $I/I_{\max}$ | $\langle r\rangle$ | $g$ (per year) | collapse | predicted $C/\lvert g\rvert$ |
|---:|---:|---:|---:|---:|
| 0.00 | 0.6999 | $+0.2122$ | — | — |
| 0.30 | 0.6340 | $+0.0981$ | — | — |
| 0.45 | 0.5867 | $+0.0163$ | — | — |
| 0.49 | 0.5711 | $-0.0109$ | 271 yr | 270 yr |
| 0.53 | 0.5548 | $-0.0390$ | 76 yr | 75 yr |
| 0.60 | 0.5235 | $-0.0932$ | 32 yr | 32 yr |
| 0.80 | 0.3895 | $-0.3253$ | 10 yr | 9 yr |

The last two columns are the test of §8.2's exact law, and it passes: every collapsing intensity
matches $C/|g|$ to within a year. Over all 82 collapsing realizations the product $|g|t$ comes
out at $3.0690 \pm 0.1469$ against $C = 2.9444$, which is $+4.2$% — and that residual is not a
tolerance but a **bracket**. The map records collapse at the first whole year past the true
crossing, so $t$ is late by between zero and one step and $|g|t$ must lie in $[C,C+|g|]$. All
82 runs do, their position within the bracket spans $0.008$ to $0.991$ with mean $0.478$ —
uniform, as rounding requires — and subtracting the expected half step gives $2.9386$, which is
$-0.2$% from exact. **The population layer is correct to two parts in a thousand.**

The curves do not settle anywhere intermediate — that is the binary equilibrium, visible. What
justifies plotting the transient at all is the fourth row: an intensity only 2% past the
measured threshold takes **271 years** to resolve its fate, five times any conservation planning
horizon. The binary equilibrium is reached only in principle.

One step of the map is taken to be one generation and one generation to be one year. *Photinus*
larvae are reported to spend one to two years as larvae [Faust 2017], and no study has yet
precisely documented the life-cycle duration of any *Photinus* species, so this is an
approximation whose *direction* is known rather than its size: if development takes two years,
every time above is a lower bound on calendar time by roughly a factor of two. It moves no
threshold, because thresholds depend on the sign of $g$ and not its size.

Across all 20 intensities, 8 seeds and 300 years, every $N_n$ stayed inside $[0, N_{\max}]$.

### 8.7 The window where synchrony and survival disagree

![the persistence window](figures/16_persistence_window.png)

This is the result the extension exists to produce. The plane is light intensity against the
persistence threshold $r^\ast$; the black curve is $I_c(r^\ast)$ from the algebra, the orange
curve is the same boundary measured from simulated nights, and everything between the boundary
and $I_{\max}$ is the window.

The simulated boundary lies to the **left** of the analytic one over most of the plane, at 17 of
23 rows, and the offset is not constant: it runs from $-0.039I_{\max}$ to $+0.022I_{\max}$,
deepening as $r^\ast$ rises and reversing sign at small $r^\ast$. The reversal is not noise and
not a separate finding — a boundary at small $r^\ast$ is crossed close to $I_{\max}$, which is
exactly where the critical rounding of §8.4 lifts measured coherence above $r_\infty$. One
mechanism, visible twice.

The boundary reaches $I = 0$ at $r^\ast = \sqrt{1-K_c/K} = 0.707$ in closed form and at $0.700$
in simulation, which is simply the unlit night average. Above that, no light level permits
persistence.

What the figure is for is the sentence it supports. **Inside the window, the one observable a
field survey can cheaply collect — is the display synchronous? — returns the healthy answer while
the population declines.** A swarm observed to flash in unison is consistent with a population on
its way out, and the gap formula says how far wrong that cheap observable can be.

### 8.8 What this extension does not model

**The binary equilibrium is a property of the model, not of fireflies.** Real populations settle
at reduced densities; $g$ multiplying the whole logistic cannot select an interior equilibrium.
Producing one would need light to enter $N_{\max}$ as well as $g$, or a density dependence in $g$.

**There is no feedback from population size onto coherence.** A declining population should
find synchrony harder, which would accelerate the collapse; here $r$ is independent of $N$. In
the mean-field limit $r_\infty$ is $N$-independent, and the ladder on the `both-extensions`
branch measured a synchronized duty cycle of $\ge 0.99$ for $N \ge 50$ — intermittency sets in
only below about fifty oscillators — so the mechanism by which a small swarm would actually
lose coherence does not switch on until the population is two orders of magnitude below
$N_{\max}$. The omission therefore biases collapse times long and leaves the thresholds — which
are set near $N_{\max}$ — alone, which is the direction a conservative model should err in.

**Light is a rate, not a habitat.** $I$ enters only through $g$, and $N_{\max}$ is independent of
light. That is defensible for a light source that degrades signalling without removing habitat, and
wrong for development that does both; habitat loss and light pollution are separate items on the
threat list [Lewis et al. 2020].

---

## 9. Environment hazard: activate the environment

Worth recording, because it stopped the project running at all. Any script touching a real matrix
product died instantly, with no Python traceback — `scipy.integrate.solve_ivp` whenever asked for
an interpolated output grid on a system of dimension $\ge 2$, and Manim's cairo renderer part-way
through the first animation.

Neither library is at fault. The Windows Application event log recorded exception code
**`0xC06D007F`**, the MSVC *delay-load failure* code: a DLL that could not be found. This
environment's BLAS is MKL, and MKL's default threading layer delay-loads the Intel OpenMP runtime
`libiomp5md.dll` **on the first BLAS call rather than at import time**. That DLL lives in
`<env>/Library/bin`, which is placed on `PATH` by `conda activate` — and by nothing else. The
scripts were being run as `<env>/python.exe script.py`, by absolute path, so numpy and scipy
imported cleanly, elementwise arithmetic worked, and the process died the instant anything
dispatched a genuine `gemm`.

| setting | result |
|---|---|
| `MKL_THREADING_LAYER` unset (default: `INTEL`) | **crashes** |
| `MKL_THREADING_LAYER=SEQUENTIAL` | works |
| `MKL_THREADING_LAYER=TBB` | works |
| `<env>/Library/bin` prepended to `PATH` | works |

Two generalizable lessons. A delay-load failure is **not reported where it happens** — the crash
surfaces at the first BLAS call, arbitrarily far from the import that set it up, and the process
dies without raising anything Python can catch. And **running an interpreter by absolute path is
not equivalent to activating its environment**; on Windows the difference is `PATH`, and
therefore the DLL search path. The tell is an exit with no traceback at all: a Python-level bug
leaves a traceback, a missing DLL leaves a Windows event-log entry. Check `Get-WinEvent` before
theorising.

**Always `conda activate kuramoto_project_env` — the name `environment.yml` creates — before
running anything in this repository.**

---

## 10. Figures

Figures 01–06 are Manim renders, tracked in [`figures/`](figures/) and copied there from Manim's
scratch directory by [`make_figures.py`](make_figures.py) under stable filenames:

```bash
python make_figures.py --check   # report what is missing or stale
python make_figures.py           # copy the current renders into figures/
```

`make_figures.py` refuses to copy a render older than the script which produced it. That guard
matters rather than being housekeeping: the PRC scenes changed model *and* changed what the $K$
axis means, so an older render carrying the same scene name is not merely out of date, it is
wrong.

| figure | scene |
|---|---|
| `01_order_parameter_sync` | $r(t)$ rising to the coherent state, $K = 4 > K_c$ |
| `02_order_parameter_decay` | $r(t)$ decaying from $r_0 = 0.95$, $K = 1.5 < K_c$ |
| `03_ensemble_3d` | $N = 1000$ Gaussian ensemble, 35 tracked oscillators flashing |
| `04_pitchfork_bifurcation` | $r_\infty$ vs. $K$ with $K_c = 2\gamma$ marked |
| `05_prc_bifurcation` | PRC sweep, mean over seeds with $\pm 1$ SD band |
| `06_prc_shape_comparison` | symmetric PRC vs. asymmetric PRC vs. sine |

The extension's figures are **not** Manim renders, so `make_figures.py` does not know about them.
They are written straight into `figures/` by `matplotlib` [Hunter 2007], as `.pdf` for
typesetting and `.png` for this document, and regenerate from the cached sweeps without a
re-solve.

| figure | content | written by |
|---|---|---|
| `13_coherence_vs_light` | night-averaged and plateau coherence vs. $I$, with $r^\ast$, $I_c$ and $I_{\max}$ marked; and the $K-I$ collapse across three couplings | `plot_population.py` |
| `14_population_trajectories` | $N_n$ vs. year for a ladder of intensities, under the exact yearly logistic map | `plot_population.py` |
| `16_persistence_window` | the $(I, r^\ast)$ plane: where synchrony survives the light and the population does not | `plot_population.py` |

The numbering has gaps because this is a deliberately reduced version of a larger study, and the
gaps are left standing rather than closed up so that every version agrees about what each figure
is. Figures 07, 09 and 11 are extension 1's and live on the `both-extensions` branch, with §7.
Figures 08, 10, 12 and 15 live on the `extended` branch, together with the moment-hierarchy
treatment of the noisy $N \to \infty$ case that §3 here quotes rather than derives.

All numerical work uses NumPy [Harris et al. 2020] and SciPy [Virtanen et al. 2020]; the
animations use Manim [The Manim Community Developers 2026].

---

## 11. Limitations

**What this project establishes.** The Ott-Antonsen reduction and its closed-form steady state,
verified numerically; the $\mathcal{O}(N)$ mean-field identity, verified exactly; the
Lorentzian and Gaussian thresholds, verified by formula and by simulation; and a two-layer
coupling of coherence to demography whose population half is exact to two parts in a thousand.

**What it does not.** It does not reproduce any firefly measurement. It does not settle whether
phase-response asymmetry helps or hinders synchronization (§6). Its biological parameters are
stated assumptions rather than fits — $\gamma$ most of all, and $\alpha$ and $\beta$ are chosen
to place $I_c$ conveniently rather than estimated from any population. The noisy $N \to \infty$
plateau is replaced by a conservative substitute (§8.1) rather than computed. And all coupling
here is all-to-all, whereas fireflies see neighbours. Two species are also mixed: the
phase-response curve of §6 is measured from *Photuris frontalis*, while the period, the
frequency spread and the one-year life-cycle step are *Photinus carolinus*. Nothing in the
model couples those choices, but no single animal is being described.

The single cleanest improvement available would be the true plateau under noise instead of the
conservative substitute, which would narrow the persistence window rather than widen it.

---

## 12. References

Full entries are in [`KuramotoReferences.bib`](KuramotoReferences.bib). Cited above:

**The model and its analysis.** [Kuramoto 1975], [Kuramoto 1984] — the model and the threshold
$K_c = 2/(\pi g(0))$. [Strogatz 2000] — the review that frames the stability questions.
[Acebrón et al. 2005] — the theoretical baseline, including the Landau damping distinction in
§3. [Ott & Antonsen 2008] — the exact continuum reduction. [Sakaguchi 1988] — the noisy
threshold $K_c = 2(\gamma + D)$, quoted in §3 and used in §8.1.
[Strogatz 2024], ch. 14 — the pedagogical framing throughout.

**Firefly synchrony.** [Buck & Buck 1968] — the original anticipatory-timing observations.
[Mirollo & Strogatz 1990] — pulse-coupled synchronization, the event-driven alternative §6
cannot test. [Ermentrout 1991] — an adaptive firefly model.
[Moiseff & Copeland 2010] — *Photinus carolinus* synchrony and its function; the source of the
species and the $12$ s burst period used in §8. [Faust 2017] — natural history and life cycle.
[Martin et al. 2026] and the accompanying
[`led_firesync`](https://github.com/peleg-lab/led_firesync) code — source of the PRC functions
in §6.

**Artificial light and decline.** [Owens & Lewis 2018] — artificial light at night and nocturnal
insects, the premise of §8. [Lewis et al. 2020] — firefly extinction threats, cited in §8.8.

**Population dynamics.** [Verhulst 1838] — the logistic equation.

**Finite size and numerical method.** [Hong et al. 2015] — finite-size scaling of the order
parameter near threshold, which is the critical rounding that §8.5 runs into.

**Software.** [Harris et al. 2020] NumPy; [Virtanen et al. 2020] SciPy; [Hunter 2007]
Matplotlib; [The Manim Community Developers 2026] Manim.
