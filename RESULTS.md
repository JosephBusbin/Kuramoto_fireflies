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
per-capita growth rate of §8 is written $g$, never $\gamma$. The spurious-stimulus rate
of §7.6 is $\lambda_s$, never bare $\lambda$, which is the linear growth rate.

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
| $\hat r_\infty$, $\hat\sigma_\infty$ | *measured* plateau and its standard deviation |
| $m$, $h$, $\epsilon_0$ | tolerance in $\hat\sigma_\infty$; hold window in $\tau$; tolerance floor |
| $t_{\mathrm{sync}}$ | time to synchronization |
| $S$ | synchronized duty cycle |
| $A$, $A_c$, $A_{\mathrm{night}}$ | light intensity; mathematical and nightly thresholds |
| $\lambda_s$, $Z(\phi)$ | spurious-stimulus rate; the phase response to one stimulus |
| $\langle Z\rangle$, $\langle Z^2\rangle$ | its moments: drift $\lambda_s\langle Z\rangle$, diffusion $D = \tfrac{\lambda_s}{2}\langle Z^2\rangle$ |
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
$N = 1000$ ensemble in the 3D scene cheap enough to animate, and the $N = 10^5$ ladder of §7.3
cheap enough to sweep.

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
modes. This document therefore uses the noisy threshold as a quoted result and measures the
noisy case with finite $N$ simulation (§7.4) rather than with a continuum closure.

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
[`validate_closed_form.py`](validate_closed_form.py) runs thirteen independent checks and exits
non-zero if any tolerance is breached, so it doubles as a regression test. Checks 1–5 cover the
three models of §§1–6, checks 6–10 were added with extension 1 (§7), and checks 11–13 with
extension 2 (§8).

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
| 9 | the constructed common $r_0$ start vs. its target | $2.2\times10^{-16}$ |
| 10 | Euler–Maruyama vs. $\mathrm{Var}\theta = 2Dt$ and $\mathbb{E}[r^2] = 1/N$ | $5.7\times10^{-3}$ rel. |
| 11 | the yearly map vs. `solve_ivp` on the same ODE | $3.8\times10^{-12}$ rel. |
| 12 | the $I_c$, $I_{\max}$ identities; the $K-I$ drift degeneracy | $4.7\times10^{-16}$; $1.4\times10^{-17}$ |
| 13 | simulated collapse threshold vs. the closed-form $I_c$ | $0.014$ in $I/I_{\max}$ |

Checks 2, 3, 5, 6, 9 and 12 are exact identities and come out at machine precision. Checks 10
and 13 are the loosest because both sides carry sampling noise, and check 13 is the only one
comparing two codepaths against each other rather than against theory — which is what would
catch a parameterization mismatch between the two layers of §8.

Two of the checks were themselves corrected, which is worth recording.

**Check 11 is the load-bearing one for extension 2, and it was verified to be so rather than
assumed:** swapping the exact yearly map for an Euler step of the same ODE makes it fail on both
of its criteria — $20$ relative error against `solve_ivp`, and escape from $[0, N_{\max}]$ at
$|g| = 2$.

**Check 13 was tightened for the opposite reason.** As first written it asserted $g \le 0$ at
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

## 7. Extension 1: how long synchronization takes

Sections 1–6 answer *whether* a population synchronizes. This section asks *how long it takes*,
how that time scales with the size of the population, what independent phase noise does to it,
and at what level of artificial light at night the answer stops mattering. Two new files:
[`sync_time.py`](sync_time.py) for the measurements and
[`plot_sync_time.py`](plot_sync_time.py) for the figures.

```bash
python sync_time.py --compute          # writes data/sync_time.npz
python plot_sync_time.py --show        # figures 07, 09, 11, no re-solve
```

The sweep reports its own elapsed time and records it in the cache metadata; it took $16.1$ min
on the machine used here. Plotting re-reads the cache and never re-solves.

### 7.1 Putting a clock on it

Everything above is dimensionless. To ask how long synchronization takes, the model needs a unit,
so the parameters are set from *Photinus carolinus*, the synchronous firefly of the southern
Appalachians, whose flash bursts repeat about every $12$ s [Moiseff & Copeland 2010;
Faust 2017]:

| quantity | value | where it comes from |
|---|---|---|
| burst period $T$ | $12$ s | *P. carolinus* field observation |
| $\omega_0 = 2\pi/T$ | $0.5236$ rad/s | definition |
| $\gamma$ | $0.05236$ rad/s $= 0.1\omega_0$ | a stated 10% spread in period, **not** a measurement |
| $K_c = 2(\gamma + D)$ | $0.10472$ rad/s at $D = 0$ | §3, shifted by noise — see §7.4 |
| $\hat K = K_{\mathrm{eff}}/K_c$ | $2$ for the main ladder | the one control parameter |
| $\tau = 1/(K - K_c)$ | $9.549$ s $= 0.80$ burst periods | relaxation time at $\hat K = 2$ |
| nightly display window | $2.5$ h $= 150$ min | the biological deadline |

$\gamma$ is an assumption, not data, and every result below quoted in seconds inherits it.
Results quoted in units of $\tau$ do not.

### 7.2 The infinite-N case is solved, not simulated

On the Ott-Antonsen manifold $\dot r = \lambda r - (K/2)r^3$ with $\lambda = (K - K_c)/2$ is a
Bernoulli equation. The substitution $u = r^{-2}$ linearizes it, giving the exact transient

$$r(t) = \frac{r_0r_\infty}{\sqrt{r_0^2 + (r_\infty^2 - r_0^2)e^{-2\lambda t}}},
\qquad r_\infty = \sqrt{1 - 1/\hat K},$$

and inverting it gives the time to reach $r = (1-\epsilon)r_\infty$:

$$t_\epsilon = \frac{1}{2\lambda}
\ln\left[\frac{r_\infty^2/r_0^2 - 1}{(1-\epsilon)^{-2} - 1}\right].$$

So the $N \to \infty$ case needs no solver at all, and becomes the benchmark the finite $N$
measurements are judged against. The algebraic form above is used in preference to the textbook
$r_\infty\big(1 + (r_\infty^2/r_0^2 - 1)e^{-2\lambda t}\big)^{-1/2}$ because the latter overflows
in floating point for the small $r_0$ this study needs.

### 7.3 The headline: synchronization gets slower as the population grows

![time to synchronize against population size](figures/07_sync_time_lnN.png)

The initial expectation was the opposite — more oscillators, more coupling, faster agreement. It
is wrong, and the reason is the initial condition. $N$ phases drawn at random are not perfectly
incoherent: they start at $r_0 \approx 0.886/\sqrt{N}$, so a small ensemble *starts* closer to
synchrony and skips the slow exponential escape from $r \approx 0$. At $\hat K = 2$, from a
random start, with $m = 3$, $h = 5$:

| $N$ | $t_{\mathrm{sync}}$ (s) | closed form (s) | $\epsilon_{\mathrm{eff}}$ | censored |
|---:|---:|---:|---:|---:|
| 5 | 22.8 | — | 0.522 | 0.55 |
| 10 | 13.4 | 8.3 | 0.445 | 0.23 |
| 20 | 29.2 | 20.4 | 0.352 | 0.07 |
| 50 | 41.7 | 38.6 | 0.195 | 0.03 |
| 100 | 46.0 | 50.0 | 0.134 | 0.05 |
| 200 | 59.4 | 60.5 | 0.096 | 0.05 |
| 500 | 74.5 | 74.7 | 0.058 | 0.00 |
| 1000 | 80.7 | 84.2 | 0.044 | 0.00 |
| 2000 | 88.5 | 93.9 | 0.033 | 0.00 |
| 5000 | 115.7 | 108.3 | 0.018 | 0.00 |
| 10000 | 119.0 | 117.3 | 0.014 | 0.00 |
| 100000 | 136.9 | 142.8 | 0.010 | 0.00 |

Fitted over the ladder, the random-start slope is $13.65$ s per unit $\ln N$, or $1.43\tau$.

**The predicted slope is $\tfrac32\tau$, and the $\tfrac32$ is the interesting part**, because
the obvious guess is $1$. Two things shrink as $N^{-1/2}$, not one. Substituting
$r_0 \propto N^{-1/2}$ into $t_\epsilon$ contributes $\tau\ln N$; but the tolerance is
self-calibrating — the band is $m\hat\sigma_\infty$ and the finite $N$ fluctuations
$\hat\sigma_\infty$ also fall as $N^{-1/2}$ — so $\epsilon \propto N^{-1/2}$ contributes a
further $\tfrac12\tau\ln N$. A larger population is asked to meet a stricter target, and
$\tfrac32\tau = 14.32$ s.

The measured $1.43\tau$ falls a little short because the band is
$\max(m\hat\sigma_\infty,\ 0.01\hat r_\infty)$: past $N \approx 10^4$ the 1% floor takes
over, $\epsilon$ stops shrinking, and the curve flattens, as the
$\epsilon_{\mathrm{eff}}$ column shows. The $\tfrac32$ is the slope of the unfloored law.

The second series in figure 07 is the control. Holding $r_0 = 0.05$ fixed at every $N$ switches
off the first mechanism and leaves only the tolerance, predicting $\tfrac12\tau = 4.77$ s;
measured, $5.69$ s $= 0.60\tau$ — about 40% of the random-start slope, so the decomposition
works in the right direction and roughly the right proportion.

Against the closed form, agreement is within a few percent from $N = 100$ to $N = 10^5$, which is
three decades. In absolute terms, $N = 10^4$ fireflies at $\hat K = 2$ synchronize in $119$ s —
about two minutes, or 1.3% of the night.

### 7.4 Noise does not add a mechanism; it moves the threshold

Independent white noise of strength $D$ shifts the threshold to $K_c = 2(\gamma + D)$
[Sakaguchi 1988; Acebrón et al. 2005]. Holding $\hat K = 2$ fixed while raising $D$ therefore
*raises* $K$, and at $N = 10^5$ the measured synchronization time falls from $139$ s to $44$ s
as $D$ goes from $0$ to $2\gamma$. Noisier populations synchronize faster, in seconds.

This is a trap, not a finding. The question "does noise slow synchronization down?" has no answer
until one says what is held fixed. Rescaling by each system's own relaxation rate
$2\lambda = 2(\gamma + D)(\hat K - 1)$:

| $D/\gamma$ | $K$ (rad/s) | $\tau$ (s) | measured $r_\infty$ | $t_{\mathrm{sync}}$ at $N=10^5$ (s) | $2\lambda t_{\mathrm{sync}}$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.2094 | 9.549 | 0.706 | 138.9 | 14.54 |
| 0.25 | 0.2618 | 7.639 | 0.730 | 118.8 | 15.55 |
| 0.5 | 0.3142 | 6.366 | 0.746 | 94.4 | 14.83 |
| 1 | 0.4189 | 4.775 | 0.766 | 68.2 | 14.28 |
| 2 | 0.6283 | 3.183 | 0.787 | 44.1 | 13.86 |

The last column spans $13.9$ to $15.6$, a spread of $\pm 6$% across a factor of $3$ in the raw
time. **The collapse succeeds.** Within this model, noise has no separate effect on the timing of
synchronization: everything it does is already contained in where it puts $K_c$. That is a
negative result, reported as one — the collapse was a test that could have failed.

The $r_\infty$ column carries a second result that §8.1 depends on. At matched $\hat K$, noise is
*gentler* on coherence than frequency spread: the measured plateau rises monotonically from
$0.706$ at pure spread to $0.787$ at $D = 2\gamma$. The mechanism is the Lorentzian's tails —
spread permanently excludes the far-detuned oscillators from the locked group, whereas every
oscillator under noise is pulled back toward the mean phase and only diffuses away from it.

### 7.5 Below about fifty oscillators, "when" is the wrong question

![duty cycle and censoring](figures/09_duty_cycle.png)

At $N = 5$ roughly half the realizations never satisfy the criterion at all, and the duty cycle
— the fraction of the second half of the run spent above the midpoint between the chance floor
and $\hat r_\infty$ — sits at $0.86$ to $0.89$ rather than $1$. Small ensembles synchronize, fall
apart and resynchronize. A first-passage time is not a meaningful summary of that behaviour, so
the measurement reports it as **censored** rather than inventing a number. By $N = 50$ the duty
cycle is $\ge 0.99$ and censoring has essentially vanished; the $\ln N$ law of §7.3 should be read
as applying above that.

### 7.6 Artificial light at night, as one parameter

![artificial light threshold](figures/11_alan_threshold.png)

Artificial light at night is a documented driver of insect and specifically firefly decline
[Owens & Lewis 2018; Lewis et al. 2020]. It acts through two channels at once. Masking raises the
threshold a flash must exceed to be seen, lowering the effective coupling; and stray light
sources deliver spurious flash-like stimuli, which through the project's own phase-response curve
(§6) become a diffusion term — Poisson stimuli at rate $\lambda_s$ give drift
$\lambda_s\langle Z\rangle$ and $D = \tfrac{\lambda_s}{2}\langle Z^2\rangle$ in the diffusion
limit, so $D$ is derived here rather than posited. With one intensity $A \in [0,1]$,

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
| 0.212 | 0.85 | 1.105 | 4.03 | 0.963 | 0.30 | 0.80 |
| 0.230 | 0.92 | 1.055 | 7.75 | 0.858 | 0.40 | 0.65 |
| 0.240 | 0.96 | 1.027 | 6.83 | 0.835 | 0.75 | 0.25 |
| 0.245 | 0.98 | 1.013 | 22.38 | 0.827 | 0.85 | 0.15 |

The expected result was that $t_{\mathrm{sync}}$ would cross the length of the night at some
$A_{\mathrm{night}} < A_c$, and that gap would be the finding. **It does not happen.** Even at
$A = 0.98A_c$ the nights that synchronize at all do so in $22$ minutes, well inside a $2.5$ h
window. The population fails a different way, and the last three columns are where it shows:
beyond $A \approx 0.92A_c$ the majority of realizations produce coherence that cannot be
separated from the chance level $0.886/\sqrt{500} = 0.040$, and the duty cycle falls to $0.83$ —
a sixth of the night spent out of the coherent band even on nights that do qualify.

So the operational threshold sits at $A_{\mathrm{night}} \approx 0.23$ to $0.24$, below
$A_c = 0.25$ but not far below, and **the failure mode is not lateness but absence**: the swarm
has no detectable collective rhythm, on most nights, while $K > K_c$ still holds mathematically.

Two cautions on that table. The $t_{\mathrm{sync}}$ column is a median over the realizations that
did resolve, so at $A/A_c \ge 0.96$ it is a median over three of twenty and is biased low by
selection — figure 11 marks those points with crosses rather than plotting them as measurements.
And "not resolvable" is a statement about an $N = 500$ population specifically; the chance floor
falls as $N^{-1/2}$, so a larger swarm would resolve coherence closer to $A_c$.

### 7.7 What the measurement cost, and how far to trust it

Defining "synchronized" turned out to be the hardest part of this extension, and three defects in
the criterion were found and fixed before any of the numbers above were believed.

1. **The comparison to the closed form was initially meaningless.** The measurement used a
   $3\hat\sigma$ band while the prediction used a fixed $\epsilon = 0.01$; they were different
   targets. The measured band is now converted to an effective
   $\epsilon = \mathrm{band}/\hat r_\infty$ and the prediction evaluated at it, which is why the
   $\epsilon_{\mathrm{eff}}$ column appears in §7.3 at all.
2. **The $\hat K$ sweep came out non-monotone** — at $N = 100$, synchronization appeared to take
   longer at $\hat K = 1.5$ than at $\hat K = 1.1$, which is backwards. Near threshold at small
   $N$ the band had grown comparable to $r_\infty$ and was swallowing the whole transient. A
   resolvability guard was added in response, and both sweeps became monotone.
3. **The duty cycle read $\approx 0.99$ everywhere**, because it was measured against a band
   estimated from the same tail and so was satisfied by construction. It was redefined against a
   band-independent midpoint between the chance floor and $\hat r_\infty$.

On the numerics: the noisy sweeps are integrated with Euler–Maruyama [Higham 2001]. Halving
that step at $N = 1000$, $\hat K = 2$, $D = 0.5\gamma$ over $60$ seeds moves the median by
$0.16$ s against an estimator standard error of $2.8$ s, so discretization is not a limitation
here. An earlier version of this check used $20$ seeds and
showed an apparent $10$ s shift that was realization noise — **differences smaller than the
plotted interquartile bars should not be read as real.**

---

## 8. Extension 2: coherence as a demographic rate

Extension 1 asked *when* a swarm synchronizes. It never asked what being late or being weak
**costs**. This extension closes that gap by making coherence a rate: if finding a mate depends
on a coherent display, then $r$ is not only an order parameter, it is a per-capita birth rate.
The question changes from "does the swarm synchronize tonight" to "does the population still
exist in thirty years".

It is deliberately smaller than extension 1 — no new closure, no new solver, no stochastic layer.
The phase layer is extension 1's integrator run over one display window; the population layer is
three lines of algebra. What it buys is a result the algebra predicts and the simulation then
shifts: **there is a band of light intensity in which the display is still visibly synchronous
and the population is nonetheless going extinct.**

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

**One intensity absorbs both light channels.** Extension 1 carried two: masking lowers
$K_{\mathrm{eff}}$, phase noise raises $K_c$. This extension carries one, and the justification
is algebra rather than convenience. Since $K_c = 2(\gamma+D)$, the systems $(K,\gamma,D)$ and
$(K-2D,\gamma,0)$ share both $K_c$ and the linear growth rate $\lambda$, so

$$I \longleftrightarrow I_{\mathrm{mask}} + 2D$$

is **exact at linear order** — it reproduces the threshold and the timescale, which is more than
a dimensional argument would give. Where it stops being exact is the plateau height, and that is
the weakest joint in this extension, so it is stated plainly. §7.4 measured a plateau rising from
$0.706$ at pure frequency spread to $0.787$ at $D = 2\gamma$: noise is *gentler* on coherence.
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

This is the same shape as extension 1's finding that the operative threshold $A_{\mathrm{night}}$
sits strictly below the mathematical one $A_c$ (§7.6). In both extensions the system fails before
the bifurcation, and for a reason the bifurcation analysis cannot see — there, detectability at
finite $N$; here, demography.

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
$N \to \infty$, where $g \to \beta = -1$ at the boundary. Check 11 confirms the criterion by
failing, on both accuracy and interval invariance, when the map is swapped back for Euler.

One more trap, because it cost a run: $N_0 = N_{\max}$ is a fixed point of the logistic for
**either** sign of $g$, so starting at carrying capacity gives a population that never moves. The
runs start at $N_0 = N_{\max}/2$.

| symbol | value | note |
|---|---|---|
| $K_c = 2\gamma$ | $0.10472$ rad/s | inherited from extension 1 |
| $K$ | $2K_c$ (main); $1.5K_c, 2K_c, 3K_c$ | $\hat K = 2$ is extension 1's working point |
| display window | $2.5$ h | inherited |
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
$\langle r\rangle = 0.5798$. Check 12 confirms the degeneracy at the level of the drift itself:
two different $(K,I)$ pairs with the same difference agree to $1.4\times10^{-17}$.

Every one of the 24 points agrees with the closed form to within $0.010$ in $r$, except the
single near-threshold point at $\hat K = 1.02$, which sits $+0.041$ high. That is finite-size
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
incoherence while the plateau is read from the final quarter — this is extension 1's
$t_{\mathrm{sync}}$ result reappearing as a demographic quantity. And the **plateau itself sits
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

The direction matters and would have been reported either way. Extension 1 predicts a downward
shift; had it come out upward, the two-layer model would have been inconsistent with extension 1,
and that is what the result would have said.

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

**There is no feedback from population size onto coherence.** A declining population should find
synchrony harder, which would accelerate the collapse; here $r$ is independent of $N$. In the
mean-field limit $r_\infty$ is $N$-independent, and §7.5 measured a duty cycle $\ge 0.99$ for
$N \ge 50$, so the mechanism by which a small swarm would actually lose coherence does not switch
on until the population is two orders of magnitude below $N_{\max}$. The omission therefore
biases collapse times long and leaves the thresholds — which are set near $N_{\max}$ — alone,
which is the direction a conservative model should err in.

**Light is a rate, not a habitat.** $I$ enters only through $g$, and $N_{\max}$ is independent of
light. That is defensible for a light source that degrades signalling without removing habitat,
and wrong for development that does both.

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

**Always `conda activate MATH441_project_env` before running anything in this repository.**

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

The extension figures are **not** Manim renders, so `make_figures.py` does not know about them.
They are written straight into `figures/` by `matplotlib` [Hunter 2007], as `.pdf` for
typesetting and `.png` for this document, and regenerate from the cached sweeps without a
re-solve.

| figure | content | written by |
|---|---|---|
| `07_sync_time_lnN` | $t_{\mathrm{sync}}$ vs. $N$, both initial-condition protocols, against the exact closed form | `plot_sync_time.py` |
| `09_duty_cycle` | duty cycle $S$ and censored fraction vs. $N$ — where intermittency appears | `plot_sync_time.py` |
| `11_alan_threshold` | sync time vs. artificial-light intensity, against the length of the night | `plot_sync_time.py` |
| `13_coherence_vs_light` | night-averaged and plateau coherence vs. $I$, with $r^\ast$, $I_c$ and $I_{\max}$ marked; and the $K-I$ collapse across three couplings | `plot_population.py` |
| `14_population_trajectories` | $N_n$ vs. year for a ladder of intensities, under the exact yearly logistic map | `plot_population.py` |
| `16_persistence_window` | the $(I, r^\ast)$ plane: where synchrony survives the light and the population does not | `plot_population.py` |

The numbering has gaps because this is a deliberately reduced version of a larger study; the
figures that filled them live on the `extended` branch, together with the moment-hierarchy
treatment of the noisy $N \to \infty$ case that §3 here quotes rather than derives.

All numerical work uses NumPy [Harris et al. 2020] and SciPy [Virtanen et al. 2020]; the
animations use Manim [The Manim Community Developers 2026].

---

## 11. Limitations

**What this project establishes.** The Ott-Antonsen reduction and its closed-form steady state,
verified numerically; the $\mathcal{O}(N)$ mean-field identity, verified exactly; the Lorentzian
and Gaussian thresholds, verified by formula and by simulation; a measured $\ln N$ law for the
time to synchronize, with its coefficient predicted and explained; a single-parameter account of
artificial light at night; and a two-layer coupling of coherence to demography whose population
half is exact to two parts in a thousand.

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
threshold $K_c = 2(\gamma + D)$, quoted in §3 and used in §7.4 and §8.1.
[Strogatz 2024], ch. 14 — the pedagogical framing throughout.

**Firefly synchrony.** [Buck & Buck 1968] — the original anticipatory-timing observations.
[Mirollo & Strogatz 1990] — pulse-coupled synchronization, the event-driven alternative §6
cannot test. [Ermentrout 1991] — an adaptive firefly model.
[Moiseff & Copeland 2010] — *Photinus carolinus* synchrony and its function; the source of the
species used in §7.1. [Faust 2017] — natural history and life cycle.
[Martin et al. 2026] and the accompanying
[`led_firesync`](https://github.com/peleg-lab/led_firesync) code — source of the PRC functions
in §6.

**Artificial light and decline.** [Owens & Lewis 2018] — artificial light at night and nocturnal
insects, the premise of §7.6 and §8. [Lewis et al. 2020] — firefly extinction threats.

**Population dynamics.** [Verhulst 1838] — the logistic equation.

**Finite size and numerical method.** [Hong et al. 2015] — finite-size scaling of the order
parameter near threshold, which is the critical rounding that §8.5 runs into.
[Higham 2001] — the Euler–Maruyama scheme used for every noisy sweep.

**Software.** [Harris et al. 2020] NumPy; [Virtanen et al. 2020] SciPy; [Hunter 2007]
Matplotlib; [The Manim Community Developers 2026] Manim.
