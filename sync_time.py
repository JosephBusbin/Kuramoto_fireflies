"""How long does a firefly population take to synchronize?

The rest of this repository answers *whether* a population synchronizes. This module
answers *how long it takes*, for the infinite-oscillator case and for a ladder of
finite N, with and without white noise standing in for artificial light at night.

Three things are worth knowing before reading the code.

1. The infinite-N noiseless case is not simulated, because it is exactly solvable.
   The Ott-Antonsen ODE dr/dt = (K/2 - gamma) r - (K/2) r^3 is a Bernoulli equation,
   linearized by u = r^-2, with solution

       r(t) = r0 * r_inf / sqrt(r0^2 + (r_inf^2 - r0^2) exp(-2*lambda*t))

   and therefore a closed-form time to reach (1 - eps) * r_inf. See
   `oa_closed_form` / `oa_sync_time`. The simulations are measured *against* this.

2. Sync time grows like log(N), it does not shrink. A random incoherent start has
   r0 ~ 0.886/sqrt(N), so a small ensemble begins much closer to synchrony and skips
   most of the slow exponential escape from r = 0. Feeding that r0 into the closed
   form gives t_sync ~ (log N + const) / (K - Kc). This is the headline result, and
   it is the opposite of the intuition that small populations are slow.

3. The control parameter is K_hat = K / Kc with Kc = 2*(gamma + D), not K. Noise
   raises the threshold, so holding K fixed while adding noise walks the system
   toward threshold and conflates "noise adds jitter" with "noise approaches the
   critical point". Every sweep here holds K_hat fixed and rescales K instead.

Everything is integrated in the rotating frame (mean frequency zero). The mean
frequency rotates every phase equally and so leaves r untouched; carrying it would
only force the solver to track an irrelevant fast rotation. OMEGA_0 and
BURST_PERIOD_S below exist purely to convert results into seconds and minutes.

Run it with:

    python sync_time.py --compute      # all sweeps -> data/sync_time.npz
    python sync_time.py --compute --quick   # coarse version, for a smoke test
    python sync_time.py --time         # timing probe only, no cache written
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ----------------------------------------------------------------------------------
# Physical constants and units
# ----------------------------------------------------------------------------------

# Photinus carolinus, the synchronous firefly of the southern Appalachians, flashes in
# bursts with a period of roughly 10-15 s. 12 s is taken as the time unit. The nightly
# display window is roughly 2-3 h after dusk; 2.5 h is used as the budget a population
# has to get synchronized in. Both numbers are modelling choices rather than
# measurements made here, and both are stated as such in the write-up.
BURST_PERIOD_S = 12.0
OMEGA_0 = 2.0 * np.pi / BURST_PERIOD_S
NIGHT_WINDOW_S = 2.5 * 3600.0

# Lorentzian half-width at half-maximum of the natural-frequency distribution. Set to
# 10% of the mean frequency, i.e. a population whose flash periods vary by about 10%.
# This is an assumption, not a measurement.
GAMMA = 0.1 * OMEGA_0

# The N-ladder runs at this K_hat: comfortably above threshold (r_inf = 0.707) but not
# so far above that the population becomes a metronome. Essentially all of the
# variation in sync time lives in K_hat between 1 and 10.
K_HAT_MAIN = 2.0

# Log-spaced, so a scaling law can actually be fitted. The user's original ladder had a
# factor-of-ten gap at the top and a dense cluster at 200-500 where little happens.
N_LADDER = (5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10_000, 100_000)

# Noise levels for Part B, as multiples of GAMMA. D = 0 reproduces Part A.
D_OVER_GAMMA = (0.0, 0.25, 0.5, 1.0, 2.0)

# K_hat - 1 values for the critical-slowing-down sweep, log spaced because the
# divergence is in (K_hat - 1).
K_HAT_EXCESS = (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0)
K_HAT_SWEEP_N = (100, 1000, 10_000)

# ----------------------------------------------------------------------------------
# The synchronization criterion
# ----------------------------------------------------------------------------------

# r must sit within M_TOL measured standard deviations of its measured plateau, and
# stay there for H_HOLD relaxation times. Both are fixed across every case in the
# study: no per-N tuning, which is the whole point. A fixed absolute tolerance would
# have had to be hand-widened as N shrank, and a fixed 15 s hold would have been
# meaningless near threshold where the system's own relaxation time is minutes.
M_TOL = 3.0
H_HOLD = 5.0

# ...but the band is floored at EPS_FLOOR * r_inf. Without a floor, a large noiseless
# ensemble converges so cleanly that its measured tail SD is ~1e-5, the band collapses,
# and the criterion silently becomes a precision test on the exponential tail instead
# of a synchronization test. With the floor, the noiseless large-N case reduces exactly
# to the closed form's eps-criterion and is directly comparable to theory, while noisy
# and small-N cases are governed by the 3-sigma branch as intended. Which branch bound
# each case is recorded in the cache.
EPS_FLOOR = 0.01

TAIL_FRACTION = 0.25  # plateau estimated from the final quarter, as elsewhere in repo
DUTY_FRACTION = 0.50  # duty cycle measured over the final half, post-transient

# ----------------------------------------------------------------------------------
# Discretization
# ----------------------------------------------------------------------------------

# t_max is set in relaxation times, never in absolute seconds. Near threshold tau
# diverges, so a fixed t_max would silently censor exactly the runs that matter and
# produce a plot that looks fine and is wrong. The log(N) term is the escape time from
# r0 ~ N^-1/2 predicted by the closed form.
T_MAX_SLACK_TAUS = 8.0
STEPS_PER_TAU = 20.0  # output-grid resolution, also RK45's max_step

DT_TAUS = 0.01  # Euler-Maruyama step, as a fraction of tau
KICK_MAX_RAD = 0.1  # ...but never let one noise increment exceed this many radians

R0_COMMON = 0.05  # the constructed common start, for the secondary protocol

# No single run may exceed this. A near-threshold or heavily-lit population's predicted
# sync time diverges, so without a cap a sweep would never finish -- and a run that
# fails to synchronize inside a bounded night is precisely the result, recorded as
# censoring rather than as a longer number.
T_MAX_CAP_S = 4.0 * NIGHT_WINDOW_S

CACHE_PATH = Path(__file__).parent / "data" / "sync_time.npz"


def n_seeds_for(n: int) -> int:
    """Seed count, scaled down as N grows.

    Per-realization scatter shrinks like N^-1/2, so equal precision in the estimate
    needs fewer realizations at large N. Scaling the seed count this way flattens the
    cost curve (cost grows like N * seeds) and keeps N = 100,000 in the study instead
    of forcing the ladder to be truncated.
    """
    if n <= 100:
        return 40
    if n <= 1000:
        return 20
    if n <= 10_000:
        return 8
    return 3


# ----------------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------------

def k_critical(gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    """Kc = 2*(gamma + D). Noise raises the threshold; that is the whole reason K_hat
    rather than K is the control parameter."""
    return 2.0 * (gamma + d_noise)


def coupling_from_k_hat(k_hat: float, gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    return k_hat * k_critical(gamma, d_noise)


def growth_rate(k_coupling: float, gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    """lambda = (K - Kc)/2. The relaxation rate toward r_inf is 2*lambda; the escape
    rate away from r = 0 is lambda. They differ by a factor of two and it is easy to
    quote the wrong one."""
    return 0.5 * (k_coupling - k_critical(gamma, d_noise))


def relaxation_time(k_coupling: float, gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    """tau = 1/(2*lambda) = 1/(K - Kc). Sets t_max, dt and the hold window."""
    return 1.0 / (k_coupling - k_critical(gamma, d_noise))


def mean_field_drift(theta: np.ndarray, omega: np.ndarray, k_coupling: float) -> np.ndarray:
    """d(theta)/dt for all-to-all sine coupling, in O(N) rather than O(N^2) time.

    Uses sin(theta_j - theta_i) = sin(theta_j)cos(theta_i) - cos(theta_j)sin(theta_i),
    so the double sum collapses onto the two mean-field components. Identical in
    content to `kuramoto_3d_sync.kuramoto_mean_field_ode`, which the 3D scene uses;
    check 6 of validate_closed_form.py asserts the two agree to machine precision, so
    the duplication is a tested invariant rather than a place for them to drift. It is
    duplicated rather than imported because that module imports Manim, and this one
    runs long sweeps that have no business paying for a rendering library.

    Trailing axis is the oscillator axis, so this works on (N,) and on (n_seeds, N).
    """
    cos_theta = np.cos(theta)
    sin_theta = np.sin(theta)
    rx = cos_theta.mean(axis=-1, keepdims=True)
    ry = sin_theta.mean(axis=-1, keepdims=True)
    return omega + k_coupling * (ry * cos_theta - rx * sin_theta)


def order_parameter(theta: np.ndarray) -> np.ndarray:
    """r = |mean(exp(i*theta))| over the trailing axis."""
    return np.hypot(np.cos(theta).mean(axis=-1), np.sin(theta).mean(axis=-1))


def draw_frequencies(n: int, rng: np.random.Generator, gamma: float = GAMMA,
                     size: tuple[int, ...] | None = None) -> np.ndarray:
    """Lorentzian natural frequencies, mean zero (rotating frame).

    A standard Cauchy scaled by gamma *is* a Lorentzian of half-width gamma. Drawn
    randomly rather than placed at quantiles: random draws are what "the fireflies
    have a common frequency only by chance" actually means, and at N = 5 the two
    differ enormously.
    """
    shape = (n,) if size is None else size
    return gamma * rng.standard_cauchy(shape)


# ----------------------------------------------------------------------------------
# Initial conditions: two protocols
# ----------------------------------------------------------------------------------

def random_incoherent_phases(n: int, rng: np.random.Generator) -> np.ndarray:
    """Uniform phases. The primary protocol.

    E[r] ~ 0.886/sqrt(N) for such a draw, so r0 falls with N. That is not a confound
    to be engineered away: at dusk the population is synchronized only by chance, and
    the N-dependence of that chance alignment is part of the biology. It is also where
    the log(N) scaling comes from.
    """
    return rng.uniform(0.0, 2.0 * np.pi, size=n)


def _quantile_phases(n: int, rho: float) -> np.ndarray:
    """N phases at the quantiles of a wrapped Cauchy density of concentration rho.

    The wrapped Cauchy is the Poisson kernel on the circle -- precisely the density
    the Ott-Antonsen manifold consists of -- and its quantile function is the circular
    Mobius map, in closed form:

        theta = 2*arctan( ((1-rho)/(1+rho)) * tan(u/2) ),    u uniform on (-pi, pi).

    Two properties make it the right choice here. Its mean resultant length is exactly
    rho, so the root-find below starts on the answer, and its quantiles cost two
    vectorized transcendentals instead of a numerical distribution inversion.
    `scipy.stats.vonmises.ppf` would also work mathematically but inverts per element:
    measured at 239 s for one call at N = 100,000, against 0.004 s here, and the
    root-find makes tens of calls.

    rho = 0 is the uniform limit, a perfect N-gon, giving r = 0 exactly at every N.
    """
    u = 2.0 * np.pi * (np.arange(1, n + 1) - 0.5) / n - np.pi
    if rho <= 1e-15:
        return u
    return 2.0 * np.arctan(((1.0 - rho) / (1.0 + rho)) * np.tan(0.5 * u))


def concentration_for_r0(n: int, r0: float) -> float:
    """Concentration whose N wrapped-Cauchy quantiles give exactly r = r0."""
    if r0 <= 0.0:
        return 0.0
    hi = min(0.5 * (1.0 + r0), 1.0 - 1e-12)
    while order_parameter(_quantile_phases(n, hi)) < r0:
        hi = 0.5 * (hi + 1.0)
        if 1.0 - hi < 1e-13:
            raise ValueError(f"r0={r0} unreachable at N={n}")
    return float(brentq(lambda rho: order_parameter(_quantile_phases(n, rho)) - r0,
                        0.0, hi, xtol=1e-15, rtol=8.9e-16))


def constructed_phases(n: int, r0: float, rng: np.random.Generator) -> np.ndarray:
    """N phases with r exactly equal to r0, at any N down to 2. The secondary protocol.

    Sampling cannot do this. A random draw at N = 5 lands at r ~ 0.886/sqrt(5) = 0.40,
    nowhere near incoherence, so a *common* low r0 across the whole ladder is simply
    not available by sampling. Placing the phases at the quantiles of a wrapped Cauchy
    density and solving for its concentration does reach it, because the 0.886/sqrt(N)
    floor is a property of *random* draws and not a bound on r: a deterministic
    low-discrepancy arrangement sits below it.

    The point of this protocol is a control. With r0 held fixed the only remaining
    N-dependence is the dynamics, so the measurement can be compared against an
    infinite-N prediction that no longer moves with N because of its starting point.
    The density used is also the one the infinite-N theory lives on, so the finite-N
    and infinite-N initial conditions agree by construction rather than by accident.
    """
    theta = _quantile_phases(n, concentration_for_r0(n, r0))
    # A global rotation and a shuffle: neither changes r, both remove the artificial
    # ordering so phase carries no information about which frequency an oscillator got.
    theta = theta + rng.uniform(0.0, 2.0 * np.pi)
    rng.shuffle(theta)
    return theta


def initial_phases(n: int, protocol: str, rng: np.random.Generator) -> np.ndarray:
    if protocol == "random":
        return random_incoherent_phases(n, rng)
    if protocol == "common":
        return constructed_phases(n, R0_COMMON, rng)
    raise ValueError(f"unknown protocol {protocol!r}")


def incoherent_floor(n: int) -> float:
    """E[r] for N uniform random phases: sqrt(pi)/2 / sqrt(N) = 0.886/sqrt(N).

    For N i.i.d. uniform phases N*r^2 converges to Exp(1), so E[r] = Gamma(3/2)/sqrt(N).
    This repository already measured it: 0.0893 +- 0.0372 against 0.0886 predicted at
    N = 100. It is the coherence a population shows by pure chance, and therefore the
    reference every statement about "synchronized" has to clear.
    """
    return 0.5 * np.sqrt(np.pi) / np.sqrt(n)


def expected_r0(n: int, protocol: str) -> float:
    """The r0 each protocol starts from, for the closed-form prediction."""
    if protocol == "common":
        return R0_COMMON
    return incoherent_floor(n)


# ----------------------------------------------------------------------------------
# The exact infinite-N noiseless solution
# ----------------------------------------------------------------------------------

def r_infinity(k_hat: float) -> float:
    """r_inf = sqrt(1 - 1/K_hat), equivalently sqrt(1 - Kc/K)."""
    return float(np.sqrt(max(0.0, 1.0 - 1.0 / k_hat)))


def oa_closed_form(t: np.ndarray, k_coupling: float, gamma: float = GAMMA,
                   r0: float = 0.05) -> np.ndarray:
    """Exact r(t) for the Ott-Antonsen ODE.

    dr/dt = lambda*r - (K/2)*r^3 is a Bernoulli equation; u = r^-2 turns it linear and
    gives

        r(t) = r0 * r_inf / sqrt(r0^2 + (r_inf^2 - r0^2) * exp(-2*lambda*t)).

    Written this way rather than with exp(+lambda*t) in the numerator so it cannot
    overflow at large t.
    """
    lam = growth_rate(k_coupling, gamma, 0.0)
    r_inf = r_infinity(k_coupling / k_critical(gamma, 0.0))
    if lam <= 0.0:
        # Below threshold r decays to zero at rate |lambda|; no cubic saturation.
        return r0 * np.exp(lam * np.asarray(t, dtype=float))
    decay = np.exp(-2.0 * lam * np.asarray(t, dtype=float))
    return r0 * r_inf / np.sqrt(r0**2 + (r_inf**2 - r0**2) * decay)


def oa_sync_time(k_coupling: float, gamma: float = GAMMA, r0: float = 0.05,
                 eps: float = EPS_FLOOR) -> float:
    """Closed-form time for r to first reach (1 - eps) * r_inf.

        t_eps = (1/(2*lambda)) * log[ (r_inf^2/r0^2 - 1) / ((1-eps)^-2 - 1) ]

    Returns 0.0 when r0 already exceeds the target (small N can start above it), and
    nan below threshold where there is no plateau to reach.
    """
    lam = growth_rate(k_coupling, gamma, 0.0)
    if lam <= 0.0:
        return float("nan")
    r_inf = r_infinity(k_coupling / k_critical(gamma, 0.0))
    if not 0.0 < eps < 1.0 or r0 >= (1.0 - eps) * r_inf:
        return 0.0
    numer = (r_inf / r0) ** 2 - 1.0
    denom = (1.0 - eps) ** -2 - 1.0
    return float(np.log(numer / denom) / (2.0 * lam))


# ----------------------------------------------------------------------------------
# The criterion
# ----------------------------------------------------------------------------------

def sync_statistics(t: np.ndarray, r: np.ndarray, tau: float, n: int,
                    m: float = M_TOL, h: float = H_HOLD) -> dict[str, float]:
    """Time to synchronization and duty cycle for one r(t) trace.

    t_sync is the first time r enters the band |r - r_inf_hat| <= band and then stays
    inside it for at least h*tau. It is nan when that never happens: censoring is
    data -- at small N with noise a population can synchronize, fall apart and
    resynchronize, so a run that never qualifies is a result, not a failure.

    It is also nan when the synchronized state is not *resolvable*: if the band reaches
    down past the coherence a population of this size shows by chance, then "r has
    settled near its plateau" and "r is fluctuating incoherently" are the same
    statement and no sync time exists. Without this guard the criterion silently
    returns small numbers exactly where it should refuse to answer -- near threshold at
    small N, where it made the K_hat sweep non-monotone.

    duty is the fraction of the final half of the trace spent more than halfway from
    chance alignment to the measured plateau. It deliberately does *not* use the band:
    a band estimated from the same tail is satisfied almost by construction, which made
    an earlier version report ~0.99 everywhere and measure nothing. It stays meaningful
    under intermittency, and it is the quantity artificial light degrades most
    meaningfully -- a population synchronized for 30% of the night is a clearer harm
    than one that took longer to get there once.
    """
    t = np.asarray(t, dtype=float)
    r = np.asarray(r, dtype=float)
    tail = r[int((1.0 - TAIL_FRACTION) * r.size):]
    r_inf_hat = float(tail.mean())
    sigma_hat = float(tail.std(ddof=1)) if tail.size > 1 else 0.0

    sigma_band = m * sigma_hat
    floor_band = EPS_FLOOR * r_inf_hat
    band = max(sigma_band, floor_band)
    floor = incoherent_floor(n)
    resolvable = (r_inf_hat - band) > floor

    # The tolerance the measurement actually applied, as a fraction of the plateau.
    # The closed-form prediction is evaluated at this eps rather than at EPS_FLOOR, so
    # the two are measuring the same thing and the comparison means something.
    eps_eff = band / r_inf_hat if r_inf_hat > 0.0 else float("nan")

    t_sync = float("nan")
    if resolvable:
        inside = np.abs(r - r_inf_hat) <= band
        hold = h * tau
        padded = np.concatenate(([False], inside, [False]))
        edges = np.flatnonzero(padded[1:] != padded[:-1])
        for first, last in zip(edges[0::2], edges[1::2]):
            if t[last - 1] - t[first] >= hold:
                t_sync = float(t[first])
                break

    half = r[int((1.0 - DUTY_FRACTION) * r.size):]
    duty_threshold = 0.5 * (floor + r_inf_hat)
    duty = float(np.mean(half > duty_threshold))

    return {
        "t_sync": t_sync,
        "duty": duty,
        "r_inf_hat": r_inf_hat,
        "sigma_hat": sigma_hat,
        "band": band,
        "eps_eff": eps_eff,
        "resolvable": float(resolvable),
        # 1.0 when the measured-SD branch set the band, 0.0 when the eps floor did.
        "band_from_sigma": float(sigma_band >= floor_band),
    }


# ----------------------------------------------------------------------------------
# Part A: noiseless, adaptive RK45
# ----------------------------------------------------------------------------------

def run_window(n: int, tau: float) -> tuple[float, int]:
    """(t_max, num_steps) for one run, expressed in relaxation times.

    The log(N) term is the escape time from r0 ~ N^-1/2 that the closed form predicts,
    H_HOLD covers the hold window the criterion needs on top of it, and the slack
    absorbs the constant term plus any finite-N slowdown.
    """
    taus = T_MAX_SLACK_TAUS + np.log(n) + H_HOLD
    t_max = float(taus * tau)
    if t_max > T_MAX_CAP_S:
        t_max = T_MAX_CAP_S
        taus = t_max / tau
    return t_max, int(max(200, round(taus * STEPS_PER_TAU)))


def solve_part_a(n: int, k_hat: float, seed: int, protocol: str = "random",
                 gamma: float = GAMMA,
                 t_max: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """One noiseless realization. Returns (t_grid, r).

    `t_max` overrides the run_window length, for a caller that needs the trace over a
    window of its own choosing rather than one scaled to the relaxation time -- the
    population model of extension 2 wants exactly one night, every time, because it
    averages r over the night. The output-grid rule is unchanged: STEPS_PER_TAU points
    per relaxation time, with the same floor, so a near-threshold night (large tau, few
    relaxation times to a night) is not left under-sampled.
    """
    k_coupling = coupling_from_k_hat(k_hat, gamma, 0.0)
    tau = relaxation_time(k_coupling, gamma, 0.0)
    if t_max is None:
        t_max, num_steps = run_window(n, tau)
    else:
        t_max = float(t_max)
        num_steps = int(max(200, round((t_max / tau) * STEPS_PER_TAU)))

    rng = np.random.default_rng(seed)
    omega = draw_frequencies(n, rng, gamma)
    theta0 = initial_phases(n, protocol, rng)

    # Integrated adaptively and resampled onto a uniform grid with np.interp, as every
    # other solver in this repository does. max_step caps the step at tau/20 so the
    # resampling error stays well below the fluctuation scale the criterion measures.
    solution = solve_ivp(
        fun=lambda _t, y: mean_field_drift(y, omega, k_coupling),
        t_span=(0.0, t_max), y0=theta0, method="RK45",
        max_step=t_max / num_steps,
    )
    t_grid = np.linspace(0.0, t_max, num_steps)
    theta = np.vstack([np.interp(t_grid, solution.t, row) for row in solution.y])
    return t_grid, order_parameter(theta.T)


# ----------------------------------------------------------------------------------
# Part B: white noise, Euler-Maruyama
# ----------------------------------------------------------------------------------

def euler_maruyama_step_size(tau: float, d_noise: float) -> float:
    """dt = tau/100, but never large enough for one noise kick to exceed 0.1 rad.

    Both constraints matter. Scaling with tau is what lets the near-threshold runs
    work at all, since their dynamics are genuinely slower; the absolute cap stops the
    sqrt(2*D*dt) increment from becoming a large angle once tau grows to minutes.
    """
    dt = DT_TAUS * tau
    if d_noise > 0.0:
        dt = min(dt, KICK_MAX_RAD**2 / (2.0 * d_noise))
    return float(dt)


def solve_part_b(n: int, k_hat: float, d_noise: float, seeds: int, seed: int = 0,
                 protocol: str = "random",
                 gamma: float = GAMMA) -> tuple[np.ndarray, np.ndarray]:
    """`seeds` noisy realizations at once. Returns (t_grid, r) with r shape (steps, seeds).

    dtheta_i = [omega_i + (K/N) sum_j sin(theta_j - theta_i)] dt + sqrt(2 D dt) * xi,
    i.e. Acebron et al. 2005 eq. 23, integrated by Euler-Maruyama. For *additive*
    noise Euler-Maruyama is strong order 1.0, so there is nothing to gain from a
    Milstein correction here.

    All realizations advance in one vectorized step as an (seeds, N) array, which costs
    barely more than one realization because the inner loop is memory-bound. r is read
    off the same cos/sin already computed for the drift, so it is free.
    """
    k_coupling = coupling_from_k_hat(k_hat, gamma, d_noise)
    tau = relaxation_time(k_coupling, gamma, d_noise)
    t_max, _ = run_window(n, tau)
    dt = euler_maruyama_step_size(tau, d_noise)
    n_steps = int(round(t_max / dt))

    rng = np.random.default_rng(seed)
    omega = draw_frequencies(n, rng, gamma, size=(seeds, n))
    theta = np.vstack([initial_phases(n, protocol, rng) for _ in range(seeds)])

    amplitude = np.sqrt(2.0 * d_noise * dt)
    r = np.empty((n_steps + 1, seeds))
    for step in range(n_steps + 1):
        cos_theta = np.cos(theta)
        sin_theta = np.sin(theta)
        rx = cos_theta.mean(axis=-1, keepdims=True)
        ry = sin_theta.mean(axis=-1, keepdims=True)
        r[step] = np.hypot(rx[:, 0], ry[:, 0])
        if step == n_steps:
            break
        theta += dt * (omega + k_coupling * (ry * cos_theta - rx * sin_theta))
        if amplitude > 0.0:
            theta += amplitude * rng.standard_normal(theta.shape)

    return np.linspace(0.0, t_max, n_steps + 1), r


# ----------------------------------------------------------------------------------
# Aggregation
# ----------------------------------------------------------------------------------

def summarize(stats: list[dict[str, float]]) -> dict[str, float]:
    """Median and IQR over realizations, plus the censoring fraction.

    Median and IQR rather than mean and SD because a first-passage time is
    right-skewed, and because some realizations may not have synchronized at all --
    a mean over the uncensored ones only would be a biased number.
    """
    times = np.array([s["t_sync"] for s in stats], dtype=float)
    finite = times[np.isfinite(times)]
    quartiles = np.percentile(finite, [25, 50, 75]) if finite.size else [np.nan] * 3
    return {
        "t_median": float(quartiles[1]),
        "t_q25": float(quartiles[0]),
        "t_q75": float(quartiles[2]),
        "censored": float(np.mean(~np.isfinite(times))),
        "duty": float(np.mean([s["duty"] for s in stats])),
        "r_inf_hat": float(np.mean([s["r_inf_hat"] for s in stats])),
        "sigma_hat": float(np.mean([s["sigma_hat"] for s in stats])),
        "band_from_sigma": float(np.mean([s["band_from_sigma"] for s in stats])),
        "eps_eff": float(np.mean([s["eps_eff"] for s in stats])),
        "resolvable": float(np.mean([s["resolvable"] for s in stats])),
        "n_realizations": float(len(stats)),
    }


_SUMMARY_KEYS = ("t_median", "t_q25", "t_q75", "censored", "duty", "r_inf_hat",
                 "sigma_hat", "band_from_sigma", "eps_eff", "resolvable",
                 "n_realizations")


def _stack(rows: list[dict[str, float]]) -> dict[str, np.ndarray]:
    return {key: np.array([row[key] for row in rows], dtype=float)
            for key in _SUMMARY_KEYS}


# ----------------------------------------------------------------------------------
# Artificial light at night, as a single control parameter
# ----------------------------------------------------------------------------------

# One intensity A in [0, 1] drives both documented mechanisms at once:
#
#   masking    -- a firefly perceives fewer of its neighbours' flashes reliably,
#                 lowering the effective coupling: K_eff = K0 * (1 - A).
#   false cues -- uncorrelated spurious flash-like stimuli (flicker, headlights,
#                 reflections) arriving as a Poisson process of rate lambda and acting
#                 through a phase-response curve Z give, in the diffusion limit, a
#                 drift lambda*<Z> and a diffusion D = (lambda/2)*<Z^2>. So the noise
#                 channel is derived from the PRC machinery already in this repository
#                 rather than being a free knob: D = D_MAX * A.
#
# Both act on the same scalar K_hat = K_eff / (2*(gamma + D)). Sync time diverges like
# (K_hat - 1)^-1, so there are two thresholds and they are not the same number:
#
#   A_c       -- K_hat reaches 1 and synchrony becomes impossible, and
#   A_night   -- t_sync first exceeds the nightly display window, so the population
#                effectively never synchronizes even though K > Kc still holds.
#
# A_night < A_c strictly, and the gap between them *is* critical slowing down.
ALAN_K0 = 2.0 * K_HAT_MAIN * GAMMA  # A = 0 puts the population at K_HAT_MAIN
ALAN_D_MAX = 2.0 * GAMMA
ALAN_N = 500
ALAN_A_OVER_AC = (0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.96, 0.98)

def alan_parameters(intensity: float) -> tuple[float, float, float]:
    """(K_eff, D, K_hat) at ALAN intensity A."""
    k_eff = ALAN_K0 * (1.0 - intensity)
    d_noise = ALAN_D_MAX * intensity
    return k_eff, d_noise, k_eff / k_critical(GAMMA, d_noise)


def alan_critical_intensity() -> float:
    """A_c = (K0 - 2*gamma) / (K0 + 2*D_max), where K_hat(A) reaches 1."""
    return (ALAN_K0 - 2.0 * GAMMA) / (ALAN_K0 + 2.0 * ALAN_D_MAX)


# ----------------------------------------------------------------------------------
# Sweeps
# ----------------------------------------------------------------------------------

def sweep_ladder_a(ladder: tuple[int, ...], protocol: str,
                   verbose: bool = True) -> dict[str, np.ndarray]:
    """Part A: the noiseless N-ladder. The log(N) headline."""
    k_coupling = coupling_from_k_hat(K_HAT_MAIN)
    tau = relaxation_time(k_coupling)
    rows, predicted = [], []
    for n in ladder:
        seeds = n_seeds_for(n)
        stats = []
        for s in range(seeds):
            t, r = solve_part_a(n, K_HAT_MAIN, seed=1000 * s + n, protocol=protocol)
            stats.append(sync_statistics(t, r, tau, n))
        row = summarize(stats)
        rows.append(row)
        predicted.append(oa_sync_time(k_coupling, GAMMA, expected_r0(n, protocol),
                                      eps=row["eps_eff"]))
        if verbose:
            print(f"    N={n:>7} seeds={seeds:>2}  t_med={row['t_median']:8.2f}s"
                  f"  (closed form {predicted[-1]:7.2f}s, eps={row['eps_eff']:.3f})"
                  f"  cens={row['censored']:.2f} res={row['resolvable']:.2f}",
                  flush=True)
    out = _stack(rows)
    out["n_values"] = np.array(ladder, dtype=float)
    out["t_predicted"] = np.array(predicted, dtype=float)
    out["tau"] = np.array([tau])
    return out


def sweep_ladder_b(ladder: tuple[int, ...], d_over_gamma: tuple[float, ...],
                   verbose: bool = True) -> dict[str, np.ndarray]:
    """Part B: the same ladder at several noise levels, K_hat held fixed.

    K is rescaled at each D so that K_hat stays at K_HAT_MAIN. Holding K fixed instead
    would have walked the system toward threshold as D grew and conflated the jitter
    the noise adds with the threshold shift it causes.
    """
    rows, meta = [], []
    for d_ratio in d_over_gamma:
        d_noise = d_ratio * GAMMA
        k_coupling = coupling_from_k_hat(K_HAT_MAIN, GAMMA, d_noise)
        tau = relaxation_time(k_coupling, GAMMA, d_noise)
        if verbose:
            print(f"  D/gamma = {d_ratio}:  K = {k_coupling:.5f}, tau = {tau:.2f}s",
                  flush=True)
        for n in ladder:
            seeds = n_seeds_for(n)
            t, r = solve_part_b(n, K_HAT_MAIN, d_noise, seeds, seed=7000 + n)
            stats = [sync_statistics(t, r[:, j], tau, n) for j in range(seeds)]
            row = summarize(stats)
            row["d_over_gamma"] = d_ratio
            row["n"] = float(n)
            row["tau"] = tau
            row["two_lambda"] = 2.0 * growth_rate(k_coupling, GAMMA, d_noise)
            rows.append(row)
            if verbose:
                print(f"    N={n:>7} seeds={seeds:>2}  t_med={row['t_median']:8.2f}s"
                      f"  r_inf={row['r_inf_hat']:.3f}  duty={row['duty']:.3f}"
                      f"  cens={row['censored']:.2f} res={row['resolvable']:.2f}",
                      flush=True)
        meta.append(d_ratio)
    out = _stack(rows)
    for key in ("d_over_gamma", "n", "tau", "two_lambda"):
        out[key] = np.array([row[key] for row in rows], dtype=float)
    return out


def sweep_k_hat(excess: tuple[float, ...], n_values: tuple[int, ...],
                verbose: bool = True) -> dict[str, np.ndarray]:
    """Critical slowing down: sync time against K_hat - 1, noiseless.

    Sync time is essentially a function of K_hat alone (times the time unit), and it
    diverges like (K_hat - 1)^-1 as threshold is approached. Nearly all of the
    variation lives in K_hat between 1 and 10; raising K far beyond that buys shorter
    runs and nothing else.
    """
    rows = []
    for n in n_values:
        seeds = n_seeds_for(n)
        for dk in excess:
            k_hat = 1.0 + dk
            k_coupling = coupling_from_k_hat(k_hat)
            tau = relaxation_time(k_coupling)
            stats = []
            for s in range(seeds):
                t, r = solve_part_a(n, k_hat, seed=31_000 * s + n, protocol="random")
                stats.append(sync_statistics(t, r, tau, n))
            row = summarize(stats)
            row["n"] = float(n)
            row["k_hat"] = k_hat
            row["tau"] = tau
            row["t_predicted"] = oa_sync_time(k_coupling, GAMMA,
                                              expected_r0(n, "random"),
                                              eps=row["eps_eff"])
            rows.append(row)
            if verbose:
                print(f"    N={n:>6} K_hat={k_hat:5.2f}  t_med={row['t_median']:9.2f}s"
                      f"  (closed form {row['t_predicted']:9.2f}s)"
                      f"  res={row['resolvable']:.2f}", flush=True)
    out = _stack(rows)
    for key in ("n", "k_hat", "tau", "t_predicted"):
        out[key] = np.array([row[key] for row in rows], dtype=float)
    return out


def sweep_alan(a_over_ac: tuple[float, ...], verbose: bool = True) -> dict[str, np.ndarray]:
    """Sync time against artificial-light intensity, both channels active."""
    a_c = alan_critical_intensity()
    rows = []
    for ratio in a_over_ac:
        intensity = ratio * a_c
        k_eff, d_noise, k_hat = alan_parameters(intensity)
        tau = relaxation_time(k_eff, GAMMA, d_noise)
        seeds = n_seeds_for(ALAN_N)
        t, r = solve_part_b(ALAN_N, k_hat, d_noise, seeds, seed=90_000)
        stats = [sync_statistics(t, r[:, j], tau, ALAN_N) for j in range(seeds)]
        row = summarize(stats)
        row.update({"intensity": intensity, "a_over_ac": ratio, "k_hat": k_hat,
                    "k_eff": k_eff, "d_noise": d_noise, "tau": tau})
        rows.append(row)
        if verbose:
            print(f"    A={intensity:.4f} (A/Ac={ratio:.2f})  K_hat={k_hat:6.3f}"
                  f"  t_med={row['t_median']:9.1f}s = {row['t_median']/60.0:6.2f}min"
                  f"  duty={row['duty']:.3f}  cens={row['censored']:.2f}"
                  f"  res={row['resolvable']:.2f}", flush=True)
    out = _stack(rows)
    for key in ("intensity", "a_over_ac", "k_hat", "k_eff", "d_noise", "tau"):
        out[key] = np.array([row[key] for row in rows], dtype=float)
    out["a_critical"] = np.array([a_c])
    return out


# ----------------------------------------------------------------------------------
# Cache
# ----------------------------------------------------------------------------------

QUICK_LADDER = (5, 20, 100, 500, 2000)
QUICK_D = (0.0, 0.5)
QUICK_EXCESS = (0.1, 0.5, 2.0)
QUICK_N = (100, 1000)
QUICK_ALAN = (0.0, 0.5, 0.9)


def compute_and_cache(quick: bool = False) -> dict[str, np.ndarray]:
    """Run every sweep once and write the results to data/sync_time.npz."""
    ladder = QUICK_LADDER if quick else N_LADDER
    d_ratios = QUICK_D if quick else D_OVER_GAMMA
    excess = QUICK_EXCESS if quick else K_HAT_EXCESS
    k_hat_n = QUICK_N if quick else K_HAT_SWEEP_N
    alan_a = QUICK_ALAN if quick else ALAN_A_OVER_AC

    payload: dict[str, np.ndarray] = {}
    started = time.perf_counter()

    print("[1/5] Part A ladder, random incoherent start (the log N headline)",
          flush=True)
    for key, arr in sweep_ladder_a(ladder, "random").items():
        payload[f"ladder_a_random__{key}"] = arr

    print("[2/5] Part A ladder, constructed common r0 (the control)", flush=True)
    for key, arr in sweep_ladder_a(ladder, "common").items():
        payload[f"ladder_a_common__{key}"] = arr

    print("[3/5] Part B ladder, white noise at fixed K_hat", flush=True)
    for key, arr in sweep_ladder_b(ladder, d_ratios).items():
        payload[f"ladder_b__{key}"] = arr

    print("[4/5] Critical slowing down: K_hat sweep", flush=True)
    for key, arr in sweep_k_hat(excess, k_hat_n).items():
        payload[f"k_hat__{key}"] = arr

    print("[5/5] Artificial light at night", flush=True)
    for key, arr in sweep_alan(alan_a).items():
        payload[f"alan__{key}"] = arr

    elapsed = time.perf_counter() - started
    metadata = {
        "quick": quick,
        "burst_period_s": BURST_PERIOD_S,
        "omega_0": OMEGA_0,
        "gamma": GAMMA,
        "gamma_over_omega_0": GAMMA / OMEGA_0,
        "night_window_s": NIGHT_WINDOW_S,
        "k_hat_main": K_HAT_MAIN,
        "k_critical_noiseless": k_critical(),
        "r_infinity_main": r_infinity(K_HAT_MAIN),
        "tau_main_s": relaxation_time(coupling_from_k_hat(K_HAT_MAIN)),
        "n_ladder": list(ladder),
        "d_over_gamma": list(d_ratios),
        "k_hat_excess": list(excess),
        "k_hat_sweep_n": list(k_hat_n),
        "m_tol": M_TOL,
        "h_hold": H_HOLD,
        "eps_floor": EPS_FLOOR,
        "tail_fraction": TAIL_FRACTION,
        "duty_fraction": DUTY_FRACTION,
        "t_max_slack_taus": T_MAX_SLACK_TAUS,
        "t_max_cap_s": T_MAX_CAP_S,
        "steps_per_tau": STEPS_PER_TAU,
        "dt_taus": DT_TAUS,
        "kick_max_rad": KICK_MAX_RAD,
        "r0_common": R0_COMMON,
        "alan_k0": ALAN_K0,
        "alan_d_max": ALAN_D_MAX,
        "alan_n": ALAN_N,
        "alan_a_critical": alan_critical_intensity(),
        "part_a_solver": "scipy RK45, max_step = tau/20, resampled with np.interp",
        "part_b_solver": "Euler-Maruyama, strong order 1.0 for additive noise",
        "frame": "rotating (mean natural frequency zero)",
        "compute_seconds": elapsed,
    }
    payload["metadata_json"] = np.array(json.dumps(metadata))

    CACHE_PATH.parent.mkdir(exist_ok=True)
    np.savez(CACHE_PATH, **payload)
    print(f"\n  cached -> {CACHE_PATH}  ({elapsed/60.0:.1f} min)", flush=True)
    return payload


def load_cache() -> tuple[dict[str, np.ndarray], dict]:
    """Load the cached sweeps, computing them first if the cache is missing."""
    if not CACHE_PATH.exists():
        print(f"No cache at {CACHE_PATH}.\n"
              "Computing it now -- this is the slow part. To do it explicitly, run:\n"
              "    python sync_time.py --compute\n", flush=True)
        compute_and_cache()
    with np.load(CACHE_PATH, allow_pickle=False) as data:
        payload = {k: data[k] for k in data.files}
    return payload, json.loads(str(payload["metadata_json"]))


def series(payload: dict[str, np.ndarray], prefix: str) -> dict[str, np.ndarray]:
    """Pull one sweep's arrays back out of the flat cache namespace."""
    head = f"{prefix}__"
    return {k[len(head):]: v for k, v in payload.items() if k.startswith(head)}


# ----------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------

def report_parameters() -> None:
    k_coupling = coupling_from_k_hat(K_HAT_MAIN)
    tau = relaxation_time(k_coupling)
    a_c = alan_critical_intensity()
    print(f"  burst period T   = {BURST_PERIOD_S:.1f} s   "
          f"(omega_0 = {OMEGA_0:.5f} rad/s)")
    print(f"  gamma            = {GAMMA:.5f} rad/s   "
          f"(= {GAMMA/OMEGA_0:.2f} * omega_0)")
    print(f"  Kc (D = 0)       = {k_critical():.5f}")
    print(f"  K_hat_main       = {K_HAT_MAIN}  ->  K = {k_coupling:.5f}, "
          f"r_inf = {r_infinity(K_HAT_MAIN):.4f}")
    print(f"  tau = 1/(K - Kc) = {tau:.3f} s   ({tau/BURST_PERIOD_S:.2f} burst periods)")
    print(f"  night window     = {NIGHT_WINDOW_S/3600.0:.1f} h")
    print(f"  ALAN A_c         = {a_c:.4f}   "
          f"(K0 = {ALAN_K0:.5f}, D_max = {ALAN_D_MAX:.5f})")


def timing_probe() -> None:
    """Measure one run of each part, so grid sizes rest on data not estimates."""
    report_parameters()
    print()
    for n in (10_000, 100_000):
        t0 = time.perf_counter()
        t, r = solve_part_a(n, K_HAT_MAIN, seed=0)
        el = time.perf_counter() - t0
        tau = relaxation_time(coupling_from_k_hat(K_HAT_MAIN))
        st = sync_statistics(t, r, tau, n)
        print(f"  Part A  N={n:>7}  {el:6.2f} s   t_max={t[-1]:6.1f}s  "
              f"r: {r[0]:.4f} -> {r[-1]:.4f}  t_sync={st['t_sync']:.1f}s  "
              f"band={'sigma' if st['band_from_sigma'] else 'eps'}")
    for n, seeds in ((10_000, 8), (100_000, 3)):
        d_noise = 0.5 * GAMMA
        t0 = time.perf_counter()
        t, r = solve_part_b(n, K_HAT_MAIN, d_noise, seeds, seed=0)
        el = time.perf_counter() - t0
        print(f"  Part B  N={n:>7} seeds={seeds}  {el:6.2f} s   "
              f"t_max={t[-1]:6.1f}s  steps={t.size - 1}  "
              f"r final mean={r[-1].mean():.4f}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--compute", action="store_true",
                        help="run every sweep and write data/sync_time.npz")
    parser.add_argument("--quick", action="store_true",
                        help="with --compute, use coarse grids (smoke test)")
    parser.add_argument("--time", action="store_true",
                        help="time one run of each part and exit")
    args = parser.parse_args(argv)

    if args.time:
        timing_probe()
        return 0
    if args.compute:
        report_parameters()
        print()
        compute_and_cache(quick=args.quick)
        return 0

    report_parameters()
    print("\nNothing to do. Pass --compute to run the sweeps, or --time to measure one run.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
