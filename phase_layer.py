"""The phase layer: one night of a finite firefly population.

This is the numerical core the rest of the repository is built on. It integrates a
finite Kuramoto ensemble over a bounded window and reports the order parameter, and
it carries the closed forms that result is measured against.

`solve_night` is the whole public surface. The population model of the extension
calls it once per intensity per seed, over one 2.5-hour display window, and averages
r across the night; nothing else here runs a simulation.

Three things are worth knowing before reading the code.

1. The control parameter is K_hat = K / Kc with Kc = 2*(gamma + D), not K. Noise
   raises the threshold, so holding K fixed while adding noise walks the system
   toward threshold and conflates "noise adds jitter" with "noise approaches the
   critical point". Everything here is parameterized by K_hat and rescales K.

2. A night starts incoherent, by chance alone. Uniform random phases give
   E[r] ~ 0.886/sqrt(N), and that chance alignment -- not a tuned initial condition --
   is where each night begins. `incoherent_floor` is the reference every statement
   about "synchronized" has to clear.

3. The infinite-N noiseless steady state is exactly solvable: the Ott-Antonsen ODE
   dr/dt = (K/2 - gamma) r - (K/2) r^3 has the stable fixed point
   r_inf = sqrt(1 - 1/K_hat). `r_infinity` is that closed form, and it is the single
   authority for it in this repository -- the plotting and the population model both
   reach it through here rather than restating it.

Everything is integrated in the rotating frame (mean frequency zero). The mean
frequency rotates every phase equally and so leaves r untouched; carrying it would
only force the solver to track an irrelevant fast rotation. OMEGA_0 and
BURST_PERIOD_S below exist purely to convert results into seconds and minutes.

This module imports no Manim and runs no sweeps of its own, so it is cheap to import.
That is deliberate: see `mean_field_drift` for the one duplication it buys, and the
validator check that keeps the duplication honest.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------------------------
# Physical constants and units
# ----------------------------------------------------------------------------------

# Photinus carolinus, the synchronous firefly of the southern Appalachians, flashes in
# bursts with a period of roughly 10-15 s. 12 s is taken as the time unit. The nightly
# display window is roughly 2-3 h after dusk; 2.5 h is used as the length of the night
# a population has to work with. Both numbers are modelling choices rather than
# measurements made here, and both are stated as such in the write-up.
BURST_PERIOD_S = 12.0
OMEGA_0 = 2.0 * np.pi / BURST_PERIOD_S
NIGHT_WINDOW_S = 2.5 * 3600.0

# Lorentzian half-width at half-maximum of the natural-frequency distribution. Set to
# 10% of the mean frequency, i.e. a population whose flash periods vary by about 10%.
# This is an assumption, not a measurement.
GAMMA = 0.1 * OMEGA_0

TAIL_FRACTION = 0.25  # plateau estimated from the final quarter, as elsewhere in repo

STEPS_PER_TAU = 20.0  # output-grid resolution, also RK45's max_step


# ----------------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------------

def k_critical(gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    """Kc = 2*(gamma + D). Noise raises the threshold; that is the whole reason K_hat
    rather than K is the control parameter."""
    return 2.0 * (gamma + d_noise)


def coupling_from_k_hat(k_hat: float, gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    return k_hat * k_critical(gamma, d_noise)


def relaxation_time(k_coupling: float, gamma: float = GAMMA, d_noise: float = 0.0) -> float:
    """tau = 1/(2*lambda) = 1/(K - Kc).

    Sets the output-grid spacing. Near threshold tau diverges, which is why the grid is
    specified in relaxation times rather than in seconds: a near-threshold night has few
    relaxation times in it and must not be left under-sampled.
    """
    return 1.0 / (k_coupling - k_critical(gamma, d_noise))


def mean_field_drift(theta: np.ndarray, omega: np.ndarray, k_coupling: float) -> np.ndarray:
    """d(theta)/dt for all-to-all sine coupling, in O(N) rather than O(N^2) time.

    Uses sin(theta_j - theta_i) = sin(theta_j)cos(theta_i) - cos(theta_j)sin(theta_i),
    so the double sum collapses onto the two mean-field components. Identical in
    content to `kuramoto_3d_sync.kuramoto_mean_field_ode`, which the 3D scene uses;
    check 6 of validate_closed_form.py asserts the two agree to machine precision, so
    the duplication is a tested invariant rather than a place for them to drift. It is
    duplicated rather than imported because that module imports Manim, and this one
    runs inside long sweeps that have no business paying for a rendering library.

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


def draw_frequencies(n: int, rng: np.random.Generator,
                     gamma: float = GAMMA) -> np.ndarray:
    """Lorentzian natural frequencies, mean zero (rotating frame).

    A standard Cauchy scaled by gamma *is* a Lorentzian of half-width gamma. Drawn
    randomly rather than placed at quantiles: random draws are what "the fireflies
    have a common frequency only by chance" actually means, and the two differ
    enormously at the small N a deterministic arrangement would be used for.
    """
    return gamma * rng.standard_cauchy(n)


def random_incoherent_phases(n: int, rng: np.random.Generator) -> np.ndarray:
    """Uniform phases: how a night starts.

    E[r] ~ 0.886/sqrt(N) for such a draw, so r0 falls with N. That is not a confound
    to be engineered away: at dusk the population is synchronized only by chance, and
    the N-dependence of that chance alignment is part of the biology.
    """
    return rng.uniform(0.0, 2.0 * np.pi, size=n)


def incoherent_floor(n: int) -> float:
    """E[r] for N uniform random phases: sqrt(pi)/2 / sqrt(N) = 0.886/sqrt(N).

    For N i.i.d. uniform phases N*r^2 converges to Exp(1), so E[r] = Gamma(3/2)/sqrt(N).
    This repository already measured it: 0.0893 +- 0.0372 against 0.0886 predicted at
    N = 100. It is the coherence a population shows by pure chance, and therefore the
    reference every statement about "synchronized" has to clear.
    """
    return 0.5 * np.sqrt(np.pi) / np.sqrt(n)


# ----------------------------------------------------------------------------------
# The exact infinite-N noiseless steady state
# ----------------------------------------------------------------------------------

def r_infinity(k_hat: float) -> float:
    """r_inf = sqrt(1 - 1/K_hat), equivalently sqrt(1 - Kc/K)."""
    return float(np.sqrt(max(0.0, 1.0 - 1.0 / k_hat)))


# ----------------------------------------------------------------------------------
# One night
# ----------------------------------------------------------------------------------

def solve_night(n: int, k_hat: float, t_max: float, seed: int = 0,
                gamma: float = GAMMA) -> tuple[np.ndarray, np.ndarray]:
    """One noiseless realization over a window of `t_max` seconds. Returns (t_grid, r).

    `t_max` is required rather than derived, because the window is set by the biology:
    the population model wants exactly one display window, every time, since it
    averages r over the night. The output-grid rule is STEPS_PER_TAU points per
    relaxation time with a floor of 200, so a near-threshold night -- large tau, few
    relaxation times to a night -- is not left under-sampled.

    The start is always a random incoherent draw. There is no second protocol here:
    a night begins with whatever chance alignment the population happens to have.
    """
    k_coupling = coupling_from_k_hat(k_hat, gamma, 0.0)
    tau = relaxation_time(k_coupling, gamma, 0.0)
    t_max = float(t_max)
    num_steps = int(max(200, round((t_max / tau) * STEPS_PER_TAU)))

    rng = np.random.default_rng(seed)
    omega = draw_frequencies(n, rng, gamma)
    theta0 = random_incoherent_phases(n, rng)

    # Integrated adaptively and resampled onto a uniform grid with np.interp, as every
    # other solver in this repository does. max_step caps the step at tau/20 so the
    # resampling error stays well below the fluctuation scale being measured.
    solution = solve_ivp(
        fun=lambda _t, y: mean_field_drift(y, omega, k_coupling),
        t_span=(0.0, t_max), y0=theta0, method="RK45",
        max_step=t_max / num_steps,
    )
    t_grid = np.linspace(0.0, t_max, num_steps)
    theta = np.vstack([np.interp(t_grid, solution.t, row) for row in solution.y])
    return t_grid, order_parameter(theta.T)
