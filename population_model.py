"""Coherence as a demographic rate: does the population survive the light?

The rest of this repository asks *whether* a swarm synchronizes on a given night. This
module asks what the answer does to the population over years. It is a two-layer model,
and the two layers run on time scales three orders of magnitude apart.

The phase layer is the Kuramoto model of the rest of the repository with artificial
light entering as a coupling reduction,

    dTheta_i/dt = omega_i + (K - I) * r * sin(psi - Theta_i),      0 <= I <= K,

which is algebraically the same O(N) mean-field form already used and validated here,
with K replaced by K - I. One intensity I carries both documented light channels at
once: masking lowers the coupling directly, and stray flash-like stimuli raise the
phase noise D. The second of those is a coupling reduction in disguise, exactly: the
noisy threshold is Kc = 2*(gamma + D), so a system (K, gamma, D) has the same
threshold *and* the same linear growth rate lambda = (K - Kc)/2 as (K - 2D, gamma, 0).
The identification I <-> I_mask + 2D is therefore exact at linear order. It is not
exact above threshold -- noise is gentler on coherence than frequency spread, so the
substitution understates r by at most sqrt(2) -- which makes it conservative in a known
direction, overstating rather than understating the harm.

The population layer is logistic on the yearly scale, with the per-capita rate driven
by how coherent the swarm manages to be:

    dN/dt = g(r) * N * (1 - N/N_max),        g(r) = beta + alpha * r,

with alpha > 0 and beta < 0. Note `g`, not `gamma`: gamma is the Lorentzian half-width
everywhere else in this repository, where Kc = 2*gamma.

Three things are worth knowing before reading the code.

1. The model gives its main result in closed form, and the simulation is measured
   against that rather than standing alone. The population grows only when r exceeds
   r* = -beta/alpha, so with r_inf = sqrt(1 - Kc/(K - I)) there are two intensities,

       I_max = K - Kc                     synchrony disappears
       I_c   = K - Kc/(1 - r*^2)          the population collapses

   and I_c < I_max strictly, the gap being Kc * r*^2 / (1 - r*^2). Between them the
   swarm still synchronizes measurably and the population still dies. That window is
   the point of this extension. The same shape turns up in the synchronization-time
   study on the `both-extensions` branch, where the operative light threshold sits
   strictly below the mathematical one: the system fails before the bifurcation.

2. The equilibrium is binary, so the transient is the observable. Because g multiplies
   the whole logistic, N* = N_max whenever g > 0 and N* = 0 whenever g < 0, with no
   dependence on how large g is. Plotting equilibrium population against I would give a
   step function. What varies is the time to collapse, which goes like
   1/(alpha * (r* - r)) and so diverges as (I - I_c)^-1 -- the same critical slowing
   down that governs the approach to coherence itself, one layer up.

3. The yearly map is the EXACT solution of the logistic over one year, not an Euler
   step. This matters rather than being fastidious: for g < 0 and N > N_max both
   factors of g*N*(1 - N/N_max) are negative, so dN/dt > 0 and the population diverges
   in finite time. A discrete step that overshoots N_max lands there and the run blows
   up instead of going extinct. Integrating exactly removes the failure mode without
   changing the model. See `logistic_year`, and check 7 of validate_closed_form.py.

N = N_max is a fixed point for either sign of g, so runs start at half capacity.

The oscillator count in the phase layer is held fixed; the population size does not
feed back into it. That is a real simplification and it is defensible with numbers
rather than a shrug: r_inf is N-independent in the mean field, and the ladder on the
`both-extensions` branch measured where the N-dependence actually lives -- in the
synchronization time and the duty cycle, not in r_inf -- with the duty cycle already
>= 0.99 by N = 50, two orders of magnitude below the N_max used here.

Run it with:

    python population_model.py                # print the parameter set and thresholds
    python population_model.py --demo         # one intensity, start to finish
    python population_model.py --compute      # all sweeps -> data/population_model.npz
    python population_model.py --compute --quick
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

import phase_layer as ph

# ----------------------------------------------------------------------------------
# The phase layer
# ----------------------------------------------------------------------------------

# Everything about the oscillators lives in phase_layer.py: the 12 s burst period
# [Moiseff & Copeland 2010], gamma = 0.1*omega_0, the 2.5 h night. Kc = 2*gamma here
# because the noise channel has been folded into I rather than carried explicitly.
K_CRITICAL = ph.k_critical(ph.GAMMA, 0.0)

# "A small range of K slightly above Kc", as proposed. K_MAIN carries the sweep; the
# other two exist to demonstrate that the phase layer depends on K and I only through
# their difference, which is a result about the model rather than a redundancy.
K_MAIN = 2.0 * K_CRITICAL
K_COLLAPSE_SET = (1.5 * K_CRITICAL, 2.0 * K_CRITICAL, 3.0 * K_CRITICAL)

N_OSCILLATORS = 1000
SEEDS_MAIN = 8
SEEDS_COLLAPSE = 4

# ----------------------------------------------------------------------------------
# The population layer
# ----------------------------------------------------------------------------------

# r* is not a free choice. It is picked so that I_c lands exactly halfway to I_max at
# K = K_MAIN, which puts the interesting window in the middle of the sweep instead of
# at an arbitrary place in it. Solving 0.5*(K - Kc) = K - Kc/(1 - r*^2) at K = 2*Kc
# gives 1 - r*^2 = 2/3, so r* = 1/sqrt(3) exactly, and the collapse sits at K_hat = 1.5.
R_STAR = 1.0 / np.sqrt(3.0)

# Per YEAR, not per second. The phase layer runs in seconds; the only quantity that
# crosses between the two time scales is the dimensionless night-averaged r.
BETA = -1.0                  # mortality with no synchrony at all: one-year e-folding
ALPHA = -BETA / R_STAR       # fixed by r*, not chosen independently

N_MAX = 10_000.0
N_START = 0.5 * N_MAX        # NOT N_MAX: that is a fixed point for either sign of g
YEARS = 300                  # long enough to resolve the divergence near I_c
COLLAPSE_FRACTION = 0.05     # "collapsed" = below this fraction of N_max
HORIZON_YEARS = 50.0         # a conservation-planning horizon, for reference only

# One map step is one year. Photinus carolinus larval development takes roughly two, so
# this is a stated approximation rather than a measurement.
YEARS_PER_STEP = 1.0

# ----------------------------------------------------------------------------------
# Sweep grids
# ----------------------------------------------------------------------------------

# Denser around I/I_max = 0.5, where the analytic collapse sits and where the time to
# collapse diverges. Stops short of 1.0: at I = I_max the coupling is exactly critical.
I_OVER_IMAX = (0.0, 0.10, 0.20, 0.30, 0.35, 0.40, 0.43, 0.45, 0.47, 0.49,
               0.51, 0.53, 0.56, 0.60, 0.65, 0.72, 0.80, 0.88, 0.95, 0.98)
I_OVER_IMAX_COLLAPSE = (0.0, 0.15, 0.30, 0.45, 0.60, 0.75, 0.88, 0.96)

# The (I, r*) plane of figure 16 costs nothing extra: the phase layer has already been
# run at every I, so the fate at any other r* is a comparison, not a new simulation.
R_STAR_PLANE = tuple(np.round(np.linspace(0.15, 0.90, 31), 6))

QUICK_I = (0.0, 0.30, 0.47, 0.53, 0.72, 0.95)
QUICK_I_COLLAPSE = (0.0, 0.45, 0.88)
QUICK_SEEDS = 3

CACHE_PATH = Path(__file__).parent / "data" / "population_model.npz"


# ----------------------------------------------------------------------------------
# Closed forms
# ----------------------------------------------------------------------------------

def per_capita_rate(r: np.ndarray | float, alpha: float = ALPHA,
                    beta: float = BETA) -> np.ndarray | float:
    """g(r) = beta + alpha*r, the per-capita net growth rate, per year.

    Named `per_capita_rate` to keep it clear of the order parameter's linear rate
    lambda = (K - Kc)/2, which governs the phase layer. The two are different things on
    time scales three orders of magnitude apart.
    """
    return beta + alpha * np.asarray(r, dtype=float)


def persistence_threshold(alpha: float = ALPHA, beta: float = BETA) -> float:
    """r* = -beta/alpha, the coherence a population needs merely to hold its own."""
    return -beta / alpha


def max_intensity(k_coupling: float = K_MAIN,
                  k_c: float = K_CRITICAL) -> float:
    """I_max = K - Kc: above this the coupling is subcritical and r collapses to zero."""
    return k_coupling - k_c


def critical_intensity(k_coupling: float = K_MAIN, k_c: float = K_CRITICAL,
                       r_star: float = R_STAR) -> float:
    """I_c: the intensity at which r_inf falls to r* and the population stops growing.

    From r_inf = sqrt(1 - Kc/(K - I)) > r*, rearranged. Strictly below I_max, by
    Kc * r*^2 / (1 - r*^2) -- that gap is the window in which the swarm still
    synchronizes and the population dies anyway.
    """
    return k_coupling - k_c / (1.0 - r_star**2)


def intensity_gap(k_c: float = K_CRITICAL, r_star: float = R_STAR) -> float:
    """I_max - I_c, which depends on the coupling only through Kc."""
    return k_c * r_star**2 / (1.0 - r_star**2)


def k_hat_of_intensity(intensity: float, k_coupling: float = K_MAIN,
                       k_c: float = K_CRITICAL) -> float:
    """The extension-1 control parameter, (K - I)/Kc."""
    return (k_coupling - intensity) / k_c


# ----------------------------------------------------------------------------------
# The yearly map
# ----------------------------------------------------------------------------------

def logistic_year(n: np.ndarray | float, g: np.ndarray | float,
                  n_max: float = N_MAX,
                  years: float = YEARS_PER_STEP) -> np.ndarray | float:
    """Advance the logistic exactly by `years`, rather than taking an Euler step.

        N(t+T) = N_max * N * exp(g*T) / (N_max + N * (exp(g*T) - 1))

    This is the closed-form solution of dN/dt = g*N*(1 - N/N_max), so it is the agreed
    model solved, not a different model. Written with expm1 so that the g -> 0 limit
    (where the exact answer is N unchanged) comes out right instead of cancelling.

    For 0 <= N <= N_max the denominator is bounded away from zero for either sign of g,
    so the interval is invariant and the extinction case decays rather than diverging.
    The map does still reproduce the genuine finite-time blow-up of the ODE for N > N_max
    with g < 0, because that blow-up is real; the point is that it does not manufacture
    one for trajectories where the ODE has none, which an Euler step does.
    """
    n = np.asarray(n, dtype=float)
    growth = np.asarray(g, dtype=float) * years
    expm1_g = np.expm1(growth)
    return n_max * n * np.exp(growth) / (n_max + n * expm1_g)


def run_years(r_value: np.ndarray | float, years: int = YEARS,
              n0: float = N_START, n_max: float = N_MAX,
              alpha: float = ALPHA, beta: float = BETA) -> np.ndarray:
    """Population trajectory, shape (years+1,) or (years+1, ...) for vector r.

    r is held fixed across years: the light intensity does not change, and the
    population does not feed back into the phase layer, so the map is autonomous.
    """
    g = per_capita_rate(r_value, alpha, beta)
    trajectory = np.empty((years + 1,) + np.shape(g), dtype=float)
    trajectory[0] = n0
    for year in range(years):
        trajectory[year + 1] = logistic_year(trajectory[year], g, n_max)
    return trajectory


def years_to_collapse(trajectory: np.ndarray, n_max: float = N_MAX,
                      fraction: float = COLLAPSE_FRACTION) -> float:
    """First year the population drops below `fraction * n_max`; nan if it never does.

    nan is censoring, not an error: a population that is still above the line at the
    end of the run has not been observed to collapse, and
    recording that honestly is better than extrapolating.
    """
    below = np.flatnonzero(trajectory < fraction * n_max)
    return float(below[0] * YEARS_PER_STEP) if below.size else float("nan")


# ----------------------------------------------------------------------------------
# The phase layer, one night at a time
# ----------------------------------------------------------------------------------

def nightly_coherence(k_eff: float, n: int = N_OSCILLATORS, seed: int = 0,
                      gamma: float = ph.GAMMA) -> tuple[float, float]:
    """One night. Returns (night-averaged r, plateau r over the final quarter).

    The night average is what the population layer is fed, because a night that spends
    twenty minutes climbing to coherence delivers less of it than one that is coherent
    from the start -- the climb out of incoherence is coherence the population never
    gets. The plateau is returned alongside so the two can be compared against the
    infinite-N closed form, and they do not agree: near threshold finite-N fluctuations
    push the plateau above r_inf while the transient pulls the average below it.
    """
    k_hat = k_eff / ph.k_critical(gamma, 0.0)
    _, r = ph.solve_night(n, k_hat, ph.NIGHT_WINDOW_S, seed=seed, gamma=gamma)
    tail = r[int((1.0 - ph.TAIL_FRACTION) * r.size):]
    return float(r.mean()), float(tail.mean())


def coherence_over_seeds(k_eff: float, seeds: int, n: int = N_OSCILLATORS,
                         seed0: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """(r_bar, r_tail) across independent realizations of one night."""
    rows = [nightly_coherence(k_eff, n=n, seed=seed0 + j) for j in range(seeds)]
    return (np.array([row[0] for row in rows]),
            np.array([row[1] for row in rows]))


# ----------------------------------------------------------------------------------
# Sweeps
# ----------------------------------------------------------------------------------

def sweep_intensity(i_over_imax: tuple[float, ...], k_coupling: float = K_MAIN,
                    seeds: int = SEEDS_MAIN, verbose: bool = True) -> dict:
    """The main sweep: light intensity against coherence, growth rate and fate."""
    i_max = max_intensity(k_coupling)
    i_c = critical_intensity(k_coupling)
    rows: dict[str, list] = {k: [] for k in
                             ("i_over_imax", "intensity", "k_eff", "k_hat", "r_inf",
                              "r_bar_mean", "r_bar_sd", "r_tail_mean", "r_tail_sd",
                              "g_mean", "t_collapse_median", "t_collapse_q25",
                              "t_collapse_q75", "no_collapse", "fraction_growing",
                              "final_fraction")}
    per_seed_r = []
    per_seed_t = []
    per_seed_g = []

    if verbose:
        print(f"  K = {k_coupling:.5f}, I_max = {i_max:.5f}, "
              f"I_c = {i_c:.5f} (analytic), r* = {R_STAR:.4f}", flush=True)

    for ratio in i_over_imax:
        intensity = ratio * i_max
        k_eff = k_coupling - intensity
        r_bar, r_tail = coherence_over_seeds(k_eff, seeds)
        trajectories = run_years(r_bar)
        t_coll = np.array([years_to_collapse(trajectories[:, j])
                           for j in range(seeds)])
        finite = t_coll[np.isfinite(t_coll)]

        rows["i_over_imax"].append(ratio)
        rows["intensity"].append(intensity)
        rows["k_eff"].append(k_eff)
        rows["k_hat"].append(k_eff / K_CRITICAL)
        rows["r_inf"].append(ph.r_infinity(k_eff / K_CRITICAL))
        rows["r_bar_mean"].append(r_bar.mean())
        rows["r_bar_sd"].append(r_bar.std(ddof=1) if seeds > 1 else 0.0)
        rows["r_tail_mean"].append(r_tail.mean())
        rows["r_tail_sd"].append(r_tail.std(ddof=1) if seeds > 1 else 0.0)
        rows["g_mean"].append(float(per_capita_rate(r_bar.mean())))
        rows["t_collapse_median"].append(np.median(finite) if finite.size
                                         else float("nan"))
        rows["t_collapse_q25"].append(np.percentile(finite, 25) if finite.size
                                      else float("nan"))
        rows["t_collapse_q75"].append(np.percentile(finite, 75) if finite.size
                                      else float("nan"))
        # "no collapse" is not censoring in the usual sense: for a growing
        # population it is the correct answer, not a failed measurement. The two are
        # separated here -- fraction_growing is g > 0, which is unambiguous, while
        # no_collapse also catches the doomed-but-slow runs near I_c that simply have
        # not crossed the line within the run.
        g_seeds = np.asarray(per_capita_rate(r_bar), dtype=float)
        rows["no_collapse"].append(float(np.mean(~np.isfinite(t_coll))))
        rows["fraction_growing"].append(float(np.mean(g_seeds > 0.0)))
        rows["final_fraction"].append(float(trajectories[-1].mean() / N_MAX))
        per_seed_r.append(r_bar)
        per_seed_t.append(t_coll)
        per_seed_g.append(g_seeds)

        if verbose:
            med = rows["t_collapse_median"][-1]
            shown = f"{med:7.1f}" if np.isfinite(med) else "      -"
            print(f"    I/I_max={ratio:5.2f}  K_hat={rows['k_hat'][-1]:5.3f}  "
                  f"<r>={r_bar.mean():.4f} (r_inf={rows['r_inf'][-1]:.4f})  "
                  f"g={rows['g_mean'][-1]:+.4f}/yr  collapse={shown} yr  "
                  f"growing={rows['fraction_growing'][-1]:.2f}", flush=True)

    out = {k: np.array(v, dtype=float) for k, v in rows.items()}
    out["r_bar_seeds"] = np.array(per_seed_r)
    out["t_collapse_seeds"] = np.array(per_seed_t)
    out["g_seeds"] = np.array(per_seed_g)
    out["i_critical_analytic"] = np.array([i_c])
    out["i_max"] = np.array([i_max])
    out["k_coupling"] = np.array([k_coupling])
    return out


def sweep_k_collapse(k_values: tuple[float, ...], i_over_imax: tuple[float, ...],
                     seeds: int = SEEDS_COLLAPSE, verbose: bool = True) -> dict:
    """Three couplings, to show the phase layer sees only K - I."""
    rows: dict[str, list] = {k: [] for k in
                             ("k_coupling", "i_over_imax", "intensity", "k_minus_i",
                              "r_bar_mean", "r_bar_sd", "r_inf")}
    for k_coupling in k_values:
        i_max = max_intensity(k_coupling)
        if verbose:
            print(f"  K = {k_coupling:.5f} ({k_coupling / K_CRITICAL:.2f} Kc)",
                  flush=True)
        for ratio in i_over_imax:
            intensity = ratio * i_max
            k_eff = k_coupling - intensity
            r_bar, _ = coherence_over_seeds(k_eff, seeds, seed0=1000)
            rows["k_coupling"].append(k_coupling)
            rows["i_over_imax"].append(ratio)
            rows["intensity"].append(intensity)
            rows["k_minus_i"].append(k_eff)
            rows["r_bar_mean"].append(r_bar.mean())
            rows["r_bar_sd"].append(r_bar.std(ddof=1) if seeds > 1 else 0.0)
            rows["r_inf"].append(ph.r_infinity(k_eff / K_CRITICAL))
    return {k: np.array(v, dtype=float) for k, v in rows.items()}


def threshold_plane(main: dict, r_stars: tuple[float, ...]) -> dict:
    """Fate over the (I, r*) plane, reusing the coherence already measured.

    No new phase runs: the night average at each intensity is already in hand, so the
    outcome at a different persistence threshold is a comparison. Two analytic curves
    are returned with it -- where synchrony ends, and where the population does.
    """
    intensity = main["intensity"]
    r_bar = main["r_bar_mean"]
    k_coupling = float(main["k_coupling"][0])
    fate = np.zeros((len(r_stars), intensity.size))
    for row, r_star in enumerate(r_stars):
        alpha = -BETA / r_star
        fate[row] = (per_capita_rate(r_bar, alpha, BETA) > 0.0).astype(float)
    return {
        "r_star": np.array(r_stars, dtype=float),
        "intensity": intensity,
        "i_over_imax": main["i_over_imax"],
        "fate": fate,
        "i_critical": np.array([critical_intensity(k_coupling, K_CRITICAL, rs)
                                for rs in r_stars]),
        "i_max": np.array([max_intensity(k_coupling)]),
    }


# ----------------------------------------------------------------------------------
# Cache
# ----------------------------------------------------------------------------------

def compute_and_cache(quick: bool = False) -> dict[str, np.ndarray]:
    """Run every sweep and write data/population_model.npz."""
    started = time.perf_counter()
    i_grid = QUICK_I if quick else I_OVER_IMAX
    i_grid_collapse = QUICK_I_COLLAPSE if quick else I_OVER_IMAX_COLLAPSE
    seeds_main = QUICK_SEEDS if quick else SEEDS_MAIN
    seeds_collapse = QUICK_SEEDS if quick else SEEDS_COLLAPSE

    report_parameters()

    print("\n[1/3] light intensity against coherence and fate", flush=True)
    main = sweep_intensity(i_grid, K_MAIN, seeds_main)

    print("\n[2/3] three couplings: the phase layer sees only K - I", flush=True)
    collapse = sweep_k_collapse(K_COLLAPSE_SET, i_grid_collapse, seeds_collapse)

    print("\n[3/3] the (I, r*) plane, from coherence already measured", flush=True)
    plane = threshold_plane(main, R_STAR_PLANE)

    payload: dict[str, np.ndarray] = {}
    for prefix, block in (("main", main), ("collapse", collapse), ("plane", plane)):
        for key, value in block.items():
            payload[f"{prefix}__{key}"] = np.asarray(value)

    # A representative set of trajectories for the figure, at the intensities that
    # bracket the transition.
    ladder = np.array([0.0, 0.30, 0.45, 0.49, 0.53, 0.60, 0.80])
    ladder_r = np.array([float(np.interp(x, main["i_over_imax"],
                                         main["r_bar_mean"])) for x in ladder])
    payload["traj__i_over_imax"] = ladder
    payload["traj__r_bar"] = ladder_r
    payload["traj__n"] = run_years(ladder_r)

    elapsed = time.perf_counter() - started
    metadata = {
        "quick": quick,
        "compute_seconds": elapsed,
        "burst_period_s": ph.BURST_PERIOD_S,
        "gamma": ph.GAMMA,
        "night_window_s": ph.NIGHT_WINDOW_S,
        "k_critical": K_CRITICAL,
        "k_main": K_MAIN,
        "k_collapse_set": list(K_COLLAPSE_SET),
        "n_oscillators": N_OSCILLATORS,
        "seeds_main": seeds_main,
        "seeds_collapse": seeds_collapse,
        "r_star": R_STAR,
        "alpha_per_year": ALPHA,
        "beta_per_year": BETA,
        "n_max": N_MAX,
        "n_start": N_START,
        "years": YEARS,
        "years_per_step": YEARS_PER_STEP,
        "collapse_fraction": COLLAPSE_FRACTION,
        "horizon_years": HORIZON_YEARS,
        "i_max": max_intensity(K_MAIN),
        "i_critical_analytic": critical_intensity(K_MAIN),
        "intensity_gap": intensity_gap(),
        "note": "r fed to the population layer is the night average, not the plateau; "
                "the two differ and both are cached. One map step is one year, which "
                "is an approximation against a roughly two-year larval stage.",
    }
    payload["metadata_json"] = np.array(json.dumps(metadata))

    CACHE_PATH.parent.mkdir(exist_ok=True)
    np.savez(CACHE_PATH, **payload)
    print(f"\n  cached -> {CACHE_PATH}  ({elapsed / 60.0:.1f} min)", flush=True)
    return payload


def load_cache() -> tuple[dict[str, np.ndarray], dict]:
    """Read the cache back, or say what to run if it is missing."""
    if not CACHE_PATH.exists():
        raise FileNotFoundError(
            f"{CACHE_PATH} not found. Run `python population_model.py --compute` first."
        )
    with np.load(CACHE_PATH, allow_pickle=True) as handle:
        payload = {k: handle[k] for k in handle.files}
    metadata = json.loads(str(payload.pop("metadata_json")))
    return payload, metadata


# ----------------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------------

def report_parameters() -> None:
    """The parameter set and the thresholds it implies, before anything is run."""
    i_max = max_intensity(K_MAIN)
    i_c = critical_intensity(K_MAIN)
    print(f"  Kc = 2*gamma      = {K_CRITICAL:.5f} rad/s")
    print(f"  K (main sweep)    = {K_MAIN:.5f} rad/s  = {K_MAIN / K_CRITICAL:.2f} Kc")
    print(f"  r* = -beta/alpha  = {R_STAR:.4f}   (alpha = {ALPHA:.4f}/yr, "
          f"beta = {BETA:.4f}/yr)")
    print(f"  I_max = K - Kc    = {i_max:.5f}   -> synchrony ends")
    print(f"  I_c               = {i_c:.5f}   -> population collapses, "
          f"at I/I_max = {i_c / i_max:.3f}")
    print(f"  gap I_max - I_c   = {intensity_gap():.5f}   "
          f"= {intensity_gap() / i_max:.3f} I_max")
    print(f"  K_hat at collapse = {k_hat_of_intensity(i_c):.4f}")
    print(f"  N_max = {N_MAX:.0f}, start at {N_START:.0f}, {YEARS} years, "
          f"collapse below {COLLAPSE_FRACTION * N_MAX:.0f}")
    print(f"  phase layer: N = {N_OSCILLATORS} oscillators, "
          f"chance floor {ph.incoherent_floor(N_OSCILLATORS):.4f}, "
          f"night {ph.NIGHT_WINDOW_S / 3600.0:.1f} h")


def demo() -> None:
    """One intensity either side of I_c, start to finish."""
    report_parameters()
    i_max = max_intensity(K_MAIN)
    for ratio in (0.30, 0.70):
        intensity = ratio * i_max
        k_eff = K_MAIN - intensity
        r_bar, r_tail = nightly_coherence(k_eff, seed=11)
        g = float(per_capita_rate(r_bar))
        traj = run_years(r_bar)
        t_coll = years_to_collapse(traj)
        shown = f"{t_coll:.0f} yr" if np.isfinite(t_coll) else "no collapse in 300 yr"
        print(f"\n  I/I_max = {ratio:.2f}  (I = {intensity:.5f}, "
              f"K_hat = {k_eff / K_CRITICAL:.3f})")
        print(f"    night average r = {r_bar:.4f}, plateau {r_tail:.4f}, "
              f"closed form {ph.r_infinity(k_eff / K_CRITICAL):.4f}")
        print(f"    g(r) = {g:+.4f}/yr   (r* = {R_STAR:.4f})")
        print(f"    N: {traj[0]:.0f} -> {traj[10]:.0f} (yr 10) -> "
              f"{traj[50]:.0f} (yr 50) -> {traj[-1]:.0f} (yr {YEARS})")
        print(f"    collapse: {shown}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--compute", action="store_true",
                        help="run every sweep and write the cache")
    parser.add_argument("--quick", action="store_true",
                        help="coarse grid, for a smoke test")
    parser.add_argument("--demo", action="store_true",
                        help="one intensity either side of I_c")
    args = parser.parse_args(argv)

    if args.compute:
        compute_and_cache(quick=args.quick)
    elif args.demo:
        demo()
    else:
        report_parameters()
        print("\nNothing to do. Pass --compute to run the sweeps, "
              "or --demo for one worked intensity.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
