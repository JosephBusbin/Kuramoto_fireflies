"""Phase-response-curve coupling in a finite Kuramoto ensemble.

Two scenes:

  LedFiresyncBifurcation  -- r vs. K for N=100 oscillators coupled through a tanh
                             phase response curve, averaged over many random
                             realizations with a +-1 SD band.
  PRCShapeComparison      -- the same sweep for three different coupling rules
                             (symmetric PRC, asymmetric PRC, plain sine), asking
                             whether the *shape* of the phase response changes the
                             character of the transition.

The sweeps are expensive, so they are computed once and cached:

    python kuramoto_led_firesync_bifur.py --compute
    manim -pqh kuramoto_led_firesync_bifur.py LedFiresyncBifurcation
    manim -pqh kuramoto_led_firesync_bifur.py PRCShapeComparison

See RESULTS.md for what this experiment does and does not show. In short: the PRC
*function* below is borrowed from the Peleg Lab, but the parameter values and the
surrounding mean-field model are ours, and they differ from the upstream work in
ways that matter.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Callable, Sequence

import numpy as np
from scipy.integrate import solve_ivp
from manim import (
    Axes,
    BLUE,
    Create,
    DashedLine,
    Line,
    Polygon,
    RED,
    Scene,
    Text,
    VGroup,
    WHITE,
    YELLOW,
)


# ----------------------------------------------------------------------------------
# Exact PRC Helpers & Factory from peleg-lab/led_firesync prc_simulator.py
# Paper: https://www.biorxiv.org/content/10.64898/2026.01.19.700439v1.full
# github: https://github.com/peleg-lab/led_firesync/blob/master/simulation/prc_simulator.py
#
# This code was taken straight from their github in order to replicate their
# estimation of the phase response. It is their original work and coding and is only
# being used for the purposes of replicating their simulation and education.
# If they did not already have it coded, I would probably not have attempted this.
#
# IMPORTANT, and not a detail: upstream these four shape parameters have NO defaults
# -- the caller must supply them, and upstream's own parameter search explores
# kappa in {6, 10, 14}, phi_c in {-0.05, ..., 0.05}, Ymax in {0.30, 0.50, 0.80} and
# y0 in {0.96, 0.98, 1.00}. The values this project uses are OUR choice, not fits,
# and y0 = 0 in particular sits far outside that range. At y0 = 0 the curve is
# perfectly odd, which switches OFF the excitation-inhibition asymmetry that the
# upstream paper is about. See RESULTS.md.
#
# LICENSE: this repository is MIT licensed, except the six phase-response functions
# below (wrap1, wrap_half, _alpha, R_tanh_step, Z_from_R, make_tanh_prc). Those are the
# work of Martin, Nechyporenko, Jayaram and Peleg (peleg-lab/led_firesync), are used
# here with credit, and are not covered by this license.
# ----------------------------------------------------------------------------------

def wrap1(u: np.ndarray) -> np.ndarray:
    """Wrap values into the interval (-1, 1] via u - 2*floor((u + 1)/2)."""
    u_arr = np.asarray(u, dtype=float)
    return u_arr - 2.0 * np.floor((u_arr + 1.0) / 2.0)


def wrap_half(phi: np.ndarray) -> np.ndarray:
    """Half-wrap unit-cycle phase differences into (-0.5, 0.5]."""
    phi_arr = np.asarray(phi, dtype=float)
    return ((phi_arr + 0.5) % 1.0) - 0.5


def _alpha(kappa: float, phi_c: float, eps: float = 1e-15) -> float:
    """Compute the normalization factor 2 / (tanh(k*(0.5 - phi_c)) + tanh(k*(0.5 + phi_c)))."""
    t1 = np.tanh(kappa * (0.5 - phi_c))
    t2 = np.tanh(kappa * (0.5 + phi_c))
    denom = t1 + t2
    # Guard against division by zero if kappa approaches 0
    tiny = np.where(
        np.abs(denom) < eps,
        np.sign(denom) * eps + (denom == 0.0) * eps,
        denom,
    )
    return float(2.0 / tiny)


def R_tanh_step(
    phi: np.ndarray,
    Ymax: float,
    kappa: float,
    phi_c: float,
    y0: float,
    sgn: float = 1.0,
) -> np.ndarray:
    """Evaluate the measured period-ratio model R_tanh(phi_eval) from prc_simulator.py."""
    phi_eval = wrap_half(phi)
    a = _alpha(kappa, phi_c)
    core = sgn * a * (y0 + np.tanh(kappa * (phi_eval - phi_c)))
    return 1.0 + Ymax * wrap1(core)


def Z_from_R(
    phi: np.ndarray, R_func: Callable[[np.ndarray], np.ndarray]
) -> np.ndarray:
    """Convert the period ratio R(phi_eval) into the impulse PRC Z(phi_eval) = 1 - R(phi_eval)."""
    return 1.0 - R_func(phi)


def make_tanh_prc(
    Ymax: float = 0.25,
    kappa: float = 5.0,
    phi_c: float = 0.0,
    y0: float = 0.0,
    sgn: float = 1.0,
) -> tuple[Callable[[np.ndarray], np.ndarray], Callable[[np.ndarray], np.ndarray]]:
    """Factory returning (R_func, Z_func) callables consistent with Z = 1 - R.

    The defaults here are this project's choice and are NOT upstream defaults --
    upstream requires all four to be passed explicitly. See the note above.
    """
    def R(phi: np.ndarray) -> np.ndarray:
        return R_tanh_step(phi, Ymax=Ymax, kappa=kappa, phi_c=phi_c, y0=y0, sgn=sgn)

    def Z(phi: np.ndarray) -> np.ndarray:
        return Z_from_R(phi, R)

    return R, Z


# ----------------------------------------------------------------------------------
# Our own work from here down: the coupling rules, the ensemble, and the sweeps.
# ----------------------------------------------------------------------------------

N_OSCILLATORS = 100
OMEGA_STD = 0.6
T_MAX = 30.0
NUM_STEPS = 80
TAIL_FRACTION = 0.25  # average r(t) over the final quarter of each trajectory
DEFAULT_SEEDS = tuple(range(10))

# Cap on the adaptive solver's step size. This bounds the error introduced when we
# resample onto the output grid, without forcing a step per grid point.
#
# Chosen by measurement, not taste: against a reference run at max_step = 0.375
# (one step per output point), max_step = 1.0 reproduces the tail-averaged r to
# ~1e-3 or better across all four couplings at K = 0, 0.5, 2 and 4, for 2-3x less
# work. In the transition region the two disagree by up to ~0.03 -- but there the
# seed-to-seed spread is an order of magnitude larger than that, so the step size
# is not the limiting source of uncertainty and the error bands say so honestly.
MAX_STEP = 1.0

CACHE_PATH = Path(__file__).parent / "data" / "firesync_sweep.npz"


def prc_sup_norm(z_func: Callable[[np.ndarray], np.ndarray], n_grid: int = 20001) -> float:
    """Largest |Z| over one cycle, used to normalize couplings to a common scale."""
    phi = np.linspace(-0.5, 0.5, n_grid)
    return float(np.max(np.abs(z_func(phi))))


def make_sine_coupling() -> Callable[[np.ndarray], np.ndarray]:
    """Plain Kuramoto coupling expressed as a function of the unit-cycle phase lag.

    With phi = (theta_i - theta_j) / (2*pi), the usual attracting Kuramoto term
    sin(theta_j - theta_i) is exactly -sin(2*pi*phi), so the sign convention here
    matches the PRC's (both are negative for small positive phi).
    """
    def f(phi: np.ndarray) -> np.ndarray:
        return -np.sin(2.0 * np.pi * np.asarray(phi, dtype=float))

    return f


def coupled_phase_ode(
    t: float,
    theta: np.ndarray,
    omega: np.ndarray,
    k_coupling: float,
    coupling_func: Callable[[np.ndarray], np.ndarray],
    scale: float,
) -> np.ndarray:
    """d(theta)/dt for N oscillators coupled through an arbitrary phase-lag function.

    The coupling term is scale * K * mean_{j != i} f((theta_i - theta_j) / 2*pi).

    The self term j = i is excluded. That matters: f(0) is exactly zero only for an
    odd coupling, and for the asymmetric PRC f(0) is of order 0.3-0.5, which would
    otherwise inject a spurious uniform frequency offset into every oscillator.
    """
    n = theta.shape[0]

    # Pairwise unit-cycle phase differences: (theta_i - theta_j) / (2*pi)
    unit_phase_diff = (theta[:, None] - theta[None, :]) / (2.0 * np.pi)

    # Evaluate the coupling across all N x N pairs, then drop the diagonal
    f_matrix = coupling_func(unit_phase_diff)
    np.fill_diagonal(f_matrix, 0.0)
    mean_f = f_matrix.sum(axis=1) / (n - 1)

    return omega + scale * k_coupling * mean_f


def solve_ensemble(
    omega: np.ndarray,
    theta0: np.ndarray,
    k_coupling: float,
    coupling_func: Callable[[np.ndarray], np.ndarray],
    scale: float,
    t_max: float = T_MAX,
    num_steps: int = NUM_STEPS,
) -> tuple[np.ndarray, np.ndarray]:
    """Integrate one realization and return (t, r(t)) on a uniform grid.

    Note on how the output grid is produced: we integrate adaptively, then sample
    the result onto a uniform grid ourselves with np.interp, rather than handing
    scipy a `t_eval` grid. Sampling explicitly makes the interpolation step
    visible instead of hidden inside the solver, and leaves `max_step` as the
    single knob controlling both accuracy and cost -- which matters here, because
    this sweep is the expensive part of the project.

    The step size is capped at MAX_STEP to bound the resampling error; see the
    note on that constant for the measurement behind the value.
    """
    solution = solve_ivp(
        fun=coupled_phase_ode,
        t_span=(0.0, t_max),
        y0=theta0,
        args=(omega, k_coupling, coupling_func, scale),
        method="RK45",
        max_step=MAX_STEP,
    )

    t_grid = np.linspace(0.0, t_max, num_steps)
    phases = np.vstack(
        [np.interp(t_grid, solution.t, row) for row in solution.y]
    )

    # Order parameter r(t) = |mean of exp(i*theta)| across all N oscillators
    rx = np.mean(np.cos(phases), axis=0)
    ry = np.mean(np.sin(phases), axis=0)
    return t_grid, np.hypot(rx, ry)


def steady_state_r(
    omega: np.ndarray,
    theta0: np.ndarray,
    k_coupling: float,
    coupling_func: Callable[[np.ndarray], np.ndarray],
    scale: float,
) -> float:
    """Tail-average of r(t) for one realization, smoothing finite-N jitter."""
    _, r_traj = solve_ensemble(omega, theta0, k_coupling, coupling_func, scale)
    tail = max(1, int(TAIL_FRACTION * len(r_traj)))
    return float(np.mean(r_traj[-tail:]))


def sweep_coupling(
    coupling_func: Callable[[np.ndarray], np.ndarray],
    scale: float,
    k_max: float,
    num_k: int,
    seeds: Sequence[int] = DEFAULT_SEEDS,
    n_oscillators: int = N_OSCILLATORS,
    omega_std: float = OMEGA_STD,
    progress_label: str = "",
) -> dict[str, np.ndarray]:
    """Sweep K over many independent realizations.

    Each seed is a fresh draw of natural frequencies and initial phases, so the
    spread across seeds is an honest finite-N error estimate rather than a single
    lucky draw.
    """
    k_vals = np.linspace(0.0, k_max, num_k)
    per_seed = np.empty((len(seeds), num_k), dtype=float)

    for s_idx, seed in enumerate(seeds):
        rng = np.random.default_rng(seed)
        omega = rng.normal(loc=0.0, scale=omega_std, size=n_oscillators)
        theta0 = rng.uniform(low=0.0, high=2.0 * np.pi, size=n_oscillators)
        for k_idx, k_val in enumerate(k_vals):
            per_seed[s_idx, k_idx] = steady_state_r(
                omega, theta0, float(k_val), coupling_func, scale
            )
        if progress_label:
            print(
                f"    {progress_label}: seed {s_idx + 1}/{len(seeds)} done",
                flush=True,
            )

    return {
        "k_vals": k_vals,
        "r_mean": per_seed.mean(axis=0),
        "r_std": per_seed.std(axis=0, ddof=1) if len(seeds) > 1 else np.zeros(num_k),
        "r_sem": (
            per_seed.std(axis=0, ddof=1) / np.sqrt(len(seeds))
            if len(seeds) > 1
            else np.zeros(num_k)
        ),
    }


def estimate_k_critical(
    k_vals: np.ndarray, r_mean: np.ndarray, r_std: np.ndarray, n_sigma: float = 3.0
) -> float:
    """Estimate Kc as the first K whose mean r clears the incoherent noise floor.

    The old criterion in this project was `first K with r > 0.25`, which is a magic
    number: for N = 100 the incoherent floor is already E[r] ~ 0.886/sqrt(N) ~ 0.089,
    so 0.25 was simply "comfortably above the noise" rather than a stated criterion.

    Here the floor is *measured* at K = 0 and the threshold is floor + n_sigma * SD,
    linearly interpolated between grid points. It is still an estimate, not an exact
    bifurcation point, and the figures say so.
    """
    floor_mean = float(r_mean[0])
    floor_std = float(r_std[0])
    threshold = floor_mean + n_sigma * floor_std

    above = np.where(r_mean > threshold)[0]
    if len(above) == 0:
        return float("nan")

    idx = int(above[0])
    if idx == 0:
        return float(k_vals[0])

    # Linear interpolation between the last sub-threshold point and the first above it
    k_lo, k_hi = float(k_vals[idx - 1]), float(k_vals[idx])
    r_lo, r_hi = float(r_mean[idx - 1]), float(r_mean[idx])
    if r_hi == r_lo:
        return k_hi
    return k_lo + (threshold - r_lo) * (k_hi - k_lo) / (r_hi - r_lo)


# ----------------------------------------------------------------------------------
# The three coupling rules compared in PRCShapeComparison
# ----------------------------------------------------------------------------------

def build_couplings() -> dict[str, dict]:
    """Define the coupling rules, normalized so a given K means the same thing.

    The PRC enters the physical model as 2*pi*K*<Z>, which is dimensionally sensible
    (Z is a phase shift in cycles, K is an interaction rate, so 2*pi*K*Z is radians
    per unit time). But |Z| <= Ymax, so comparing a PRC against a plain sine at equal
    K would silently compare different coupling strengths.

    For the comparison every rule is therefore divided by its own sup-norm, giving
    each a peak amplitude of exactly 1. Note this is a *choice*: normalizing instead
    by the first Fourier sine coefficient would align the thresholds by construction
    and hide the very effect we are looking for. See RESULTS.md.
    """
    _, z_odd = make_tanh_prc(Ymax=0.25, kappa=5.0, phi_c=0.0, y0=0.0)
    _, z_asym = make_tanh_prc(Ymax=0.50, kappa=10.0, phi_c=0.0, y0=0.98)
    f_sine = make_sine_coupling()

    sup_odd = prc_sup_norm(z_odd)
    sup_asym = prc_sup_norm(z_asym)

    return {
        "prc_odd": {
            "label": "Symmetric PRC (y0 = 0)",
            "func": lambda phi, z=z_odd, s=sup_odd: z(phi) / s,
            "scale": 1.0,
            "color": BLUE,
        },
        "prc_asym": {
            "label": "Asymmetric PRC (y0 = 0.98)",
            "func": lambda phi, z=z_asym, s=sup_asym: z(phi) / s,
            "scale": 1.0,
            "color": YELLOW,
        },
        "sine": {
            "label": "Sine (classic Kuramoto)",
            "func": f_sine,
            "scale": 1.0,
            "color": RED,
        },
    }


# ----------------------------------------------------------------------------------
# Compute & cache
# ----------------------------------------------------------------------------------

PHYSICAL_K_MAX = 4.0
PHYSICAL_NUM_K = 25
COMPARISON_K_MAX = 3.0
COMPARISON_NUM_K = 20


def compute_and_cache(seeds: Sequence[int] = DEFAULT_SEEDS) -> dict[str, np.ndarray]:
    """Run every sweep once and write the results to data/firesync_sweep.npz."""
    payload: dict[str, np.ndarray] = {}

    # 1. The physical PRC sweep, keeping the 2*pi*K scaling the model is built on.
    _, z_physical = make_tanh_prc()
    print("  [1/4] physical PRC sweep (2*pi*K scaling)", flush=True)
    physical = sweep_coupling(
        coupling_func=z_physical,
        scale=2.0 * np.pi,
        k_max=PHYSICAL_K_MAX,
        num_k=PHYSICAL_NUM_K,
        seeds=seeds,
        progress_label="physical",
    )
    for key, arr in physical.items():
        payload[f"physical__{key}"] = arr

    # 2-4. The normalized comparison sweeps.
    couplings = build_couplings()
    for idx, (name, spec) in enumerate(couplings.items(), start=2):
        print(f"  [{idx}/4] comparison sweep: {spec['label']}", flush=True)
        result = sweep_coupling(
            coupling_func=spec["func"],
            scale=spec["scale"],
            k_max=COMPARISON_K_MAX,
            num_k=COMPARISON_NUM_K,
            seeds=seeds,
            progress_label=name,
        )
        for key, arr in result.items():
            payload[f"{name}__{key}"] = arr

    metadata = {
        "n_oscillators": N_OSCILLATORS,
        "omega_std": OMEGA_STD,
        "t_max": T_MAX,
        "num_steps": NUM_STEPS,
        "tail_fraction": TAIL_FRACTION,
        "n_seeds": len(seeds),
        "seeds": list(seeds),
        "physical_k_max": PHYSICAL_K_MAX,
        "comparison_k_max": COMPARISON_K_MAX,
        "solver": "RK45",
        "max_step": MAX_STEP,
        "normalization": "comparison couplings divided by their sup-norm",
    }
    payload["metadata_json"] = np.array(json.dumps(metadata))

    CACHE_PATH.parent.mkdir(exist_ok=True)
    np.savez(CACHE_PATH, **payload)
    print(f"\n  cached -> {CACHE_PATH}", flush=True)
    return payload


def load_cache() -> tuple[dict[str, np.ndarray], dict]:
    """Load the cached sweeps, computing them first if the cache is missing."""
    if not CACHE_PATH.exists():
        print(
            f"No cache at {CACHE_PATH}.\n"
            "Computing it now -- this is the slow part. To do it explicitly, run:\n"
            "    python kuramoto_led_firesync_bifur.py --compute\n",
            flush=True,
        )
        compute_and_cache()

    with np.load(CACHE_PATH, allow_pickle=False) as data:
        payload = {k: data[k] for k in data.files}
    metadata = json.loads(str(payload["metadata_json"]))
    return payload, metadata


def _series(payload: dict[str, np.ndarray], prefix: str) -> dict[str, np.ndarray]:
    return {
        key: payload[f"{prefix}__{key}"]
        for key in ("k_vals", "r_mean", "r_std", "r_sem")
    }


# ----------------------------------------------------------------------------------
# Shared Manim helpers
# ----------------------------------------------------------------------------------

def make_band(axes: Axes, k_vals, r_mean, r_std, color) -> Polygon:
    """A filled +-1 SD ribbon around the mean curve."""
    upper = [
        axes.c2p(float(k), float(min(1.0, m + s)))
        for k, m, s in zip(k_vals, r_mean, r_std)
    ]
    lower = [
        axes.c2p(float(k), float(max(0.0, m - s)))
        for k, m, s in zip(k_vals, r_mean, r_std)
    ][::-1]
    return Polygon(
        *upper, *lower, stroke_width=0, fill_color=color, fill_opacity=0.22
    )


def make_axes(k_max: float, x_label: str) -> tuple[Axes, VGroup]:
    axes = Axes(
        x_range=[0, k_max, 1],
        y_range=[0, 1.0, 0.2],
        x_length=9,
        y_length=5,
        axis_config={"include_numbers": True, "color": WHITE},
        tips=False,
    )
    return axes, axes.get_axis_labels(x_label=x_label, y_label="r")


def make_legend(entries: Sequence[tuple[str, object]], corner) -> VGroup:
    rows = VGroup()
    for label, color in entries:
        swatch = Line(start=[0, 0, 0], end=[0.45, 0, 0], color=color, stroke_width=5)
        text = Text(label, font_size=18, color=WHITE).next_to(swatch, buff=0.18)
        rows.add(VGroup(swatch, text))
    rows.arrange_in_grid(cols=1, cell_alignment=[-1, 0, 0], buff=0.18)
    return rows.to_corner(corner, buff=0.4)


# ----------------------------------------------------------------------------------
# Scene 1: the physical PRC bifurcation diagram, now with an error band
# ----------------------------------------------------------------------------------

class LedFiresyncBifurcation(Scene):
    """r vs. K for N=100 oscillators under the tanh PRC, averaged over seeds."""

    def construct(self) -> None:
        payload, meta = load_cache()
        series = _series(payload, "physical")
        k_vals = series["k_vals"]
        r_mean = series["r_mean"]
        r_std = series["r_std"]

        k_critical = estimate_k_critical(k_vals, r_mean, r_std)

        axes, labels = make_axes(float(meta["physical_k_max"]), "K")
        band = make_band(axes, k_vals, r_mean, r_std, BLUE)
        curve = axes.plot_line_graph(
            x_values=k_vals, y_values=r_mean, line_color=BLUE, add_vertex_dots=False
        )

        annotation = Text(
            f"N = {meta['n_oscillators']}, {meta['n_seeds']} seeds, "
            f"band = ±1 SD",
            font_size=18,
            color=WHITE,
        ).to_corner([-1, 1, 0], buff=0.4)

        self.add(axes, labels, annotation)

        if np.isfinite(k_critical):
            kc_line = DashedLine(
                axes.c2p(k_critical, 0.0), axes.c2p(k_critical, 1.0), color=RED
            )
            # Nudged right of the dashed line: at a small k_critical the label would
            # otherwise sit on top of the "r" axis label.
            kc_label = Text(
                f"Kc ≈ {k_critical:.2f}", font_size=22, color=RED
            ).next_to(
                axes.c2p(k_critical, 1.0), direction=[0, 1, 0], buff=0.15
            ).shift([0.7, 0, 0])
            criterion = Text(
                "Kc: first K with mean r above (floor + 3 SD)",
                font_size=16,
                color=RED,
            ).to_corner([1, -1, 0], buff=0.4)
            self.add(kc_line, kc_label, criterion)

        self.add(band)
        self.play(Create(curve), run_time=6.5)
        self.wait(3.0)


# ----------------------------------------------------------------------------------
# Scene 2: does the shape of the phase response matter?
# ----------------------------------------------------------------------------------

class PRCShapeComparison(Scene):
    """Compare symmetric PRC, asymmetric PRC and sine coupling at matched amplitude."""

    def construct(self) -> None:
        payload, meta = load_cache()
        couplings = build_couplings()

        # Axis labels are typeset as MathTex, so they stay short; the normalization
        # note goes in the plain-text annotation instead.
        axes, labels = make_axes(float(meta["comparison_k_max"]), "K")
        self.add(axes, labels)

        annotation = Text(
            f"N = {meta['n_oscillators']}, {meta['n_seeds']} seeds, bands = ±1 SD\n"
            "K normalized to unit peak coupling amplitude",
            font_size=18,
            color=WHITE,
            line_spacing=0.6,
        ).to_corner([-1, 1, 0], buff=0.4)
        # Placed inside the axes rather than in the frame corner: the frame corner
        # overlaps the x-axis and its tick labels. The lower-right of the plot is
        # empty because every curve has either saturated or stayed on the floor by
        # then, so the legend sits in dead space.
        legend = make_legend(
            [(spec["label"], spec["color"]) for spec in couplings.values()],
            corner=[1, -1, 0],
        ).move_to(axes.c2p(COMPARISON_K_MAX * 0.78, 0.42))
        self.add(annotation, legend)

        curves = []
        for name, spec in couplings.items():
            series = _series(payload, name)
            band = make_band(
                axes,
                series["k_vals"],
                series["r_mean"],
                series["r_std"],
                spec["color"],
            )
            curve = axes.plot_line_graph(
                x_values=series["k_vals"],
                y_values=series["r_mean"],
                line_color=spec["color"],
                add_vertex_dots=False,
            )
            self.add(band)
            curves.append(curve)

        self.play(*[Create(c) for c in curves], run_time=7.0)
        self.wait(3.0)


# ----------------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------------

def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compute",
        action="store_true",
        help="run every sweep and write data/firesync_sweep.npz",
    )
    parser.add_argument(
        "--seeds",
        type=int,
        default=len(DEFAULT_SEEDS),
        help=f"number of random realizations (default {len(DEFAULT_SEEDS)})",
    )
    args = parser.parse_args(argv)

    if not args.compute:
        parser.print_help()
        return 0

    seeds = tuple(range(args.seeds))
    print(f"Computing sweeps over {len(seeds)} seeds...", flush=True)
    compute_and_cache(seeds)
    return 0


if __name__ == "__main__":
    sys.exit(main())
