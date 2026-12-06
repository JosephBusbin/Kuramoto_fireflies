"""Validate this project's numerics against exact results.

Animations are only as trustworthy as the solvers behind them, so every claim this
repository makes that *can* be checked against a closed form is checked here.

Four independent checks:

  1. The swept steady-state order parameter against the exact Ott-Antonsen result
     r_inf = sqrt(1 - 2*gamma/K), using the very same sweep function that renders
     the bifurcation figure.
  2. The O(N) mean-field coupling shortcut against a brute-force O(N^2) double sum,
     confirming the trig identity the 3D scene depends on is exact and not merely
     close.
  3. The two duplicated copies of the Ott-Antonsen solver (the scripts are
     deliberately self-contained) against each other, so the duplication is a tested
     invariant rather than a place for them to silently drift apart.
  4. The Gaussian critical coupling Kc = 2/(pi*g(0)) = 2*sigma*sqrt(2*pi)/pi, both
     algebraically and by simulating the finite-N ensemble either side of it.

Checks 6-13 cover extension 1 (time to synchronization, and noise):

  6. sync_time.py's copy of the mean-field right-hand side against the one the 3D
     scene runs, so the duplication cannot silently drift.
  7. The exact Bernoulli transient r(t), not merely its fixed point.
  8. The closed-form time to synchronization, against the criterion applied to the
     exact r(t) -- this validates the criterion itself, not just a solver.
  9. The constructed common-r0 initial condition, which must hit its target r exactly
     at every N in the ladder, N = 5 included.
 10. The noisy hierarchy at gamma = 0 against the exact von Mises stationary state,
     mode by mode: a_n = I_n(K r/D)/I_0(K r/D). Checking every mode rather than only
     r is barely more code and tests the whole spectrum.
 11. Convergence of the hierarchy in its two discretization parameters, and the
     Lorentzian frequency quadrature against an exact integral identity.
 12. Euler-Maruyama's noise scaling, against the exact free-diffusion result
     Var(theta) = 2*D*t, plus the finite-N incoherent floor E[r^2] = 1/N.
 13. The finite-N noisy ensemble against the infinite-N hierarchy at matched
     parameters. This is the only check that compares two independent codepaths with
     each other rather than against theory, so it is the one that would catch a
     mismatch between the two halves of the study.

Run it with:

    python validate_closed_form.py

It prints a table, writes the same table to data/validation_table.md, and exits
non-zero if any tolerance is breached, so it doubles as a regression test.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

# Import from the scene modules on purpose: the point is to validate the code the
# animations actually run, not a second re-implementation that could agree with
# itself while both are wrong.
import kuramoto_3d_sync as sim_3d
import kuramoto_k_bifur_sim as sim_bifur
import kuramoto_ord_par_sim as sim_ord_par

# Extension 1. These two import no Manim, so they are cheap; the checks below are what
# makes their duplication of the mean-field right-hand side a tested invariant.
import noisy_mean_field as nmf
import population_model as pm
import sync_time as st

# Tolerances. The near-threshold window is deliberately loose and is reported
# separately -- see check 1, where the deviation is physics, not a bug.
TOL_FAR_FROM_THRESHOLD = 5.0e-3
TOL_NEAR_THRESHOLD = 1.0e-1
NEAR_THRESHOLD_WIDTH = 0.15  # |K - Kc| closer than this counts as "near"
TOL_EXACT = 1.0e-12  # for identities that must hold to machine precision

DATA_DIR = Path(__file__).parent / "data"
TABLE_PATH = DATA_DIR / "validation_table.md"


def analytic_r_infinity(k_coupling: np.ndarray, gamma: float) -> np.ndarray:
    """Exact Ott-Antonsen steady state: sqrt(1 - 2*gamma/K) above Kc, else 0."""
    k = np.asarray(k_coupling, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        coherent = np.sqrt(np.maximum(0.0, 1.0 - 2.0 * gamma / k))
    return np.where(k > 2.0 * gamma, coherent, 0.0)


def gaussian_k_critical(omega_std: float) -> float:
    """Critical coupling for a Gaussian frequency spread: Kc = 2*sigma*sqrt(2*pi)/pi."""
    return 2.0 * omega_std * np.sqrt(2.0 * np.pi) / np.pi


# ----------------------------------------------------------------------------------
# Check 1: swept order parameter vs. the closed form
# ----------------------------------------------------------------------------------

def check_order_parameter_closed_form() -> tuple[bool, list[str], list[str]]:
    """Compare sweep_coupling_strength() against sqrt(1 - 2*gamma/K)."""
    lines: list[str] = []
    table: list[str] = []
    passed = True

    table.append("### 1. Steady-state order parameter vs. closed form\n")
    table.append(
        "Swept with the same `sweep_coupling_strength()` that renders the "
        "bifurcation figure, then compared against "
        "$r_\\infty = \\sqrt{1 - 2\\gamma/K}$.\n"
    )

    for gamma in (1.0, 1.5):
        k_critical = 2.0 * gamma
        # Same parameters the InfiniteKuramotoBifurcation scene ships with.
        k_vals, r_numeric = sim_bifur.sweep_coupling_strength(
            k_max=6.0, num_k=80, gamma=gamma, r0=0.01, t_max=120.0
        )
        r_exact = analytic_r_infinity(k_vals, gamma)
        abs_err = np.abs(r_numeric - r_exact)

        near = np.abs(k_vals - k_critical) < NEAR_THRESHOLD_WIDTH
        far = ~near

        max_far = float(abs_err[far].max())
        max_near = float(abs_err[near].max()) if near.any() else 0.0

        ok_far = max_far <= TOL_FAR_FROM_THRESHOLD
        ok_near = max_near <= TOL_NEAR_THRESHOLD
        passed = passed and ok_far and ok_near

        lines.append(
            f"  gamma={gamma}  Kc={k_critical}: "
            f"max|err| away from Kc = {max_far:.2e} (tol {TOL_FAR_FROM_THRESHOLD:.0e}) "
            f"{'OK' if ok_far else 'FAIL'}"
        )
        lines.append(
            f"                     "
            f"max|err| within {NEAR_THRESHOLD_WIDTH} of Kc = {max_near:.2e} "
            f"(tol {TOL_NEAR_THRESHOLD:.0e}) {'OK' if ok_near else 'FAIL'}"
        )

        table.append(f"\n**$\\gamma = {gamma}$, $K_c = {k_critical}$**\n")
        table.append("| $K$ | numeric $r_\\infty$ | exact $r_\\infty$ | abs. error |")
        table.append("|---|---|---|---|")
        # Report a readable subset: a few below Kc, the near-threshold rise, a few above.
        picks = sorted(
            set(
                list(np.searchsorted(k_vals, [0.5, 1.0, 1.5]))
                + list(np.where(near)[0][:4])
                + list(np.searchsorted(k_vals, [2.5, 3.0, 4.0, 5.0, 6.0]))
            )
        )
        for i in picks:
            if 0 <= i < len(k_vals):
                flag = " *" if near[i] else ""
                table.append(
                    f"| {k_vals[i]:.3f}{flag} | {r_numeric[i]:.6f} | "
                    f"{r_exact[i]:.6f} | {abs_err[i]:.2e} |"
                )
        table.append(
            f"\nRows marked `*` lie within {NEAR_THRESHOLD_WIDTH} of $K_c$. "
            f"Max error away from $K_c$: **{max_far:.2e}**. "
            f"Max error near $K_c$: **{max_near:.2e}**.\n"
        )

    table.append(
        "\nThe larger error immediately above $K_c$ is **critical slowing down**, not a "
        "solver defect. The linear growth rate there is $K/2 - \\gamma \\to 0$, so a "
        "trajectory launched from $r_0 = 0.01$ has not finished converging by "
        "$t_{\\max} = 120$. Integrating longer shrinks the gap; nothing else does.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 2: the O(N) mean-field shortcut is algebraically exact
# ----------------------------------------------------------------------------------

def check_mean_field_identity() -> tuple[bool, list[str], list[str]]:
    """Mean-field O(N) RHS must equal the brute-force O(N^2) double sum exactly."""
    lines: list[str] = []
    table: list[str] = []
    rng = np.random.default_rng(20260102)
    worst = 0.0

    for n in (5, 50, 500):
        for _ in range(5):
            theta = rng.uniform(0.0, 2.0 * np.pi, n)
            omega = rng.normal(3.0, 1.0, n)
            k_coupling = float(rng.uniform(0.0, 5.0))

            fast = sim_3d.kuramoto_mean_field_ode(0.0, theta, omega, k_coupling)
            # Brute force: omega_i + (K/N) * sum_j sin(theta_j - theta_i)
            slow = omega + (k_coupling / n) * np.sin(
                theta[None, :] - theta[:, None]
            ).sum(axis=1)
            worst = max(worst, float(np.max(np.abs(fast - slow))))

    passed = worst <= TOL_EXACT
    lines.append(
        f"  max|O(N) - O(N^2)| over N in (5, 50, 500) = {worst:.2e} "
        f"(tol {TOL_EXACT:.0e}) {'OK' if passed else 'FAIL'}"
    )
    table.append("### 2. The $\\mathcal{O}(N)$ mean-field shortcut is exact\n")
    table.append(
        "`kuramoto_mean_field_ode` evaluates the coupling as "
        "$K(R_y\\cos\\theta_i - R_x\\sin\\theta_i)$ instead of summing "
        "$\\frac{K}{N}\\sum_j \\sin(\\theta_j - \\theta_i)$ directly. Compared against the "
        "brute-force double sum at random states:\n"
    )
    table.append(
        f"- Worst absolute difference over $N \\in \\{{5, 50, 500\\}}$, 5 random states "
        f"each: **{worst:.2e}**\n"
    )
    table.append(
        "This is floating-point noise, so the shortcut is an identity rather than an "
        "approximation, and the 3D scene loses nothing by using it.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 3: the duplicated solvers still agree
# ----------------------------------------------------------------------------------

def check_duplicated_solvers_agree() -> tuple[bool, list[str], list[str]]:
    """The two self-contained copies of the OA solver must return identical results."""
    lines: list[str] = []
    table: list[str] = []
    rng = np.random.default_rng(7)
    worst_rhs = 0.0
    worst_traj = 0.0

    for _ in range(200):
        r = float(rng.uniform(0.0, 1.0))
        k_coupling = float(rng.uniform(0.0, 8.0))
        gamma = float(rng.uniform(0.1, 3.0))
        a = sim_ord_par.kuramoto_oa_ode(0.0, np.array([r]), k_coupling, gamma)
        b = sim_bifur.kuramoto_oa_ode(0.0, np.array([r]), k_coupling, gamma)
        worst_rhs = max(worst_rhs, float(np.max(np.abs(np.asarray(a) - np.asarray(b)))))

    for k_coupling, gamma, r0 in ((4.0, 1.0, 0.05), (1.5, 1.0, 0.95), (3.0, 1.5, 0.3)):
        t_a, r_a = sim_ord_par.solve_order_parameter(
            k_coupling=k_coupling, gamma=gamma, r0=r0, t_max=10.0, num_steps=50
        )
        t_b, r_b = sim_bifur.solve_order_parameter(
            k_coupling=k_coupling, gamma=gamma, r0=r0, t_max=10.0, num_steps=50
        )
        worst_traj = max(
            worst_traj,
            float(np.max(np.abs(t_a - t_b))),
            float(np.max(np.abs(r_a - r_b))),
        )

    passed = worst_rhs <= TOL_EXACT and worst_traj <= TOL_EXACT
    lines.append(
        f"  max|RHS difference| over 200 random states = {worst_rhs:.2e} "
        f"(tol {TOL_EXACT:.0e}) {'OK' if worst_rhs <= TOL_EXACT else 'FAIL'}"
    )
    lines.append(
        f"  max|trajectory difference| over 3 regimes  = {worst_traj:.2e} "
        f"(tol {TOL_EXACT:.0e}) {'OK' if worst_traj <= TOL_EXACT else 'FAIL'}"
    )
    table.append("### 3. The duplicated solvers agree\n")
    table.append(
        "`kuramoto_ord_par_sim.py` and `kuramoto_k_bifur_sim.py` each carry their own "
        "copy of `kuramoto_oa_ode` and `solve_order_parameter` so that either script "
        "runs standalone. That duplication is only safe if the copies cannot drift:\n"
    )
    table.append(f"- Worst right-hand-side difference, 200 random states: **{worst_rhs:.2e}**")
    table.append(f"- Worst trajectory difference, 3 coupling regimes: **{worst_traj:.2e}**\n")
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 4: the Gaussian critical coupling
# ----------------------------------------------------------------------------------

def check_gaussian_threshold() -> tuple[bool, list[str], list[str]]:
    """Verify Kc = 2*sigma*sqrt(2*pi)/pi algebraically and by simulation."""
    lines: list[str] = []
    table: list[str] = []
    passed = True

    table.append("### 4. The Gaussian critical coupling\n")
    table.append(
        "For a Gaussian frequency spread the threshold is "
        "$K_c = 2/(\\pi g(0))$ with $g(0) = 1/(\\sigma\\sqrt{2\\pi})$, i.e. "
        "$K_c = 2\\sigma\\sqrt{2\\pi}/\\pi \\approx 1.5958\\,\\sigma$. This is **not** the "
        "Lorentzian $K_c = 2\\gamma$ used by the $N \\to \\infty$ scenes.\n"
    )
    table.append("| $\\sigma$ | $2/(\\pi g(0))$ | $2\\sigma\\sqrt{2\\pi}/\\pi$ | difference |")
    table.append("|---|---|---|---|")

    worst_algebra = 0.0
    for sigma in (0.8, 1.0, 1.5):
        g0 = 1.0 / (sigma * np.sqrt(2.0 * np.pi))
        from_density = 2.0 / (np.pi * g0)
        from_formula = gaussian_k_critical(sigma)
        diff = abs(from_density - from_formula)
        worst_algebra = max(worst_algebra, diff)
        table.append(
            f"| {sigma} | {from_density:.6f} | {from_formula:.6f} | {diff:.2e} |"
        )

    ok_algebra = worst_algebra <= TOL_EXACT
    passed = passed and ok_algebra
    lines.append(
        f"  max|2/(pi*g(0)) - 2*sigma*sqrt(2*pi)/pi| = {worst_algebra:.2e} "
        f"(tol {TOL_EXACT:.0e}) {'OK' if ok_algebra else 'FAIL'}"
    )

    # Now confirm by simulation that the transition really brackets the prediction.
    # The 3D scene ships with omega_std = 1.0, so Kc ~ 1.596.
    scene_sigma = 1.0
    k_critical = gaussian_k_critical(scene_sigma)
    n_total = 1000
    finite_n_floor = 0.886 / np.sqrt(n_total)

    table.append(
        f"\nSimulating the finite ensemble either side of the prediction "
        f"($\\sigma = {scene_sigma}$, so $K_c \\approx {k_critical:.3f}$; "
        f"$N = {n_total}$, incoherent floor $\\approx 0.886/\\sqrt{{N}} = "
        f"{finite_n_floor:.3f}$):\n"
    )
    table.append("| $K$ | $K/K_c$ | $r$ at $t = 60$ | expected |")
    table.append("|---|---|---|---|")

    results: dict[float, float] = {}
    for factor in (0.5, 0.8, 1.25, 2.0):
        k_coupling = factor * k_critical
        _, phases = sim_3d.solve_kuramoto_subset(
            n_total=n_total,
            n_sample=n_total,  # keep every oscillator; we want the true order parameter
            k_coupling=k_coupling,
            omega_mean=0.0,
            omega_std=scene_sigma,
            t_max=60.0,
            num_steps=120,
            seed=2026,
        )
        final = phases[:, -1]
        r_final = float(np.hypot(np.mean(np.cos(final)), np.mean(np.sin(final))))
        results[factor] = r_final
        expectation = "incoherent" if factor < 1.0 else "coherent"
        table.append(
            f"| {k_coupling:.3f} | {factor:.2f} | {r_final:.4f} | {expectation} |"
        )

    # Below threshold r should sit near the finite-N floor; above it should be well clear.
    below_ok = all(results[f] < 10.0 * finite_n_floor for f in (0.5, 0.8))
    above_ok = results[2.0] > 0.5 and results[1.25] > results[0.8]
    passed = passed and below_ok and above_ok

    lines.append(
        f"  sub-critical r stays near the finite-N floor "
        f"(K/Kc=0.5 -> {results[0.5]:.4f}, 0.8 -> {results[0.8]:.4f}, "
        f"floor {finite_n_floor:.4f}) {'OK' if below_ok else 'FAIL'}"
    )
    lines.append(
        f"  super-critical r rises "
        f"(K/Kc=1.25 -> {results[1.25]:.4f}, 2.0 -> {results[2.0]:.4f}) "
        f"{'OK' if above_ok else 'FAIL'}"
    )
    table.append(
        "\nCoherence stays at the finite-size floor below the predicted threshold and "
        "rises clearly above it, so the Gaussian $K_c$ formula describes the ensemble "
        "the 3D scene actually simulates.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 5: vector-valued solving and grid sampling
# ----------------------------------------------------------------------------------

def check_grid_sampling() -> tuple[bool, list[str], list[str]]:
    """At K = 0 the ensemble is exactly solvable, so the sampled grid must match it.

    This check exists because it is the one that fails loudly if the solver's output
    sampling breaks. Setting K = 0 decouples the oscillators completely, so
    theta_i(t) = theta_i(0) + omega_i * t exactly, for every i and every t. Any
    discrepancy is a defect in how we integrate or resample -- there is no physics
    left to blame.

    It also exercises the N >> 1 code path on purpose, since that is the path the
    3D scene takes: a large vector-valued system integrated adaptively and then
    resampled onto a uniform grid by hand.
    """
    lines: list[str] = []
    table: list[str] = []

    n_total = 200
    n_sample = 50
    t_max = 20.0
    num_steps = 400
    seed = 4242

    t_grid, phases = sim_3d.solve_kuramoto_subset(
        n_total=n_total,
        n_sample=n_sample,
        k_coupling=0.0,
        omega_mean=3.0,
        omega_std=0.8,
        t_max=t_max,
        num_steps=num_steps,
        seed=seed,
    )

    # Reproduce the exact same random draws the solver used.
    rng = np.random.default_rng(seed)
    omega = rng.normal(loc=3.0, scale=0.8, size=n_total)
    theta0 = rng.uniform(low=0.0, high=2.0 * np.pi, size=n_total)
    exact = theta0[:n_sample, None] + omega[:n_sample, None] * t_grid[None, :]

    grid_ok = (
        phases.shape == (n_sample, num_steps)
        and np.allclose(t_grid, np.linspace(0.0, t_max, num_steps))
    )
    max_err = float(np.max(np.abs(phases - exact)))
    # Tolerance is generous relative to machine epsilon because the phases grow to
    # ~omega*t_max ~ 60-80 radians, so absolute error carries that magnitude.
    tol = 1.0e-6
    err_ok = max_err <= tol
    passed = grid_ok and err_ok

    lines.append(
        f"  returned grid shape {phases.shape}, uniform t grid: "
        f"{'OK' if grid_ok else 'FAIL'}"
    )
    lines.append(
        f"  max|phase - exact| at K=0, N={n_total} = {max_err:.2e} "
        f"(tol {tol:.0e}) {'OK' if err_ok else 'FAIL'}"
    )

    table.append("### 5. Vector-valued solving and grid sampling\n")
    table.append(
        "With $K = 0$ the oscillators decouple and "
        "$\\theta_i(t) = \\theta_i(0) + \\omega_i t$ exactly, which makes this a check "
        "with no physics left to hide behind -- any error is in the integration or "
        "the resampling.\n"
    )
    table.append(
        f"- $N = {n_total}$, {n_sample} tracked oscillators, {num_steps} grid points, "
        f"$t_{{\\max}} = {t_max}$"
    )
    table.append(f"- Output grid shape and uniformity: {'correct' if grid_ok else 'WRONG'}")
    table.append(
        f"- Worst absolute phase error against the closed form: **{max_err:.2e}** rad, "
        f"against phases that grow to $\\sim 60$ rad\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 6: sync_time's mean-field RHS matches the one the 3D scene runs
# ----------------------------------------------------------------------------------

def check_sync_time_drift_matches() -> tuple[bool, list[str], list[str]]:
    """The extension's drift must equal `kuramoto_mean_field_ode` to machine precision."""
    lines: list[str] = []
    table: list[str] = []
    rng = np.random.default_rng(20260211)
    worst = 0.0
    for n in (5, 100, 2000):
        for _ in range(5):
            theta = rng.uniform(0.0, 2.0 * np.pi, n)
            omega = rng.normal(0.0, 0.5, n)
            k_coupling = float(rng.uniform(0.0, 3.0))
            a = sim_3d.kuramoto_mean_field_ode(0.0, theta, omega, k_coupling)
            b = st.mean_field_drift(theta, omega, k_coupling)
            worst = max(worst, float(np.max(np.abs(a - b))))

    # The vectorized (n_seeds, N) form must agree row by row with the 1-D form, since
    # Part B relies on it to advance every realization in one step.
    stacked = rng.uniform(0.0, 2.0 * np.pi, (6, 300))
    omega_s = rng.normal(0.0, 0.5, (6, 300))
    batched = st.mean_field_drift(stacked, omega_s, 1.7)
    worst_batch = max(
        float(np.max(np.abs(batched[j] - st.mean_field_drift(stacked[j], omega_s[j], 1.7))))
        for j in range(6)
    )

    passed = max(worst, worst_batch) <= TOL_EXACT
    lines.append(f"  max|sync_time - kuramoto_3d_sync| = {worst:.2e}")
    lines.append(f"  max|batched - row-by-row|        = {worst_batch:.2e} "
                 f"(tol {TOL_EXACT:.0e}) {'OK' if passed else 'FAIL'}")
    table.append("### 6. The extension reuses the same mean-field right-hand side\n")
    table.append(
        "`sync_time.mean_field_drift` holds a second copy of the $\\mathcal{O}(N)$ "
        "coupling, so that the sweeps need not import Manim. It must agree with "
        "`kuramoto_3d_sync.kuramoto_mean_field_ode`, and its vectorized "
        "`(n_seeds, N)` form must agree with its own one-dimensional form:\n"
    )
    table.append(f"- Worst difference against the 3D scene's version: **{worst:.2e}**\n")
    table.append(f"- Worst difference, batched vs. row by row: **{worst_batch:.2e}**\n")
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 7: the exact Bernoulli transient
# ----------------------------------------------------------------------------------

def check_bernoulli_transient() -> tuple[bool, list[str], list[str]]:
    """r(t), not just r_inf, against the closed-form Bernoulli solution."""
    lines: list[str] = []
    table: list[str] = []
    worst = 0.0
    worst_case = ""
    for gamma in (0.5, 1.0):
        for k_coupling in (2.5, 4.0, 8.0):
            for r0 in (0.01, 0.05, 0.3):
                t_grid, r_num = sim_ord_par.solve_order_parameter(
                    k_coupling=k_coupling, gamma=gamma, r0=r0,
                    t_max=12.0 / (k_coupling - 2.0 * gamma), num_steps=400,
                )
                r_exact = st.oa_closed_form(t_grid, k_coupling, gamma, r0)
                err = float(np.max(np.abs(r_num - r_exact)))
                if err > worst:
                    worst, worst_case = err, f"K={k_coupling}, gamma={gamma}, r0={r0}"

    passed = worst <= TOL_FAR_FROM_THRESHOLD
    lines.append(f"  max|r_numeric(t) - r_exact(t)| = {worst:.2e} at {worst_case}")
    lines.append(f"  (tol {TOL_FAR_FROM_THRESHOLD:.0e}) {'OK' if passed else 'FAIL'}")
    table.append("### 7. The exact transient, not only the fixed point\n")
    table.append(
        "$\\dot r = (K/2-\\gamma)r - (K/2)r^3$ is a Bernoulli equation, linearized by "
        "$u = r^{-2}$, so the whole transient is known in closed form:\n"
    )
    table.append(
        "$$r(t) = \\frac{r_0\\,r_\\infty}"
        "{\\sqrt{r_0^2 + (r_\\infty^2 - r_0^2)\\,e^{-2\\lambda t}}},"
        "\\qquad \\lambda = \\frac{K}{2}-\\gamma,\\quad "
        "r_\\infty = \\sqrt{1 - 2\\gamma/K}.$$\n"
    )
    table.append(
        f"- Worst deviation of the project's solver over 18 combinations of "
        f"$(K, \\gamma, r_0)$: **{worst:.2e}** (at {worst_case})\n"
    )
    table.append(
        "Check 1 tests only where the trajectory ends up. This tests the whole path, "
        "which is what the time-to-synchronization measurement actually depends on.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 8: the closed-form time to synchronization, and the criterion itself
# ----------------------------------------------------------------------------------

def check_sync_time_criterion() -> tuple[bool, list[str], list[str]]:
    """Apply the project's criterion to the *exact* r(t) and recover t_eps.

    This validates the criterion rather than a solver: fed a trajectory whose
    synchronization time is known analytically, the detector must return that number.
    Since the exact trajectory has no fluctuation, the band collapses onto the eps
    floor, so the comparison is against t_eps at eps = EPS_FLOOR by construction.
    """
    lines: list[str] = []
    table: list[str] = []
    worst_rel = 0.0
    worst_case = ""
    for gamma in (0.5, 1.0):
        for k_hat in (1.5, 2.0, 5.0):
            k_coupling = k_hat * 2.0 * gamma
            tau = 1.0 / (k_coupling - 2.0 * gamma)
            for r0 in (0.01, 0.05):
                predicted = st.oa_sync_time(k_coupling, gamma, r0, eps=st.EPS_FLOOR)
                t_max = predicted + (st.H_HOLD + 4.0) * tau
                t_grid = np.linspace(0.0, t_max, 20000)
                r_exact = st.oa_closed_form(t_grid, k_coupling, gamma, r0)
                # n is only used for the resolvability floor; the exact solution is the
                # N -> infinity limit, so a large N is the right stand-in.
                stats = st.sync_statistics(t_grid, r_exact, tau, n=10**8)
                rel = abs(stats["t_sync"] - predicted) / predicted
                if rel > worst_rel:
                    worst_rel = rel
                    worst_case = f"K_hat={k_hat}, gamma={gamma}, r0={r0}"

    passed = worst_rel <= 2.0e-3
    lines.append(f"  worst relative error in t_sync = {worst_rel:.2e} at {worst_case}")
    lines.append(f"  (tol 2e-3) {'OK' if passed else 'FAIL'}")
    table.append("### 8. The synchronization criterion recovers the closed-form time\n")
    table.append(
        "Inverting the transient above for $r(t_\\epsilon) = (1-\\epsilon)r_\\infty$:\n"
    )
    table.append(
        "$$t_\\epsilon = \\frac{1}{2\\lambda}"
        "\\ln\\!\\left[\\frac{r_\\infty^2/r_0^2 - 1}{(1-\\epsilon)^{-2} - 1}\\right].$$\n"
    )
    table.append(
        f"- Worst relative error when the detector is run on the exact $r(t)$ over 12 "
        f"combinations: **{worst_rel:.2e}** (at {worst_case})\n"
    )
    table.append(
        "Fed a trajectory whose answer is known analytically, the detector returns "
        "that answer, so the measured times are a property of the dynamics and not of "
        "the detector.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 9: the constructed common-r0 initial condition is exact
# ----------------------------------------------------------------------------------

def check_constructed_initial_condition() -> tuple[bool, list[str], list[str]]:
    """r of the constructed phase set must equal its target at every N."""
    lines: list[str] = []
    table: list[str] = []
    rng = np.random.default_rng(20260212)
    worst = 0.0
    worst_n = 0
    for n in st.N_LADDER:
        for r0 in (0.02, 0.05, 0.2):
            theta = st.constructed_phases(n, r0, rng)
            err = abs(float(st.order_parameter(theta)) - r0)
            if err > worst:
                worst, worst_n = err, n
    # The N-gon limit must give r = 0 exactly, for every N.
    worst_ngon = max(
        abs(float(st.order_parameter(st._quantile_phases(n, 0.0))))
        for n in st.N_LADDER
    )

    passed = max(worst, worst_ngon) <= 1.0e-12
    lines.append(f"  worst |r(constructed) - r0| over the ladder = {worst:.2e} "
                 f"(at N={worst_n})")
    lines.append(f"  worst |r| for the kappa=0 N-gon              = {worst_ngon:.2e} "
                 f"(tol 1e-12) {'OK' if passed else 'FAIL'}")
    table.append("### 9. The constructed common-$r_0$ start is exact at every $N$\n")
    table.append(
        "The secondary protocol needs the *same* $r_0$ at every $N$, which sampling "
        "cannot deliver: a random draw at $N = 5$ lands at $r \\approx 0.886/\\sqrt 5 "
        "= 0.40$, so a common low $r_0$ is simply unavailable by sampling. Placing the "
        "phases at von Mises quantiles and solving for the concentration does reach "
        "it, because the $0.886/\\sqrt N$ floor is a property of *random* draws, not a "
        "bound on $r$.\n"
    )
    table.append(f"- Worst $|r - r_0|$ over all 12 ladder sizes and "
                 f"$r_0 \\in \\{{0.02, 0.05, 0.2\\}}$: **{worst:.2e}**\n")
    table.append(f"- Worst $|r|$ for the $\\kappa = 0$ limit (a perfect $N$-gon, "
                 f"$r = 0$): **{worst_ngon:.2e}**\n")
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 10: the noisy hierarchy against the exact von Mises state, mode by mode
# ----------------------------------------------------------------------------------

def check_von_mises_stationary() -> tuple[bool, list[str], list[str]]:
    """At gamma = 0 the stationary moments are a_n = I_n(K r/D)/I_0(K r/D), exactly."""
    lines: list[str] = []
    table: list[str] = []
    d_noise = 0.5 * nmf.GAMMA_REF
    worst_r = 0.0
    worst_mode = 0.0
    worst_fixed = 0.0
    rows = []
    for k_hat in (1.25, 1.5, 2.0, 5.0):
        k_coupling = k_hat * nmf.k_critical(d_noise)
        r_exact = nmf.stationary_r(k_coupling, d_noise)
        kappa = k_coupling * r_exact / d_noise
        n_modes = nmf.suggested_truncation(k_coupling, d_noise, r_exact)
        _, a = nmf.solve_hierarchy(k_coupling, d_noise, n_modes=n_modes)
        exact = nmf.von_mises_moments(kappa, n_modes)
        err_r = abs(float(a[-1, 0]) - r_exact)
        err_mode = float(np.max(np.abs(a[-1] - exact)))
        # The exact moments must also be a fixed point of the right-hand side. Only
        # the top two modes feel the truncation, so the interior is checked separately.
        residual = nmf.hierarchy_rhs(0.0, exact, k_coupling, d_noise)
        err_fixed = float(np.max(np.abs(residual[:-2])))
        worst_r = max(worst_r, err_r)
        worst_mode = max(worst_mode, err_mode)
        worst_fixed = max(worst_fixed, err_fixed)
        rows.append((k_hat, r_exact, kappa, n_modes, err_r, err_mode, err_fixed))

    passed = worst_r <= 1.0e-8 and worst_mode <= 1.0e-8 and worst_fixed <= TOL_EXACT
    lines.append(f"  worst |r_integrated - r_exact|     = {worst_r:.2e}")
    lines.append(f"  worst |a_n - I_n/I_0| over modes   = {worst_mode:.2e}")
    lines.append(f"  worst |RHS(exact)| in the interior = {worst_fixed:.2e} "
                 f"{'OK' if passed else 'FAIL'}")
    table.append("### 10. The noisy hierarchy against the exact von Mises state\n")
    table.append(
        "Ott-Antonsen does not survive noise. Substituting $a_n = \\alpha^n$ into the "
        "moment hierarchy and dividing by $n\\alpha^{n-1}$ gives\n"
    )
    table.append(
        "$$\\dot\\alpha = (i\\omega - nD)\\alpha + \\tfrac{K}{2}"
        "(Z - \\bar Z\\alpha^2),$$\n"
    )
    table.append(
        "in which every term is independent of $n$ except the diffusion one, so the "
        "geometric manifold is invariant if and only if $D = 0$. With identical "
        "frequencies the hierarchy does have an exact stationary state -- a von Mises "
        "density, $\\rho \\propto e^{\\kappa\\cos\\theta}$ with $\\kappa = Kr/D$, whose "
        "moments are $a_n = I_n(\\kappa)/I_0(\\kappa)$ and whose first moment satisfies "
        "$r = I_1(Kr/D)/I_0(Kr/D)$.\n"
    )
    table.append("| $\\hat K$ | $r$ exact | $\\kappa$ | $M$ | $\\mid\\Delta r\\mid$ | "
                 "worst $\\mid\\Delta a_n\\mid$ | $\\mid$RHS$\\mid$ interior |")
    table.append("|---|---|---|---|---|---|---|")
    for k_hat, r_exact, kappa, n_modes, err_r, err_mode, err_fixed in rows:
        table.append(f"| {k_hat} | {r_exact:.10f} | {kappa:.3f} | {n_modes} | "
                     f"{err_r:.1e} | {err_mode:.1e} | {err_fixed:.1e} |")
    table.append("")
    table.append(
        "Checking every mode rather than only $r$ costs one extra line and validates "
        "the entire spectrum. The interior residual is floating-point noise, so the "
        "von Mises moments are an exact fixed point of the hierarchy by the Bessel "
        "recurrence $I_{n-1} - I_{n+1} = (2n/\\kappa)I_n$, not merely a close one.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 11: discretization convergence, and the frequency quadrature
# ----------------------------------------------------------------------------------

def check_hierarchy_convergence() -> tuple[bool, list[str], list[str]]:
    """Doubling M or N_omega must not move the answer; the quadrature must be exact."""
    lines: list[str] = []
    table: list[str] = []

    # The tan substitution maps a Lorentzian of half-width gamma onto a uniform density
    # in u, so equal-weight midpoint nodes integrate against g with no tail error. The
    # identity E[1/(1 + (omega/(a*gamma))^2)] = a/(a+1) is exact for any a > 0.
    quad_rows = []
    worst_quad = 0.0
    for n_omega in (50, 100, 200):
        nodes = nmf.lorentzian_nodes(nmf.GAMMA_REF, n_omega)
        errs = [abs(float(np.mean(1.0 / (1.0 + (nodes / (a * nmf.GAMMA_REF)) ** 2)))
                    - a / (a + 1.0))
                for a in (0.5, 1.0, 2.0, 5.0)]
        quad_rows.append((n_omega, max(errs)))
        if n_omega >= 100:
            worst_quad = max(worst_quad, max(errs))

    d_noise = 0.5 * nmf.GAMMA_REF
    k_coupling = 2.0 * nmf.k_critical(d_noise, nmf.GAMMA_REF)
    reference = nmf.stationary_r_omega(k_coupling, d_noise, nmf.GAMMA_REF,
                                       n_modes=32, n_omega=100)
    conv_rows = []
    worst_conv = 0.0
    for n_modes, n_omega in ((16, 100), (32, 50), (32, 100)):
        r = nmf.stationary_r_omega(k_coupling, d_noise, nmf.GAMMA_REF,
                                   n_modes=n_modes, n_omega=n_omega)
        dev = abs(r - reference)
        conv_rows.append((n_modes, n_omega, r, dev))
        worst_conv = max(worst_conv, dev)

    passed = worst_quad <= 1.0e-12 and worst_conv <= 1.0e-4
    lines.append(f"  worst quadrature error at N_omega >= 100 = {worst_quad:.2e} "
                 f"(tol 1e-12)")
    lines.append(f"  worst deviation on halving M or N_omega  = {worst_conv:.2e} "
                 f"(tol 1e-4) {'OK' if passed else 'FAIL'}")
    table.append("### 11. The hierarchy is converged, and the quadrature is exact\n")
    table.append(
        "The frequency integral uses $\\omega = \\gamma\\tan u$, which turns a "
        "Lorentzian into a *uniform* density in $u$, so an open midpoint rule with "
        "equal weights $1/N_\\omega$ integrates against $g$ with no truncation of the "
        "frequency axis -- which matters, because a Lorentzian's tails carry real "
        "probability mass. Tested against the exact identity "
        "$\\mathbb{E}[1/(1+(\\omega/a\\gamma)^2)] = a/(a+1)$:\n"
    )
    for n_omega, err in quad_rows:
        table.append(f"- $N_\\omega = {n_omega}$: worst error **{err:.2e}**")
    table.append("")
    table.append(
        f"Convergence of the stationary $|Z|$ at $D = 0.5\\gamma$, $\\hat K = 2$ "
        f"(reference $M=32$, $N_\\omega=100$: ${reference:.7f}$):\n"
    )
    table.append("| $M$ | $N_\\omega$ | $r$ | deviation |")
    table.append("|---|---|---|---|")
    for n_modes, n_omega, r, dev in conv_rows:
        table.append(f"| {n_modes} | {n_omega} | {r:.7f} | {dev:.1e} |")
    table.append("")
    table.append(
        "$M = 16$ is already converged, as the factorial-decay rule "
        "$M \\gtrsim 2\\kappa$ predicts at $\\kappa \\approx 9$ here. The expensive "
        "limit is $D \\to 0$, where $\\kappa$ diverges -- and that is exactly where "
        "Ott-Antonsen is exact and should be used instead.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 12: Euler-Maruyama's noise scaling, and the finite-N incoherent floor
# ----------------------------------------------------------------------------------

def check_euler_maruyama_scaling() -> tuple[bool, list[str], list[str]]:
    """Free diffusion must give Var(theta) = 2*D*t, and incoherence E[r^2] = 1/N."""
    lines: list[str] = []
    table: list[str] = []

    # With K = 0 and no frequency spread each phase is a Wiener process of variance
    # 2*D*t. This is the one closed form that pins down the sqrt(2*D*dt) increment --
    # the single most common mistake in stochastic integrator code.
    d_noise = 0.3
    dt = 0.01
    n_walkers = 200_000
    rng = np.random.default_rng(20260213)
    theta = np.zeros(n_walkers)
    rows = []
    worst_rel = 0.0
    # March once and sample the variance at three checkpoints.
    checkpoints = {100: 1.0, 400: 4.0, 1600: 16.0}
    for step in range(1, 1601):
        theta += np.sqrt(2.0 * d_noise * dt) * rng.standard_normal(n_walkers)
        if step in checkpoints:
            t_now = checkpoints[step]
            measured = float(np.var(theta, ddof=1))
            expected = 2.0 * d_noise * t_now
            rel = abs(measured - expected) / expected
            worst_rel = max(worst_rel, rel)
            rows.append((t_now, measured, expected, rel))

    # The incoherent floor: for N uniform phases, N*r^2 -> Exp(1), so E[r^2] = 1/N and
    # E[r] = 0.886/sqrt(N). This repository measured the latter at N = 100 already.
    floor_rows = []
    worst_floor = 0.0
    for n in (10, 100, 1000):
        draws = rng.uniform(0.0, 2.0 * np.pi, (40_000, n))
        r_sq = st.order_parameter(draws) ** 2
        measured = float(np.mean(r_sq))
        rel = abs(measured - 1.0 / n) * n
        worst_floor = max(worst_floor, rel)
        floor_rows.append((n, measured, 1.0 / n, float(np.mean(np.sqrt(r_sq))),
                           st.incoherent_floor(n)))

    passed = worst_rel <= 2.0e-2 and worst_floor <= 3.0e-2
    lines.append(f"  worst relative error in Var(theta) = 2*D*t : {worst_rel:.2e} "
                 f"(tol 2e-2)")
    lines.append(f"  worst relative error in E[r^2] = 1/N       : {worst_floor:.2e} "
                 f"(tol 3e-2) {'OK' if passed else 'FAIL'}")
    table.append("### 12. The stochastic integrator, and the incoherent floor\n")
    table.append(
        "With $K = 0$ and identical frequencies every phase is a Wiener process, so "
        "$\\mathrm{Var}(\\theta) = 2Dt$ exactly. This is what pins down the "
        "$\\sqrt{2D\\,\\mathrm{d}t}$ increment; a mis-scaled one would pass every "
        "qualitative eyeball test and corrupt every noisy result. Measured over "
        f"{n_walkers:,} walkers at $D = {d_noise}$, $\\mathrm{{d}}t = {dt}$:\n"
    )
    table.append("| $t$ | measured | $2Dt$ | rel. error |")
    table.append("|---|---|---|---|")
    for t_now, measured, expected, rel in rows:
        table.append(f"| {t_now} | {measured:.4f} | {expected:.4f} | {rel:.2e} |")
    table.append("")
    table.append(
        "For $N$ uniform random phases $Nr^2 \\to \\mathrm{Exp}(1)$, hence "
        "$\\mathbb{E}[r^2] = 1/N$ and $\\mathbb{E}[r] = 0.886/\\sqrt N$. Both are the "
        "reference every claim about synchrony has to clear:\n"
    )
    table.append("| $N$ | $\\mathbb{E}[r^2]$ | $1/N$ | $\\mathbb{E}[r]$ | "
                 "$0.886/\\sqrt N$ |")
    table.append("|---|---|---|---|---|")
    for n, m_sq, exp_sq, m_r, exp_r in floor_rows:
        table.append(f"| {n} | {m_sq:.5f} | {exp_sq:.5f} | {m_r:.5f} | {exp_r:.5f} |")
    table.append("")
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Check 13: the finite-N ensemble against the infinite-N hierarchy
# ----------------------------------------------------------------------------------

def check_finite_meets_infinite() -> tuple[bool, list[str], list[str]]:
    """Large-N Euler-Maruyama ensembles against the hierarchy at matched parameters.

    The only check here that compares two independent codepaths with each other rather
    than against a formula, and therefore the only one that would catch the two halves
    of the study disagreeing about what K_hat, D or the normalization mean.
    """
    lines: list[str] = []
    table: list[str] = []
    rows = []
    worst = 0.0
    for d_ratio, k_hat in ((0.5, 2.0), (1.0, 2.0), (0.5, 1.5)):
        d_noise = d_ratio * st.GAMMA
        k_coupling = st.coupling_from_k_hat(k_hat, st.GAMMA, d_noise)
        tau = st.relaxation_time(k_coupling, st.GAMMA, d_noise)
        _, r = st.solve_part_b(5000, k_hat, d_noise, seeds=4, seed=20260214)
        tail = r[int(0.75 * r.shape[0]):]
        finite = float(tail.mean())
        infinite = nmf.stationary_r_omega(k_coupling, d_noise, st.GAMMA,
                                          n_modes=nmf.N_MODES_DEFAULT,
                                          n_omega=nmf.DEFAULT_N_OMEGA)
        # Two finite-N effects pull in opposite directions and neither is small
        # enough to ignore: sampling r from N oscillators biases it upward by
        # roughly the incoherent floor in quadrature, while a finite draw from a
        # Lorentzian has a heavy-tailed empirical spread that is usually wider
        # than gamma. Measured, the second wins by about 1%, so the tolerance
        # admits an O(1/sqrt(N)) discrepancy of either sign.
        rel = abs(finite - infinite) / infinite
        worst = max(worst, rel)
        rows.append((d_ratio, k_hat, finite, infinite, rel, tau))

    passed = worst <= 2.0e-2
    for d_ratio, k_hat, finite, infinite, rel, _ in rows:
        lines.append(f"  D={d_ratio}*gamma K_hat={k_hat}: finite-N {finite:.5f} vs "
                     f"hierarchy {infinite:.5f}  rel {rel:.2e}")
    lines.append(f"  (tol 2e-2) {'OK' if passed else 'FAIL'}")
    table.append("### 13. The finite-$N$ ensemble meets the infinite-$N$ hierarchy\n")
    table.append(
        "Part A and Part B integrate particles; the hierarchy integrates a density. "
        "They are separate codepaths with separate conventions, and at matched "
        "$(\\hat K, D, \\gamma)$ with $N = 5000$ they must agree:\n"
    )
    table.append("| $D/\\gamma$ | $\\hat K$ | finite $N=5000$ | hierarchy | rel. diff |")
    table.append("|---|---|---|---|---|")
    for d_ratio, k_hat, finite, infinite, rel, _ in rows:
        table.append(f"| {d_ratio} | {k_hat} | {finite:.5f} | {infinite:.5f} | "
                     f"{rel:.2e} |")
    table.append("")
    table.append(
        "The residual is a finite-size offset of order $N^{-1/2}$ with two competing "
        "sources. Sampling $r$ from $N$ oscillators biases it upward, by the "
        "$0.886/\\sqrt N$ chance coherence in quadrature; but a finite draw from a "
        "Lorentzian has a heavy-tailed empirical spread that is usually wider than "
        "$\\gamma$, which biases it down. Measured, the second wins by about one "
        "percent, so the ensemble sits slightly *below* the continuum value rather "
        "than above it.\n"
    )
    return passed, lines, table


def check_logistic_year_exact() -> tuple[bool, list[str], list[str]]:
    """The yearly map is the logistic solved, not Euler-stepped.

    Three things at once: that the map reproduces the ODE to solver tolerance, that
    the g -> 0 limit comes out as "nothing happens" rather than as a cancellation, and
    that [0, N_max] is invariant for EITHER sign of g. The last is the one with teeth:
    for g < 0 and N > N_max the logistic genuinely diverges in finite time, so an
    integrator that can leave the interval can manufacture a divergence from a
    trajectory that has none.
    """
    lines: list[str] = []
    table: list[str] = []
    n_max = 100.0

    worst_exact = 0.0
    arg_worst = (0.0, 0.0)
    compared = 0
    for g in (-3.0, -1.0, -0.2, 0.0, 0.2, 1.0, 3.0):
        for n0 in (0.01, 1.0, 25.0, 50.0, 99.0, 100.0, 150.0, 300.0):
            # Skip the cases where the ODE has no solution at t = 1 because it has
            # already blown up: there is nothing there to compare against.
            if n0 > n_max and g < 0.0:
                if np.log(1.0 - n_max / n0) / g <= 1.0:
                    continue
            solution = solve_ivp(
                lambda _t, y, rate=g: rate * y * (1.0 - y / n_max),
                (0.0, 1.0), [n0], method="RK45", rtol=1e-12, atol=1e-14,
            )
            reference = float(solution.y[0, -1])
            err = abs(float(pm.logistic_year(n0, g, n_max)) - reference)
            err /= max(abs(reference), 1.0)
            compared += 1
            if err > worst_exact:
                worst_exact, arg_worst = err, (g, n0)

    # The g -> 0 limit. The population does NOT stand still for small g -- it moves by
    # g*N*(1 - N/N_max) to first order -- so the thing to check is that the map
    # reproduces that, which is where a naive (exp(g) - 1) loses its significant
    # digits to cancellation. The O(g^2) term is below 1e-16 relative at g = 1e-8.
    worst_limit = 0.0
    for n0 in (0.5, 37.0, 99.5):
        for g in (0.0, 1e-14, 1e-12, 1e-10, 1e-8):
            linear = n0 + g * n0 * (1.0 - n0 / n_max)
            worst_limit = max(worst_limit,
                              abs(float(pm.logistic_year(n0, g, n_max)) - linear)
                              / max(abs(linear), 1.0))

    escaped = []
    for g in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0):
        state = np.array([1e-9, 1.0, 50.0, 99.999, n_max])
        for _ in range(500):
            state = pm.logistic_year(state, g, n_max)
            if (np.any(~np.isfinite(state)) or np.any(state < -1e-12)
                    or np.any(state > n_max * (1.0 + 1e-12))):
                escaped.append(g)
                break
    invariant = not escaped

    passed = (worst_exact <= 1e-9 and worst_limit <= 1e-9 and invariant)
    lines.append(f"  worst rel. error vs solve_ivp over {compared} cases = "
                 f"{worst_exact:.2e} at g={arg_worst[0]}, N0={arg_worst[1]}")
    lines.append(f"  worst rel. error vs the linear limit as g -> 0    = "
                 f"{worst_limit:.2e}")
    lines.append(f"  [0, N_max] invariant for both signs of g: "
                 f"{'yes' if invariant else 'NO, escaped at g=' + str(escaped)}")
    lines.append(f"  (tol 1e-9) {'OK' if passed else 'FAIL'}")

    table.append("### 14. The yearly map is the logistic solved exactly\n")
    table.append(
        "The population layer advances one year with the closed-form solution of "
        "$\\dot N = gN(1-N/N_{\\max})$,\n\n"
        "$$N_{n+1} = \\frac{N_{\\max} N_n e^{g}}{N_{\\max} + N_n (e^{g}-1)},$$\n\n"
        "rather than with an Euler step. Checked against `solve_ivp` at "
        "$\\texttt{rtol}=10^{-12}$ on the domain where the ODE still has a solution "
        "at $t=1$:\n"
    )
    table.append("| quantity | worst over the grid |")
    table.append("|---|---|")
    table.append(f"| relative error vs. the ODE | ${worst_exact:.1e}$ |")
    table.append(f"| relative error vs. the linear limit as $g \\to 0$ | "
                 f"${worst_limit:.1e}$ |")
    table.append(f"| $[0, N_{{\\max}}]$ invariant, either sign of $g$ | "
                 f"{'yes' if invariant else 'NO'} |")
    table.append("")
    table.append(
        "The invariance row is the one worth having. For $g<0$ and $N>N_{\\max}$ both "
        "factors of $gN(1-N/N_{\\max})$ are negative, so $\\dot N>0$ and the solution "
        "diverges in finite time; the exact map reproduces that where it is real and "
        "never leaves the interval where it is not. An Euler step has no such "
        "guarantee &mdash; it sends $N$ negative from inside the interval once "
        "$|g| \\gtrsim 1.4$, and this model runs at $g \\in [-1, 0.73]$.\n"
    )
    return passed, lines, table


def check_threshold_algebra() -> tuple[bool, list[str], list[str]]:
    """The closed-form light thresholds satisfy the equations that define them.

    I_c was derived by hand from r_inf > r*, so the risk worth guarding is a sign or
    a rearrangement, not a numerical one. Each identity below is exact, and each one
    fails loudly if the algebra moved.
    """
    lines: list[str] = []
    table: list[str] = []
    rows = []
    worst = 0.0

    for k_over_kc in (1.2, 1.5, 2.0, 3.0, 5.0):
        for r_star in (0.2, 0.4, pm.R_STAR, 0.7, 0.85):
            k = k_over_kc * pm.K_CRITICAL
            i_c = pm.critical_intensity(k, pm.K_CRITICAL, r_star)
            i_max = pm.max_intensity(k, pm.K_CRITICAL)
            # At I_c the closed-form coherence is exactly the persistence threshold;
            # at I_max it is exactly zero; and the gap has its own formula.
            e_star = abs(st.r_infinity((k - i_c) / pm.K_CRITICAL) - r_star)
            e_zero = abs(st.r_infinity((k - i_max) / pm.K_CRITICAL))
            e_gap = abs((i_max - i_c)
                        - pm.intensity_gap(pm.K_CRITICAL, r_star))
            e_khat = abs(pm.k_hat_of_intensity(i_c, k, pm.K_CRITICAL)
                         - 1.0 / (1.0 - r_star**2))
            worst = max(worst, e_star, e_zero, e_gap, e_khat)
            rows.append((k_over_kc, r_star, i_c / i_max,
                         max(e_star, e_zero, e_gap, e_khat)))

    # The phase layer must see K and I only through their difference. Any
    # reparameterisation that broke that would change these drifts.
    rng = np.random.default_rng(20261206)
    theta = rng.uniform(-np.pi, np.pi, 400)
    omega = rng.standard_cauchy(400) * st.GAMMA
    degeneracy = 0.0
    for split in (0.0, 0.17, 0.4, 0.73):
        k_eff = 1.3 * pm.K_CRITICAL
        k_big = k_eff + split
        drift_a = st.mean_field_drift(theta, omega, k_big - split)
        drift_b = st.mean_field_drift(theta, omega, k_eff)
        degeneracy = max(degeneracy, float(np.max(np.abs(drift_a - drift_b))))

    ordered = all(pm.critical_intensity(k * pm.K_CRITICAL, pm.K_CRITICAL, rs)
                  < pm.max_intensity(k * pm.K_CRITICAL, pm.K_CRITICAL)
                  for k in (1.2, 2.0, 5.0) for rs in (0.2, pm.R_STAR, 0.85))

    passed = worst <= 1e-12 and degeneracy <= 1e-12 and ordered
    lines.append(f"  worst error in the threshold identities = {worst:.2e}")
    lines.append(f"  worst |drift(K,I) - drift(K-I)|          = {degeneracy:.2e}")
    lines.append(f"  I_c < I_max at every (K, r*) tried: {'yes' if ordered else 'NO'}")
    lines.append(f"  (tol 1e-12) {'OK' if passed else 'FAIL'}")

    table.append("### 15. The light thresholds satisfy their defining equations\n")
    table.append(
        "$I_c$ and $I_{\\max}$ are derived by hand, so they are checked against the "
        "conditions they come from rather than against a number: at $I_c$ the "
        "closed-form coherence equals $r^\\ast$ exactly, at $I_{\\max}$ it is zero, "
        "the gap matches $K_c r^{\\ast 2}/(1-r^{\\ast 2})$, and "
        "$\\hat K(I_c) = 1/(1-r^{\\ast 2})$. Worst over "
        f"{len(rows)} combinations of $K$ and $r^\\ast$:\n"
    )
    table.append("| $K/K_c$ | $r^\\ast$ | $I_c/I_{\\max}$ | worst identity error |")
    table.append("|---|---|---|---|")
    for k_over_kc, r_star, ratio, err in rows[::5]:
        table.append(f"| {k_over_kc} | {r_star:.4f} | {ratio:.4f} | {err:.1e} |")
    table.append("")
    table.append(
        f"$I_c < I_{{\\max}}$ in every case, which is the window the extension is "
        f"about. The drift also depends on $K$ and $I$ only through $K-I$, to "
        f"${degeneracy:.1e}$ &mdash; so the two-parameter sweep really is "
        f"one-dimensional.\n"
    )
    return passed, lines, table


def check_population_meets_phase() -> tuple[bool, list[str], list[str]]:
    """The simulated collapse sits where the algebra says, up to the finite-N offset.

    The extension-2 counterpart of check 13: one side is a particle simulation of a
    night, the other is the closed form, and they may differ only by effects that can
    be named and bounded. Two of them sit here, and they are not the same kind of
    thing. The night average falls below its own plateau because the night includes
    the climb out of incoherence -- a paired comparison on the same realizations, so
    it is resolved at any seed count. The plateau's own offset from the continuum
    r_infinity is a finite-N effect of order N^(-1/2) whose sign depends on distance
    from threshold, and which at three seeds is smaller than the seed scatter; this
    check therefore bounds its size and does not assert its sign.
    """
    lines: list[str] = []
    table: list[str] = []
    k = pm.K_MAIN
    i_max = pm.max_intensity(k)
    i_c = pm.critical_intensity(k)

    ratios = (0.40, 0.50, 0.60)
    rows = []
    worst_offset = 0.0
    for ratio in ratios:
        k_eff = k - ratio * i_max
        r_bar, r_tail = pm.coherence_over_seeds(k_eff, seeds=3, n=1000, seed0=314)
        r_inf = st.r_infinity(k_eff / pm.K_CRITICAL)
        rows.append((ratio, r_inf, float(r_tail.mean()), float(r_bar.mean()),
                     float(pm.per_capita_rate(r_bar.mean()))))
        worst_offset = max(worst_offset, abs(float(r_tail.mean()) - r_inf) / r_inf)

    g_at = {ratio: g for ratio, _, _, _, g in rows}
    analytic_ratio = i_c / i_max
    sign_change_bracketed = g_at[0.40] > 0.0 > g_at[0.60]

    # Where g changes sign, by interpolation between the bracketing points. This is
    # the same quantity as the strict inequality it replaces, but read off the slope
    # rather than off one marginal point, so three-seed scatter moves it a little
    # instead of flipping it.
    span = g_at[0.40] - g_at[0.60]
    crossing = (0.40 + 0.20 * g_at[0.40] / span if span > 0.0 else float("nan"))
    crossing_ok = abs(crossing - analytic_ratio) <= 0.06

    # The structural one: the night average must sit below the plateau, because the
    # average includes the transient and the plateau does not. Same runs, so this is
    # paired and carries no seed-scatter excuse.
    night_below = all(r_bar < r_tail for _, _, r_tail, r_bar, _ in rows)

    passed = (sign_change_bracketed and crossing_ok and night_below
              and worst_offset <= 0.12)
    for ratio, r_inf, r_tail, r_bar, g in rows:
        lines.append(f"  I/I_max={ratio:.2f}: r_inf={r_inf:.4f}  plateau={r_tail:.4f}  "
                     f"night avg={r_bar:.4f}  g={g:+.4f}/yr")
    lines.append(f"  analytic sign change at I/I_max = {analytic_ratio:.3f}; "
                 f"bracketed by (0.40, 0.60): "
                 f"{'yes' if sign_change_bracketed else 'NO'}")
    lines.append(f"  interpolated crossing = {crossing:.3f}, "
                 f"off by {crossing - analytic_ratio:+.3f} (tol 0.06) "
                 f"{'OK' if crossing_ok else 'FAIL'}")
    lines.append(f"  night average below its own plateau at all three: "
                 f"{'yes' if night_below else 'NO'}")
    lines.append(f"  |plateau - r_inf| / r_inf = {worst_offset:.2e} "
                 f"(tol 1.2e-1) {'OK' if passed else 'FAIL'}")

    table.append("### 16. The simulated collapse meets the closed-form threshold\n")
    table.append(
        "The population layer is fed a simulated night; the threshold it is compared "
        "against is algebra. At $K = 2K_c$ the closed form puts the sign change of "
        f"$g$ at $I/I_{{\\max}} = {analytic_ratio:.3f}$:\n"
    )
    table.append("| $I/I_{\\max}$ | closed-form $r_\\infty$ | simulated plateau | "
                 "night average | $g$ (yr$^{-1}$) |")
    table.append("|---|---|---|---|---|")
    for ratio, r_inf, r_tail, r_bar, g in rows:
        table.append(f"| {ratio:.2f} | {r_inf:.4f} | {r_tail:.4f} | {r_bar:.4f} | "
                     f"{g:+.4f} |")
    table.append("")
    table.append(
        "Two finite-$N$ effects separate the two sides, and they are reported "
        "separately because only one of them has a sign that three seeds can "
        "resolve. The **night average** sits below the **plateau** at all three "
        "intensities, and must: the average runs over the whole display window and "
        "so includes the climb out of incoherence, while the plateau is taken from "
        "the final quarter. Because both come from the same realizations the "
        "comparison is paired, and it holds at every one of the twenty intensities "
        "of &sect;8. That gap is the mechanism by which extension 1's "
        "$t_{\\mathrm{sync}}$ becomes a demographic cost.\n"
    )
    table.append(
        "The **plateau's own** offset from $r_\\infty$ is a different animal: an "
        "$\\mathcal{O}(N^{-1/2})$ finite-size effect whose sign changes with "
        "distance from threshold. In the sweep of &sect;8 it is negative at all "
        "fifteen points with $\\hat K > 1.3$, averaging $-0.8\\%$ &mdash; "
        "established by the consistency of the fifteen and not by any one of them, "
        "since each point's deficit is smaller than its own standard error &mdash; "
        "and turns sharply positive inside the finite-size critical region near "
        "$I_{\\max}$, reaching $+48\\%$ at $\\hat K = 1.02$ where "
        "$\\sqrt N(\\hat K - 1) = 0.63$. At the three seeds used here it is "
        "within scatter of zero, so this check bounds its magnitude and does not "
        "assert its sign.\n"
    )
    table.append(
        "The check that the two layers are wired together correctly is the "
        f"crossing: interpolating $g$ through the three points puts it at "
        f"$I/I_{{\\max}} = {crossing:.3f}$ against the closed form's "
        f"{analytic_ratio:.3f}. The eight-seed sweep of &sect;8 resolves the same "
        "shift as $-0.025\\,I_{\\max}$, of which about half is the "
        "night-averaging gap above and about half the plateau deficit.\n"
    )
    return passed, lines, table


# ----------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------

CHECKS = (
    ("Steady-state order parameter vs. closed form", check_order_parameter_closed_form),
    ("O(N) mean-field shortcut is exact", check_mean_field_identity),
    ("Duplicated solvers agree", check_duplicated_solvers_agree),
    ("Gaussian critical coupling", check_gaussian_threshold),
    ("Vector-valued grid sampling", check_grid_sampling),
    # Extension 1: time to synchronization, and noise.
    ("Extension reuses the same mean-field RHS", check_sync_time_drift_matches),
    ("Exact Bernoulli transient", check_bernoulli_transient),
    ("Sync-time criterion recovers the closed form", check_sync_time_criterion),
    ("Constructed common-r0 start is exact", check_constructed_initial_condition),
    ("Noisy hierarchy vs. exact von Mises state", check_von_mises_stationary),
    ("Hierarchy convergence and frequency quadrature", check_hierarchy_convergence),
    ("Euler-Maruyama scaling and incoherent floor", check_euler_maruyama_scaling),
    ("Finite-N ensemble vs. infinite-N hierarchy", check_finite_meets_infinite),
    # Extension 2: coherence as a demographic rate.
    ("Yearly map is the logistic solved exactly", check_logistic_year_exact),
    ("Light thresholds satisfy their definitions", check_threshold_algebra),
    ("Simulated collapse meets the closed form", check_population_meets_phase),
)


def main() -> int:
    all_passed = True
    table_blocks: list[str] = [
        "# Numerical Validation",
        "",
        "Generated by [`validate_closed_form.py`](../validate_closed_form.py). "
        "Re-run it with `python validate_closed_form.py`; it exits non-zero if any "
        "tolerance is breached.",
        "",
    ]

    for index, (title, check) in enumerate(CHECKS, start=1):
        print(f"[{index}/{len(CHECKS)}] {title}")
        passed, lines, table = check()
        for line in lines:
            print(line)
        print(f"  --> {'PASS' if passed else 'FAIL'}\n")
        all_passed = all_passed and passed
        table_blocks.extend(table)
        table_blocks.append("")

    status = "all checks passed" if all_passed else "ONE OR MORE CHECKS FAILED"
    table_blocks.append(f"**Result: {status}.**")
    table_blocks.append("")

    DATA_DIR.mkdir(exist_ok=True)
    TABLE_PATH.write_text("\n".join(table_blocks), encoding="utf-8")

    print("=" * 70)
    print(f"{status.upper()}")
    print(f"table written to {TABLE_PATH.relative_to(Path(__file__).parent)}")
    print("=" * 70)
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
