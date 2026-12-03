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

Run it with:

    python validate_closed_form.py

It prints a table, writes the same table to data/validation_table.md, and exits
non-zero if any tolerance is breached, so it doubles as a regression test.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

# Import from the scene modules on purpose: the point is to validate the code the
# animations actually run, not a second re-implementation that could agree with
# itself while both are wrong.
import kuramoto_3d_sync as sim_3d
import kuramoto_k_bifur_sim as sim_bifur
import kuramoto_ord_par_sim as sim_ord_par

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
# Driver
# ----------------------------------------------------------------------------------

CHECKS = (
    ("Steady-state order parameter vs. closed form", check_order_parameter_closed_form),
    ("O(N) mean-field shortcut is exact", check_mean_field_identity),
    ("Duplicated solvers agree", check_duplicated_solvers_agree),
    ("Gaussian critical coupling", check_gaussian_threshold),
    ("Vector-valued grid sampling", check_grid_sampling),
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
