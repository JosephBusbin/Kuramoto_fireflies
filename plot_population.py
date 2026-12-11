"""Figures 13, 14 and 16: coherence as a demographic rate.

Reads data/population_model.npz and writes figures/13, 14 and 16 as .pdf and .png. No
solving happens here -- if the cache is missing, run

    python population_model.py --compute

first. The palette, the rcParams, the Agg backend and the save helper all come from
plot_style, which is the single place the look of a plotted figure is decided;
nothing about the colour scheme is duplicated or re-chosen here. `plt` is taken from
there too, so the backend is chosen before pyplot is first touched and the two import
lines can never be reordered into a bug.

Colour assignment follows one rule. An ordered physical
parameter -- light intensity, the persistence threshold -- gets a single-hue ramp
from light to dark, because it encodes magnitude and the reader should be able to
rank the series without consulting the legend. Series identity that is not ordered
-- the three couplings, the night average against the plateau -- gets the
categorical pair, which was checked for colour-vision separation.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

import phase_layer as ph
import population_model as pm
from plot_style import CAT, GRID as GREY, INK, INK2, RAMP3, RAMP5, plt, save

DATA = Path(__file__).parent / "data" / "population_model.npz"


def load() -> tuple[dict, dict]:
    """The cache and its metadata, read by population_model's own loader.

    Going through pm.load_cache rather than opening the npz here keeps one reader for
    the file, so the metadata convention cannot drift between the module that writes
    the cache and the module that plots it.
    """
    try:
        return pm.load_cache()
    except FileNotFoundError as exc:
        raise SystemExit(str(exc)) from exc


def block(cache: dict, prefix: str) -> dict:
    """Pull one sweep back out of the flat npz namespace."""
    tag = f"{prefix}__"
    return {k[len(tag):]: v for k, v in cache.items() if k.startswith(tag)}


def ramp(n: int) -> list[str]:
    """n steps of the project's single-hue ordinal ramp.

    RAMP5 is the validated five-step ladder; a series count between its steps is
    taken by interpolating along it rather than by inventing a new hue. Lightness
    stays monotone because interpolation between two monotone steps is monotone, so
    the ramp still ranks correctly -- adjacent steps are merely closer together,
    which is why every series in these figures also carries a legend entry.
    """
    if n <= 3:
        return list(RAMP3[:n])
    if n == 5:
        return list(RAMP5)
    cmap = LinearSegmentedColormap.from_list("ramp", list(RAMP5))
    return [cmap(x) for x in np.linspace(0.0, 1.0, n)]


def r_inf_curve(k_hat) -> np.ndarray:
    r"""phase_layer.r_infinity over an array of $\hat K$.

    The scalar function in phase_layer stays the single authority for the closed form
    -- this calls it elementwise rather than restating the expression, so the curve
    drawn here cannot drift from the one the validator checks.
    """
    return np.array([ph.r_infinity(float(k)) for k in np.atleast_1d(k_hat)])


def measured_threshold(ratio: np.ndarray, r_bar: np.ndarray,
                       r_star: float) -> float:
    """Where the measured night average crosses r*, in units of I_max.

    The night average falls monotonically with intensity, so this is a plain
    interpolation once both arrays are flipped into increasing order. nan if the
    crossing lies outside the swept range.
    """
    order = np.argsort(r_bar)
    x, y = r_bar[order], ratio[order]
    if r_star < x[0] or r_star > x[-1]:
        return float("nan")
    return float(np.interp(r_star, x, y))


def fit_power_slope(x: np.ndarray, y: np.ndarray,
                    mask: np.ndarray) -> tuple[float, float]:
    """Least squares log y = s log x + c over the selected points."""
    keep = mask & np.isfinite(x) & np.isfinite(y) & (x > 0.0) & (y > 0.0)
    if keep.sum() < 3:
        return float("nan"), float("nan")
    s, c = np.polyfit(np.log(x[keep]), np.log(y[keep]), 1)
    return float(s), float(c)


# ----------------------------------------------------------------------------------
# 13: coherence against light
# ----------------------------------------------------------------------------------

def figure_coherence(cache: dict, meta: dict) -> None:
    main = block(cache, "main")
    coll = block(cache, "collapse")
    r_star = meta["r_star"]
    seeds = meta["seeds_main"]
    i_c_analytic = float(main["i_critical_analytic"][0]) / float(main["i_max"][0])
    i_c_plateau = measured_threshold(main["i_over_imax"], main["r_tail_mean"], r_star)
    i_c_measured = measured_threshold(main["i_over_imax"], main["r_bar_mean"], r_star)

    # Standard error of the mean, not the seed spread: the comparison is between an
    # eight-seed mean and a closed form, so the SD would overstate the bar by sqrt(8)
    # and hide a deficit that is in fact resolved.
    sem_tail = main["r_tail_sd"] / np.sqrt(seeds)
    sem_bar = main["r_bar_sd"] / np.sqrt(seeds)

    fig = plt.figure(figsize=(9.4, 4.3))
    grid = fig.add_gridspec(2, 2, height_ratios=[3.0, 1.25], hspace=0.08, wspace=0.28)
    top = fig.add_subplot(grid[0, 0])
    res = fig.add_subplot(grid[1, 0], sharex=top)
    right = fig.add_subplot(grid[:, 1])

    x = main["i_over_imax"]
    dense = np.linspace(0.0, 1.0, 400)
    k_eff_dense = float(main["k_coupling"][0]) * (1.0 - dense) + pm.K_CRITICAL * dense
    curve = r_inf_curve(k_eff_dense / pm.K_CRITICAL)

    # -- top: the two measured coherences against the closed form.
    top.plot(dense, curve, color=INK, lw=1.4, zorder=2, label=r"closed form $r_\infty$")
    top.errorbar(x, main["r_tail_mean"], yerr=sem_tail, fmt="s", color=CAT[0],
                 ms=4.5, lw=1.0, capsize=2, zorder=3,
                 label=r"plateau $\hat r_\infty$ (final quarter)")
    top.errorbar(x, main["r_bar_mean"], yerr=sem_bar, fmt="o", color=CAT[1],
                 ms=4.5, lw=1.0, capsize=2, zorder=4,
                 label=r"night average $\langle r\rangle$")
    top.axhline(r_star, color=INK2, ls=(0, (4, 2)), lw=1.0, zorder=1)
    top.annotate(rf"$r^\ast = {r_star:.3f}$", xy=(0.015, r_star), xytext=(0, 3),
                 textcoords="offset points", color=INK2, fontsize=8, va="bottom")
    top.axvspan(i_c_measured, 1.0, color=RAMP5[0], alpha=0.30, lw=0, zorder=0)
    top.axvline(i_c_analytic, color=INK2, ls=":", lw=1.0, zorder=1)
    top.axvline(1.0, color=INK2, ls=":", lw=1.0, zorder=1)
    top.annotate(rf"$I_c$: {i_c_analytic:.3f} closed form,"
                 f"\n{i_c_measured:.3f} measured",
                 xy=(i_c_analytic, 0.705), xytext=(5, 0),
                 textcoords="offset points", color=INK2, fontsize=7.5, va="top")
    top.set_ylabel("nightly coherence")
    top.set_ylim(0.0, 0.78)
    top.set_title("(a) Coherence and the two thresholds")
    top.legend(loc="lower left", fontsize=7.5)
    top.tick_params(labelbottom=False)

    # -- bottom: the residuals, which is where the threshold shift actually comes from.
    r_inf_at = main["r_inf"]
    d_tail = main["r_tail_mean"] - r_inf_at
    d_bar = main["r_bar_mean"] - r_inf_at
    # The top is clipped on purpose -- one point inside the critical region runs far
    # above the rest and is labelled with its value instead. The bottom is not: take
    # the lower limit from the data so no measured point falls off the axes.
    lo = min(-0.017, float(np.min(d_tail)), float(np.min(d_bar))) - 0.0015
    hi = 0.030
    # One band rather than twenty bars: the per-point error exceeds the per-point
    # deficit, so bars would read as "unresolved" at every point and hide the fact
    # that every supercritical point falls on the same side of zero.
    typ = float(np.median(sem_tail))
    res.axhspan(-typ, typ, color=GREY, alpha=0.45, lw=0, zorder=1)
    res.axhline(0.0, color=INK, lw=1.0, zorder=2)
    res.axvspan(i_c_measured, 1.0, color=RAMP5[0], alpha=0.30, lw=0, zorder=0)
    res.plot(x, d_tail, "-s", color=CAT[0], ms=3.8, lw=0.9, zorder=3)
    res.plot(x, d_bar, "-o", color=CAT[1], ms=3.8, lw=0.9, zorder=4)
    worst = int(np.argmax(d_tail))
    if d_tail[worst] > hi:
        res.annotate(rf"$+{d_tail[worst]:.3f}\;\uparrow$", xy=(x[worst], hi),
                     xytext=(-3, -10), textcoords="offset points", ha="right",
                     color=CAT[0], fontsize=7)
    res.annotate(rf"band: $\pm1$ SEM ($\pm{typ:.3f}$)", xy=(0.015, typ),
                 xytext=(0, 3), textcoords="offset points", color=INK2,
                 fontsize=7, va="bottom")
    res.set_ylim(lo, hi)
    res.set_xlabel(r"light intensity $I / I_{\max}$")
    res.set_ylabel(r"measured $-\,r_\infty$", fontsize=8)
    res.set_xlim(0.0, 1.02)

    # -- right: the K - I degeneracy.
    ks = np.unique(coll["k_coupling"])
    shades = ramp(len(ks))
    marks = ("o", "s", "^")
    span = np.linspace(1.001, max(coll["k_minus_i"]) / pm.K_CRITICAL, 400)
    right.plot(span, r_inf_curve(span), color=INK, lw=1.4, zorder=2,
               label=r"closed form $r_\infty$")
    for shade, mark, k in zip(shades, marks, ks):
        sel = coll["k_coupling"] == k
        right.errorbar(coll["k_minus_i"][sel] / pm.K_CRITICAL,
                       coll["r_bar_mean"][sel],
                       yerr=coll["r_bar_sd"][sel] / np.sqrt(meta["seeds_collapse"]),
                       fmt=mark, color=shade, ms=5.0, lw=1.0, capsize=2, zorder=3,
                       label=rf"$K = {k / pm.K_CRITICAL:.1f}\,K_c$")
    right.set_xlabel(r"effective coupling $(K - I) / K_c$")
    right.set_ylabel(r"night average $\langle r\rangle$")
    right.set_title(r"(b) The phase layer sees only $K - I$")
    right.legend(loc="lower right", fontsize=7.5)

    save(fig, "13_coherence_vs_light")
    print(f"  I_c/I_max: closed form {i_c_analytic:.4f}, plateau {i_c_plateau:.4f}, "
          f"night average {i_c_measured:.4f}")
    total = i_c_measured - i_c_analytic
    print(f"    shift {total:+.4f} I_max = {100 * total / i_c_analytic:+.1f}% of I_c; "
          f"finite-N plateau {100 * (i_c_plateau - i_c_analytic) / total:.0f}%, "
          f"night averaging {100 * (i_c_measured - i_c_plateau) / total:.0f}%")
    print(f"    lethal window {1 - i_c_analytic:.4f} -> {1 - i_c_measured:.4f} I_max "
          f"({100 * ((1 - i_c_measured) / (1 - i_c_analytic) - 1):+.1f}% wider)")


# ----------------------------------------------------------------------------------
# 14: population trajectories
# ----------------------------------------------------------------------------------

def figure_trajectories(cache: dict, meta: dict) -> None:
    ladder = cache["traj__i_over_imax"]
    traj = cache["traj__n"]
    r_bar = cache["traj__r_bar"]
    n_max = meta["n_max"]
    years = np.arange(traj.shape[0]) * meta["years_per_step"]
    shades = ramp(len(ladder))

    fig, ax = plt.subplots(figsize=(6.2, 3.9))
    for shade, ratio, column, r in zip(shades, ladder, traj.T, r_bar):
        g = pm.per_capita_rate(r)
        ax.plot(years, column / n_max, color=shade,
                label=rf"${ratio:.2f}$   ${g:+.3f}$")

    ax.axhline(meta["collapse_fraction"], color=INK2,
               ls=(0, (4, 2)), lw=1.0, zorder=1)
    ax.annotate(rf"collapse line ({meta['collapse_fraction']:.0%} of "
                rf"$N_{{\max}}$)",
                xy=(0.985, meta["collapse_fraction"]),
                xycoords=ax.get_yaxis_transform(),
                xytext=(0, 5), textcoords="offset points", ha="right",
                color=INK2, fontsize=8)
    ax.axvline(meta["horizon_years"], color=INK2, ls=":", lw=1.0, zorder=1)
    ax.annotate(rf"{meta['horizon_years']:.0f}-year horizon",
                xy=(meta["horizon_years"], 0.97), xytext=(4, 0),
                textcoords="offset points", color=INK2, fontsize=8, va="top")

    ax.set_xlabel("years")
    ax.set_ylabel(r"population $N_n / N_{\max}$")
    ax.set_xlim(0.0, 120.0)
    ax.set_ylim(-0.02, 1.02)
    ax.set_title(r"Population under the exact yearly logistic map")
    leg = ax.legend(loc="center right", fontsize=7.5,
                    title=r"$I/I_{\max}$   $g$ (yr$^{-1}$)",
                    title_fontsize=7.5)
    leg._legend_box.align = "left"
    fig.tight_layout()
    save(fig, "14_population_trajectories")
    inside = (traj >= -1e-9) & (traj <= n_max + 1e-9)
    print(f"  trajectories inside [0, N_max]: {inside.all()} "
          f"(min {traj.min():.3e}, max {traj.max():.1f})")


# ----------------------------------------------------------------------------------
# The exact collapse-time constant -- shared by the tables in RESULTS.md section 8
# ----------------------------------------------------------------------------------

def collapse_constant(meta: dict) -> float:
    r"""The exact value of $|g|\,t_{\mathrm{collapse}}$, with no linearisation.

    Setting $N(t) = f\,N_{\max}$ in the closed-form logistic and solving for $t$ gives
    $g t = \ln[f(1-A)/(A(1-f))]$ with $A = N_0/N_{\max}$ -- exact, and independent of
    $g$. The widely quoted small-$N$ form $\ln(N_0/f N_{\max})$ drops the saturation
    factor and is 22% off at $A = 1/2$, so it is not used here.
    """
    a = meta["n_start"] / meta["n_max"]
    f = meta["collapse_fraction"]
    return -float(np.log(f * (1.0 - a) / (a * (1.0 - f))))


# ----------------------------------------------------------------------------------
# 16: the persistence window
# ----------------------------------------------------------------------------------

def figure_window(cache: dict, meta: dict) -> None:
    plane = block(cache, "plane")
    main = block(cache, "main")
    r_star = meta["r_star"]
    ratio = plane["i_over_imax"]
    rs = plane["r_star"]
    fate = plane["fate"]
    i_c_curve = plane["i_critical"] / float(plane["i_max"][0])
    # Above this threshold even an unlit night is too incoherent to sustain the
    # population, so the boundary leaves the plane at I = 0 rather than being clipped.
    r_doomed = ph.r_infinity(float(main["k_coupling"][0]) / pm.K_CRITICAL)

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    # Only the collapsing region is filled. Leaving persistence as bare surface makes
    # the shaded area itself the result rather than one half of a two-colour map.
    ax.contourf(ratio, rs, 1.0 - fate, levels=[0.5, 1.5], colors=[RAMP5[1]],
                alpha=0.45, zorder=0)
    ax.contour(ratio, rs, 1.0 - fate, levels=[0.5], colors=[CAT[1]],
               linewidths=1.8, zorder=2)
    admissible = i_c_curve >= 0.0
    # Carry the curve to its exact exit point, I_c = 0 at r* = sqrt(1 - Kc/K), so that it
    # meets the marker below. The r* grid steps by 0.025, so the last admissible row is
    # r* = 0.70 at I_c = 0.039*Imax, and without this the curve stops visibly short and
    # reads as missing data rather than as a boundary leaving the plane.
    ax.plot(np.append(i_c_curve[admissible], 0.0),
            np.append(rs[admissible], r_doomed),
            color=INK, lw=1.6, zorder=3, label=r"$I_c(r^\ast)$ closed form")
    # A contour carries no legend handle of its own, so this empty line stands in for the
    # orange staircase. It is the boundary of the filled region, not a separate curve.
    ax.plot([], [], color=CAT[1], lw=1.8,
            label=r"its boundary: $I_c(r^\ast)$ simulated")

    ax.plot([0.0], [r_doomed], marker="o", ms=5.0, color=INK, ls="none", zorder=4,
            label=rf"$r^\ast = \sqrt{{1-K_c/K}} = {r_doomed:.3f}$: doomed unlit")

    ax.axvline(1.0, color=INK2, ls=":", lw=1.0, zorder=1)
    ax.annotate(r"$I_{\max}$: synchrony ends", xy=(1.0, 0.55), xytext=(-4, 0),
                textcoords="offset points", ha="right", color=INK2, fontsize=8)
    # The marker for the chosen r* and its cross-reference have been removed: the panel
    # was crowded, and a figure number written into the image cannot follow the
    # document's renumbering. The caption carries both, where they stay adjustable.
    ax.annotate("population persists", xy=(0.26, 0.36), color=INK, fontsize=9)
    ax.annotate("population collapses", xy=(0.60, 0.82), color=RAMP5[4], fontsize=9)

    ax.set_xlabel(r"light intensity $I / I_{\max}$")
    ax.set_ylabel(r"persistence threshold $r^\ast = -\beta/\alpha$")
    ax.set_xlim(0.0, 1.04)
    ax.set_ylim(rs.min(), rs.max())
    ax.set_title("Where synchrony survives the light and the population does not")
    # The filled region is the largest element on the panel and had no key entry at all.
    # The swatch carries the fill colour with the contour colour as its edge, so the key
    # itself shows that the staircase is that region's boundary rather than a third curve.
    handles, _ = ax.get_legend_handles_labels()
    handles.insert(0, Patch(facecolor=RAMP5[1], alpha=0.45, edgecolor=CAT[1], lw=1.2,
                            label="population collapses (simulated)"))
    ax.legend(handles=handles, loc="lower left", fontsize=7.5)
    save(fig, "16_persistence_window")

    # The shift of the whole boundary, which the prose must not call constant.
    order = np.argsort(main["r_bar_mean"])
    xs, ys = main["r_bar_mean"][order], main["i_over_imax"][order]
    sim = np.array([np.interp(r, xs, ys) if r <= xs[-1] else 0.0 for r in rs])
    inside = (i_c_curve > 0.02) & (i_c_curve < 0.98)
    shift = sim[inside] - i_c_curve[inside]
    width = 1.0 - np.clip(i_c_curve[inside], 0.0, 1.0)
    print(f"  lethal window over r* in [{rs[inside].min():.2f}, "
          f"{rs[inside].max():.2f}]: {width.min():.3f} to {width.max():.3f} I_max")
    print(f"  boundary shift (simulated - closed form): {shift.min():+.4f} to "
          f"{shift.max():+.4f} I_max, leftward at {(shift < 0).sum()}/{len(shift)} "
          f"rows")
    print(f"  no light level persists above r* = {r_doomed:.4f} (closed form), "
          f"{main['r_bar_mean'].max():.4f} (simulated)")


def main() -> None:
    cache, meta = load()
    print(f"cache: {DATA.name}, computed in {meta['compute_seconds'] / 60:.1f} min"
          f"{' (QUICK)' if meta['quick'] else ''}")
    figure_coherence(cache, meta)
    figure_trajectories(cache, meta)
    figure_window(cache, meta)


if __name__ == "__main__":
    main()
