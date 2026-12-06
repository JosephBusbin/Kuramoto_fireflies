"""Render extension 1's figures straight into figures/.

Deliberately matplotlib rather than Manim. The existing six scenes are animated
pedagogy and stay as they are, but these results are quantitative -- error bars,
log axes, fitted slopes -- and the written report wants vector PDFs, not mp4s. So
these figures are written directly to figures/ and `make_figures.py`, which copies
Manim's output, does not touch them.

Each figure is written twice: .pdf for LaTeX and .png for RESULTS.md on GitHub.

Usage:

    python plot_sync_time.py           # all figures, from the cached sweeps
    python plot_sync_time.py --show    # also print the fitted numbers
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import noisy_mean_field as nmf
import sync_time as st

FIGURES = Path(__file__).parent / "figures"

# Colours. Ordered physical parameters (noise level, population size, concentration)
# get a single-hue ordinal ramp, light to dark, because they encode magnitude;
# protocol identity gets two categorical hues. Both sets were checked with the
# data-visualisation palette validator: the ramps pass monotone-lightness, adjacent
# dL and light-end contrast, and the categorical pair passes CVD separation. The
# categorical orange sits below 3:1 against white, so the two protocol series carry
# visible direct labels and not only a legend entry.
CAT = ("#257de0", "#f47230")
RAMP5 = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e")
RAMP3 = ("#84b9f3", "#257de0", "#0e3d7e")
INK = "#191919"
INK2 = "#666666"
GRID = "#d8d8d8"

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "font.size": 9,
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.edgecolor": INK2,
    "axes.labelcolor": INK,
    "axes.linewidth": 0.8,
    "axes.titlesize": 10,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "grid.alpha": 0.9,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "lines.linewidth": 1.6,
    "lines.markersize": 5.5,
})


def save(fig: plt.Figure, stem: str) -> None:
    FIGURES.mkdir(exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / f"{stem}.{suffix}")
    plt.close(fig)
    print(f"  wrote figures/{stem}.pdf and .png")


def asymmetric_errors(med: np.ndarray, q25: np.ndarray,
                      q75: np.ndarray) -> np.ndarray:
    """Interquartile bars, clipped non-negative. Median and IQR rather than mean and
    SD because a first-passage time is right-skewed."""
    return np.vstack([np.maximum(0.0, med - q25), np.maximum(0.0, q75 - med)])


def fit_log_slope(n: np.ndarray, t: np.ndarray,
                  mask: np.ndarray) -> tuple[float, float]:
    """Least squares t = a*ln(N) + b over the points the criterion could resolve."""
    if mask.sum() < 3:
        return float("nan"), float("nan")
    a, b = np.polyfit(np.log(n[mask]), t[mask], 1)
    return float(a), float(b)


# ----------------------------------------------------------------------------------
# 07: the log N law
# ----------------------------------------------------------------------------------

def figure_lnN(payload: dict, meta: dict, verbose: bool) -> None:
    tau = meta["tau_main_s"]
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    summary = []

    specs = [
        ("ladder_a_random", "random incoherent start", CAT[0], "o"),
        ("ladder_a_common", f"constructed $r_0={meta['r0_common']}$", CAT[1], "s"),
    ]
    for prefix, label, colour, marker in specs:
        s = st.series(payload, prefix)
        n = s["n_values"]
        good = s["resolvable"] > 0.9
        ax.errorbar(n, s["t_median"],
                    yerr=asymmetric_errors(s["t_median"], s["t_q25"], s["t_q75"]),
                    fmt=marker, color=colour, mfc="white", mew=1.5,
                    elinewidth=0.9, capsize=2.5, label=label, zorder=3)
        ax.plot(n, s["t_predicted"], color=colour, lw=1.2, alpha=0.75, zorder=2)
        slope, intercept = fit_log_slope(n, s["t_median"], good)
        summary.append((label, slope, intercept, slope / tau))
        # Relief for the low-contrast categorical slot: name the series on the plot.
        idx = int(np.argmax(n))
        ax.annotate(label, xy=(n[idx], s["t_median"][idx]),
                    xytext=(-4, 10 if marker == "o" else -16),
                    textcoords="offset points", ha="right", color=colour, fontsize=8)

    # The measured slope is 3/2 * tau, not tau: r0 falls as N^-1/2 *and* the
    # self-calibrating tolerance narrows as N^-1/2, so ln(1/eps) contributes another
    # (1/2) ln N on top of the (1) ln N from the starting point.
    n_ref = np.array([5.0, 1e5])
    ref = 1.5 * tau * np.log(n_ref)
    ref += summary[0][1] * np.log(n_ref[0]) + summary[0][2] - ref[0]
    ax.plot(n_ref, ref, color=INK, lw=1.0, ls=(0, (5, 3)), alpha=0.7, zorder=1,
            label=r"slope $\frac{3}{2}\tau$")

    ax.set_xscale("log")
    ax.set_xlabel(r"population size $N$")
    ax.set_ylabel(r"time to synchronise $t_{\mathrm{sync}}$  (s)")
    ax.set_title(r"Synchronisation time grows like $\ln N$"
                 f"  ($\\hat{{K}}={meta['k_hat_main']:g}$, "
                 f"$\\tau={tau:.1f}$ s)")
    ax.secondary_yaxis("right", functions=(lambda v: v / 60.0,
                                           lambda v: v * 60.0)).set_ylabel("(min)")
    ax.legend(loc="upper left")
    ax.annotate("solid lines: exact infinite-$N$ closed form,\n"
                "evaluated at each case's own tolerance",
                xy=(0.97, 0.06), xycoords="axes fraction", ha="right",
                color=INK2, fontsize=7.5)
    save(fig, "07_sync_time_lnN")

    if verbose:
        print(f"\n  tau = {tau:.4f} s;  3/2 * tau = {1.5 * tau:.4f} s per ln N")
        for label, slope, _, ratio in summary:
            print(f"    {label:32s} fitted slope {slope:7.3f} s  "
                  f"= {ratio:.3f} tau")


# ----------------------------------------------------------------------------------
# 08: the noise collapse test
# ----------------------------------------------------------------------------------

def figure_collapse(payload: dict, meta: dict, verbose: bool) -> None:
    s = st.series(payload, "ladder_b")
    ratios = np.unique(s["d_over_gamma"])
    fig, (ax_raw, ax_col) = plt.subplots(1, 2, figsize=(8.4, 3.6))

    for idx, ratio in enumerate(ratios):
        sel = (s["d_over_gamma"] == ratio) & (s["resolvable"] > 0.9)
        colour = RAMP5[min(idx, len(RAMP5) - 1)]
        label = rf"$D={ratio:g}\gamma$"
        ax_raw.errorbar(s["n"][sel], s["t_median"][sel],
                        yerr=asymmetric_errors(s["t_median"][sel], s["t_q25"][sel],
                                               s["t_q75"][sel]),
                        fmt="o-", color=colour, mfc="white", mew=1.2,
                        elinewidth=0.8, capsize=2, label=label)
        ax_col.plot(s["n"][sel], s["two_lambda"][sel] * s["t_median"][sel],
                    "o-", color=colour, mfc="white", mew=1.2, label=label)

    for ax in (ax_raw, ax_col):
        ax.set_xscale("log")
        ax.set_xlabel(r"population size $N$")
    ax_raw.set_ylabel(r"$t_{\mathrm{sync}}$  (s)")
    ax_raw.set_title("Raw time: noise makes it $\\it{faster}$")
    ax_col.set_ylabel(r"$2\lambda\, t_{\mathrm{sync}}$  (dimensionless)")
    ax_col.set_title(r"Rescaled by the system's own rate")
    ax_col.legend(loc="upper left", ncol=2)
    ax_raw.annotate("at fixed $\\hat{K}$, raising $D$ raises $K_c$\n"
                    "and so raises $K$: the absolute rate\n"
                    r"$2\lambda = 2(\gamma+D)(\hat{K}-1)$ grows",
                    xy=(0.96, 0.92), xycoords="axes fraction", ha="right", va="top",
                    color=INK2, fontsize=7.5)
    fig.suptitle(r"Collapse test: does $2\lambda\,t_{\mathrm{sync}}$ "
                 r"vs. $\ln N$ fall on one line?", y=1.02)
    save(fig, "08_sync_time_collapse")

    if verbose:
        print("\n  collapse: 2*lambda*t_sync at the ladder extremes")
        for ratio in ratios:
            sel = (s["d_over_gamma"] == ratio) & (s["resolvable"] > 0.9)
            scaled = s["two_lambda"][sel] * s["t_median"][sel]
            order = np.argsort(s["n"][sel])
            if scaled.size:
                print(f"    D={ratio:4.2f}g: N={s['n'][sel][order][0]:>7.0f} -> "
                      f"{scaled[order][0]:5.2f}   "
                      f"N={s['n'][sel][order][-1]:>7.0f} -> {scaled[order][-1]:5.2f}")


# ----------------------------------------------------------------------------------
# 09: duty cycle and censoring -- where small-N intermittency shows up
# ----------------------------------------------------------------------------------

def figure_duty(payload: dict, meta: dict, verbose: bool) -> None:
    s = st.series(payload, "ladder_b")
    ratios = np.unique(s["d_over_gamma"])
    # Two panels rather than two y-axes on one: duty cycle and censored fraction are
    # different measures and must not share a scale.
    fig, (ax_duty, ax_cens) = plt.subplots(1, 2, figsize=(8.4, 3.6), sharex=True)

    for idx, ratio in enumerate(ratios):
        sel = s["d_over_gamma"] == ratio
        order = np.argsort(s["n"][sel])
        colour = RAMP5[min(idx, len(RAMP5) - 1)]
        label = rf"$D={ratio:g}\gamma$"
        ax_duty.plot(s["n"][sel][order], s["duty"][sel][order], "o-", color=colour,
                     mfc="white", mew=1.2, label=label)
        ax_cens.plot(s["n"][sel][order], s["censored"][sel][order], "o-",
                     color=colour, mfc="white", mew=1.2, label=label)

    for ax in (ax_duty, ax_cens):
        ax.set_xscale("log")
        ax.set_xlabel(r"population size $N$")
        ax.set_ylim(-0.04, 1.08)
    ax_duty.set_ylabel("synchronised duty cycle $S$")
    ax_duty.set_title("Fraction of the run spent synchronised")
    ax_cens.set_ylabel("fraction of realisations censored")
    ax_cens.set_title(r"Realisations with no $t_{\mathrm{sync}}$ at all")
    ax_duty.legend(loc="lower right", ncol=2)
    ax_cens.annotate("small ensembles synchronise,\nfall apart and resynchronise:\n"
                     "a first-passage time is then\nnot the right question",
                     xy=(0.96, 0.92), xycoords="axes fraction", ha="right", va="top",
                     color=INK2, fontsize=7.5)
    save(fig, "09_duty_cycle")

    if verbose:
        print("\n  duty cycle and censoring at the small-N end")
        for ratio in ratios:
            sel = s["d_over_gamma"] == ratio
            order = np.argsort(s["n"][sel])
            print(f"    D={ratio:4.2f}g: " + "  ".join(
                f"N={int(nn)}: S={dd:.2f}/c={cc:.2f}"
                for nn, dd, cc in zip(s["n"][sel][order][:3], s["duty"][sel][order][:3],
                                      s["censored"][sel][order][:3])))


# ----------------------------------------------------------------------------------
# 10: critical slowing down
# ----------------------------------------------------------------------------------

def figure_critical_slowing(payload: dict, meta: dict, verbose: bool) -> None:
    s = st.series(payload, "k_hat")
    sizes = np.unique(s["n"])
    fig, ax = plt.subplots(figsize=(5.6, 3.8))

    for idx, n in enumerate(sizes):
        sel = (s["n"] == n) & (s["resolvable"] > 0.9)
        order = np.argsort(s["k_hat"][sel])
        colour = RAMP3[min(idx, len(RAMP3) - 1)]
        excess = s["k_hat"][sel][order] - 1.0
        ax.errorbar(excess, s["t_median"][sel][order],
                    yerr=asymmetric_errors(s["t_median"][sel][order],
                                           s["t_q25"][sel][order],
                                           s["t_q75"][sel][order]),
                    fmt="o-", color=colour, mfc="white", mew=1.2, elinewidth=0.8,
                    capsize=2, label=rf"$N={int(n)}$")

    # The divergence is (K_hat - 1)^-1: it comes from the Stuart-Landau normal form,
    # so it survives noise with modified coefficients and is not an Ott-Antonsen
    # artefact.
    sel = (s["n"] == sizes[-1]) & (s["resolvable"] > 0.9)
    if sel.any():
        anchor_x = float((s["k_hat"][sel] - 1.0).min())
        anchor_y = float(s["t_median"][sel][np.argmin(s["k_hat"][sel])])
        ref_x = np.array([anchor_x, 4.0])
        ax.plot(ref_x, anchor_y * anchor_x / ref_x, color=INK, lw=1.0,
                ls=(0, (5, 3)), alpha=0.7, label=r"$(\hat{K}-1)^{-1}$")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\hat{K} - 1$   (distance above threshold)")
    ax.set_ylabel(r"$t_{\mathrm{sync}}$  (s)")
    ax.set_title("Critical slowing down near threshold")
    ax.legend(loc="lower left")
    ax.annotate("nearly all the variation in sync time\n"
                r"lives in $\hat{K}\in[1,10]$; raising $K$ further"
                "\nbuys shorter runs and nothing else",
                xy=(0.97, 0.93), xycoords="axes fraction", ha="right", va="top",
                color=INK2, fontsize=7.5)
    save(fig, "10_critical_slowing")

    if verbose:
        print("\n  critical slowing: t_sync against K_hat")
        for n in sizes:
            sel = (s["n"] == n) & (s["resolvable"] > 0.9)
            order = np.argsort(s["k_hat"][sel])
            print(f"    N={int(n):>6}: " + "  ".join(
                f"K={k:.2f}:{t:7.1f}s" for k, t in
                zip(s["k_hat"][sel][order], s["t_median"][sel][order])))


# ----------------------------------------------------------------------------------
# 11: artificial light at night
# ----------------------------------------------------------------------------------

def figure_alan(payload: dict, meta: dict, verbose: bool) -> None:
    s = st.series(payload, "alan")
    a_c = float(s["a_critical"][0])
    night_min = meta["night_window_s"] / 60.0
    order = np.argsort(s["intensity"])
    intensity = s["intensity"][order]
    t_min = s["t_median"][order] / 60.0

    fig, (ax_t, ax_s) = plt.subplots(2, 1, figsize=(5.8, 5.4), sharex=True,
                                     height_ratios=(1.5, 1.0))

    ok = s["resolvable"][order] > 0.5
    ax_t.errorbar(intensity[ok], t_min[ok],
                  yerr=asymmetric_errors(t_min[ok], s["t_q25"][order][ok] / 60.0,
                                         s["t_q75"][order][ok] / 60.0),
                  fmt="o-", color=CAT[0], mfc="white", mew=1.5, elinewidth=0.9,
                  capsize=2.5, label=r"measured $t_{\mathrm{sync}}$", zorder=3)
    if (~ok).any():
        ax_t.plot(intensity[~ok], t_min[~ok], "x", color=INK2, mew=1.4,
                  label="synchrony not resolvable", zorder=3)

    ax_t.axhline(night_min, color=INK, lw=1.0, ls=(0, (5, 3)), alpha=0.8)
    ax_t.annotate(f"nightly display window, {night_min / 60.0:.1f} h",
                  xy=(0.02, night_min), xycoords=("axes fraction", "data"),
                  xytext=(0, 4), textcoords="offset points", color=INK, fontsize=7.5)
    ax_t.axvline(a_c, color=INK2, lw=1.0, ls=":")
    ax_t.annotate(r"$A_c$: $\hat{K}\to 1$," "\nsynchrony impossible",
                  xy=(a_c, 0.06), xycoords=("data", "axes fraction"),
                  xytext=(-5, 0), textcoords="offset points", ha="right",
                  color=INK2, fontsize=7.5)
    ax_t.set_yscale("log")
    ax_t.set_ylabel(r"$t_{\mathrm{sync}}$  (min)")
    ax_t.set_title("Artificial light pushes the population toward threshold\n"
                   r"$K_{\mathrm{eff}}=K_0(1-A)$,  $D=D_{\max}A$,  "
                   r"$\hat{K}=K_{\mathrm{eff}}/2(\gamma+D)$")
    ax_t.legend(loc="center left")
    # The night window is never the binding constraint on this grid, so say
    # so on the figure rather than leaving the dashed line to imply it is.
    ax_t.annotate("the nights that do synchronise still do so in minutes;\n"
                  "the population fails by never resolving at all\n"
                  "(lower panel), not by running out of night",
                  xy=(0.97, 0.90), xycoords="axes fraction", ha="right",
                  va="top", color=INK2, fontsize=7.5)

    ax_s.plot(intensity, s["duty"][order], "o-", color=RAMP3[2], mfc="white",
              mew=1.2, label="duty cycle $S$")
    ax_s.plot(intensity, s["censored"][order], "s--", color=CAT[1], mfc="white",
              mew=1.2, label="fraction censored")
    ax_s.axvline(a_c, color=INK2, lw=1.0, ls=":")
    ax_s.set_ylim(-0.05, 1.08)
    ax_s.set_xlabel("artificial-light intensity $A$")
    ax_s.set_ylabel("fraction")
    ax_s.legend(loc="center left")
    save(fig, "11_alan_threshold")

    if verbose:
        print(f"\n  ALAN: A_c = {a_c:.4f}, night window = {night_min:.0f} min")
        for a, k, t, d, c, res in zip(intensity, s["k_hat"][order], t_min,
                                      s["duty"][order], s["censored"][order],
                                      s["resolvable"][order]):
            flag = "" if res > 0.5 else "   <- not resolvable"
            print(f"    A={a:.4f}  K_hat={k:6.3f}  t={t:8.2f} min  S={d:.3f}  "
                  f"censored={c:.2f}{flag}")
        crossing = np.where(s["t_median"][order] > meta["night_window_s"])[0]
        if crossing.size:
            print(f"    t_sync first exceeds the night at A = "
                  f"{intensity[crossing[0]]:.4f} "
                  f"(A/A_c = {intensity[crossing[0]] / a_c:.3f})")
        else:
            print("    t_sync never exceeded the night window on this grid; the "
                  "censored/unresolvable points are where the population fails")


# ----------------------------------------------------------------------------------
# 12: the hierarchy -- spectral decay, and the noisy transition curve
# ----------------------------------------------------------------------------------

def figure_hierarchy(verbose: bool) -> None:
    payload, meta = nmf.load_cache()
    fig, (ax_spec, ax_curve) = plt.subplots(1, 2, figsize=(8.4, 3.6))

    k_hats = payload["spectrum__k_hat"]
    kappas = payload["spectrum__kappa"]
    for idx, (k_hat, kappa) in enumerate(zip(k_hats, kappas)):
        a = payload[f"spectrum_{idx}__a"]
        exact = payload[f"spectrum_{idx}__exact"]
        n = np.arange(1, a.size + 1)
        colour = RAMP3[min(idx, len(RAMP3) - 1)]
        ax_spec.plot(n, exact, "-", color=colour, lw=1.3, alpha=0.85)
        ax_spec.plot(n, np.maximum(a, 1e-18), "o", color=colour, mfc="white",
                     mew=1.2, ms=4.5,
                     label=rf"$\hat{{K}}={k_hat:g}$, $\kappa={kappa:.1f}$")
        ax_spec.axvline(0.5 * kappa, color=colour, lw=0.8, ls=":", alpha=0.7)

    ax_spec.set_yscale("log")
    ax_spec.set_ylim(1e-17, 3.0)
    ax_spec.set_xlabel(r"mode index $n$")
    ax_spec.set_ylabel(r"$|a_n|$")
    ax_spec.set_title(r"Factorial decay: $a_n \sim (\kappa/2)^n/n!$")
    ax_spec.legend(loc="lower left")
    ax_spec.annotate("lines: exact $I_n(\\kappa)/I_0(\\kappa)$\n"
                     "markers: integrated hierarchy\n"
                     r"dotted: $n=\kappa/2$, where decay begins",
                     xy=(0.97, 0.95), xycoords="axes fraction", ha="right", va="top",
                     color=INK2, fontsize=7.5)

    ax_curve.plot(payload["gamma0__k_hat"], payload["gamma0__r_exact"], "-",
                  color=INK, lw=1.2, alpha=0.8,
                  label=r"exact, $\gamma=0$: $r=I_1/I_0$")
    ax_curve.plot(payload["gamma0__k_hat"], payload["gamma0__r"], "o", color=INK,
                  mfc="white", mew=1.2, ms=4.5, label=r"integrated, $\gamma=0$")
    ratios = np.unique(payload["stage2__d_over_gamma"])
    for idx, ratio in enumerate(ratios):
        sel = payload["stage2__d_over_gamma"] == ratio
        order = np.argsort(payload["stage2__k_hat"][sel])
        ax_curve.plot(payload["stage2__k_hat"][sel][order],
                      payload["stage2__r"][sel][order], "s-",
                      color=RAMP5[min(idx, len(RAMP5) - 1)], mfc="white", mew=1.0,
                      ms=4.0, lw=1.2, label=rf"$D={ratio:g}\gamma$, $\gamma>0$")
    k_grid = np.linspace(1.0, payload["gamma0__k_hat"].max(), 200)
    ax_curve.plot(k_grid, np.sqrt(1.0 - 1.0 / k_grid), color=INK, lw=1.0,
                  ls=(0, (5, 3)), alpha=0.6,
                  label=r"Ott-Antonsen $\sqrt{1-1/\hat{K}}$")
    ax_curve.set_xlabel(r"$\hat{K} = K/K_c$,   $K_c = 2(\gamma+D)$")
    ax_curve.set_ylabel(r"stationary $r$")
    ax_curve.set_title("Noise is gentler on coherence\nthan frequency spread")
    ax_curve.legend(loc="lower right", fontsize=7)
    save(fig, "12_hierarchy")

    if verbose:
        print("\n  hierarchy vs. exact von Mises self-consistency (gamma = 0)")
        err = np.abs(payload["gamma0__r"] - payload["gamma0__r_exact"])
        above = payload["gamma0__k_hat"] > 1.0 + 1e-9
        print(f"    worst |integrated - exact|, K_hat > 1: {err[above].max():.2e}")
        # At and below threshold the exact stationary state is r = 0, and the
        # approach to it is not exponential -- at K_hat = 1 exactly it is
        # algebraic (critical slowing down), so a finite integration window
        # leaves a residue. That residue is physics, not solver error, so it
        # is reported separately rather than folded into the accuracy figure.
        for k_hat, residue in zip(payload["gamma0__k_hat"][~above],
                                  payload["gamma0__r"][~above]):
            print(f"    K_hat = {k_hat:.2f} (exact r = 0): decaying transient "
                  f"still at r = {residue:.4f} when integration stopped")
        print("    stationary r at K_hat = 2:")
        idx2 = int(np.argmin(np.abs(payload["gamma0__k_hat"] - 2.0)))
        print(f"      gamma = 0 (pure noise):            "
              f"{payload['gamma0__r_exact'][idx2]:.5f}")
        for ratio in ratios:
            sel = ((payload["stage2__d_over_gamma"] == ratio)
                   & (np.abs(payload["stage2__k_hat"] - 2.0) < 1e-9))
            if sel.any():
                print(f"      gamma > 0, D = {ratio:4.2f} gamma:          "
                      f"{float(payload['stage2__r'][sel][0]):.5f}")
        print(f"      D = 0 (pure frequency spread, OA): "
              f"{np.sqrt(0.5):.5f}")


# ----------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--show", action="store_true",
                        help="also print the fitted numbers")
    args = parser.parse_args(argv)

    payload, meta = st.load_cache()
    print("Rendering extension 1 figures into figures/")
    figure_lnN(payload, meta, args.show)
    figure_collapse(payload, meta, args.show)
    figure_duty(payload, meta, args.show)
    figure_critical_slowing(payload, meta, args.show)
    figure_alan(payload, meta, args.show)
    figure_hierarchy(args.show)
    return 0


if __name__ == "__main__":
    sys.exit(main())
