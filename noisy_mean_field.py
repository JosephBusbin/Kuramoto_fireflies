"""The infinite-N Kuramoto model *with noise*, which Ott-Antonsen cannot describe.

Everything else in this repository that takes N to infinity uses the Ott-Antonsen
reduction: the two-variable ODE dr/dt = (K/2 - gamma) r - (K/2) r^3. Adding white
noise breaks it, and the breakage is worth stating precisely because it is the reason
this module exists.

Expand the phase density in Fourier modes, with a_n the n-th circular moment,

    rho(theta, t | omega) = (1/2pi) * sum_n a_n(omega, t) exp(-i n theta),
    a_n = <exp(i n theta)>,   a_0 = 1,   a_-n = conj(a_n),

and the nonlinear Fokker-Planck equation (Acebron et al. 2005, eqs. 26-28) becomes an
infinite tridiagonal hierarchy:

    d a_n / dt = (i n omega - n^2 D) a_n + (n K / 2) * (Z a_{n-1} - conj(Z) a_{n+1}),
    Z = integral g(omega) a_1(omega, t) d omega.                               (*)

The Ott-Antonsen ansatz is a_n = alpha^n. Substitute it into (*) and divide by
n*alpha^(n-1):

    d alpha / dt = (i omega - n D) alpha + (K/2) * (Z - conj(Z) alpha^2).

Every term is independent of n except the diffusion one. The geometric manifold is
therefore invariant if and only if D = 0, which is why Acebron's section III is written
in terms of the Fokker-Planck equation rather than a two-variable ODE, and why the
noisy infinite-N case needs the hierarchy.

Truncating at mode M -- asserting a_{M+1} = 0 -- is itself a closure, just a different
one from Ott-Antonsen's a_n = alpha^n. The difference is that this one is controllable:
increase M and watch the answer stop moving. It converges fast, because in quasi-steady
state the feed into mode n from below balances its damping,

    a_n / a_{n-1} ~ K r / (2 n D) = kappa / (2 n),    kappa = K r / D,

so the ratio shrinks like 1/n and a_n ~ (kappa/2)^n / n!. That is *factorial* decay:
faster than C*lambda^n for every lambda, hence "super-exponential". Decay only begins
once n > kappa/2, so the rule is M >~ 2*kappa, verified by doubling.

Note the contrast with this project's earlier Fourier attempt, which was abandoned: the
object expanded there was the *coupling function*, a phase-response curve with a genuine
jump, whose coefficients decay like 1/n (Gibbs) so that 128 modes still left 18% error.
The object expanded here is a probability density evolving under a diffusion, which is
smooth for all t > 0, so 16 modes reach machine precision. Same technique, opposite
verdict, for a reason that is a property of the function and not of the method.

Run it with:

    python noisy_mean_field.py --compute   # -> data/noisy_mean_field.npz
    python noisy_mean_field.py --demo      # print the benchmark, write nothing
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
from scipy.special import ive

CACHE_PATH = Path(__file__).parent / "data" / "noisy_mean_field.npz"

# Truncation: M = max(M_FLOOR, ceil(TRUNC_SAFETY * kappa) + M_MARGIN).
M_FLOOR = 16
M_MARGIN = 8
TRUNC_SAFETY = 2.0


# ----------------------------------------------------------------------------------
# Stage 1: identical frequencies (gamma = 0)
# ----------------------------------------------------------------------------------
#
# With no frequency spread the omega dimension disappears, Z = a_1 exactly, and the
# whole infinite-N problem is M ODEs. It is also the case with an exact closed-form
# answer to check against, which is why it is built and validated first.
#
# Rotational symmetry lets the moments be taken real: a real initial condition keeps Z
# real, so conj(Z) = Z and the right-hand side stays real for all time. The phase of Z
# is arbitrary here and carries no information.

def hierarchy_rhs(_t: float, a: np.ndarray, k_coupling: float, d_noise: float) -> np.ndarray:
    """Right-hand side of the truncated moment hierarchy at gamma = 0.

    `a` holds a_1 .. a_M. a_0 = 1 by normalization and a_{M+1} = 0 is the truncation.
    """
    n = np.arange(1, a.size + 1)
    a_below = np.concatenate(([1.0], a[:-1]))      # a_0   .. a_{M-1}
    a_above = np.concatenate((a[1:], [0.0]))       # a_2   .. a_{M+1} = 0
    z = a[0]
    return -(n**2) * d_noise * a + 0.5 * n * k_coupling * z * (a_below - a_above)


def k_critical(d_noise: float, gamma: float = 0.0) -> float:
    """Kc = 2*(gamma + D). At gamma = 0 this is 2D.

    It drops straight out of the n = 1 equation linearized about incoherence:
    d a_1/dt = (K/2 - D) a_1, so a_1 grows exactly when K > 2D.
    """
    return 2.0 * (gamma + d_noise)


def bessel_ratio(n: int, kappa: float) -> float:
    """I_n(kappa)/I_0(kappa), computed with the exponentially scaled Bessel functions
    so that large kappa does not overflow."""
    if kappa <= 0.0:
        return 1.0 if n == 0 else 0.0
    return float(ive(n, kappa) / ive(0, kappa))


def von_mises_moments(kappa: float, n_modes: int) -> np.ndarray:
    """a_n = I_n(kappa)/I_0(kappa) for n = 1..M: the moments of exp(kappa*cos(theta))."""
    return np.array([bessel_ratio(n, kappa) for n in range(1, n_modes + 1)])


def stationary_r(k_coupling: float, d_noise: float) -> float:
    """Exact stationary order parameter at gamma = 0.

    The stationary density of the noisy Fokker-Planck equation with identical
    frequencies is von Mises, rho ~ exp(kappa*cos(theta)) with kappa = K*r/D, so r
    satisfies the self-consistency relation

        r = I_1(K r / D) / I_0(K r / D).

    Since I_1(x)/I_0(x) ~ x/2 for small x, the incoherent branch loses stability at
    K = 2D, recovering Kc. Returns 0 below threshold.
    """
    if k_coupling <= k_critical(d_noise):
        return 0.0

    def residual(r: float) -> float:
        return bessel_ratio(1, k_coupling * r / d_noise) - r

    return float(brentq(residual, 1e-12, 1.0 - 1e-15, xtol=1e-15, rtol=8.9e-16))


def suggested_truncation(k_coupling: float, d_noise: float, r: float | None = None) -> int:
    """M from the factorial-decay rule M >~ 2*kappa, kappa = K*r/D.

    The order needed is set by K*r/D, not by K and not by N. Strong coupling with weak
    noise means a sharply peaked density and many modes; the expensive limit is D -> 0,
    which is exactly where Ott-Antonsen is exact and should be used instead.
    """
    if r is None:
        r = stationary_r(k_coupling, d_noise)
    kappa = k_coupling * r / d_noise if d_noise > 0.0 else np.inf
    if not np.isfinite(kappa):
        return M_FLOOR
    return int(max(M_FLOOR, np.ceil(TRUNC_SAFETY * kappa) + M_MARGIN))


def solve_hierarchy(k_coupling: float, d_noise: float, r0: float = 0.05,
                    n_modes: int | None = None, t_max: float | None = None,
                    num_steps: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """Integrate the hierarchy from a von Mises initial density with r = r0.

    Returns (t_grid, a) with a of shape (num_steps, M); a[:, 0] is r(t).

    The initial condition is a wrapped Cauchy density, whose moments are simply
    a_n = r0^n -- the Ott-Antonsen ansatz itself. Three reasons. It is smooth, where a
    delta would need a huge M at t = 0+ even though diffusion smooths it instantly in
    theory. It is the same density sync_time.py samples for its constructed finite-N
    start, so the finite-N and infinite-N runs begin from matching states by
    construction. And starting *on* the Ott-Antonsen manifold makes the departure from
    it visible: with D > 0 the spectrum immediately stops being geometric, which is the
    whole point of this module.
    """
    if n_modes is None:
        n_modes = suggested_truncation(k_coupling, d_noise)
    if t_max is None:
        rate = 0.5 * (k_coupling - k_critical(d_noise))
        t_max = 30.0 / rate if rate > 0.0 else 30.0 / d_noise

    a0 = r0 ** np.arange(1, n_modes + 1, dtype=float)

    solution = solve_ivp(
        fun=hierarchy_rhs, t_span=(0.0, t_max), y0=a0,
        args=(k_coupling, d_noise), method="RK45",
        max_step=t_max / num_steps, rtol=1e-10, atol=1e-12,
    )
    t_grid = np.linspace(0.0, t_max, num_steps)
    a = np.vstack([np.interp(t_grid, solution.t, row) for row in solution.y]).T
    return t_grid, a


# ----------------------------------------------------------------------------------
# Stage 2: Lorentzian frequency spread (gamma > 0)
# ----------------------------------------------------------------------------------
#
# Now the moments carry a frequency label and the hierarchy becomes a family of small
# systems coupled only through the single complex scalar Z. The frequency integral is
# handled by one substitution that does all the work:
#
#     omega = gamma * tan(u),    u in (-pi/2, pi/2)   =>   g(omega) d omega = du / pi,
#
# i.e. a Lorentzian is *uniform* in u. So an open midpoint rule on u with equal weights
# 1/N_omega integrates against g exactly in the sense that matters -- no truncation of
# the frequency axis and therefore no tail error, which a naive grid in omega would
# suffer badly because a Lorentzian's tails carry real probability mass. The rule must
# be open: the endpoints map to omega = +-infinity.
#
# N_omega quadrature nodes are NOT N_omega oscillators. Each node carries a continuum
# sub-population whose phase density is described by the M moments there. N_omega and M
# are discretization parameters to be refined until the answer stops moving; N in
# sync_time.py is a physical parameter deliberately varied.

# Measured, not guessed. The *quadrature* is exact to machine precision by N_omega =
# 200, but the *dynamics* is converged by N_omega = 50: the far-tail nodes hold
# oscillators that never entrain, so they contribute almost nothing to Z while
# spinning at n*omega and forcing the solver into tiny steps. Doubling 50 -> 100
# changes the stationary r by 5e-6 and costs 4x the time. 100 is a safe default.
DEFAULT_N_OMEGA = 100


def lorentzian_nodes(gamma: float, n_omega: int = DEFAULT_N_OMEGA) -> np.ndarray:
    """Frequency quadrature nodes for a Lorentzian of half-width gamma, mean zero.

    Equal weights 1/n_omega, so the caller just takes a plain mean.
    """
    u = -0.5 * np.pi + np.pi * (np.arange(1, n_omega + 1) - 0.5) / n_omega
    return gamma * np.tan(u)


def _pack(a: np.ndarray) -> np.ndarray:
    return np.concatenate((a.real.ravel(), a.imag.ravel()))


def _unpack(y: np.ndarray, n_modes: int, n_omega: int) -> np.ndarray:
    half = y.size // 2
    return (y[:half] + 1j * y[half:]).reshape(n_modes, n_omega)


def hierarchy_rhs_omega(_t: float, y: np.ndarray, k_coupling: float, d_noise: float,
                        omega: np.ndarray, n_modes: int) -> np.ndarray:
    """Right-hand side of the truncated hierarchy with a frequency spread."""
    n_omega = omega.size
    a = _unpack(y, n_modes, n_omega)
    n = np.arange(1, n_modes + 1)[:, None]
    a_below = np.vstack((np.ones((1, n_omega)), a[:-1]))
    a_above = np.vstack((a[1:], np.zeros((1, n_omega))))
    z = a[0].mean()  # equal quadrature weights, by the tan substitution
    rhs = ((1j * n * omega[None, :] - n**2 * d_noise) * a
           + 0.5 * n * k_coupling * (z * a_below - np.conj(z) * a_above))
    return _pack(rhs)


def solve_hierarchy_omega(k_coupling: float, d_noise: float, gamma: float,
                          r0: float = 0.05, n_modes: int = 32,
                          n_omega: int = DEFAULT_N_OMEGA,
                          t_max: float | None = None,
                          num_steps: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """Integrate the hierarchy with a Lorentzian frequency spread.

    Returns (t_grid, r) where r(t) = |Z(t)|.
    """
    omega = lorentzian_nodes(gamma, n_omega)
    if t_max is None:
        # 20 e-folding times is ample to reach the plateau, and the far-tail modes make
        # every extra unit of t expensive.
        rate = 0.5 * (k_coupling - k_critical(d_noise, gamma))
        t_max = 20.0 / rate if rate > 0.0 else 20.0 / (gamma + d_noise)

    # Wrapped Cauchy, i.e. a_n = r0^n: the Ott-Antonsen manifold, identical at every
    # frequency. See solve_hierarchy for why.
    a0 = np.repeat((r0 ** np.arange(1, n_modes + 1, dtype=float))[:, None],
                   n_omega, axis=1)

    solution = solve_ivp(
        fun=hierarchy_rhs_omega, t_span=(0.0, t_max), y0=_pack(a0.astype(complex)),
        args=(k_coupling, d_noise, omega, n_modes), method="RK45",
        # Only ~1e-5 accuracy in r is needed, and the tolerance is what the fast
        # far-tail modes charge for most.
        max_step=t_max / num_steps, rtol=1e-6, atol=1e-9,
    )
    t_grid = np.linspace(0.0, t_max, num_steps)
    resampled = np.vstack([np.interp(t_grid, solution.t, row) for row in solution.y])
    r = np.array([np.abs(_unpack(col, n_modes, n_omega)[0].mean())
                  for col in resampled.T])
    return t_grid, r


def stationary_r_omega(k_coupling: float, d_noise: float, gamma: float,
                       n_modes: int = 32, n_omega: int = DEFAULT_N_OMEGA,
                       tail_fraction: float = 0.2) -> float:
    """Stationary |Z| with both noise and a frequency spread. No closed form exists
    here, which is the whole point of integrating the hierarchy."""
    _, r = solve_hierarchy_omega(k_coupling, d_noise, gamma,
                                 n_modes=n_modes, n_omega=n_omega)
    return float(r[int((1.0 - tail_fraction) * r.size):].mean())


# ----------------------------------------------------------------------------------
# Cache
# ----------------------------------------------------------------------------------

# Measured defaults. M = 16 is bit-identical to M = 32 here, exactly as the
# M >~ 2*kappa rule predicts (kappa ~ 9 at these parameters).
N_MODES_DEFAULT = 16
GAMMA_REF = 0.1 * (2.0 * np.pi / 12.0)  # matches sync_time.GAMMA
D_OVER_GAMMA = (0.25, 0.5, 1.0, 2.0)
K_HAT_GRID = (0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 3.0, 5.0)
SPECTRUM_K_HAT = (1.5, 2.0, 5.0)


def compute_and_cache() -> dict[str, np.ndarray]:
    """Run the hierarchy benchmarks and sweeps, writing data/noisy_mean_field.npz."""
    started = time.perf_counter()
    payload: dict[str, np.ndarray] = {}

    # 1. Stage 1 (gamma = 0): the exact von Mises benchmark, and the spectra that
    #    justify the truncation.
    print("[1/3] stage 1: gamma = 0, exact von Mises benchmark", flush=True)
    d_ref = 0.5 * GAMMA_REF
    spec_modes, spec_exact, spec_kappa, spec_r = [], [], [], []
    for k_hat in SPECTRUM_K_HAT:
        k_coupling = k_hat * k_critical(d_ref)
        r_exact = stationary_r(k_coupling, d_ref)
        n_modes = suggested_truncation(k_coupling, d_ref, r_exact)
        _, a = solve_hierarchy(k_coupling, d_ref, n_modes=n_modes)
        kappa = k_coupling * r_exact / d_ref
        spec_modes.append(np.abs(a[-1]))
        spec_exact.append(von_mises_moments(kappa, n_modes))
        spec_kappa.append(kappa)
        spec_r.append(r_exact)
        print(f"    K_hat={k_hat}  r_exact={r_exact:.8f}  integrated={a[-1, 0]:.8f}"
              f"  kappa={kappa:.3f}  M={n_modes}", flush=True)
    # Ragged in M, so each spectrum is stored under its own key.
    for idx, k_hat in enumerate(SPECTRUM_K_HAT):
        payload[f"spectrum_{idx}__a"] = spec_modes[idx]
        payload[f"spectrum_{idx}__exact"] = spec_exact[idx]
    payload["spectrum__k_hat"] = np.array(SPECTRUM_K_HAT, dtype=float)
    payload["spectrum__kappa"] = np.array(spec_kappa, dtype=float)
    payload["spectrum__r"] = np.array(spec_r, dtype=float)

    # 2. Stage 1 across K_hat: the exact noisy transition curve at gamma = 0.
    print("[2/3] stage 1: r vs K_hat, against the self-consistency relation",
          flush=True)
    r_gamma0, r_gamma0_exact = [], []
    for k_hat in K_HAT_GRID:
        k_coupling = k_hat * k_critical(d_ref)
        exact = stationary_r(k_coupling, d_ref)
        _, a = solve_hierarchy(k_coupling, d_ref,
                              n_modes=suggested_truncation(k_coupling, d_ref, exact))
        r_gamma0.append(float(a[-1, 0]))
        r_gamma0_exact.append(exact)
        print(f"    K_hat={k_hat:4.2f}  integrated {r_gamma0[-1]:.8f}"
              f"  exact {exact:.8f}  |diff| {abs(r_gamma0[-1] - exact):.2e}",
              flush=True)
    payload["gamma0__k_hat"] = np.array(K_HAT_GRID, dtype=float)
    payload["gamma0__r"] = np.array(r_gamma0, dtype=float)
    payload["gamma0__r_exact"] = np.array(r_gamma0_exact, dtype=float)

    # 3. Stage 2 (gamma > 0): both noise and frequency spread. No closed form here --
    #    this is the genuinely new number, and the reference the finite-N noisy
    #    ensembles are checked against.
    print("[3/3] stage 2: gamma > 0, noise and frequency spread together", flush=True)
    rows = []
    for d_ratio in D_OVER_GAMMA:
        d_noise = d_ratio * GAMMA_REF
        kc = k_critical(d_noise, GAMMA_REF)
        for k_hat in K_HAT_GRID:
            r = stationary_r_omega(k_hat * kc, d_noise, GAMMA_REF,
                                   n_modes=N_MODES_DEFAULT,
                                   n_omega=DEFAULT_N_OMEGA)
            rows.append((d_ratio, k_hat, r))
            print(f"    D={d_ratio:4.2f}*gamma  K_hat={k_hat:4.2f}  r={r:.6f}",
                  flush=True)
    arr = np.array(rows, dtype=float)
    payload["stage2__d_over_gamma"] = arr[:, 0]
    payload["stage2__k_hat"] = arr[:, 1]
    payload["stage2__r"] = arr[:, 2]

    metadata = {
        "gamma": GAMMA_REF,
        "d_reference_over_gamma": 0.5,
        "n_modes_default": N_MODES_DEFAULT,
        "n_omega_default": DEFAULT_N_OMEGA,
        "truncation_rule": "M >= max(16, ceil(2*K*r/D) + 8)",
        "quadrature": "omega = gamma*tan(u), open midpoint in u, equal weights 1/N_omega",
        "k_hat_grid": list(K_HAT_GRID),
        "d_over_gamma": list(D_OVER_GAMMA),
        "spectrum_k_hat": list(SPECTRUM_K_HAT),
        "note": "N_omega quadrature nodes are not N_omega oscillators; each node "
                "carries a continuum sub-population described by the M moments there.",
    }
    elapsed = time.perf_counter() - started
    metadata["compute_seconds"] = elapsed
    payload["metadata_json"] = np.array(json.dumps(metadata))

    CACHE_PATH.parent.mkdir(exist_ok=True)
    np.savez(CACHE_PATH, **payload)
    print(f"\n  cached -> {CACHE_PATH}  ({elapsed/60.0:.1f} min)", flush=True)
    return payload


def load_cache() -> tuple[dict[str, np.ndarray], dict]:
    if not CACHE_PATH.exists():
        print(f"No cache at {CACHE_PATH}. Computing it now.\n", flush=True)
        compute_and_cache()
    with np.load(CACHE_PATH, allow_pickle=False) as data:
        payload = {k: data[k] for k in data.files}
    return payload, json.loads(str(payload["metadata_json"]))


def demo() -> None:
    """Print the stage-1 benchmark and the spectral decay, write nothing."""
    d_noise = 0.5 * GAMMA_REF
    print(f"gamma = {GAMMA_REF:.5f}, D = {d_noise:.5f}, Kc = 2D = "
          f"{k_critical(d_noise):.5f}  (gamma = 0, stage 1)\n")
    for k_hat in (1.5, 2.0, 5.0):
        k_coupling = k_hat * k_critical(d_noise)
        r_exact = stationary_r(k_coupling, d_noise)
        kappa = k_coupling * r_exact / d_noise
        n_modes = suggested_truncation(k_coupling, d_noise, r_exact)
        _, a = solve_hierarchy(k_coupling, d_noise, n_modes=n_modes)
        exact = von_mises_moments(kappa, n_modes)
        print(f"K_hat = {k_hat}:  r = {a[-1, 0]:.10f} integrated, "
              f"{r_exact:.10f} exact  (kappa = {kappa:.3f}, M = {n_modes})")
        print(f"  max |a_n - I_n/I_0| over all modes: "
              f"{np.abs(a[-1] - exact).max():.3e}")
        shown = min(10, n_modes)
        print("  n:        " + "".join(f"{n:>10d}" for n in range(1, shown + 1)))
        print("  a_n:      " + "".join(f"{v:10.2e}" for v in a[-1, :shown]))
        print("  I_n/I_0:  " + "".join(f"{v:10.2e}" for v in exact[:shown]))
        print()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--compute", action="store_true",
                        help="run the benchmarks and sweeps -> data/noisy_mean_field.npz")
    parser.add_argument("--demo", action="store_true",
                        help="print the stage-1 benchmark and spectrum, write nothing")
    args = parser.parse_args(argv)
    if args.compute:
        compute_and_cache()
        return 0
    demo()
    return 0


if __name__ == "__main__":
    sys.exit(main())
