"""Prototype (tested 2026-10-22 on Landfill_Project_Data.db): Gaussian-copula AR (ARTA-style) synthetic generator, per well, ensemble.

Reference implementation for the research hand-off. numpy / scipy / statsmodels only.
"""
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.tsa.arima.model import ARIMA


# ---------------------------------------------------------------- data prep
def regularize_series(df_well, col, step_days=14, agg="median"):
    """Aggregate irregular readings onto a fixed step grid. Empty bins stay NaN."""
    s = (df_well.set_index("record_date")[col].sort_index()
         .resample(f"{step_days}D").agg(agg))
    return s


# ---------------------------------------------------------------- marginal
def fit_marginal(x, lower=0.0, upper=100.0, zero_thresh=1.0):
    """Empirical marginal with an explicit point mass p0 for x <= zero_thresh.

    Positive part stored as sorted values with plotting positions so that
    F^{-1} is a piecewise-linear interpolation, extended to the physical bounds.
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    zero = x <= zero_thresh
    p0 = zero.mean()
    pos = np.sort(x[~zero])
    n = len(pos)
    # Hazen plotting positions, then pin the ends to the physical bounds
    pp = (np.arange(1, n + 1) - 0.5) / n
    q_u = np.concatenate([[0.0], pp, [1.0]])
    q_x = np.concatenate([[max(lower, zero_thresh)], pos, [pos.max()]])  # no extrapolation past max
    return dict(p0=p0, q_u=q_u, q_x=q_x, zero_thresh=zero_thresh,
                zero_vals=x[zero] if zero.any() else np.array([0.0]),
                lower=lower, upper=upper)


def marginal_ppf(u, m, rng=None):
    """Mixed quantile function: u <= p0 -> 'off' value, else positive-part quantile."""
    u = np.asarray(u, float)
    out = np.empty_like(u)
    off = u <= m["p0"]
    if off.any():
        rng = np.random.default_rng() if rng is None else rng
        out[off] = rng.choice(m["zero_vals"], size=off.sum())
    v = (u[~off] - m["p0"]) / (1 - m["p0"])
    out[~off] = np.interp(v, m["q_u"], m["q_x"])
    return np.clip(out, m["lower"], m["upper"])


def to_normal_scores(x, m, rng):
    """z = Phi^{-1}(F(x)). Zeros (tied mass) get random truncated-normal scores."""
    x = np.asarray(x, float)
    z = np.full_like(x, np.nan)
    ok = np.isfinite(x)
    zero = ok & (x <= m["zero_thresh"])
    pos = ok & ~zero
    c = stats.norm.ppf(m["p0"]) if m["p0"] > 0 else -np.inf
    # positive part: rank-based (mid-rank) PIT within the positive sub-sample
    xp = x[pos]
    r = stats.rankdata(xp) / (len(xp) + 1)
    z[pos] = stats.norm.ppf(m["p0"] + (1 - m["p0"]) * r)
    if zero.any():
        z[zero] = stats.truncnorm.rvs(-np.inf, c, size=zero.sum(), random_state=rng)
    return z


# ---------------------------------------------------------------- fit / simulate
def fit_gaussian_copula_ar(series, max_p=3, lower=0.0, upper=100.0,
                           zero_thresh=1.0, calibrate=True, rng=None):
    """Fit marginal + AR(p) on normal scores (NaN gaps handled by Kalman filter)."""
    rng = np.random.default_rng(0) if rng is None else rng
    x = np.asarray(series, float)
    m = fit_marginal(x, lower, upper, zero_thresh)
    z = to_normal_scores(x, m, rng)
    best = None
    for p in range(1, max_p + 1):
        res = ARIMA(z, order=(p, 0, 0), trend="n").fit()
        if best is None or res.aic < best.aic:
            best = res
    phi = np.asarray(best.arparams)
    p = len(phi)
    target, rho_z = None, None
    if calibrate:
        target = acf_gappy(x, p)[1:]
        if np.all(target > 0.05):                       # skip calibration on noise-level ACF
            phi_c, rho_z = calibrate_phi_to_target_acf(target, m)
            if np.all(np.abs(np.roots(np.r_[1, -phi_c][::-1])) > 1):   # stationarity check
                phi = phi_c
    return dict(marg=m, phi=phi, p=p, aic=best.aic, z_last=z[np.isfinite(z)][-p:],
                target_acf=target, rho_z=rho_z)


def simulate_gaussian_copula_ar(params, n_steps, rng=None, n_sims=1, burn=200,
                                condition_on_last=False):
    """Simulate unit-variance Gaussian AR(p) then back-transform. Returns (n_sims, n_steps)."""
    rng = np.random.default_rng() if rng is None else rng
    phi = params["phi"]
    p = len(phi)
    # innovation variance so that Var(z)=1: sigma^2 = 1 - sum phi_k rho_k
    rho = _ar_acf(phi, p)
    s2 = max(1.0 - np.dot(phi, rho[1:p + 1]), 1e-6)
    T = n_steps + burn
    z = np.zeros((n_sims, T + p))
    if condition_on_last:
        z[:, :p] = params["z_last"]  # chronological order
        burn = 0
    eps = rng.normal(0, np.sqrt(s2), size=(n_sims, T))
    for t in range(p, T + p):
        z[:, t] = z[:, t - p:t][:, ::-1] @ phi + eps[:, t - p]
    z = z[:, p + burn:p + burn + n_steps]
    u = stats.norm.cdf(z)
    x = marginal_ppf(u.ravel(), params["marg"], rng).reshape(u.shape)
    return x


def _ar_acf(phi, nlags):
    from statsmodels.tsa.arima_process import ArmaProcess
    return ArmaProcess(np.r_[1, -phi], [1]).acf(nlags + 1)


# ---------------------------------------------------------------- validation helpers
def acf_gappy(x, nlags):
    """Pairwise-complete lag-k Pearson autocorrelation for a gridded series with NaN gaps.

    NOTE: statsmodels acf(..., missing='conservative') is biased toward 0 with gaps
    (it normalises by the full length): with 25 % NaNs a true 0.70 reads as 0.53.
    """
    x = np.asarray(x, float)
    out = np.ones(nlags + 1)
    for k in range(1, nlags + 1):
        a, b = x[:-k], x[k:]
        ok = np.isfinite(a) & np.isfinite(b)
        out[k] = np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() > 3 else np.nan
    return out


def run_lengths(x, threshold, below=True):
    x = np.asarray(x, float)
    flag = (x < threshold) if below else (x > threshold)
    flag = flag & np.isfinite(x)
    runs, n = [], 0
    for f in flag:
        if f:
            n += 1
        elif n:
            runs.append(n); n = 0
    if n:
        runs.append(n)
    return np.array(runs)


# ---------------------------------------------------------------- ARTA / ACTI correction
def acti_rho_x(rho_z, marg, n_mc=60_000, seed=12345):
    """Pearson lag-correlation of X=F^{-1}(Phi(Z)) when corr(Z_t,Z_{t+k})=rho_z.

    Monte Carlo evaluation of the ACTI (Cario & Nelson 1996; Papalexiou 2018) with
    common random numbers (fixed seed) so the map is smooth/monotone for brentq.
    NOTE: high-order Gauss-Hermite quadrature is unreliable here because the
    empirical quantile function is piecewise-linear with extreme end points.
    """
    r = np.random.default_rng(seed)
    e1, e2 = r.normal(size=n_mc), r.normal(size=n_mc)
    z2 = rho_z * e1 + np.sqrt(max(1 - rho_z ** 2, 0.0)) * e2
    m = {**marg, "zero_vals": np.array([np.mean(marg["zero_vals"])])}
    x1 = marginal_ppf(stats.norm.cdf(e1), m)
    x2 = marginal_ppf(stats.norm.cdf(z2), m)
    return np.corrcoef(x1, x2)[0, 1]


def calibrate_phi_to_target_acf(target_rho_x, marg):
    """Invert ACTI lag by lag (brentq), then Yule-Walker -> AR(p) coefficients for Z."""
    from scipy.optimize import brentq
    from scipy.linalg import solve_toeplitz
    rz = []
    for r in target_rho_x:
        lo, hi = acti_rho_x(-0.999, marg), acti_rho_x(0.999, marg)
        r = float(np.clip(r, lo + 1e-4, hi - 1e-4))      # ARTA feasibility clip
        rz.append(brentq(lambda q: acti_rho_x(q, marg) - r, -0.999, 0.999))
    rz = np.asarray(rz)
    phi = solve_toeplitz(np.r_[1.0, rz[:-1]], rz)
    return phi, rz
