"""Fill missing numeric entries in South_Wake_Landfill.db `monitoring` with gcar_prototype.

Usage:  python impute_gcar.py IN.db OUT.db

Order of operations (each filled cell is logged in table `imputation_log`):
  1. pair_ratio    - adj_* missing but init_* present (or vice versa): partner value x
                     that well's median adj/init ratio.
  2. gcar_*        - remaining gaps in the primary columns (ch4, o2, adj_temp,
                     adj_stat_press_h2o, adj_diff_press_h2o, adj_flow_scfm,
                     sys_pressure_h2o) are filled per well by *conditional* simulation
                     from the Gaussian-copula AR model in gcar_prototype.py: the fitted
                     AR(p) on normal scores is run through a Kalman simulation smoother,
                     so each draw is consistent with the readings before and after the gap,
                     then back-transformed through the well's own empirical marginal.
                     30 draws per gap; the median is written, the 5-95 % range and one raw
                     draw are kept in imputation_log.
                       gcar_conditional        well has >= 20 readings: own marginal + own AR(p)
                       gcar_pooled_ar          5-19 readings: own marginal, AR(1) phi pooled across wells
                       gcar_pooled_marginal    < 5 readings: pooled marginal, pooled AR(1)
                       gcar_unconditional      0 readings for that column at that well
  3. pair_ratio    - init_* for rows where both were missing, from the imputed adj_*.
  4. gas_closure   - bal_gas = 100 - ch4 - co2 - o2 (exact identity in the data);
                     imputed ch4 / o2 are capped so the closure stays >= 0.
"""
import sqlite3
import sys
import shutil
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import ArmaProcess

import gcar_prototype as g

warnings.filterwarnings("ignore")
SEED = 20261026
N_DRAWS = 30

# column -> (physical lower, physical upper, zero_thresh, decimals)
PRIMARY = {
    "ch4":                (0.0, 100.0, 1.0, 1),
    "o2":                 (0.0, 100.0, -np.inf, 1),
    "adj_temp":           (0.0, np.inf, -np.inf, 1),
    "adj_stat_press_h2o": (-np.inf, np.inf, -np.inf, 2),
    "adj_diff_press_h2o": (-np.inf, np.inf, -np.inf, 3),
    "adj_flow_scfm":      (0.0, np.inf, 0.5, 1),
    "sys_pressure_h2o":   (-np.inf, np.inf, -np.inf, 2),
}
PAIRS = [("init_temp", "adj_temp", 1), ("init_stat_press_h2o", "adj_stat_press_h2o", 2),
         ("init_diff_press_h2o", "adj_diff_press_h2o", 3), ("init_flow_scfm", "adj_flow_scfm", 1)]
GAS = ["ch4", "co2", "o2", "bal_gas"]


def marginal_for(x, col):
    lo, hi, zt, _ = PRIMARY[col]
    x = x[np.isfinite(x)]
    lower = max(lo, x.min()) if zt == -np.inf else lo     # no extrapolation below observed min
    return g.fit_marginal(x, lower=lower, upper=hi, zero_thresh=zt)


def conditional_fill(z, phi, rng):
    """Draw latent z at NaN positions given observed z (Kalman simulation smoother)."""
    phi = np.atleast_1d(np.asarray(phi, float))
    p = len(phi)
    rho = g._ar_acf(phi, p)
    s2 = max(1.0 - float(np.dot(phi, rho[1:p + 1])), 1e-6)   # unit-variance latent process
    mod = ARIMA(z, order=(p, 0, 0), trend="n")
    mod.smooth(np.r_[phi, s2])
    sim = mod.simulation_smoother(random_state=rng)
    sim.simulate()
    zs = np.asarray(sim.simulated_state[0])
    ok = np.isfinite(z)
    assert np.allclose(zs[ok], z[ok], atol=1e-6), "smoother changed observed values"
    return zs


def ratio_by_well(df, a, b):
    ok = df[a].notna() & df[b].notna() & (df[a] != 0)
    r = (df.loc[ok, b] / df.loc[ok, a])
    by = r.groupby(df.loc[ok, "point_id"]).median()
    glob = float(r.median()) if len(r) else 1.0
    return by, glob


def main(src, dst):
    shutil.copy(src, dst)
    con = sqlite3.connect(dst)
    df = pd.read_sql("SELECT * FROM monitoring", con)
    df["_t"] = pd.to_datetime(df["record_date"], errors="coerce")
    df = df.sort_values(["point_id", "_t", "source_row"]).reset_index(drop=True)
    orig_na = df[list(dict.fromkeys(list(PRIMARY) + [c for p in PAIRS for c in p[:2]] + GAS))].isna()
    log = []
    rng = np.random.default_rng(SEED)

    def record(idx, col, method, **kw):
        for i in np.atleast_1d(idx):
            log.append(dict(source_row=int(df.at[i, "source_row"]), point_id=df.at[i, "point_id"],
                            record_date=df.at[i, "record_date"], column=col, method=method, **kw))

    # ---- 1. pair copy where exactly one partner present
    for a, b, dec in PAIRS:
        by, glob = ratio_by_well(df, a, b)
        r = df["point_id"].map(by).fillna(glob)
        m = df[b].isna() & df[a].notna()
        df.loc[m, b] = (df.loc[m, a] * r[m]).round(dec); record(df.index[m], b, "pair_ratio")
        m = df[a].isna() & df[b].notna()
        df.loc[m, a] = np.where(r[m] != 0, df.loc[m, b] / r[m], df.loc[m, b]).round(dec); record(df.index[m], a, "pair_ratio")

    # ---- 2. GCAR conditional simulation per well per primary column
    summary = []
    for col, (lo, hi, zt, dec) in PRIMARY.items():
        allobs = df[col].to_numpy(float)
        pooled_marg = marginal_for(allobs, col)
        # pass A: fit wells with enough data, collect AR(1)-equivalent phi for pooling
        fits = {}
        for pid, grp in df.groupby("point_id"):
            x = grp[col].to_numpy(float)
            if not np.isnan(x).any():
                continue
            ok = np.isfinite(x)
            if ok.sum() >= 20 and len(np.unique(x[ok])) >= 5:
                try:
                    lower = max(lo, x[ok].min()) if zt == -np.inf else lo
                    P = g.fit_gaussian_copula_ar(x, max_p=3, lower=lower, upper=hi,
                                                 zero_thresh=zt, calibrate=True, rng=rng)
                    fits[pid] = P
                except Exception as e:                       # fall back to pooled
                    print(f"  fit failed {col} {pid}: {e}")
        # pooled AR(1) phi from all wells with >= 20 readings (not only gappy ones)
        lag1 = []
        for pid, grp in df.groupby("point_id"):
            x = grp[col].to_numpy(float)
            if np.isfinite(x).sum() >= 20 and np.nanstd(x) > 0:
                v = g.acf_gappy(x, 1)[1]
                if np.isfinite(v):
                    lag1.append(v)
        phi_pool = float(np.clip(np.median(lag1), 0.0, 0.95)) if lag1 else 0.5

        n_by = {}
        for pid, grp in df.groupby("point_id"):
            x = grp[col].to_numpy(float)
            miss = np.isnan(x)
            if not miss.any():
                continue
            ok = ~miss
            n = int(ok.sum())
            if pid in fits:
                P, method = fits[pid], "gcar_conditional"
                marg, phi = P["marg"], P["phi"]
            else:
                if n >= 5 and len(np.unique(x[ok])) >= 3:
                    marg, method = marginal_for(x, col), "gcar_pooled_ar"
                elif n > 0:
                    marg, method = pooled_marg, "gcar_pooled_marginal"
                else:
                    marg, method = pooled_marg, "gcar_unconditional"
                phi = np.array([phi_pool])
            z = np.full(len(x), np.nan)
            if n:
                # normal scores of this well's observations under the chosen marginal
                if method == "gcar_pooled_marginal":
                    u = np.interp(x[ok], np.sort(allobs[np.isfinite(allobs)]),
                                  np.linspace(0.001, 0.999, np.isfinite(allobs).sum()))
                    z[ok] = stats.norm.ppf(u)
                else:
                    z[ok] = g.to_normal_scores(x[ok], marg, rng)
            # N_DRAWS conditional simulations; the filled value is their median (best
            # estimate). One raw draw and the 5-95 % range are kept in imputation_log.
            draws = np.array([g.marginal_ppf(stats.norm.cdf(conditional_fill(z, phi, rng)[miss]),
                                             marg, rng) for _ in range(N_DRAWS)])
            draws = np.clip(draws, lo, hi)
            vals = np.median(draws, axis=0).round(dec)
            p05, p95 = np.quantile(draws, [0.05, 0.95], axis=0).round(dec)
            idx = grp.index[miss]
            df.loc[idx, col] = vals
            k0 = len(log)
            record(idx, col, method, n_obs_in_well=n, ar_order=len(np.atleast_1d(phi)),
                   phi=",".join(f"{v:.3f}" for v in np.atleast_1d(phi)))
            for j, rec in enumerate(log[k0:]):
                rec.update(p05=float(p05[j]), p95=float(p95[j]),
                           single_random_draw=float(round(draws[0, j], dec)))
            n_by[method] = n_by.get(method, 0) + int(miss.sum())
        summary.append((col, n_by, len(fits), round(phi_pool, 3)))

    # ---- 3. init_* for rows where both partners were missing
    for a, b, dec in PAIRS:
        by, glob = ratio_by_well(df[~orig_na[a] & ~orig_na[b]], a, b)
        r = df["point_id"].map(by).fillna(glob)
        m = df[a].isna() & df[b].notna()
        df.loc[m, a] = np.where(r[m] != 0, df.loc[m, b] / r[m], df.loc[m, b]).round(dec)
        record(df.index[m], a, "pair_ratio_from_imputed")

    # ---- 4. gas closure (bal_gas = 100 - ch4 - co2 - o2); keep imputed components feasible
    room = 100 - df["co2"] - df["o2"]
    m = orig_na["ch4"] & (df["ch4"] > room)
    df.loc[m, "ch4"] = room[m].clip(lower=0).round(1)
    room = 100 - df["co2"] - df["ch4"]
    m = orig_na["o2"] & (df["o2"] > room)
    df.loc[m, "o2"] = room[m].clip(lower=0).round(1)
    m = df["bal_gas"].isna()
    df.loc[m, "bal_gas"] = (100 - df.loc[m, ["ch4", "co2", "o2"]].sum(axis=1)).clip(lower=0).round(1)
    record(df.index[m], "bal_gas", "gas_closure")

    # imputed values into the log
    L = pd.DataFrame(log)
    key = df.set_index("source_row")
    L["imputed_value"] = [key.at[s, c] for s, c in zip(L.source_row, L.column)]

    # ---- write back (only the filled cells; schema and views untouched)
    cur = con.cursor()
    for col in L["column"].unique():
        sub = L[L.column == col]
        cur.executemany(f'UPDATE monitoring SET "{col}"=? WHERE source_row=?',
                        [(float(v), int(s)) for v, s in zip(sub.imputed_value, sub.source_row)])
    # keep the materialised join table consistent with monitoring
    for jc, mc in [("adjusted_flow_scfm", "adj_flow_scfm"), ("methane_pct", "ch4"),
                   ("adjusted_static_pressure_in_h2o", "adj_stat_press_h2o")]:
        cur.execute(f'UPDATE left_join_full SET "{jc}"=(SELECT m."{mc}" FROM monitoring m '
                    f'WHERE m.source_row=left_join_full.monitoring_source_row) WHERE "{jc}" IS NULL')
    L.to_sql("imputation_log", con, if_exists="replace", index=False)
    cur.execute("CREATE INDEX IF NOT EXISTS ix_implog ON imputation_log(source_row, column)")
    con.commit()

    left = pd.read_sql("SELECT * FROM monitoring", con)
    print("remaining NaN in monitoring:", int(left.drop(columns=[]).isna().sum().sum()))
    print("cells filled:", len(L))
    print(L.groupby(["column", "method"]).size().to_string())
    for s in summary:
        print("summary", s)
    con.close()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
