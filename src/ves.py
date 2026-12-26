"""Data loading, the layered-earth model and the sampler shared by every script."""
import csv
import os

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA, RESULTS = os.path.join(ROOT, "data"), os.path.join(ROOT, "results")

# AB/2 in metres. Distances that appear twice were read with two potential-electrode spacings.
S = np.array([1, 2, 4, 6, 8, 10, 10, 12, 15, 20, 25, 25, 30, 40, 50, 50, 60, 80, 100, 100, 120, 150, 200, 200, 250, 300, 400.0])
SEGMENT = np.array([0] * 6 + [1] * 5 + [2] * 4 + [3] * 4 + [4] * 4 + [5] * 4)  # readings that share one spacing
OFFSET_SD = 0.10  # typical jump (natural log) between segments, from the repeated distances


def rows(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def soundings():
    """{site: 27 apparent resistivities, ohm-m} after correction."""
    out = {}
    for r in rows("soundings.csv"):
        out.setdefault(int(r["site"]), []).append(float(r["rho_a"]))
    return {k: np.array(v) for k, v in out.items()}


def sites():
    return {int(r["site"]): (float(r["lat"]), float(r["lon"]), r["village"]) for r in rows("sites.csv")}


def drill_holes():
    """{hole: dict(lat, lon, village, beds=[(top m, base m, description, is_sand)])}"""
    out = {int(r["hole"]): dict(lat=float(r["lat"]), lon=float(r["lon"]), village=r["village"], beds=[]) for r in rows("drill_holes.csv")}
    for r in rows("drill_logs.csv"):
        out[int(r["hole"])]["beds"].append((float(r["top_m"]), float(r["base_m"]), r["description"], r["is_sand"] == "1"))
    return out


def km(a, b):
    return float(np.hypot((a[0] - b[0]) * 111.2, (a[1] - b[1]) * 111.2 * np.cos(np.radians(23.3))))


# ---------------------------------------------------------------- forward model
# rho_a(s) = s^2 * integral T(l) J1(l s) l dl. Writing T as a sum of a_i exp(-l z_i) gives the exact
# result sum a_i s^3 / (s^2 + z_i^2)^1.5, so one fixed matrix turns T into apparent resistivity.
_Z = np.r_[0, np.logspace(-2.0, 3.6, 75)]
LAM = np.logspace(-4.2, 2.3, 220)
_A = np.exp(-LAM[:, None] * _Z)


def operator(s):
    g = s[:, None] ** 3 / (s[:, None] ** 2 + _Z ** 2) ** 1.5
    return g @ np.linalg.solve(_A.T @ _A + 1e-9 * np.eye(len(_Z)), _A.T)


OP = operator(S)


def forward(rho, h, op=OP):
    """Apparent resistivity over layers (rho: K values, h: K-1 thicknesses). Accepts leading batch axes."""
    rho, h = np.atleast_2d(rho), np.atleast_2d(h)
    t = np.repeat(rho[:, -1:], len(LAM), 1)
    for j in range(rho.shape[1] - 2, -1, -1):
        r = rho[:, j:j + 1]
        x = np.tanh(np.minimum(LAM * h[:, j:j + 1], 50))
        t = (t + r * x) / (1 + t * x / r)
    return np.maximum(t @ op.T, 1e-3)


# ---------------------------------------------------------------- sampler
RHO_RANGE, H_RANGE, SIGMA_RANGE = (2.0, 400.0), (0.5, 120.0), (0.02, 0.30)
_same = (SEGMENT[:, None] == SEGMENT[None]).astype(float)
_w, _V = np.linalg.eigh(_same)


def sample(readings, k=5, chains=48, steps=16000, seed=1):
    """Bayesian inversion of many soundings at once (differential-evolution MCMC, uniform priors on logs).

    readings: (n, 27). Returns log-parameters with shape (draws, n, chains, 2k): k resistivities, k-1
    thicknesses, noise level. Offsets between electrode segments are integrated out analytically.
    """
    y, n, m = np.log(np.asarray(readings)), len(readings), 2 * k
    rng = np.random.default_rng(seed)
    lo = np.log(np.r_[[RHO_RANGE[0]] * k, [H_RANGE[0]] * (k - 1), SIGMA_RANGE[0]])
    hi = np.log(np.r_[[RHO_RANGE[1]] * k, [H_RANGE[1]] * (k - 1), SIGMA_RANGE[1]])
    who = np.repeat(np.arange(n), chains)

    def loglik(x):
        e = ((y[who] - np.log(forward(np.exp(x[:, :k]), np.exp(x[:, k:2 * k - 1])))) @ _V) ** 2
        v = np.exp(2 * x[:, -1])[:, None] + OFFSET_SD ** 2 * np.maximum(_w, 0)
        return -0.5 * (e / v + np.log(v)).sum(1)

    x = lo + (hi - lo) * rng.random((n * chains, m))
    ll, keep, base = loglik(x), [], np.arange(n)[:, None] * chains
    for it in range(steps):
        a, b = ((rng.integers(0, chains, (n, chains)) + base).ravel() for _ in range(2))
        g = 1.0 if it % 10 == 0 else 2.38 / np.sqrt(2 * m) * rng.choice([0.3, 1.0])
        p = x + g * (x[a] - x[b]) + 1e-3 * rng.standard_normal(x.shape)
        inside = ((p > lo) & (p < hi)).all(1)
        new = np.where(inside, loglik(np.clip(p, lo, hi)), -np.inf)
        ok = np.log(rng.random(len(ll))) < new - ll
        x[ok], ll[ok] = p[ok], new[ok]
        if it >= steps // 2 and it % 40 == 0:
            keep.append(x.reshape(n, chains, m).copy())
    return np.array(keep)


def profiles(draws, z):
    """Natural-log resistivity at depths z: (n, draws, chains, len(z))."""
    k = draws.shape[-1] // 2
    out = np.empty((draws.shape[1], draws.shape[0], draws.shape[2], len(z)), "f4")
    for i in range(draws.shape[1]):
        q = draws[:, i]
        d = np.exp(q[..., k:2 * k - 1]).cumsum(-1)
        layer = (z[:, None] > d[..., None, :]).sum(-1)
        out[i] = np.take_along_axis(q[..., :k], layer, -1)
    return out


def rhat(prof):
    """Worst Gelman-Rubin statistic over depth for each sounding."""
    w, b = prof.var(1).mean(1), prof.mean(1).var(1)
    return np.sqrt(1 + b / w).max(1)


def auc(score, positive):
    a, b = score[positive], score[~positive]
    return float((a[:, None] > b).mean() + 0.5 * (a[:, None] == b).mean())
