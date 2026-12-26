"""Layered models with uncertainty for all 22 soundings, and the blind test against the drill holes."""
import json
import os

import numpy as np

from ves import RESULTS, S, SEGMENT, OFFSET_SD, auc, drill_holes, forward, km, profiles, rhat, sample, sites, soundings

Z = np.unique(np.r_[np.logspace(0, np.log10(250), 60).round(3)])
W = np.arange(2.5, 91, 1.0)     # depths used in the comparison; the top 2 m is soil and reflects moisture


def is_sand(hole, depths=W):
    out = np.zeros(len(depths), bool)
    for top, base, _, sand in hole["beds"]:
        out[(depths >= top) & (depths < base)] = sand
    return out


def nearest(hole, where):
    return min((km((hole["lat"], hole["lon"]), p[:2]), s) for s, p in where.items())


def compare(med, holes, pairs):
    """Mean probability that a sand depth has a higher resistivity than a clay depth in the same hole."""
    return float(np.mean([auc(med[s], is_sand(holes[h])) for h, s in pairs.items()]))


def main():
    data, where, holes = soundings(), sites(), drill_holes()
    ids = sorted(data)
    y = np.array([data[i] for i in ids])
    pairs = {h: nearest(b, where)[1] for h, b in holes.items()}
    dist = {h: round(nearest(b, where)[0], 2) for h, b in holes.items()}
    out = {"pairs": {str(h): {"site": s, "km": dist[h]} for h, s in pairs.items()}, "layers": {}}
    rng = np.random.default_rng(0)
    for k in (4, 5, 6):
        d = sample(y, k=k)
        p = profiles(d, Z)
        med = {i: np.interp(W, Z, np.median(p[n], (0, 1))) for n, i in enumerate(ids)}
        real = compare(med, holes, pairs)
        null = np.array([compare(med, holes, dict(zip(holes, rng.choice(ids, 5, False)))) for _ in range(5000)])
        q = np.percentile(p.reshape(len(ids), -1, len(Z)), [5, 50, 95], 1)
        wide = (q[2] - q[0]) / np.log(10)
        out["layers"][str(k)] = {
            "rhat_max": round(float(rhat(p).max()), 3), "auc": round(real, 3),
            "auc_each": {str(h): round(auc(med[s], is_sand(holes[h])), 2) for h, s in pairs.items()},
            "auc_random_pairs": np.percentile(null, [5, 50, 95]).round(3).tolist(), "p": round(float((null >= real).mean()), 3),
            "range_factor": {str(z): round(float(10 ** np.median(wide[:, np.argmin(abs(Z - z))])), 1) for z in (5, 10, 20, 30, 40, 60, 90)}}
        print(k, out["layers"][str(k)])
        if k == 5:
            draws, prof, quant = d, p, q
    k = 5
    fits = []
    for n, i in enumerate(ids):            # curve and misfit of a typical draw from each posterior
        s = draws[:, n].reshape(-1, 2 * k)
        s = s[rng.choice(len(s), 400, False)]
        f = np.log(forward(np.exp(s[:, :k]), np.exp(s[:, k:2 * k - 1])))
        fits.append((np.median(f, 0), np.exp(np.median(s[:, -1]))))
    # depth below which the 90% range exceeds a factor of 3
    limit = []
    for n in range(len(ids)):
        bad = np.where((quant[2, n] - quant[0, n]) > np.log(3))[0]
        bad = bad[Z[bad] > 3]
        limit.append(float(Z[bad[0]]) if len(bad) else 250.0)
    jumps = np.array([[abs(np.log(r[b] / r[a])) for a, b in ((5, 6), (10, 11), (14, 15), (18, 19), (22, 23))] for r in y])
    out.update(depths=Z.round(2).tolist(), sites={
        str(i): {"q05": np.exp(quant[0, n]).round(1).tolist(), "q50": np.exp(quant[1, n]).round(1).tolist(),
                 "q95": np.exp(quant[2, n]).round(1).tolist(), "curve": np.exp(fits[n][0]).round(2).tolist(),
                 "noise": round(float(fits[n][1]), 3), "limit_m": round(limit[n], 1)} for n, i in enumerate(ids)},
        noise_median=round(float(np.median([f[1] for f in fits])), 3), limit_median=round(float(np.median(limit)), 1),
        jump_median=round(float(np.median(jumps)), 3))
    json.dump(out, open(os.path.join(RESULTS, "layers.json"), "w"))
    print({i: (out["sites"][str(i)]["noise"], out["sites"][str(i)]["limit_m"]) for i in ids}, out["noise_median"], out["limit_median"], out["jump_median"])


if __name__ == "__main__":
    main()
