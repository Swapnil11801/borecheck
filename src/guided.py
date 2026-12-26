"""Fit soundings using the beds that were actually drilled.

Bed depths come from a drill log. Only four things are free: the top soil (thickness and resistivity), one
resistivity for every sand bed, one for every clay bed, and one below the bottom of the hole.

1. What sand and clay resistivities do the two closest soundings want?
2. Swap test: does a sounding fit its own drill log better than the other four?
"""
import json
import os

import numpy as np
from scipy.optimize import least_squares

from layers import W, Z, is_sand, nearest
from ves import OFFSET_SD, RESULTS, SEGMENT, auc, drill_holes, forward, sites, soundings

NOISE = 0.08
C = NOISE ** 2 * np.eye(27) + OFFSET_SD ** 2 * (SEGMENT[:, None] == SEGMENT[None])
WHITE = np.linalg.cholesky(np.linalg.inv(C)).T
LO, HI = np.log([2, 0.5, 2, 2, 2]), np.log([400, 6, 400, 400, 400])


def model(p, beds):
    soil, depth, sand, clay, below = np.exp(p)
    tops = [(max(t, depth), b, s) for t, b, _, s in beds if b > depth]
    rho = np.r_[soil, [sand if s else clay for _, _, s in tops], below]
    return np.log(forward(rho, np.r_[depth, [b - t for t, b, _ in tops]])[0])


def fit(y, beds):
    best = None
    for soil in (10, 50):
        for sand, clay in ((40, 10), (15, 15), (10, 40)):
            r = least_squares(lambda p: WHITE @ (y - model(p, beds)), np.log([soil, 2, sand, clay, 10]), bounds=(LO, HI), x_scale=0.5)
            best = r if best is None or r.cost < best.cost else best
    return best


def interval(y, beds, best, which, limit=3.84):
    """95% profile-likelihood interval for one parameter."""
    grid, ok = np.linspace(LO[which], HI[which], 41), []
    for g in grid:
        lo, hi = LO.copy(), HI.copy()
        lo[which], hi[which] = g - 1e-6, g + 1e-6
        x0 = np.clip(best.x, lo + 1e-7, hi - 1e-7)
        c = min(least_squares(lambda p: WHITE @ (y - model(p, beds)), np.clip(x0 + d, lo + 1e-7, hi - 1e-7), bounds=(lo, hi), x_scale=0.5).cost for d in (0, 0.5, -0.5))
        if 2 * (c - best.cost) < limit:
            ok.append(g)
    return [round(float(np.exp(ok[0])), 1), round(float(np.exp(ok[-1])), 1)]


def main():
    data, where, holes = soundings(), sites(), drill_holes()
    pairs = {h: nearest(b, where) for h, b in holes.items()}
    out = {"closest": {}, "swap": {}}
    for h in (4, 5):
        y = np.log(data[pairs[h][1]])
        b = fit(y, holes[h]["beds"])
        v = np.exp(b.x)
        out["closest"][str(h)] = {"site": pairs[h][1], "sand": round(v[2], 1), "sand_95": interval(y, holes[h]["beds"], b, 2),
                                  "clay": round(v[3], 1), "clay_95": interval(y, holes[h]["beds"], b, 3), "chi2": round(2 * b.cost, 1),
                                  "curve": np.exp(model(b.x, holes[h]["beds"])).round(2).tolist()}
        print(h, {k: x for k, x in out["closest"][str(h)].items() if k != "curve"})
    ranks = []
    for h, (_, s) in pairs.items():
        chi = {g: 2 * fit(np.log(data[s]), holes[g]["beds"]).cost for g in holes}
        rank = sorted(chi, key=chi.get).index(h) + 1
        ranks.append(rank)
        out["swap"][str(h)] = {"site": s, "chi2": {str(g): round(c, 1) for g, c in chi.items()}, "rank_of_own_log": rank}
        print(h, out["swap"][str(h)])
    out["mean_rank"], out["mean_rank_by_chance"] = float(np.mean(ranks)), 3.0
    L = json.load(open(os.path.join(RESULTS, "layers.json")))
    med = {int(i): np.interp(W, Z, np.log(v["q50"])) for i, v in L["sites"].items()}
    out["auc_all_soundings"] = {}
    for h in holes:
        a = {s: auc(m, is_sand(holes[h])) for s, m in med.items()}
        own = a[pairs[h][1]]
        out["auc_all_soundings"][str(h)] = {"own": round(own, 2), "share_of_others_at_least_as_good": round(float(np.mean([v >= own for s, v in a.items() if s != pairs[h][1]])), 2)}
    print(out["auc_all_soundings"], out["mean_rank"])
    json.dump(out, open(os.path.join(RESULTS, "guided.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
