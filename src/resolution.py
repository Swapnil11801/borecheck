"""How thick must a buried sand bed be before a sounding can see it, and how far does one sounding reach sideways?"""
import json
import os

import numpy as np
from scipy.optimize import least_squares

from layers import Z
from ves import OFFSET_SD, RESULTS, SEGMENT, drill_holes, forward, km, sites

NOISE, CLAY, SAND = 0.08, 10.0, 25.0     # sand about 2.5 times clay, as found next to drill holes 4 and 5
C = NOISE ** 2 * np.eye(27) + OFFSET_SD ** 2 * (SEGMENT[:, None] == SEGMENT[None])
WHITE = np.linalg.cholesky(np.linalg.inv(C)).T


def signal(top, thick):
    """Squared misfit left when the bed is ignored and plain, uniform ground is fitted instead."""
    y = np.log(forward([CLAY, SAND, CLAY], [top, thick])[0])
    f = lambda p: WHITE @ (y - p[0])
    return 2 * least_squares(f, [np.log(CLAY)]).cost


def main():
    depths, thick = [5, 10, 20, 30, 40, 50, 60, 70], np.r_[np.arange(1, 20, 1.0), np.arange(20, 121, 2.5)]
    need = {}
    for d in depths:
        ok = [t for t in thick if signal(d, t) > 9]      # 9 = a three-sigma difference
        need[str(d)] = float(ok[0]) if ok else None
    sand = []
    for h, b in drill_holes().items():        # neighbouring sand beds count as one body
        run = None
        for top, base, _, s in b["beds"]:
            if s:
                run = [run[0], base] if run else [top, base]
            if run and (not s or base == b["beds"][-1][1]):
                sand.append((h, round(run[0], 1), round(run[1] - run[0], 1)))
                run = None
    seen = [t >= np.interp(d, depths, [need[str(x)] or 999 for x in depths]) for _, d, t in sand]
    brown = {}
    for h, b in drill_holes().items():
        brown[str(h)] = next(round(t, 1) for t, _, d, s in b["beds"] if s and "brown" in d.lower())

    L = json.load(open(os.path.join(RESULTS, "layers.json")))["sites"]
    where, ids = sites(), sorted(int(i) for i in L)
    top = (Z >= 3) & (Z <= 20)
    v = np.array([np.log(np.array(L[str(i)]["q50"]))[top].mean() for i in ids])
    dist = np.array([[km(where[a][:2], where[b][:2]) for b in ids] for a in ids])
    iu = np.triu_indices(len(ids), 1)
    near = dist[iu] < 2
    diff = lambda x: np.abs(x[:, None] - x[None])[iu]
    rng = np.random.default_rng(0)
    real = diff(v)[near].mean() / diff(v)[~near].mean()
    null = []
    for _ in range(5000):
        d = diff(rng.permutation(v))
        null.append(d[near].mean() / d[~near].mean())
    out = {"sand_bodies": [list(map(float, x)) for x in sand], "n_sand_bodies": len(sand), "n_thick_enough": int(sum(seen)),
           "thickness_needed_m": need, "brown_sand_first_m": brown,
           "neighbours": {"pairs_within_2km": int(near.sum()), "difference_ratio": round(float(real), 2), "p": round(float((np.array(null) <= real).mean()), 3)}}
    json.dump(out, open(os.path.join(RESULTS, "resolution.json"), "w"), indent=1)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
