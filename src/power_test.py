"""Would the blind test have worked if sand and clay really had different resistivities?

Each drill log is turned into made-up ground (every sand bed one resistivity, every clay bed another),
measured with the same electrode distances, offsets and noise as the field data, inverted in the same
way, and compared with the log it came from.
"""
import json
import os

import numpy as np

from layers import W, Z, is_sand
from ves import OFFSET_SD, RESULTS, S, SEGMENT, auc, drill_holes, forward, profiles, sample

CLAY, NOISE, REPEATS = 12.0, 0.06, 6
CONTRASTS = [1.0, 2.0, 4.0, 8.0]


def main():
    rng, holes, out = np.random.default_rng(3), drill_holes(), {}
    y, tag = [], []
    for c in CONTRASTS:
        for h, b in holes.items():
            beds = b["beds"]
            rho = np.array([CLAY * c if x[3] else CLAY for x in beds])
            h_ = np.array([x[1] - x[0] for x in beds[:-1]])     # last bed continues downwards
            clean = np.log(forward(rho, h_)[0])
            for _ in range(REPEATS):
                y.append(np.exp(clean + NOISE * rng.standard_normal(len(S)) + OFFSET_SD * rng.standard_normal(6)[SEGMENT]))
                tag.append((c, h))
    med = np.median(profiles(sample(np.array(y), chains=32, steps=12000), Z), (1, 2))
    score = np.array([auc(np.interp(W, Z, m), is_sand(holes[h])) for m, (c, h) in zip(med, tag)])
    for c in CONTRASTS:
        # one "survey" = five holes, one repeat of each
        s = np.array([score[i] for i, t in enumerate(tag) if t[0] == c]).reshape(len(holes), REPEATS)
        out[str(c)] = {"auc_mean": round(float(s.mean()), 3), "auc_surveys": s.mean(0).round(3).tolist(), "auc_by_hole": s.mean(1).round(2).tolist()}
        print(c, out[str(c)])
    json.dump({"clay": CLAY, "noise": NOISE, "repeats": REPEATS, "contrast": out}, open(os.path.join(RESULTS, "power.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
