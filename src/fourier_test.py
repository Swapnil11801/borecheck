"""Do the 'recurring frequencies' in the original thesis carry geological information?

1. Every possible peak lies on a multiple of 1/27, because each sounding has 27 readings.
2. Are some multiples more common in the real soundings than after shuffling the readings?
3. Made-up ground: do soundings over the same ground share peaks more than soundings over different ground?
"""
import json
import os

import numpy as np
from scipy.signal import find_peaks

from ves import RESULTS, forward, rows, soundings

N = 27
THESIS = {int(r["site"]): [float(x) for x in r["peaks"].split()] for r in rows("thesis_peaks.csv")}
LABELS = ["0.15", "0.26", "0.33", "0.48"]


def peaks(y):
    """Positive-frequency peaks as whole-number bins, found the way the thesis did it."""
    a = np.abs(np.fft.fft(y))
    bins = np.round(np.fft.fftfreq(N) * N).astype(int)
    found = [bins[i] for i in find_peaks(a)[0]]
    return frozenset(abs(b) for b in found)


def main():
    rng = np.random.default_rng(0)
    data = soundings()
    sets = {s: peaks(y) for s, y in data.items()}
    originals = {int(r["site"]): [] for r in rows("soundings.csv")}
    for r in rows("soundings.csv"):
        originals[int(r["site"])].append(float(r["rho_a_original"]))
    thesis = {s: frozenset(round(abs(f) * N) for f in v) for s, v in THESIS.items()}
    as_typed = {s: peaks(np.array(v)) for s, v in originals.items()}
    match = {t: [s for s in as_typed if as_typed[s] == thesis[t]] for t in thesis}

    counts = np.array([sum(b in v for v in sets.values()) for b in range(1, 14)])
    null = np.array([[sum(b in v for v in ss) for b in range(1, 14)]
                     for ss in ([peaks(rng.permutation(y)) for y in data.values()] for _ in range(2000))])
    # allowance for looking at 13 bins at once: compare the largest excess over the shuffled mean
    excess = (counts - null.mean(0)).max()
    p_any = float(((null - null.mean(0)).max(1) >= excess).mean())

    # made-up ground: 40 random four-layer models, each measured 10 times with 6% noise
    same, diff, sig = [], [], []
    for _ in range(40):
        rho, h = np.exp(rng.uniform(np.log(5), np.log(100), 4)), np.exp(rng.uniform(np.log(2), np.log(60), 3))
        clean = forward(rho, h)[0]
        sig.append([peaks(clean * np.exp(0.06 * rng.standard_normal(N))) for _ in range(10)])
    jac = lambda a, b: len(a & b) / max(1, len(a | b))
    for i in range(40):
        same += [jac(sig[i][a], sig[i][b]) for a in range(10) for b in range(a)]
        diff += [jac(sig[i][a], sig[j][a]) for a in range(10) for j in range(i)]
    # matching test: 40 grounds measured twice. Can the first reading find its own repeat?
    def ground():
        rho, h = np.exp(rng.uniform(np.log(5), np.log(100), 4)), np.exp(rng.uniform(np.log(2), np.log(60), 3))
        c = forward(rho, h)[0]
        return [c * np.exp(0.06 * rng.standard_normal(N)) for _ in range(2)]

    hits_fft, hits_raw = [], []
    for _ in range(25):
        pairs = [ground() for _ in range(40)]
        second = [peaks(b) for _, b in pairs]
        for i, (first, _) in enumerate(pairs):
            f = np.array([jac(peaks(first), q) for q in second])
            r = np.array([-np.mean((np.log(first) - np.log(b)) ** 2) for _, b in pairs])
            hits_fft.append(float(f[i] == f.max()) / np.sum(f == f.max()))
            hits_raw.append(float(r.argmax() == i))

    res = {
        "n_readings": N,
        "all_thesis_peaks_on_grid": bool(all(abs(abs(f) * N - round(abs(f) * N)) < 0.2 for v in THESIS.values() for f in v)),
        "bins": [round(b / N, 3) for b in range(1, 14)],
        "sites_with_peak": counts.tolist(),
        "shuffled_mean": null.mean(0).round(1).tolist(),
        "shuffled_range": np.percentile(null, [2.5, 97.5], 0).tolist(),
        "p_any_bin": round(p_any, 3),
        "label_match": {str(t): m for t, m in match.items()},
        "made_up_ground": {"similarity_same_ground": round(float(np.mean(same)), 2), "similarity_other_ground": round(float(np.mean(diff)), 2),
                           "matched_by_peaks": round(float(np.mean(hits_fft)), 3), "matched_by_readings": round(float(np.mean(hits_raw)), 3),
                           "matched_by_chance": 1 / 40, "matching_trials": len(hits_fft)},
    }
    json.dump(res, open(os.path.join(RESULTS, "fourier.json"), "w"), indent=1)
    print(json.dumps(res, indent=None))


if __name__ == "__main__":
    main()
