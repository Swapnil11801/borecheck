"""python tests/test_borecheck.py"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from ves import RESULTS, S, drill_holes, forward, profiles, rows, sample, sites, soundings  # noqa: E402


def test_forward_matches_exact_two_layer_solution():
    n = np.arange(1, 4000)[:, None]
    for r1, r2, h in ((50, 5, 10), (5, 50, 10), (30, 10, 60), (10, 40, 3)):
        k = (r2 - r1) / (r2 + r1)
        exact = r1 * (1 + 2 * (k ** n * (1 + (2 * n * h / S) ** 2) ** -1.5).sum(0))
        assert np.max(np.abs(forward([r1, r2], [h])[0] / exact - 1)) < 2e-4


def test_splitting_a_layer_changes_nothing():
    assert np.allclose(forward([20, 60, 8], [5, 30]), forward([20, 60, 60, 8], [5, 12, 18]))


def test_data_are_complete_and_corrections_are_marked():
    d = soundings()
    assert sorted(d) == list(range(1, 23)) == sorted(sites())
    assert all(len(v) == 27 and 1 < v.min() and v.max() < 200 for v in d.values())
    changed = [r for r in rows("soundings.csv") if r["rho_a"] != r["rho_a_original"]]
    assert len(changed) == 1 and changed[0]["site"] == "21" and changed[0]["note"]
    for h in drill_holes().values():
        assert h["beds"][0][0] == 0 and abs(h["beds"][-1][1] - 91.44) < 0.01
        assert all(a[1] == b[0] for a, b in zip(h["beds"], h["beds"][1:]))


def test_sampler_recovers_a_known_ground():
    rng = np.random.default_rng(5)
    y = forward([30, 8, 60], [8, 20])[0] * np.exp(0.03 * rng.standard_normal(27))
    p = profiles(sample([y], k=3, chains=32, steps=6000), np.array([4.0, 18.0, 150.0]))[0].reshape(-1, 3)
    lo, hi = np.exp(np.percentile(p, [1, 99], 0))
    assert (lo < [30, 8, 60]).all() and ([30, 8, 60] < hi).all(), (lo, hi)


def test_results_support_the_claims_on_the_page():
    load = lambda n: json.load(open(os.path.join(RESULTS, n + ".json")))
    f, l, p = load("fourier"), load("layers"), load("power")
    assert f["all_thesis_peaks_on_grid"] and f["p_any_bin"] > 0.05
    assert [f["label_match"][str(t)] for t in (16, 21, 22)] == [[17], [22], [22]]
    for k in l["layers"].values():
        assert k["rhat_max"] < 1.1 and k["p"] > 0.05
        assert k["auc"] < min(p["contrast"]["2.0"]["auc_surveys"])


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
