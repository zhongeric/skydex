"""Replay the six band fits from derived photometry, fixed phases and TESS block sums."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / (name + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def array(data, key):
    return np.array([float(r[key]) for r in data])


def rms_delete(x):
    return np.std(x, axis=0) * np.sqrt(len(x) - 1)


def scale(b):
    assert np.all(b[-2:] > 0)
    return np.r_[b[-2:], b[-1] / b[-2]]


def regress(x, y, blocks):
    def fit(mask):
        return scale(np.linalg.lstsq(x[mask], y[mask], rcond=None)[0])
    return fit(np.ones(len(y), bool)), np.array([fit(blocks != b) for b in np.unique(blocks)])


def tess():
    # Each row contains the upper triangle of [X,y].T @ [X,y] in one time block.
    parts = []
    table = rows("tess")
    for row in table:
        block = np.zeros((15, 15))
        i, j = np.triu_indices(15)
        block[i, j] = [float(row[f"s{a}_{b}"]) for a, b in zip(i, j)]
        block[j, i] = block[i, j]
        np.testing.assert_allclose(np.trace(block[:8, :8]), float(row["n"]))
        parts.append(block)

    def fit(g):
        active = np.diag(g)[:-1] > 0
        return scale(np.linalg.solve(g[:-1, :-1][active][:, active], g[:-1, -1][active]))

    total = sum(parts)
    return int(array(table, "n").sum()), fit(total), np.array([fit(total - b) for b in parts])


profile = np.loadtxt(HERE / "profile.csv", skiprows=1, delimiter=",").T


def eclipse(p):
    return np.column_stack([np.interp(p, profile[0], w, period=1) for w in profile[1:]])


def baseline(data, key):
    labels = array(data, key)
    p = 2 * np.pi * array(data, "phase")
    return np.column_stack([labels[:, None] == np.unique(labels), np.sin(p), np.cos(p),
                            np.sin(2 * p), np.cos(2 * p)])


def infrared(data, band):
    mag = array(data, band)
    y = 1 - 10 ** (-0.4 * (mag - np.median(mag)))
    x = baseline(data, "season")
    p = array(data, "phase")
    return x, p, y


def test_controls(neo, band):
    # Fit only nonnegative eclipse depths after projecting out the baseline.
    scores = {}
    for r in rows("checks"):
        if r["band"].upper() != band:
            continue
        d = [q for q in neo if q["id"] == r["id"] and q[band]]
        assert len(d) == int(r["n"]) and len(d) >= 30
        x, p, y = infrared(d, band)
        pinv = np.linalg.pinv(x)
        y -= x @ (pinv @ y)
        powers = []
        for j in range(200):
            h = eclipse(p - j / 200)
            h -= x @ (pinv @ h)
            powers.append(1 - nnls(h, y)[1] ** 2 / (y @ y))
        np.testing.assert_allclose([powers[0], max(powers)], [float(r["power"]), float(r["best"])], atol=2e-6)
        scores[r["id"]] = max(powers)
        if r["id"] == "0":
            real = powers[0]
    del scores["0"]
    print(band, "fixed phase %.4f, best of %d controls over all shifts %.4f" %
          (real, len(scores), max(scores.values())))
    assert real > max(scores.values())


def main():
    optical = rows("photometry")
    neo = rows("neowise")
    target = [q for q in neo if q["id"] == "0"]
    print("Band   N    Primary   Secondary    Ratio   Block error")
    for r in rows("measurements"):
        band = r["band"]
        if band == "T":
            n, est, jack = tess()
        else:
            if band.startswith("W"):
                d = [q for q in target if q[band]]
                x, p, y = infrared(d, band)
                blocks = array(d, "season")
            else:
                d = [q for q in optical if q["band"] == band]
                x, p, y = baseline(d, "group"), array(d, "phase"), array(d, "loss")
                blocks = array(d, "block")
            n = len(d)
            est, jack = regress(np.c_[x, eclipse(p)], y, blocks)
        result = np.r_[est, rms_delete(jack[:, 2])]
        assert n == int(r["n"])
        np.testing.assert_allclose(result, [float(r[k]) for k in ("deep", "other", "ratio", "error")], atol=2e-6)
        print(f"{band:3} {n:6}", *(f"{v:10.5f}" for v in result))
    both = [q for q in target if q["W1"] and q["W2"]]
    pair, drops = [], []
    for band in ["W1", "W2"]:
        x, p, y = infrared(both, band)
        est, jack = regress(np.c_[x, eclipse(p)], y, array(both, "season"))
        pair.append(est[-1])
        drops.append(jack[:, -1])
        test_controls(neo, band)
    print(len(both), "shared frames,", len(drops[0]), "seasons")
    for name, a in [("mean", np.array([.5, .5])), ("W2 minus W1", np.array([-1, 1]))]:
        print(name, "%.5f +/- %.5f" % (a @ pair, rms_delete(a @ drops)))
    np.testing.assert_allclose([np.mean(pair), rms_delete(np.mean(drops, axis=0))], [.5284814, .0506224], atol=2e-6)

    events = rows("events")
    assert len(set(q["day"] for q in events)) == 8 and sum(array(events, "n")) == 17
    for r in rows("allphase"):
        ev = [q for q in events if q["det"] == r["det"]]
        p, s = [array([q for q in ev if q["group"] == g], "depth") for g in "PS"]
        print("SPHEREx D" + r["det"], "primary and secondary dates", len(p), len(s),
              "all-phase %.3f, wavelength-matched %.3f" % (float(r["S"]) / float(r["P"]), s.mean() / p.mean()))
    test = rows("injections")
    hits = np.sum(array(test, "blueD") >= array(test, "targetD"))
    assert (hits, len(test)) == (1, 12)
    print(hits, "of", len(test), "independent stars reach the matched excess after injection")


if __name__ == "__main__":
    main()
