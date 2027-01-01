#!/usr/bin/env python
"""
Generate riptide reference outputs for origami's parity tests.

Run manually in an environment where riptide is installed:

    micromamba run -n origami python tests/reference/gen_reference.py

Outputs are written as .npy files to tests/data/reference/. Every input is generated with a
fixed seed, and stored next to the outputs so that the C++ tests read identical data.
"""

import json
import os
from fractions import Fraction

import numpy as np
import riptide
from riptide import (
    TimeSeries,
    ffa2,
    find_peaks,
    running_median,
    fast_running_median,
)
from riptide.clustering import cluster1d
from riptide.libffa import downsample
from riptide.peak_detection import Peak
from riptide.pipeline.dmiter import select_dms
from riptide.pipeline.harmonic_testing import htest
from riptide.search import ffa_search

OUTDIR = os.path.join(os.path.dirname(__file__), "..", "data", "reference")


def save(name, arr):
    np.save(os.path.join(OUTDIR, f"{name}.npy"), np.ascontiguousarray(arr))


def gen_ffa(rng):
    shapes = [(1, 10), (2, 5), (3, 7), (8, 8), (37, 64), (100, 253), (255, 31)]
    for m, p in shapes:
        x = rng.normal(size=(m, p)).astype(np.float32)
        save(f"ffa_in_{m}x{p}", x)
        save(f"ffa_out_{m}x{p}", ffa2(x))
    return [list(s) for s in shapes]


def gen_downsample(rng):
    x = rng.normal(size=10001).astype(np.float32)
    factors = [1.5, 2.0, 3.7, 10.01, 64.0, 1000.3]
    save("downsample_in", x)
    for i, f in enumerate(factors):
        save(f"downsample_out_{i}", downsample(x, f))
    return factors


def gen_running_median(rng):
    x = rng.normal(size=1000).astype(np.float32)
    widths = [1, 3, 5, 11, 25, 37, 101, 999]
    save("rmed_in", x)
    for w in widths:
        save(f"rmed_out_{w}", running_median(x, w))
    y = rng.normal(size=100_000).astype(np.float32) + np.linspace(0, 5, 100_000).astype(np.float32)
    save("fast_rmed_in", y)
    params = [(2001, 101), (777, 101), (51, 101), (10001, 51)]
    for i, (w, minpts) in enumerate(params):
        save(f"fast_rmed_out_{i}", fast_running_median(y, w, minpts))
    return widths, params


def gen_search():
    """Deredden + normalise + periodogram + peaks on a fake pulsar time series."""
    np.random.seed(42)
    ts = TimeSeries.generate(length=64.0, tsamp=1e-3, period=1.1, amplitude=25.0, ducy=0.03)
    # Add red noise, so that dereddening matters
    t = np.arange(ts.nsamp) * ts.tsamp
    raw = ts.data + (3.0 * np.sin(2 * np.pi * t / 20.0)).astype(np.float32)
    raw = raw.astype(np.float32)
    save("search_raw", raw)
    ts = TimeSeries.from_numpy_array(raw, tsamp=1e-3)
    ts.metadata["dm"] = 12.5
    ts = ts.deredden(5.0, minpts=101).normalise()
    save("search_normalised", ts.data)

    ranges = [
        dict(period_min=0.5, period_max=4.0, bins_min=480, bins_max=520),
        dict(period_min=4.0, period_max=30.0, bins_min=960, bins_max=1040),
        # Down to transforms of a single row
        dict(period_min=30.0, period_max=60.0, bins_min=960, bins_max=1040),
    ]
    for i, rng in enumerate(ranges):
        _, pgram = ffa_search(ts, deredden=False, already_normalised=True, half_precision=False, **rng)
        save(f"pgram_{i}_widths", pgram.widths.astype(np.uint64))
        save(f"pgram_{i}_periods", pgram.periods)
        save(f"pgram_{i}_foldbins", pgram.foldbins.astype(np.uint32))
        save(f"pgram_{i}_snrs", pgram.snrs)
        peaks, _ = find_peaks(pgram, smin=7.0)
        cols = [[p.period, p.freq, p.width, p.ducy, p.iw, p.ip, p.snr, p.dm] for p in peaks]
        save(f"peaks_{i}", np.asarray(cols, dtype=np.float64).reshape(-1, 8))

    # Folding at the signal period, with a few subint settings
    for name, subints in [("32", 32), ("1", 1), ("all", None)]:
        save(f"fold_{name}", ts.fold(1.1, 512, subints=subints))
    save("fold_9_256", ts.fold(0.731, 256, subints=9))
    return ranges


def gen_cluster1d(rng):
    x = np.sort(rng.uniform(0, 10, size=300))
    rng.shuffle(x)
    r = 0.05
    labels = np.zeros(x.size, dtype=np.int64)
    for k, cl in enumerate(cluster1d(x, r)):
        labels[cl] = k
    save("cluster_x", x)
    save("cluster_labels", labels)
    return r


def gen_harmonics(rng):
    # limit_denominator
    xs = np.concatenate([rng.uniform(1.0, 50.0, 500), [1.0, 2.0, 1.5, 3.0000001, 7.0 / 3.0]])
    fr = [Fraction(float(x)).limit_denominator(100) for x in xs]
    save("limden_x", xs)
    save("limden_out", np.asarray([[f.numerator, f.denominator] for f in fr], dtype=np.int64))

    # htest on random pairs, half of them near-harmonic
    n = 400
    rows_in, rows_out = [], []
    for i in range(n):
        f0 = rng.uniform(0.1, 3.0)
        if i % 2:
            p, q = rng.integers(1, 6), rng.integers(1, 6)
            f1 = f0 * p / q * (1 + rng.normal(scale=1e-5))
        else:
            f1 = rng.uniform(0.1, 3.0)
        F = Peak(period=1 / f0, freq=f0, width=10, ducy=rng.uniform(0.01, 0.1), iw=0, ip=0,
                 snr=rng.uniform(10, 40), dm=rng.uniform(0, 50))
        H = Peak(period=1 / f1, freq=f1, width=10, ducy=rng.uniform(0.01, 0.1), iw=0, ip=0,
                 snr=rng.uniform(5, 30), dm=F.dm + rng.normal(scale=0.5))
        related, frac = htest(F, H, 600.0, 1200.0, 1500.0, denom_max=100)
        rows_in.append([F.freq, F.ducy, F.snr, F.dm, H.freq, H.ducy, H.snr, H.dm])
        rows_out.append([int(related), frac.numerator, frac.denominator])
    save("htest_in", np.asarray(rows_in))
    save("htest_out", np.asarray(rows_out, dtype=np.int64))


def gen_select_dms():
    trial = np.arange(0.0, 300.0, 0.25)
    out = {}
    cases = [(0.0, 300.0, 1182.0, 1582.0, 1024, 1e-3), (10.0, 200.0, 300.0, 500.0, 2048, 5e-4)]
    for i, c in enumerate(cases):
        save(f"selectdms_out_{i}", select_dms(trial, *c))
    save("selectdms_trials", trial)
    return [list(c) for c in cases]


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    rng = np.random.default_rng(20261209)
    meta = {"riptide_version": riptide.__version__}
    meta["ffa_shapes"] = gen_ffa(rng)
    meta["downsample_factors"] = gen_downsample(rng)
    meta["rmed_widths"], meta["fast_rmed_params"] = gen_running_median(rng)
    meta["search"] = {"tsamp": 1e-3, "dm": 12.5, "rmed_width": 5.0, "rmed_minpts": 101,
                      "ranges": gen_search(), "smin": 7.0}
    meta["cluster_r"] = gen_cluster1d(rng)
    gen_harmonics(rng)
    meta["htest"] = {"tobs": 600.0, "fmin": 1200.0, "fmax": 1500.0, "denom_max": 100}
    meta["selectdms_cases"] = gen_select_dms()
    with open(os.path.join(OUTDIR, "meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"Reference data written to {os.path.realpath(OUTDIR)}")


if __name__ == "__main__":
    main()
