#!/usr/bin/env python
"""
End-to-end tests of the parts of `origami search` that riptide does not have.

Searches a synthetic filterbank with a pulsar, dedispersed in one batch of DM trials and in
several, and checks the candidate and its folded profile. Then checks that bad inputs, old
results in the output directory and failed writes are errors.
"""

import argparse
import csv
import glob
import json
import os
import re
import resource
import shutil
import struct
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "reference"))
from make_fil import put_str  # noqa: E402
from presto_generation import generate_data_presto  # noqa: E402

NCHANS, NSAMP, TSAMP = 32, 60000, 1e-3
FCH1, FOFF = 1500.0, -9.375
PERIOD, DM, DUCY = 1.0237, 100.0, 0.005

CONFIG = """
[dmselect]
min = 0.0
max = {dm_max}
[dedispersion]
max_memory_gb = {memory}
[[ranges]]
name = "all"
ffa_search = {{ period_min = 0.5, period_max = 2.0, bins_min = 240, bins_max = 260 }}
find_peaks = {{ smin = 7.0 }}
candidates = {{ bins = 256, subints = 32 }}
"""


def sigproc_header(**keys):
    h = put_str("HEADER_START")
    for key, val in keys.items():
        h += put_str(key) + struct.pack("<i" if isinstance(val, int) else "<d", val)
    return h + put_str("HEADER_END")


def write_filterbank(fname):
    data = np.random.default_rng(0).normal(100.0, 10.0, size=(NSAMP, NCHANS))
    freqs = FCH1 + FOFF * np.arange(NCHANS)
    delays = DM / 2.41e-4 * (freqs**-2 - freqs[0] ** -2)
    phases = (np.arange(NSAMP)[:, None] * TSAMP - delays) / PERIOD % 1.0
    data += 20.0 * (phases < DUCY)
    with open(fname, "wb") as f:
        f.write(sigproc_header(nchans=NCHANS, nbits=8, nifs=1, tsamp=TSAMP, fch1=FCH1, foff=FOFF,
                               tstart=60000.0))
        f.write(np.rint(data).clip(0, 255).astype(np.uint8).tobytes())


def profile_snr(cand):
    """S/N of the folded profile, for the pulse width that the search found."""
    prof = np.asarray(cand["profile"])
    n = prof.size
    w = max(1, round(cand["params"]["ducy"] * n))
    sums = np.convolve(np.concatenate([prof, prof[: w - 1]]), np.ones(w), "valid")
    return (sums.max() - w * prof.mean()) / (w * (1 - w / n)) ** 0.5


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--origami", required=True)
    p.add_argument("--workdir", required=True)
    args = p.parse_args()
    shutil.rmtree(args.workdir, ignore_errors=True)
    os.makedirs(args.workdir)
    os.chdir(args.workdir)
    errors = []

    def check(ok, message):
        if not ok:
            errors.append(message)

    def search(outdir, files, dm_max=200.0, memory=1.0, extra="", **kwargs):
        with open("config.toml", "w") as f:
            f.write(extra + CONFIG.format(dm_max=dm_max, memory=memory))
        r = subprocess.run([args.origami, "search", "-c", "config.toml", "-j", "2", "-o", outdir]
                           + files, capture_output=True, text=True, **kwargs)
        return r.returncode, r.stderr

    write_filterbank("psr.fil")
    for name, memory, one_batch in (("one", 1.0, True), ("many", 0.01, False)):
        code, log = search(name, ["psr.fil"], memory=memory)
        check(code == 0, f"{name}: search failed: {log}")
        if code != 0:
            continue
        trials = int(re.search(r"DM grid: (\d+) trials", log)[1])
        batch = int(re.search(r"batches of up to (\d+)", log)[1])
        check((batch >= trials) == one_batch, f"{name}: {trials} DM trials, batches of {batch}")
        with open(f"{name}/candidate_0000.json") as f:
            top = json.load(f)
        par = top["params"]
        check(abs(par["period"] - PERIOD) < 1e-3, f"{name}: period {par['period']}")
        # 5 units of DM delay the bottom of the band by about one pulse width
        check(abs(par["dm"] - DM) < 5.0, f"{name}: DM {par['dm']}")
        # The candidate must be folded from the DM trial that it was found in
        for fname in sorted(glob.glob(f"{name}/candidate_*.json"))[:10]:
            with open(fname) as f:
                cand = json.load(f)
            snr, expected = profile_snr(cand), cand["params"]["snr"]
            check(abs(snr - expected) < 0.25 * expected,
                  f"{fname}: folded S/N {snr:.1f}, found with {expected:.1f}")

    # Without harmonic flagging, clusters are still ranked
    code, log = search("unflagged", ["psr.fil"], extra="harmonic_flagging = { enable = false }\n")
    check(code == 0, f"search without harmonic flagging failed: {log}")
    for name, flagged in (("one", True), ("unflagged", False)):
        with open(f"{name}/clusters.csv") as f:
            rows = list(csv.DictReader(f))
        check(any(row["rank"] != row["fundamental_rank"] for row in rows) == flagged,
              f"{name}: harmonics flagged: {not flagged}")
        check(sorted(int(row["rank"]) for row in rows) == list(range(len(rows))),
              f"{name}: clusters are not ranked")

    # dmt does not accept a grid with no other DM than zero
    code, log = search("zero", ["psr.fil"], dm_max=0.0)
    check(code == 0, f"DM 0 only: {log}")

    code, log = search("one", ["psr.fil"])
    check(code != 0 and "already holds results" in log, "old results were not refused")

    # Time series: good, truncated, with a NaN, and with no room for the results
    os.makedirs("presto")
    for dm in (0.0, 10.0):
        generate_data_presto("presto", f"DM{dm}", tobs=32.0, dm=dm)
    infs = ["presto/DM0.0.inf", "presto/DM10.0.inf"]
    code, log = search("presto_out", infs)
    check(code == 0, f"PRESTO search failed: {log}")

    def limit_file_size():
        resource.setrlimit(resource.RLIMIT_FSIZE, (100, 100))

    # restore_signals=False keeps SIGXFSZ ignored, so that writes fail as on a full disk
    code, log = search("full", infs, preexec_fn=limit_file_size, restore_signals=False)
    check(code != 0 and "cannot write" in log, "failed writes were not reported")

    data = np.fromfile("presto/DM10.0.dat", np.float32)
    data[1000] = np.nan
    data.tofile("presto/DM10.0.dat")
    code, log = search("nan", infs)
    check(code != 0 and "DM = 10.000" in log and "NaN" in log, "a NaN was not reported")

    data[:-1].tofile("presto/DM10.0.dat")
    code, log = search("short", infs)
    check(code != 0 and "Running search" not in log, "a short .dat was not refused at the start")

    with open("partial.tim", "wb") as f:
        f.write(sigproc_header(nchans=1, nbits=32, nifs=1, tsamp=TSAMP, tstart=60000.0))
        f.write(data[:30000].tobytes() + b"\0")
    with open("config.toml") as f:
        config = f.read()
    with open("tim.toml", "w") as f:
        f.write("data = { fmin = 1200.0, fmax = 1500.0, nchans = 32 }\n" + config)
    r = subprocess.run([args.origami, "search", "-c", "tim.toml", "-o", "tim", "partial.tim"],
                       capture_output=True, text=True)
    check(r.returncode != 0 and "partial sample" in r.stderr and "Running search" not in r.stderr,
          "a .tim that ends in a partial sample was not refused at the start")

    # Values of the wrong type are errors, not ignored or rounded
    for good, bad, message in (("[dmselect]", "data = { format = 5 }\n[dmselect]", "data.format"),
                               ("smin = 7.0", "smin = 7.0, polydeg = 2.5", "polydeg"),
                               ("bins_max = 260", "bins_max = 260, half_precision = 1",
                                "half_precision")):
        with open("bad.toml", "w") as f:
            f.write(config.replace(good, bad))
        r = subprocess.run([args.origami, "search", "-c", "bad.toml", "-o", "bad", "psr.fil"],
                           capture_output=True, text=True)
        check(r.returncode != 0 and message in r.stderr, f"{bad!r} was not refused")

    # A pure noise search still writes its (empty) tables
    np.random.default_rng(1).normal(size=data.size).astype(np.float32).tofile("presto/DM10.0.dat")
    code, log = search("noise", infs[1:])
    for name in ("peaks", "clusters", "candidates"):
        ok = os.path.exists(f"noise/{name}.csv")
        if ok:
            with open(f"noise/{name}.csv") as f:
                ok = not list(csv.reader(f))[1:]
        check(ok, f"noise: {name}.csv is not an empty table")

    for e in errors:
        print("FAILED:", e)
    if errors:
        sys.exit(f"{len(errors)} failures")
    print("All searches behave as expected")


if __name__ == "__main__":
    main()
