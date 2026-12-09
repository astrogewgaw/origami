#!/usr/bin/env python
"""
End-to-end parity of origami's pipeline with riptide's, on riptide's own test setup.

Generates riptide's fake pulsar data (numpy only), runs `origami search`, and compares
peaks.csv, clusters.csv and candidates.csv with the outputs of riptide's pipeline stored in
tests/data/reference/pipeline_{A,B}. Then applies the assertions of riptide's
test_pipeline.py, and checks that pure noise produces no candidates.
"""

import argparse
import csv
import glob
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "reference"))
from presto_generation import generate_fakepsr, generate_purenoise  # noqa: E402

# riptide's test_pipeline.py
SIGNAL_PERIOD = 1.0
PERIOD_TOLERANCE = 1.00e-4
EXPECTED_DM = 10.0
EXPECTED_WIDTH = 13
EXPECTED_SNR = 18.5
SNR_TOLERANCE = 0.15

INT_COLUMNS = {"width", "rank", "npeaks", "hfrac_num", "hfrac_denom", "fundamental_rank"}
RTOL = 1e-4


def read_csv(fname):
    with open(fname) as f:
        return list(csv.DictReader(f))


def compare(name, got_dir, ref_dir):
    ref_path = os.path.join(ref_dir, name)
    got_path = os.path.join(got_dir, name)
    ref, got = read_csv(ref_path), read_csv(got_path)
    errors = []
    if len(ref) != len(got):
        errors.append(f"{name}: {len(got)} rows, riptide has {len(ref)}")
        return errors
    for i, (r, g) in enumerate(zip(ref, got)):
        if set(r) != set(g):
            errors.append(f"{name}: columns {sorted(g)} != riptide's {sorted(r)}")
            return errors
        for col in r:
            a, b = float(g[col]), float(r[col])
            ok = a == b if col in INT_COLUMNS else abs(a - b) <= RTOL * max(abs(b), 1e-9)
            if not ok:
                errors.append(f"{name} row {i} '{col}': origami {g[col]}, riptide {r[col]}")
    return errors


def run(origami, config, files, outdir):
    os.makedirs(outdir, exist_ok=True)
    cmd = [origami, "--log-level", "warning", "search", "-c", config, "-o", outdir] + files
    subprocess.run(cmd, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--origami", required=True)
    p.add_argument("--config", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--workdir", required=True)
    args = p.parse_args()

    shutil.rmtree(args.workdir, ignore_errors=True)
    data = os.path.join(args.workdir, "data")
    out = os.path.join(args.workdir, "out")
    os.makedirs(data)
    generate_fakepsr(data)
    run(args.origami, args.config, sorted(glob.glob(f"{data}/*.inf")), out)

    errors = []
    for name in ("peaks.csv", "clusters.csv", "candidates.csv"):
        errors += compare(name, out, args.reference)

    # riptide's own assertions on the top candidate
    with open(os.path.join(out, "candidate_0000.json")) as f:
        top = json.load(f)["params"]
    if not abs(top["period"] - SIGNAL_PERIOD) < PERIOD_TOLERANCE:
        errors.append(f"top candidate period {top['period']}")
    if top["dm"] != EXPECTED_DM:
        errors.append(f"top candidate DM {top['dm']}")
    if top["width"] != EXPECTED_WIDTH:
        errors.append(f"top candidate width {top['width']}")
    if not abs(top["snr"] - EXPECTED_SNR) < SNR_TOLERANCE:
        errors.append(f"top candidate S/N {top['snr']}")

    # Pure noise: no candidates
    noise = os.path.join(args.workdir, "noise")
    noise_out = os.path.join(args.workdir, "noise_out")
    os.makedirs(noise)
    generate_purenoise(noise)
    run(args.origami, args.config, sorted(glob.glob(f"{noise}/*.inf")), noise_out)
    if glob.glob(f"{noise_out}/*.json"):
        errors.append("pure noise produced candidates")

    for e in errors[:50]:
        print("MISMATCH:", e)
    if errors:
        sys.exit(f"{len(errors)} mismatches with riptide")
    print("Pipeline outputs match riptide")


if __name__ == "__main__":
    main()
