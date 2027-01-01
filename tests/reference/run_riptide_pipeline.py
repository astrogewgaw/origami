#!/usr/bin/env python
"""
Run riptide's pipeline on riptide's own fake pulsar test setup, and store its CSV outputs as
references for origami's pipeline parity tests (tests/data/reference/pipeline_{A,B}/).

    micromamba run -n origami python tests/reference/run_riptide_pipeline.py
"""

import glob
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)

import yaml  # noqa: E402

from presto_generation import generate_fakepsr  # noqa: E402
from riptide.pipeline.pipeline import get_parser, run_program  # noqa: E402

RIPTIDE_CONFIGS = os.environ.get("RIPTIDE_TESTS", None)


def main():
    if not RIPTIDE_CONFIGS:
        sys.exit("Set RIPTIDE_TESTS to riptide's tests/ directory (for pipeline_config_*.yml)")
    for cfg in ("A", "B"):
        outref = os.path.join(HERE, "..", "data", "reference", f"pipeline_{cfg}")
        os.makedirs(outref, exist_ok=True)
        with tempfile.TemporaryDirectory() as tmp:
            generate_fakepsr(tmp)
            # Single precision, for a strict comparison: parity_test.cc tests half precision
            with open(os.path.join(RIPTIDE_CONFIGS, f"pipeline_config_{cfg}.yml")) as f:
                config = yaml.safe_load(f)
            for rng in config["ranges"]:
                rng["ffa_search"]["half_precision"] = False
            conf = os.path.join(tmp, "config.yml")
            with open(conf, "w") as f:
                yaml.safe_dump(config, f)
            files = sorted(glob.glob(f"{tmp}/*.inf"))
            args = get_parser().parse_args(["--config", conf, "--outdir", tmp, "--log-level",
                                            "WARNING"] + files)
            run_program(args)
            for name in ("peaks.csv", "clusters.csv", "candidates.csv"):
                shutil.copy(os.path.join(tmp, name), outref)
        print(f"Config {cfg}: references written to {os.path.realpath(outref)}")


if __name__ == "__main__":
    main()
