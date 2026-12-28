#!/usr/bin/env python
"""
Benchmark origami against riptide, and write the results to bench/results.md.

    micromamba run -n origami python bench/bench_riptide.py --build build [--threads N]

Kernel level: the same inputs go through riptide's functions (timed in-process, Python call
overhead included) and through origami's kernels (timed in-process by origami_bench).
Pipeline level: riptide's `rffa` and `origami search` on riptide's fake pulsar PRESTO setup,
replicated to many DM trials, timed with hyperfine if installed (else repeated runs).
"""

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tests", "reference"))
from presto_generation import generate_data_presto, generate_signal  # noqa: E402

TSAMP = 256e-6
RANGES = [  # config A
    dict(period_min=0.5, period_max=4.0, bins_min=480, bins_max=520),
    dict(period_min=4.0, period_max=120.0, bins_min=960, bins_max=1040),
]

RIPTIDE_CONFIG = """
processes: {processes}
data: {{format: presto, fmin: , fmax: , nchans: }}
dmselect: {{min: 0.0, max: 1000.0, dmsinb_max: }}
dereddening: {{rmed_width: 5.0, rmed_minpts: 101}}
ranges:
  - name: medium
    ffa_search: {{period_min: 0.5, period_max: 4.0, bins_min: 480, bins_max: 520, wtsp: 1.5}}
    find_peaks: {{smin: 7.0}}
    candidates: {{bins: 512, subints: 32}}
  - name: long
    ffa_search: {{period_min: 4.0, period_max: 120.0, bins_min: 960, bins_max: 1040, wtsp: 1.5}}
    find_peaks: {{smin: 7.0}}
    candidates: {{bins: 1024, subints: 32}}
clustering: {{radius: 0.2}}
harmonic_flagging: {{denom_max: 100, phase_distance_max: 1.0, dm_distance_max: 3.0, snr_distance_max: 3.0}}
candidate_filters: {{dm_min: , snr_min: , remove_harmonics: False, max_number: }}
plot_candidates: False
"""


def summary(times):
    return statistics.median(times), min(times), max(times)


def time_python(fn, repeats):
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t0)
    return times


def time_origami(bench, kernel, fname, repeats, threads=1):
    out = subprocess.run([bench, kernel, fname, str(TSAMP), str(repeats), str(threads)],
                         check=True, capture_output=True, text=True).stdout
    return json.loads(out)["times"]


def kernel_benchmarks(bench, tmp, repeats, threads):
    import riptide
    from riptide import TimeSeries, ffa2, ffa_search, find_peaks, running_median

    rows = []

    def add(name, rt, og, rt_threads=None, og_threads=None):
        rm, og_m = statistics.median(rt), statistics.median(og)
        rows.append((name, rm, og_m, rm / og_m))
        if og_threads is not None:
            rm, om = statistics.median(rt_threads), statistics.median(og_threads)
            rows.append((f"{name}, {threads} threads", rm, om, rm / om))

    # FFA transform of a single block
    for m, p in [(256, 512), (2048, 1024)]:
        x = np.random.default_rng(0).normal(size=(m, p)).astype(np.float32)
        f = os.path.join(tmp, f"ffa_{m}x{p}.npy")
        np.save(f, x)
        add(f"ffa_transform {m}x{p}", time_python(lambda: ffa2(x), repeats),
            time_origami(bench, "ffa", f, repeats))

    # Running median, 101-point window
    x = np.random.default_rng(1).normal(size=1_000_000).astype(np.float32)
    f = os.path.join(tmp, "rmed.npy")
    np.save(f, x)
    add("running_median 1e6 samples, w=101", time_python(lambda: running_median(x, 101), repeats),
        time_origami(bench, "running_median", f, repeats))

    for tobs in (128.0, 1024.0, 4096.0):
        np.random.seed(0)
        n = int(round(tobs / TSAMP))
        data = generate_signal(n, 1.0 / TSAMP, ducy=0.02, amplitude=20.0).astype(np.float32)
        f = os.path.join(tmp, f"series_{int(tobs)}.npy")
        np.save(f, data)
        ts = TimeSeries.from_numpy_array(data, tsamp=TSAMP).normalise()
        nrep = repeats if tobs < 2000 else max(1, repeats // 3)

        def rt_pgram(num_threads=1):
            for rng in RANGES:
                ffa_search(ts, deredden=False, already_normalised=True,
                           num_threads=num_threads, **rng)

        add(f"periodogram (config A ranges), tobs={tobs:.0f} s", time_python(rt_pgram, nrep),
            time_origami(bench, "periodogram", f, nrep),
            time_python(lambda: rt_pgram(threads), nrep) if threads > 1 else None,
            time_origami(bench, "periodogram", f, nrep, threads) if threads > 1 else None)

        def rt_search():
            t = TimeSeries.from_numpy_array(data, tsamp=TSAMP)
            t = t.deredden(5.0, minpts=101).normalise()
            for rng in RANGES:
                _, pg = ffa_search(t, deredden=False, already_normalised=True, num_threads=1,
                                   **rng)
                find_peaks(pg, smin=7.0)

        add(f"single-DM search (deredden + periodogram + peaks), tobs={tobs:.0f} s",
            time_python(rt_search, nrep), time_origami(bench, "search", f, nrep))
    return rows, riptide.__version__


def pipeline_benchmarks(origami, tmp, ndms_list, threads_list, runs):
    rows = []
    hyperfine = shutil.which("hyperfine")
    rffa = shutil.which("rffa")
    if not rffa:
        print("rffa not found: skipping pipeline benchmarks")
        return rows
    for ndms in ndms_list:
        data = os.path.join(tmp, f"dms_{ndms}")
        os.makedirs(data, exist_ok=True)
        for i in range(ndms):
            # Widely spaced DMs so that riptide's DM selection keeps all of them
            generate_data_presto(data, f"fake_DM{10.0 * i:.3f}", dm=10.0 * i, amplitude=15.0,
                                 ducy=0.03)
        files = " ".join(sorted(os.path.join(data, f) for f in os.listdir(data) if f.endswith(".inf")))
        for threads in threads_list:
            yml = os.path.join(tmp, f"riptide_{threads}.yml")
            with open(yml, "w") as f:
                f.write(RIPTIDE_CONFIG.format(processes=threads))
            toml = os.path.join(HERE, "..", "tests", "data", "config_A.toml")
            out_r = os.path.join(tmp, "out_riptide")
            out_o = os.path.join(tmp, "out_origami")
            os.makedirs(out_r, exist_ok=True)
            cmd_r = f"{rffa} --config {yml} --outdir {out_r} --log-level WARNING {files}"
            cmd_o = (f"{origami} --log-level warning search -c {toml} -o {out_o} -j {threads} "
                     f"{files}")
            res = {}
            # origami refuses to write over the results of a previous run: remove them each time
            if hyperfine:
                jf = os.path.join(tmp, "hf.json")
                subprocess.run([hyperfine, "--runs", str(runs), "--warmup", "1", "--prepare",
                                f"rm -rf {out_o}", "--export-json", jf, "-n", "riptide", cmd_r,
                                "-n", "origami", cmd_o],
                               check=True, capture_output=True)
                with open(jf) as f:
                    for r in json.load(f)["results"]:
                        key = r.get("name", r["command"])
                        if "times" in r:  # hyperfine 1.x
                            res[key] = r["times"]
                        else:  # hyperfine 2.x
                            res[key] = [m["time_wall_clock"]["value"] for m in r["measurements"]]
            else:
                for name, cmd in (("riptide", cmd_r), ("origami", cmd_o)):
                    res[name] = time_python(lambda: (shutil.rmtree(out_o, ignore_errors=True),
                                                     subprocess.run(cmd, shell=True, check=True,
                                                                    capture_output=True)), runs)
            rm, om = statistics.median(res["riptide"]), statistics.median(res["origami"])
            rows.append((f"pipeline, {ndms} DM trials x 128 s, {threads} thread(s)", rm, om, rm / om))
            print(rows[-1])
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", default=os.path.join(HERE, "..", "build"))
    p.add_argument("--threads", type=int, default=os.cpu_count())
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--runs", type=int, default=3)
    p.add_argument("--ndms", type=int, nargs="+", default=[32, 256])
    args = p.parse_args()

    bench = os.path.join(args.build, "bench", "origami_bench")
    origami = os.path.join(args.build, "origami")
    with tempfile.TemporaryDirectory() as tmp:
        krows, version = kernel_benchmarks(bench, tmp, args.repeats, args.threads)
        for r in krows:
            print(r)
        prows = pipeline_benchmarks(origami, tmp, args.ndms, sorted({1, args.threads}), args.runs)

    lscpu = subprocess.run(["lscpu"], capture_output=True, text=True).stdout
    cpu = next((line.split(":", 1)[1].strip() for line in lscpu.splitlines()
                if line.startswith("Model name")), "unknown")
    with open(os.path.join(HERE, "results.md"), "w") as f:
        f.write("# origami vs riptide\n\n")
        f.write(f"- riptide {version}; CPU: {cpu}, {os.cpu_count()} logical cores\n")
        f.write(f"- Median of {args.repeats} repeats (kernels, in-process) and {args.runs} runs "
                "(pipelines, end-to-end wall clock)\n")
        f.write("- Generated by `bench/bench_riptide.py`\n\n")
        f.write("| Benchmark | riptide (s) | origami (s) | Speed-up |\n|---|---:|---:|---:|\n")
        for name, r, o, s in krows + prows:
            f.write(f"| {name} | {r:.4f} | {o:.4f} | {s:.1f}x |\n")
    print(f"Results written to {os.path.join(HERE, 'results.md')}")


if __name__ == "__main__":
    main()
