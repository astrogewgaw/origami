<div style="font-family:JetBrainsMono Nerd Font">
<div align="center">
<h1>origami</h1>
A fast FFA search pipeline for slow pulsars.
</div>
<br/>

![License][license-badge]
![C++20][cpp-badge]

![Stars][stars-badge]
[![Issues][issues-badge]][issues]

[![Gitmoji][gitmoji-badge]][gitmoji]

<div align="justify">

<h2>What is this?</h2>

[**`origami`**][origami] is a fast search pipeline for slow pulsars, using the
Fast Folding Algorithm (FFA). It is a C++20 port of [**`riptide`**][riptide],
whose outputs it reproduces, and it can also search filterbank data directly,
by dedispersing it with [**`dmt`**][dmt]. It takes you from data to candidates
in a single process, with OpenMP threads across DM trials:

- dedispersion, via the FDMT (filterbank data only),
- dereddening and normalisation,
- FFA periodograms,
- peak detection,
- clustering of peaks across DM trials,
- harmonic flagging,
- candidate filtering,
- folding,
- `CSV` and `JSON` outputs.

It searches the following data formats, all of them read with
[**`priwo.cpp`**][priwo.cpp]:

- [**`PRESTO`**][presto] time series (`*.inf` + `*.dat`),
- [**`SIGPROC`**][sigproc] time series (`*.tim`),
- [**`SIGPROC`**][sigproc] filterbank (`*.fil`) files, with 1, 2, 4, 8, 16 or
  32 bits per sample.

`origami` is tested against `riptide`'s own outputs, both for each component
ported from it and for the pipeline as a whole. If you find a bug, or would
like to suggest a feature, feel free to open an [issue][issues].

<h2>Using it</h2>

| Command               | What it does                                       |
| --------------------- | -------------------------------------------------- |
| `origami search`      | Runs the entire pipeline, end to end.              |
| `origami periodogram` | Computes the FFA periodogram of one time series.   |

```bash
# Search dedispersed time series, with one file per DM trial.
origami search -c configs/example.toml -o outdir -j 8 *.inf

# Search a single filterbank file.
origami search -c configs/example.toml -o outdir observation.fil

# Compute the periodogram of a single time series.
origami periodogram series.inf --period-min 0.5 --period-max 4 --bins-min 480 --bins-max 520
```

The pipeline is configured with a `TOML` file, with the same sections and keys
as `riptide`'s `YAML` configuration, plus a `[dedispersion]` section for
filterbank data. See [`configs/example.toml`](configs/example.toml) for an
example. `origami search` writes the same outputs as `riptide`, into a directory
that must not hold the results of another search:

| File                  | Contents                                                                                 |
| --------------------- | ---------------------------------------------------------------------------------------- |
| `peaks.csv`           | Every peak found, in every DM trial.                                                     |
| `clusters.csv`        | Clusters of peaks, with their harmonic relations.                                        |
| `candidates.csv`      | The parameters of the final candidates.                                                  |
| `candidate_NNNN.json` | One per candidate: parameters, metadata, member peaks, folded sub-integrations, profile. |

`origami periodogram` writes `periods.npy`, `foldbins.npy`, `snrs.npy` and
`widths.npy`. It also reads `*.npy` time series, if you give it `--tsamp`.

A few things to keep in mind:

- The DM trials to search are selected from the input files as `riptide` does.
- A `*.dat` file must have as many samples as its `*.inf` file says, and a
  `*.tim` file must not end in a partial sample. Either is an error, found
  before the search starts. NaN or infinite samples are errors too.
- `peaks.csv` is written as soon as the search is done, so that it survives a
  failure in the later steps.
- Periodograms are computed in half precision, as in `riptide`. It is faster,
  above all with many threads, for S/N errors of about 0.02 (bright signals lose
  about 0.2% of theirs). Set `half_precision = false` in `ffa_search`, or give
  `origami periodogram` the option `--no-half-precision`, for single precision.
  This is always used on CPUs without the F16C instructions, and if
  `ORIGAMI_NATIVE` is off.
- Set `enable = false` in `[harmonic_flagging]` to skip it, if you have very many
  clusters.
- `*.tim` files do not have the band in them, so give `fmin`, `fmax` and `nchans`
  in the `[data]` section of the configuration.
- Filterbank data is first time-scrunched to the resolution the search ranges
  need, then dedispersed over a DM grid from `dmt`'s S/N-loss rule. Long files
  are dedispersed in batches of DM trials that fit in `max_memory_gb`. Reading
  the file takes up to about 200 MB more, and each thread also holds the time
  series that it is working on.

It differs from `riptide` in a few ways:

- The configuration is in `TOML`, not `YAML`.
- Candidate plots are not produced.
- The `CSV` files are written even if nothing is found, with only a header.
- Filterbank input, dedispersion, and the batching of DM trials are new.
- The exact running median keeps a sorted window, rather than running a
  quickselect on every sample. The results are identical, and it is about 5x
  faster.

<h2>Installing</h2>

You need CMake ≥ 3.18, GCC ≥ 13 (for C++20, with `<format>`), OpenMP, and
[**`FFTW3`**][fftw] in single precision (for `dmt`). All other dependencies are
fetched by [**`CPM.cmake`**][cpm] when you configure the build.

```bash
cmake -S . -B build
cmake --build build -j
cmake --install build --prefix ~/.local
```

| Option                | Default | What it does                              |
| --------------------- | ------- | ----------------------------------------- |
| `ORIGAMI_NATIVE`      | `ON`    | Compiles with `-march=native`.            |
| `ORIGAMI_BUILD_TESTS` | `ON`    | Builds the tests.                         |
| `ORIGAMI_BUILD_BENCH` | `ON`    | Builds the kernel benchmarks.             |
| `ENABLE_LTO`          | `OFF`   | Enables link-time optimisation.           |

The build type is `Release`, unless you set `CMAKE_BUILD_TYPE`. With
`ORIGAMI_NATIVE`, the binary may not run on a machine with an older CPU
than the one it was built on. The tests and benchmarks are built by default
only when `origami` is the top-level project.

<h2>Developing</h2>

The core code is a static library, `liborigami`: its headers are in
`include/origami`, and its sources in `src`. The tests use
[**`Catch2`**][catch2], and the pipeline tests need Python with `numpy`. With
these in a [**`micromamba`**][micromamba] environment named `origami`:

```bash
# Run the tests.
micromamba run -n origami ctest --test-dir build

# Regenerate the reference outputs (needs riptide 0.4.0).
micromamba run -n origami python tests/reference/gen_reference.py

# Benchmark against riptide, and write the results to bench/results.md.
micromamba run -n origami python bench/bench_riptide.py --build build
```

The `SIGPROC` reader is tested with `riptide`'s fixtures, and with synthetic
filterbanks from `tests/reference/make_fil.py`. `tests/filterbank_search.py`
searches a synthetic filterbank end to end, and checks that bad inputs and
failed writes are reported.

The code follows the [**Google C++ Style Guide**][style]. With `clang-format`,
`clang-tidy` and `cpplint` installed:

```bash
files=$(git ls-files 'include/*.h' 'src/*.cc' 'tests/*.h' 'tests/*.cc' 'bench/*.cc')
echo "$files" | xargs clang-format -i
echo "$files" | grep '\.cc$' | xargs clang-tidy --quiet -p build
echo "$files" | xargs cpplint --quiet
```

It departs from the guide, on purpose, in these ways:

- **Exceptions** report errors, as they do in `priwo.cpp`, `toml++` and `CLI11`.
- **`<filesystem>`** is used, since `priwo.cpp`'s functions take its paths.
- **`size_t`** is used for sizes and indices, as in the standard library.
- **OpenMP** pragmas are used, but only inside `include/origami/parallel.h`.
  Other compiler extensions are wrapped in `include/origami/port.h`.

<br/>

</div>
</div>

[fftw]: https://www.fftw.org
[gitmoji]: https://gitmoji.dev
[dmt]: https://github.com/pravirkr/dmt
[sigproc]: https://sigproc.sourceforge.net
[catch2]: https://github.com/catchorg/Catch2
[cpm]: https://github.com/cpm-cmake/CPM.cmake
[presto]: https://github.com/scottransom/presto
[riptide]: https://github.com/v-morello/riptide
[micromamba]: https://mamba.readthedocs.io
[origami]: https://github.com/astrogewgaw/origami
[priwo.cpp]: https://github.com/astrogewgaw/priwo.cpp
[issues]: https://github.com/astrogewgaw/origami/issues
[style]: https://google.github.io/styleguide/cppguide.html
[cpp-badge]: https://img.shields.io/badge/C%2B%2B-20-00599C?style=for-the-badge&logo=cplusplus
[stars-badge]: https://img.shields.io/github/stars/astrogewgaw/origami?style=for-the-badge
[issues-badge]: https://img.shields.io/github/issues/astrogewgaw/origami?style=for-the-badge
[license-badge]: https://img.shields.io/github/license/astrogewgaw/origami?style=for-the-badge
[gitmoji-badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
