This directory contains some tools to aid in developing and testing the
ecoevolity code. Most users of ecoevolity can safely ignore this directory.

# Running the ecoevolity test suite on a cluster

I was having issues building the test suite on the compute nodes of our cluster
(bus errors despite the build working under an identical environment on the
head node).

I created the scripts in this directory to make testing more cluster-friendly.
To use them:

1.  Run the `prep-tests.sh` script on the head node. It will simply build the
    executable for the ecoevolity test suite; this runs quickly without using
    much comp resources.

    If it is run without any arguments, the script will build the ecoevolity
    tests in `../test-suite-build`. If arguments are given, the first arg is
    used as the directory where the tests are built.

    This script will also write the location of the test-suite executable to a
    file `./env-test-location.sh`. The next script will use this info.

    Before building the tests, the script will source some files if they exist:

    -   `modules-to-load.sh`: This file is meant to hold cluster-specific
        module loading commands. But, I suppose it can contain any environment
        setup.

    -   `../dependencies/env-*.sh`: The `../dependencies` dir has a few scripts
        for downloading and building some of ecoevolity's dependencies, and
        storing their locations in `env-*.sh` files. Most of these dependencies
        are bundled with ecoevolity, but building them with the scripts in the
        `dependencies` directory will allow the `prep-tests.sh` script to build
        the test suite much faster, because it doesn't have to build the
        bundled dependency code. So, if you are going to be running the tests
        regularly, it's nice to have the dependencies pre-built to save some
        time.

2.  Submit the `\.run-tests.sh` script to your job scheduler to run on a
    compute node. E.g.,

        sbatch -p -N 1 -n 1 -t 150:00:00 run-tests.sh

    The `run-tests.sh` will run the ecoevolity test suite executable built by
    `prep-tests.sh`. It gets the location of the executable from the
    `env-test-location.sh` file written by the `prept-tests.sh` script.

    Before running the tests it will source all of the same files as
    `prep-tests.sh` to make sure any libraries dynamically linked to test-suite
    executable can be found.

# Comparing the logs of two phycoeval builds

`compare-logs.sh REF NEW` runs two phycoeval executables on the synthetic
configs in `../test/data` with the same seed, at 1, 4 and 8 threads, and
checks that the state, tree and operator logs of each pair of runs are
byte-identical. The logs of one build are reproducible on one operating system
at one thread count; they are not meant to match between operating systems
(the C library's `log` and `exp` differ), so only builds made on the same
machine with the same compiler are compared.

Build both executables with `CXX="g++ -ffp-contract=off"` (or another
compiler), so that nothing is fused into a multiply-add. Without it the
compiler fuses multiplies and adds differently in code that has been
reorganised or vectorised, and two commits that do the same arithmetic still
differ in the last bits. The flag has to go in `CXX`, because `CMakeLists.txt`
replaces `CMAKE_CXX_FLAGS`. The same recipe builds the commit the series starts
from, so that a build of this code can be compared with the code before it; the
usage text of the script says more.

# Testing phycoeval checkpointing and resuming

The `test-checkpoint-resume.sh` script is an end-to-end test of phycoeval's
`--checkpoint-every` and `--resume` options. It uses the
synthetic data and config in `../test/data` (`config-checkpoint-resume.yml`).
It checks that, for a fixed seed, the state, tree, and operator logs of

-   an uninterrupted run,
-   a run stopped with `SIGTERM` (and again with `SIGINT`) and resumed,
-   a run killed with `SIGKILL` after a periodic checkpoint and resumed, and
-   a run with checkpointing that is sent a `SIGINT` it was started ignoring
    (and so finishes)

are byte-identical, and (optionally) that a run without the new options is
byte-identical to the output of a build without the checkpoint code. It also
checks that a checkpoint interval of less than one sample is refused, that a
`SIGTERM` that arrives twice in a row (as from GNU `timeout`) stops the run
once, with a checkpoint, instead of forcing an exit, that a checkpoint of each
vector kernel resumes (an x86-64 build's kernels all resume each other's), and,
on Linux x86-64, that a checkpoint is refused when glibc's FMA or baseline
versions of `log`, `exp` and `pow` differ. To compare with a build
without the checkpoint options, build that code in a separate build directory
(the parent commit; build both with `CXX="g++ -ffp-contract=off"`, since a
plain build on arm64 fuses multiplies and adds), and give the script both
executables:

    dev-tools/test-checkpoint-resume.sh path/to/build/src/ecoevolity/phycoeval path/to/parent-build/src/ecoevolity/phycoeval

The script needs `perl` (to start background runs with `SIGINT` set explicitly,
so that it gives the same result however it was started, e.g., from a job that
ignores `SIGINT`),
takes a few minutes, and exits with a non-zero status if any check
fails. The same behavior is also covered by `test_checkpoint.cpp` in the unit
test suite.

# Checking a commit

Each commit of this series is meant to change what it says and
nothing else, so that a bug found later can be traced to one commit.
`check-commit.sh` is the check every commit passes:

    dev-tools/check-commit.sh [-s] [-n] [COMMIT]

It exports the tree of `COMMIT` (default `HEAD`) with `git archive`, adding the
files of each submodule at the commit it is pinned to (run
`git submodule update --init` once), and from a clean build of exactly that
tree:

1.  builds and runs the whole unit test suite (Debug, with threads);
2.  builds phycoeval (Release, with threads) for the commit and for its parent,
    and runs `compare-logs.sh` on the two (above);
3.  if the commit has `dev-tools/test-checkpoint-resume.sh`, runs it (above).

Builds and results are kept per source tree in `$CHECK_DIR` (default
`${TMPDIR:-/tmp}/ecoevolity-check`), so a tree that has passed a step is not checked for
it again. Use `-s` to skip the unit test suite and `-n` to skip the comparison
with the parent (for a commit that is meant to change the logs). To check
a whole series, from a copy of the script outside the tree if the series
starts before the script does:

    git rebase -x 'dev-tools/check-commit.sh' BASE

Every build the check makes is configured with `CXX="$CXX -ffp-contract=off"`
(`CXX` defaults to `c++`); see "Comparing the logs of two phycoeval builds"
above for why.

Linux builds with the strict compiler flags the `CMakeLists.txt` uses when
NCL and yaml-cpp are not bundled (`-Werror -Wstrict-overflow=2 -Wcast-qual`
and the rest) need those libraries installed, and the options
`-DFORCE_BUNDLED_NCL=OFF -DFORCE_BUNDLED_YAML_CPP=OFF`.

# Benchmark data and profiling

`bench/make-benchmark.sh` simulates a synthetic data set of a chosen size
(populations, characters, gene copies, with missing data) with simphycoeval,
from a seed, and writes a phycoeval config for it. It is how the benchmarks
of the "Speed, Memory and Reproducibility" page of the phycoeval
documentation were made, so that they can be repeated on other data and
machines. The data in `../test/data/species-8-genomes-6-chars-450-missing-simulated.yml`
was made by it.

`profile/profile-phycoeval.sh COMMIT DATA_DIR CONFIG OUT_DIR` builds one
commit of this repository in a container with the release recipe and profiles a
short run of phycoeval with Linux `perf`; see the script for what it writes.
It needs Docker on a Linux x86-64 host.

# Finding arguments for the arithmetic fingerprint

`find-libm-pins.c` finds arguments of `log`, `exp` and `pow` for which the C
library's results depend on the CPU (glibc takes an FMA or a baseline version
at run time), as pinned in `get_arithmetic_fingerprint()` in
`../src/ecoevolity/likelihood.cpp`. The comment at the top of the file says how
to dump the results of a fixed scan with and without the CPU's features
(`GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F`), once per C library
version, and pick hits that differ in all of them, spread over the scan.

# GPU benchmark of the matrix exponential

`gpu-bench/` holds a CUDA program that does phycoeval's per-branch matrix
exponential (12 structured complex solves per pattern and the sum of their
results) in FP64 on an NVIDIA GPU and compares it with ecoevolity's own CPU
code; `gpu-bench/run.sh` builds and runs it (it needs `nvcc` and a GPU, and
CMake never builds it). It was written to find out whether moving that step
to a GPU would speed up a likelihood calculation. The results, on a consumer
GPU (CUDA 13.4) against one core of a 16-core x86-64 CPU, for 45
allele counts up to 45 and about 480 site patterns:

-   The GPU result is bit-identical to the CPU's when built with
    `--fmad=false`, which the script does; with fused multiply-adds the
    absolute error is below 4.4e-15.
-   One matrix exponential at 45 alleles (1080 states) for all patterns: CPU
    one thread 102 ms; GPU 3.0 ms in the kernels, 3.4 ms with both copies. A
    launch with a synchronisation costs 4.7 microseconds.
-   For this step over all 88 branches of a tree with 45 leaves: a balanced
    tree takes 132 ms on one CPU thread (16.5 ms ideal on 8) against 5.6 ms on
    the GPU with a copy per branch (3.9 ms for the kernels alone); a
    caterpillar tree 1535 ms (192 ms on 8) against 51 ms (44 ms).

That is about 3 to 4 times faster than eight CPU threads at best, while using
5,724 GPU threads (12 poles times the patterns), a small fraction of the card.
The CPU figures were measured with the code before the solves were shared
between patterns and the conjugate poles were taken from their partners (this
series solves six poles, not twelve), which has since made the CPU side
faster.

It was not pursued. The matrix exponential is one part of a likelihood: the
merge of children's partials and the sum over patterns would have to move to
the GPU too, or the partials be copied across for every branch, and the gain
that was left once the CPU code had been made faster did not justify a CUDA
dependency in a program users build from source.
