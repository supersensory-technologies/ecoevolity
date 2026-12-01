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
replaces `CMAKE_CXX_FLAGS`. The same recipe builds v1.1.2, so that a build of
this code can be compared with the v1.1.2 release; the usage text of the
script says more.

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
(the parent commit, or the upstream `v1.1.2` tag: a plain v1.1.2 build is not
bit-identical on arm64, where the compiler fuses multiplies and adds, so build
both with `CXX="g++ -ffp-contract=off"`), and give the script both executables:

    dev-tools/test-checkpoint-resume.sh path/to/build/src/ecoevolity/phycoeval path/to/v1.1.2-build/src/ecoevolity/phycoeval

The script needs `perl` (to start background runs with `SIGINT` set explicitly,
so that it gives the same result however it was started, e.g., from a job that
ignores `SIGINT`),
takes a few minutes, and exits with a non-zero status if any check
fails. The same behavior is also covered by `test_checkpoint.cpp` in the unit
test suite.
