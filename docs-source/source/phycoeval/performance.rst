|phyco_logo_long|

.. _phycoperformance:

#################################
Speed, Memory and Reproducibility
#################################

Nearly all of a |phyco|_ run is spent in the likelihood. Measured with these
changes applied to v1.1.2 (before the SubtreePruneRegraftRevJumpSampler move
was added) on 16-core x86-64 Linux, gcc 12 with AVX-512 kernels, the speed-up
over v1.1.2 was 27x at one thread and 18x at eight on a synthetic data set of
8 populations, 396 site patterns and up to 48 alleles (60 generations); across
two benchmarks
it ranged from 17x to 27x. With the ``generic`` kernel (the CPU's baseline
vectors: SSE2 or NEON) the 48-allele case gave 15x at one thread and 11x at
eight; the 99-allele case gave 8.7x and 7.2x respectively (AVX-512: 22x and
17x). These are measurements, not promises for other data or machines.
``ecoevolity`` was 7.2x as fast at one thread and 4.7x at four on a
three-comparison analysis.

**Memory.** On that data set v1.1.2 needs 14 MB and this needs 46 MB
with one thread and 54 MB with eight: a cache of branch partials shared by
all threads (32 MiB at most) and up to 16 MiB of partials per thread. It grows
with the threads and the largest number of alleles in a pattern, not with the
length of the run.

**Threads.** The site patterns are divided among the threads and the partial
sums are added in a fixed order, so a run does not depend on how fast any
thread was, but its last bits depend on the number of threads: use the same
number to resume or to compare runs. |phyco|_ keeps its worker threads between
generations; ``ecoevolity`` starts its threads for each likelihood, as before.

**Kernels.** The matrix exponential and the merge of branch partials run
through vector kernels when the compiler is GCC 7 or later, Clang 7 or later,
or Apple Clang 17 (Xcode 16.3) or later. Older versions of these, and any other
compiler, build the ``scalar`` kernel only, which does the same arithmetic one
value at a time; the other speed-ups remain. On x86-64 the ``avx2`` and
``avx512`` kernels are chosen at run time when the CPU has them, otherwise
``generic``. To see which kernel a build runs, set ``ECOEVOLITY_KERNEL`` to
``generic`` (or ``avx2``, ``avx512``, ``scalar``) with ``--dry-run`` when
starting |phyco|_: it
prints ``Kernel: generic (set by ECOEVOLITY_KERNEL)``, or stops with an error
if the build or CPU does not have that kernel, as a scalar-only build does not
have ``generic``. Without the variable |phyco|_ takes the widest kernel the
CPU runs and does not say which.

.. _phycorepro:

Reproducibility
===============

Logs are reproducible with the same arithmetic and number of threads. The
C library's math functions can differ between systems and CPU variants.
The speed-ups do not change the arithmetic: a build without fused
multiply-adds writes the logs of the code before them built the same way. This
was checked against v1.1.2 on Linux x86-64 (GCC 7, 8, 11, 12, 13 and 14; Clang
7 and 11), Linux arm64 (GCC 7, 8, 11, 12 and 13; Clang 11) and macOS (Apple
Clang 21; arm64, and x86-64 under Rosetta 2, which reported no AVX here, so
only ``scalar`` and ``generic`` ran).
Build that way with
``CXX="g++ -ffp-contract=off" ./build.sh ...`` (the flag has to go in ``CXX``,
because ``CMakeLists.txt`` replaces ``CMAKE_CXX_FLAGS``) and compare logs with
``dev-tools/compare-logs.sh``. A default build

*   on x86-64 writes the logs of the default build of the code before the
    speed-ups (checked against v1.1.2 on Linux and, under Rosetta 2, on macOS);
*   on arm64 fuses multiplies and adds, as earlier versions did, so its last
    bits, and after some hundreds of generations its chain, differ from those
    of the code before the speed-ups (the model and the statistics are the
    same).

Resume requires matching version, settings and arithmetic probes (see
:ref:`phycocheckpoint`). ``ECOEVOLITY_KERNEL`` also selects a kernel for
testing. Default arm64 scalar/vector kernels can differ within one build;
resume refuses when their probes differ. Matching probes are not proof of
identical arithmetic on untested inputs or machines.
