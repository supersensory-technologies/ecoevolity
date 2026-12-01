|phyco_logo_long|

.. _phycocheckpoint:

##########################
Stopping and Resuming Runs
##########################

.. contents::
    :local:
    :depth: 2

Long |phyco|_ analyses can take days.
If a run is interrupted (e.g., you press ``Ctrl-C``, the machine is rebooted for
an update, or the job is killed), you do not have to start over.
When you turn on checkpointing, |phyco|_ periodically saves everything it needs
to continue the MCMC chain to a *checkpoint file*, and you can resume the run
from the checkpoint later.

**A resumed run is not just similar to an uninterrupted run; it is the same
run.**
The state, tree, and operator logs of a run that was stopped and resumed
(any number of times) are byte-for-byte identical to the logs of the same
analysis (same config file, data, and seed) that was never interrupted.

Checkpointing is off by default.
If you do not use the options below, |phyco|_ behaves as before.
Its output is also the same as that of the code before the checkpoint options
and the faster likelihood were added: on x86-64 with the default build, and on
Linux and macOS when both are built without fused multiply-adds; a default
arm64 build fuses them, which changes the last bits
of the numbers and, after some hundreds of generations, the chain (see
:ref:`Reproducibility <phycorepro>`).


*****************************
Turning on checkpointing
*****************************

Add ``--checkpoint-every`` to your usual command::

    phycoeval --seed 12345 --checkpoint-every 100 phycoeval-config.yml

``--checkpoint-every N``
    Turn on checkpointing, and write a checkpoint every ``N`` samples (``N``
    is 1 or more; a sample is logged every ``sample_frequency`` generations,
    from the ``mcmc_settings`` of your config file).
    A checkpoint is written right after the sample of that generation is
    logged.

The checkpoint is written to a file next to the log files, named like the
log files but with ``checkpoint`` in place of ``state``, ``trees``, and
``operator``; for example, the checkpoint of a run of
``phycoeval-config.yml`` is ``phycoeval-config-checkpoint-run-1.txt``
(and ``--prefix`` is added to the name as it is for the log files).
The file is replaced atomically, so there is always a complete, valid
checkpoint on disk, even if the machine loses power while a new one is being
written.
Before a checkpoint is written, all the log files are flushed and synced to
disk, and if any of them could not be written (a full disk, say) the run stops
with an error instead of writing a checkpoint of a log that is missing samples.
The logs are checked again when the run reaches the end, before its last
checkpoint is deleted: if one could not be written, flushed, synced or closed
the run stops with an error and the checkpoint is kept, so that you can make
room and resume.
While a checkpointed run is going it holds a lock on a file next to the
checkpoint (the checkpoint's name with ``.lock`` added), which a run that
finishes or stops on a signal removes (see "Limits" for what the lock can and
cannot do).
When the run finishes, the checkpoint file is deleted. A run resumed from a
copy of a checkpoint goes on with the checkpoint named for its logs (as above),
not the copy, and deletes that one.

.. note::

    A checkpoint is all you need to continue; you do **not** have to stop the
    run cleanly.
    If the run is killed (even with ``kill -9``) or the machine crashes, the
    most recent checkpoint is still valid.


*****************
Stopping a run
*****************

If checkpointing is on, |phyco|_ stops cleanly when it receives ``SIGINT``
(``Ctrl-C``), ``SIGTERM`` (the default signal of ``kill``, and what a system
sends when it shuts down or reboots), or ``SIGHUP``.
A signal that was already being ignored when |phyco|_ started stays ignored:
for example, ``SIGHUP`` under ``nohup``, or ``SIGINT`` for a run that a
script started in the background with ``&``.
It then

1.  finishes the generation it is in,
2.  writes a checkpoint,
3.  flushes all the log files, and
4.  prints a message that tells you how to resume the run and exits with
    status **75**.

If you send a second signal while it is doing this, |phyco|_ exits
immediately, with status **76**, without writing anything new.
The previous checkpoint is still valid.
A signal that repeats within a second of the first is ignored, not counted as
a second: tools that stop a command by signalling it and then its whole
process group (GNU ``timeout`` does) deliver the signal twice in a row, and
that is one request to stop.

If checkpointing is not turned on, signals are not intercepted, and they stop
|phyco|_ the way they always have.

The exit statuses of |phyco|_ are:

====== ===============================================================
Status Meaning
====== ===============================================================
0      The run finished (or ``--dry-run``).
1      The run was refused or failed with an error (a checkpoint that
       exists is kept).
75     The run was stopped by a signal after writing a checkpoint, and
       can be resumed with ``--resume``.
76     A second signal, over a second after the first, forced |phyco|_
       to exit immediately; the last
       checkpoint written is still valid.
====== ===============================================================

Any other non-zero status (or termination by a signal) means an error.


*****************
Resuming a run
*****************

To continue a run, go to the directory you started it from, repeat the
command you used to start it, and add ``--resume`` with the path to the
checkpoint file::

    phycoeval --seed 12345 --checkpoint-every 100 \
        --resume phycoeval-config-checkpoint-run-1.txt \
        phycoeval-config.yml

(When |phyco|_ stops, it prints this command for you.)
|phyco|_ then

*   checks that no other process is still running the checkpoint (a run that
    is going holds its lock; if it does, |phyco|_ stops with an error and
    touches nothing: resuming a run that is going would cut its logs);
*   checks that the checkpoint was written by the same analysis, with the same
    build of the program: the config file and data file have to have the same
    contents, and the seed, the ``--prefix``, the chain length, the number of
    threads, the other options, the version of the program, the C++ standard
    library and the arithmetic of the build (see below) have to be the same.
    If anything is different, |phyco|_ stops with an error that lists the
    differences, and does not touch your files;
*   restores the state of the chain (the tree, the node heights and which
    nodes share them, all the other parameters, the random number generator,
    and the tuning and bookkeeping of all of the operators),
    which the checkpoint holds at full precision;
*   cuts off anything that was written to the log files after the checkpoint
    (for example, if the run was killed in the middle of writing a tree), and
    appends to the existing state, tree, and operator logs, instead of
    creating new ones;
*   carries on from the generation of the checkpoint.

When the run finishes, the tree log ends with ``END;`` like any other.
You do not have to give ``--seed`` when resuming (it is read from the
checkpoint), but if you do, it has to match.
Checkpointing stays on while resuming, at the interval it had unless you give
``--checkpoint-every``, and updates the checkpoint file named for the logs
(the one you resumed from, unless that is a copy).
You can add ``--dry-run`` to check that a checkpoint matches your config file
without resuming.

.. note::

    To get identical output, resume with the same build of |phyco|_ that wrote
    the checkpoint.
    Every checkpoint records a fingerprint of the *arithmetic* of the build that
    wrote it: a hash of the bits of a fixed set of calculations (merges of
    branch partials and matrix exponentials, through the kernel in use and
    through the scalar code, and the C library's ``log``, ``exp`` and ``pow``),
    made when |phyco|_ starts, with the code the likelihood uses.
    The probes can detect effects of the compiler, target, selected kernel
    and C library.
    A checkpoint is refused, with the differences listed, if the fingerprint,
    the version of |phyco|_, the C++ standard library, the number of threads or
    anything about the analysis is different; there are no warnings and no
    exceptions.
    The fingerprint checks only the arithmetic it probes, not every possible
    input: matching probes are not proof that two builds or CPUs have identical
    arithmetic. In particular, a C library can select different implementations
    on different CPUs: glibc selects FMA or non-FMA variants of ``log``, ``exp``
    and ``pow``. The probes include arguments for which those variants give
    different results (checked on glibc 2.35 and 2.39; other C libraries were
    not), but use the same build and execution environment to resume, rather
    than treating the probes as a guarantee about an untested move between
    machines.
    On x86-64 the program's vector kernels are compiled without fused
    multiply-adds (see :ref:`Reproducibility <phycorepro>`). Changing
    ``ECOEVOLITY_KERNEL`` therefore preserves their arithmetic; this does not
    make the C library CPU-independent.
    In a default arm64 build the compiler may fuse the scalar and vector paths
    differently, so their last bits can differ. A checkpoint is refused when
    the selected kernel, compiler, ``-march`` or C library changes any probe's
    result, including when fused and unfused builds give different probes.
    Do not edit or move the log files, and do not change the config file,
    between stopping and resuming.
    The checkpoint stores the paths of the log files as they were given
    (relative to the directory the run was started from), so resume from the
    same directory; otherwise |phyco|_ stops with an error that a log file
    does not exist, and does not touch any files.


*****************
Limits
*****************

*   A chain cannot be made longer: the chain length of the config file has to
    be the same when resuming.
*   The number of threads has to be the same, because every thread adds up the
    patterns of its own and the last digits of the sums depend on it.
*   The build has to be the same (see above), and so has the version.
*   A run that is still going cannot be resumed (see above); stop it first.
*   Only the state of the chain is saved, not the screen output of the
    run: a resumed run prints from where it was resumed.
*   A run that is still going is recognised by a lock (``flock``) on the
    ``.lock`` file, which the process holds and which the system drops when
    the process ends, so a run that is killed or crashes does not block its
    own resume. A run that finishes, stops on a signal or ends with an error
    that |phyco|_ reports removes the file; after a kill or a crash it
    stays, and does no harm: the next run takes it over. A lock is only as
    good as the file system's:

    *   on a network file system the lock of a client that crashed can
        outlive it, and a resume is then refused as "still going"; if you
        know no run is going, delete the ``.lock`` file and resume;
    *   where locks are local to each machine (a network file system mounted
        with ``nolock`` or ``local_lock``, for example), a resume on another
        machine does not see the lock of a run that is going, and cuts its
        logs; do not resume a run on a machine other than the one it runs on
        until it has stopped;
    *   where locking is not supported, |phyco|_ warns and the run goes on
        without a lock.

If you need a looser kind of resuming (another thread count, a longer chain,
a different build), it is not something this can do, and the output of such a
run would not be that of an uninterrupted run.


*****************************
Running under a job scheduler
*****************************

A scheduler that stops a job sends ``SIGTERM`` (Slurm does, then waits
``KillWait`` seconds, 30 by default, before ``SIGKILL``); |phyco|_ finishes
its generation, writes the checkpoint and exits with status 75.
A generation that takes longer than the grace period is cut off by ``SIGKILL``
without a checkpoint, and the run goes back to its last periodic one, so
choose ``--checkpoint-every`` so that a checkpoint is never much more than a
few minutes old.
A job that is requeued runs the same command again, which would start a
second run (``run-2``) from the beginning; to have it continue, make the
command resume when there is something to resume (an outline for Slurm, which
we have not run on a cluster; adapt it to yours)::

    #!/bin/bash
    #SBATCH --requeue
    #SBATCH --signal=TERM@120

    checkpoint=phycoeval-config-checkpoint-run-1.txt
    if [ -e "$checkpoint" ]; then
        resume="--resume=$checkpoint"
    fi
    srun phycoeval --seed 12345 --checkpoint-every 100 $resume phycoeval-config.yml
    status=$?
    if [ $status -eq 75 ]; then
        scontrol requeue "$SLURM_JOB_ID"
    fi
    exit $status

(``--signal=TERM@120`` asks Slurm to send ``SIGTERM`` to the job's steps two
minutes before the time limit, so the run stops with a checkpoint instead of
being killed.)

A requeued job that finds the run "still going" (see "Limits") stops with an
error instead of resuming: if the node that ran it crashed and the job
directory is on a network file system, the lock may have outlived it. Make
sure that no run is going, delete the ``.lock`` file next to the checkpoint,
and requeue the job.
