#!/usr/bin/env bash

# End-to-end test of phycoeval's checkpointing and resuming.
#
# Checks that
#
#   A. an uninterrupted run (no checkpointing options) with a fixed seed,
#   B. the same run stopped part-way with SIGTERM (and, separately, killed
#      with SIGKILL after a periodic checkpoint) and then resumed with
#      --resume,
#
# produce byte-identical state, tree, and operator logs, and (optionally)
#
#   C. a run without any of the new options is byte-identical to a run of the
#      reference build (see below),
#
# and that
#
#   D. a run whose checkpoint interval is longer than the chain, stopped with
#      SIGTERM, writes its checkpoint when it stops and not before,
#   E. a stop signal that arrives twice in a row (as when GNU timeout signals
#      a command and then its process group) is one request to stop: the run
#      writes its checkpoint and exits with status 75, and
#   F. a run that is still going cannot be resumed: the attempt is refused,
#      and the run finishes with the logs of an uninterrupted one,
#   G. a checkpoint interval that is not at least one sample is refused, and
#   H. on Linux x86-64, a checkpoint written with glibc's FMA versions of
#      log, exp and pow is refused by a run that takes the baseline versions
#      and the reverse (GLIBC_TUNABLES hides the CPU's FMA and AVX features),
#      if they change the logs of an uninterrupted run,
#   I. a checkpoint of each vector kernel the build has (ECOEVOLITY_KERNEL=
#      scalar, generic, avx2 or avx512) is resumed by the same kernel into the
#      logs of an uninterrupted run with it, and by any other kernel into
#      either those logs or a refusal that names the arithmetic of the build.
#      Kernels that agree to the bit (on x86-64, and anywhere built without
#      fused multiply-adds) resume each other's checkpoints; in a build that
#      fuses, such as a default build on arm64, kernels whose arithmetic
#      differs refuse.
#
# It also checks the exit statuses, that a mismatched config is refused, and
# that a SIGINT the run was started ignoring stays ignored.
#
# All of this is run for each case in CASES below: a small data set (28
# patterns) at 1 and 4 threads, and a data set with 396 patterns, missing
# data and up to 48 alleles at 4 threads, where every thread gets patterns of
# its own (the small data set splits unevenly and its threads have little to
# do). For a case with more than one thread the script checks that the
# running phycoeval really has that many OS threads.
#
# usage: dev-tools/test-checkpoint-resume.sh PHYCOEVAL [REFERENCE-PHYCOEVAL]
#
# PHYCOEVAL is the phycoeval executable to test. REFERENCE-PHYCOEVAL is an
# executable built without the checkpointing code: the same source before
# this change, or the v1.1.2 release; if it is not given, test C is skipped.
# Test C compares the logs of the two executables, so both have to be built
# without fused multiply-adds, which an unmodified build on arm64 is not
# (CXX="g++ -ffp-contract=off", see compare-logs.sh); the other tests compare
# runs of PHYCOEVAL with itself and do not depend on how it was built.
# Only synthetic test data from this repository is used.

set -u

usage () {
    echo ""
    echo "usage: $0 PHYCOEVAL [REFERENCE-PHYCOEVAL]"
    echo ""
}

if [ $# -lt 1 ] || [ $# -gt 2 ]
then
    usage
    exit 2
fi

abspath () {
    echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
}

phycoeval="$(abspath "$1")"
reference=""
if [ $# -eq 2 ]
then
    reference="$(abspath "$2")"
fi

this_dir="$(cd "$(dirname "$0")" && pwd)"
data_dir="${this_dir}/../test/data"
seed=4242

# Cases: label, config file, data file, log file stem, number of threads,
# chain length (in the config), checkpoint interval, and the generations (as
# regular expressions for the state log) the script waits for: B1 until it
# stops the first run, B1 until it stops the resumed run, B2 until it kills
# the run, and B3 until it sends the ignored SIGINT (each past a checkpoint).
# (Logs are not compared between thread counts: each thread sums its own
# patterns, so the last digit of a log likelihood depends on the number of
# threads.)
CASES=(
    "small-1|config-checkpoint-resume.yml|species-6-genomes-2-chars-300-simulated.yml|config-checkpoint-resume|1|2000|10|^600	|^1[0-9]00	|^1100	|^600	"
    "small-4|config-checkpoint-resume.yml|species-6-genomes-2-chars-300-simulated.yml|config-checkpoint-resume|4|2000|10|^600	|^1[0-9]00	|^1100	|^600	"
    "many-4|config-many-patterns.yml|species-8-genomes-6-chars-450-missing-simulated.yml|config-many-patterns|4|400|10|^120	|^2[0-9]0	|^230	|^120	"
)

work_dir="$(mktemp -d "${TMPDIR:-/tmp}/phycoeval-checkpoint-test.XXXXXX")"
echo "Working directory: ${work_dir}"

failures=0

pass () { echo "PASS: ${label:+[${label}] }$1"; }
fail () { echo "FAIL: ${label:+[${label}] }$1"; failures=$((failures + 1)); }

new_run_dir () {
    mkdir -p "${work_dir}/$1"
    cp "${data_dir}/${config_name}" "${data_dir}/${data_name}" "${work_dir}/$1/"
}

# Number of OS threads of process $1 (0 if it cannot be told)
count_threads () {
    if [ -d "/proc/$1/task" ]
    then
        ls "/proc/$1/task" | wc -l | tr -d ' '
    else
        ps -M -p "$1" 2>/dev/null | tail -n +2 | wc -l | tr -d ' '
    fi
}

# With more than one thread configured, a running phycoeval (process $2) must
# have started its workers; otherwise a threaded run proves nothing about
# threads (a data set with fewer patterns than threads has no workers).
check_workers () {
    if [ "${nthreads}" -gt 1 ]
    then
        local threads
        threads=$(count_threads "$2")
        if [ "${threads}" -ge "${nthreads}" ]
        then
            pass "$1: ${threads} OS threads while running with ${nthreads} threads"
        else
            fail "$1: only ${threads} OS threads while running with ${nthreads} threads"
        fi
    fi
}

compare_logs () {
    # $1 = description, $2 = expected dir, $3 = actual dir
    local ok=1
    for suffix in state-run-1.log trees-run-1.nex operator-run-1.log
    do
        if cmp "${2}/${stem}-${suffix}" "${3}/${stem}-${suffix}"
        then
            echo "    identical: ${suffix}"
        else
            echo "    DIFFERENT: ${suffix}"
            ok=0
        fi
    done
    if [ $ok -eq 1 ]
    then
        pass "$1"
    else
        fail "$1"
    fi
}

# Wait (up to ~10 minutes) until a file contains a line matching a pattern.
# Gives up at once if the process PID (third argument) has exited, e.g. when
# phycoeval rejects its options.
wait_for_line () {
    local file="$1"
    local pattern="$2"
    local pid="$3"
    local tries=0
    while [ $tries -lt 6000 ]
    do
        if [ -f "$file" ] && grep -q -E "$pattern" "$file"
        then
            return 0
        fi
        if ! kill -0 "$pid" 2>/dev/null
        then
            return 1
        fi
        sleep 0.1
        tries=$((tries + 1))
    done
    return 1
}

# Wait for a process to exit; sets exit_status
wait_for_exit () {
    wait "$1"
    exit_status=$?
}

# Whether SIGINT is ignored by a background command depends on how this
# script was started: a shell without job control starts background commands
# with SIGINT ignored, and so does a script that was itself started with SIGINT
# ignored (e.g., from a background job), while a job control shell does not.
# phycoeval leaves an ignored SIGINT ignored, so the two checks that send
# SIGINT set it for the child explicitly instead of inheriting it. Only for
# background commands ("... &"): the exec makes $! the PID of the command
# itself.
#
# Run a command with SIGINT handled the default way
with_sigint () {
    exec perl -e '$SIG{INT} = "DEFAULT"; exec @ARGV or die "exec: $!\n"' "$@"
}

# Run a command with SIGINT ignored
with_ignored_sigint () {
    exec perl -e '$SIG{INT} = "IGNORE"; exec @ARGV or die "exec: $!\n"' "$@"
}

# Runs the case with a checkpoint interval much longer than the chain (so a
# checkpoint is only written when the run is stopped), stops it with $2
# SIGTERMs sent one straight after the other, and resumes it to the end. $1
# names the check.
stop_between_checkpoints () {
    local name="$1"
    local signals="$2"
    new_run_dir "${label}-${name}"
    cd "${work_dir}/${label}-${name}"
    "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=1000000 ${config_name} > stdout1.txt 2>&1 &
    local pid=$!
    if ! wait_for_line "${stem}-state-run-1.log" "${b1_wait}" $pid
    then
        kill -9 $pid
        fail "${name}: run did not reach generation ${b1_wait}"
    fi
    if [ -e "${stem}-checkpoint-run-1.txt" ]
    then
        fail "${name}: a checkpoint was written before any signal"
    else
        pass "${name}: no periodic checkpoint when the interval is longer than the chain"
    fi
    local sent=0
    while [ ${sent} -lt "${signals}" ]
    do
        kill -TERM $pid
        sent=$((sent + 1))
    done
    wait_for_exit $pid
    if [ $exit_status -eq 75 ]
    then
        pass "${name}: stopped by ${signals} SIGTERM(s) with exit status 75"
    else
        fail "${name}: expected exit status 75 after ${signals} SIGTERM(s), got ${exit_status}"
    fi
    if [ -e "${stem}-checkpoint-run-1.txt" ]
    then
        pass "${name}: a checkpoint was written when the run was stopped"
    else
        fail "${name}: no checkpoint was written when the run was stopped"
    fi
    if grep -q "Second signal" stdout1.txt
    then
        fail "${name}: the repeated signal was taken for a second stop request"
    else
        pass "${name}: the repeated signal was ignored"
    fi
    "${phycoeval}" --nthreads ${nthreads} --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1
    if [ $? -eq 0 ]
    then
        pass "${name}: run finished after being resumed"
    else
        fail "${name}: resume failed"
    fi
    cd "${work_dir}"
    compare_logs "${name}: stop and resume gives the same logs as an uninterrupted run" "${label}-A" "${label}-${name}"
}

# Runs one case (see CASES): the uninterrupted run, and the stopped-and-resumed runs
run_case () {
    local label config_name data_name stem nthreads chain_length ckpt_every
    local b1_wait b1_resume_wait b2_wait b3_wait
    IFS='|' read -r label config_name data_name stem nthreads chain_length ckpt_every \
            b1_wait b1_resume_wait b2_wait b3_wait <<< "$1"
    echo ""
    echo "################ case ${label}: ${config_name}, ${nthreads} thread(s) ################"


    #############################################################################
    # A. Uninterrupted run (no checkpointing)
    #############################################################################
    echo ""
    echo "=== A: uninterrupted run ==="
    new_run_dir "${label}-A"
    ( cd "${work_dir}/${label}-A" && "${phycoeval}" --nthreads ${nthreads} --seed ${seed} ${config_name} > stdout.txt 2>&1 )
    if [ $? -eq 0 ] && tail -c 4 "${work_dir}/${label}-A/${stem}-trees-run-1.nex" | grep -q "END;"
    then
        pass "A: uninterrupted run finished, trees file ends with END;"
    else
        fail "A: uninterrupted run"
    fi
    if [ -e "${work_dir}/${label}-A/${stem}-checkpoint-run-1.txt" ]
    then
        fail "A: no checkpoint file should be written without checkpointing options"
    else
        pass "A: no checkpoint file without checkpointing options"
    fi


    #############################################################################
    # B1. Stopped with SIGTERM, then resumed
    #############################################################################
    echo ""
    echo "=== B1: SIGTERM, then resume ==="
    new_run_dir "${label}-B1"
    cd "${work_dir}/${label}-B1"
    "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=${ckpt_every} ${config_name} > stdout1.txt 2>&1 &
    pid=$!
    # The first checkpoint is written right after its sample; wait until the
    # run is a bit past it
    if ! wait_for_line "${stem}-state-run-1.log" "${b1_wait}" $pid
    then
        kill -9 $pid
        fail "B1: run did not reach generation ${b1_wait}"
    fi
    check_workers "B1" $pid
    kill -TERM $pid
    wait_for_exit $pid
    if [ $exit_status -eq 75 ]
    then
        pass "B1: stopped by SIGTERM with exit status 75"
    else
        fail "B1: expected exit status 75 after SIGTERM, got ${exit_status}"
    fi
    if grep -q -- "--resume=${stem}-checkpoint-run-1.txt" stdout1.txt
    then
        pass "B1: message says how to resume"
    else
        fail "B1: message about how to resume not found"
    fi
    if tail -c 4 "${stem}-trees-run-1.nex" | grep -q "END;"
    then
        fail "B1: run was not stopped part-way"
    fi

    # A resume with a different config must be refused, and must not touch the logs
    cp "${stem}-state-run-1.log" state-before.log
    sed "s/chain_length: ${chain_length}/chain_length: $((chain_length + 500))/" ${config_name} > changed.yml
    "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --resume=${stem}-checkpoint-run-1.txt changed.yml > stdout-changed.txt 2>&1
    changed_status=$?
    if [ $changed_status -ne 0 ] && cmp -s state-before.log "${stem}-state-run-1.log"
    then
        pass "B1: resuming with a different config is refused"
    else
        fail "B1: resuming with a different config was not refused (status ${changed_status})"
    fi
    "${phycoeval}" --nthreads ${nthreads} --seed 1 --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout-seed.txt 2>&1
    if [ $? -ne 0 ] && cmp -s state-before.log "${stem}-state-run-1.log"
    then
        pass "B1: resuming with a different seed is refused"
    else
        fail "B1: resuming with a different seed was not refused"
    fi

    # Resume, and stop again (second signal after resuming), then resume to the end
    with_sigint "${phycoeval}" --nthreads ${nthreads} --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1 &
    pid=$!
    if ! wait_for_line "${stem}-state-run-1.log" "${b1_resume_wait}" $pid
    then
        kill -9 $pid
        fail "B1: resumed run did not reach generation ${b1_resume_wait}"
    fi
    check_workers "B1 resumed" $pid
    kill -INT $pid
    wait_for_exit $pid
    if [ $exit_status -eq 75 ]
    then
        pass "B1: resumed run stopped by SIGINT with exit status 75"
    else
        fail "B1: expected exit status 75 after SIGINT, got ${exit_status}"
    fi
    "${phycoeval}" --nthreads ${nthreads} --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout3.txt 2>&1
    if [ $? -eq 0 ]
    then
        pass "B1: run finished after being resumed twice"
    else
        fail "B1: final resume failed"
    fi
    if [ -e "${stem}-checkpoint-run-1.txt" ]
    then
        fail "B1: checkpoint file should be removed when the run finishes"
    else
        pass "B1: checkpoint file removed when the run finished"
    fi
    cd "${work_dir}"
    compare_logs "B1: SIGTERM/SIGINT + resume gives the same logs as an uninterrupted run" "${label}-A" "${label}-B1"


    #############################################################################
    # B2. Killed with SIGKILL after a periodic checkpoint, then resumed
    #############################################################################
    echo ""
    echo "=== B2: SIGKILL, then resume ==="
    new_run_dir "${label}-B2"
    cd "${work_dir}/${label}-B2"
    "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=${ckpt_every} ${config_name} > stdout1.txt 2>&1 &
    pid=$!
    # Past the checkpoint of generation 1000 and part-way to the next samples, so
    # there is output after the checkpoint that has to be cut off
    if ! wait_for_line "${stem}-state-run-1.log" "${b2_wait}" $pid
    then
        kill -9 $pid
        fail "B2: run did not reach generation ${b2_wait}"
    fi
    check_workers "B2" $pid
    kill -KILL $pid
    wait_for_exit $pid
    echo "    killed, state log has $(wc -l < ${stem}-state-run-1.log) lines"
    if [ -e "${stem}-checkpoint-run-1.txt" ]
    then
        pass "B2: checkpoint exists after kill -9"
    else
        fail "B2: no checkpoint after kill -9"
    fi
    "${phycoeval}" --nthreads ${nthreads} --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1
    if [ $? -eq 0 ]
    then
        pass "B2: run finished after being resumed"
    else
        fail "B2: resume failed"
    fi
    cd "${work_dir}"
    compare_logs "B2: SIGKILL + resume gives the same logs as an uninterrupted run" "${label}-A" "${label}-B2"


    #############################################################################
    # B3. Checkpointing alone does not change the output, and a SIGINT that was
    #     ignored when the run started stays ignored
    #############################################################################
    echo ""
    echo "=== B3: checkpointing without interruption ==="
    new_run_dir "${label}-B3"
    cd "${work_dir}/${label}-B3"
    # Started with SIGINT ignored
    with_ignored_sigint "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=${ckpt_every} ${config_name} > stdout.txt 2>&1 &
    pid=$!
    if wait_for_line "${stem}-state-run-1.log" "${b3_wait}" $pid
    then
        check_workers "B3" $pid
        kill -INT $pid
    fi
    wait_for_exit $pid
    if [ $exit_status -eq 0 ]
    then
        pass "B3: run with checkpointing finished, ignoring SIGINT"
    else
        fail "B3: run with checkpointing failed (exit status ${exit_status})"
    fi
    cd "${work_dir}"
    compare_logs "B3: run with checkpointing is identical to a run without" "${label}-A" "${label}-B3"


    #############################################################################
    # C. Without the new options, identical to the reference build
    #############################################################################
    echo ""
    echo "=== C: comparison with the reference build ==="
    if [ -z "${reference}" ]
    then
        echo "SKIPPED: no reference executable given"
    elif [ "${nthreads}" -ne 1 ]
    then
        echo "SKIPPED: the reference is compared at one thread"
    else
        new_run_dir "${label}-C"
        ( cd "${work_dir}/${label}-C" && "${reference}" --seed ${seed} ${config_name} > stdout.txt 2>&1 )
        if [ $? -eq 0 ]
        then
            pass "C: reference run finished"
        else
            fail "C: reference run failed"
        fi
        compare_logs "C: output without the new options is identical to the reference build" "${label}-C" "${label}-A"
    fi

    #########################################################################
    # D. With an interval longer than the chain there is no periodic
    #    checkpoint: one is written when the run is stopped by a signal.
    #########################################################################
    echo ""
    echo "=== D: SIGTERM between checkpoints, then resume ==="
    stop_between_checkpoints "D" 1

    #########################################################################
    # E. The signal arrives twice in a row, as GNU timeout does (to the
    #    command, then to its process group): that is one request to stop,
    #    not a forced exit.
    #########################################################################
    echo ""
    echo "=== E: two SIGTERMs at once, then resume ==="
    stop_between_checkpoints "E" 2

    #########################################################################
    # F. A run that is still going cannot be resumed
    #########################################################################
    echo ""
    echo "=== F: resuming a run that is going ==="
    new_run_dir "${label}-F"
    cd "${work_dir}/${label}-F"
    "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=${ckpt_every} ${config_name} > stdout1.txt 2>&1 &
    pid=$!
    if wait_for_line "${stem}-state-run-1.log" "${b1_wait}" $pid
    then
        "${phycoeval}" --nthreads ${nthreads} --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout-live.txt 2>&1
        if [ $? -ne 0 ] && grep -q "still going" stdout-live.txt
        then
            pass "F: resuming a run that is going is refused"
        else
            fail "F: resuming a run that is going was not refused"
        fi
    else
        fail "F: run did not reach generation ${b1_wait}"
    fi
    wait_for_exit $pid
    if [ $exit_status -eq 0 ]
    then
        pass "F: the run that was resumed in vain finished"
    else
        fail "F: the run that was resumed in vain failed (exit status ${exit_status})"
    fi
    cd "${work_dir}"
    compare_logs "F: the logs of the run that was resumed in vain are those of an uninterrupted run" "${label}-A" "${label}-F"

    #########################################################################
    # G. An interval of less than one sample is refused before anything is
    #    written
    #########################################################################
    echo ""
    echo "=== G: a checkpoint interval that is not a sample ==="
    new_run_dir "${label}-G"
    cd "${work_dir}/${label}-G"
    for interval in 0 -1
    do
        "${phycoeval}" --nthreads ${nthreads} --seed ${seed} --checkpoint-every=${interval} ${config_name} > stdout-bad.txt 2>&1
        if [ $? -ne 0 ] && [ ! -e "${stem}-state-run-1.log" ]
        then
            pass "G: --checkpoint-every=${interval} is refused, and nothing is written"
        else
            fail "G: --checkpoint-every=${interval} was not refused"
        fi
    done
    cd "${work_dir}"

}

# H. The arithmetic fingerprint has to tell glibc's FMA and baseline versions
# of log, exp and pow apart: it takes arguments for which they give different
# last bits. GLIBC_TUNABLES can hide the CPU's FMA and AVX features, so that
# the same binary on the same CPU takes the baseline versions. If that changes
# the logs of an uninterrupted run, a checkpoint written with one version must
# be refused by a run with the other, and the refusal leaves the logs alone.
# If it changes nothing (a C library without such versions, a CPU without FMA,
# a tunable that has no effect) the section is skipped. Only on Linux x86-64,
# where glibc picks its versions by the CPU.
run_libm () {
    local label="libm"
    local config_name="config-checkpoint-resume.yml"
    local data_name="species-6-genomes-2-chars-300-simulated.yml"
    local stem="config-checkpoint-resume"
    local writer reader pid
    # The GLIBC_TUNABLES of a run with the CPU's features ("default") or
    # without FMA and AVX ("hidden")
    tunables_of () {
        if [ "$1" = "hidden" ]
        then
            echo "glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F"
        fi
    }
    echo ""
    echo "################ glibc's FMA and baseline math functions ################"
    if [ "$(uname -s)" != "Linux" ] || [ "$(uname -m)" != "x86_64" ]
    then
        echo "SKIPPED: only on Linux x86-64"
        return
    fi
    for writer in default hidden
    do
        new_run_dir "${label}-${writer}-whole"
        cd "${work_dir}/${label}-${writer}-whole"
        GLIBC_TUNABLES="$(tunables_of ${writer})" "${phycoeval}" --seed ${seed} ${config_name} > stdout.txt 2>&1
        cd "${work_dir}"
    done
    if cmp -s "${label}-default-whole/${stem}-state-run-1.log" "${label}-hidden-whole/${stem}-state-run-1.log"
    then
        echo "SKIPPED: hiding the CPU's FMA and AVX features does not change the logs"
        return
    fi
    echo "    hiding the CPU's FMA and AVX features changes the logs"
    for writer in default hidden
    do
        new_run_dir "${label}-${writer}"
        cd "${work_dir}/${label}-${writer}"
        GLIBC_TUNABLES="$(tunables_of ${writer})" "${phycoeval}" --seed ${seed} --checkpoint-every=10 ${config_name} > stdout1.txt 2>&1 &
        pid=$!
        if ! wait_for_line "${stem}-state-run-1.log" "^600	" $pid
        then
            fail "${writer}: run did not reach generation 600"
        fi
        kill -KILL $pid
        wait_for_exit $pid
        cd "${work_dir}"
    done
    for writer in default hidden
    do
        for reader in default hidden
        do
            cp -R "${label}-${writer}" "${label}-${writer}-under-${reader}"
            cd "${work_dir}/${label}-${writer}-under-${reader}"
            cp "${stem}-state-run-1.log" state-before.log
            GLIBC_TUNABLES="$(tunables_of ${reader})" "${phycoeval}" --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1
            local status=$?
            if [ "${writer}" = "${reader}" ]
            then
                if [ ${status} -eq 0 ]
                then
                    cd "${work_dir}"
                    compare_logs "${writer} checkpoint resumed under the same C library functions: the logs of the uninterrupted run" "${label}-${writer}-whole" "${label}-${writer}-under-${reader}"
                else
                    fail "${writer} checkpoint was not resumed under the same C library functions (status ${status})"
                fi
            elif [ ${status} -ne 0 ] && grep -q "arithmetic of the build" stdout2.txt && cmp -s state-before.log "${stem}-state-run-1.log"
            then
                pass "${writer} checkpoint resumed under the ${reader} C library functions: refused, logs left alone"
            else
                fail "${writer} checkpoint resumed under the ${reader} C library functions: not refused for its arithmetic (status ${status})"
            fi
            cd "${work_dir}"
        done
    done
}

# I. Each vector kernel (ECOEVOLITY_KERNEL; see src/ecoevolity/kernel_dispatch.hpp)
# of this build, killed after a checkpoint, is resumed by the same kernel into
# the logs of an uninterrupted run with that kernel; and by each other kernel
# into either those same logs or a refusal that names the arithmetic of the
# build (the fingerprint of the checkpoint is not that of the other kernel).
# Kernels that agree to the bit (on x86-64, and in any build without fused
# multiply-adds) resume each other; in a build that fuses, such as a default
# build on arm64, kernels whose arithmetic differs must refuse. A kernel this
# build or CPU does not run is skipped.
run_kernels () {
    local label="kernels"
    local config_name="config-many-patterns.yml"
    local data_name="species-8-genomes-6-chars-450-missing-simulated.yml"
    local stem="config-many-patterns"
    local available=()
    local kernel other pid status
    echo ""
    echo "################ every kernel: ${config_name}, 4 threads ################"
    for kernel in scalar generic avx2 avx512
    do
        if ECOEVOLITY_KERNEL=${kernel} "${phycoeval}" --dry-run --seed ${seed} "${data_dir}/${config_name}" > /dev/null 2>&1
        then
            available+=("${kernel}")
        else
            echo "SKIPPED: the ${kernel} kernel is not available here"
        fi
    done
    for kernel in "${available[@]}"
    do
        new_run_dir "${label}-${kernel}-whole"
        cd "${work_dir}/${label}-${kernel}-whole"
        ECOEVOLITY_KERNEL=${kernel} "${phycoeval}" --nthreads 4 --seed ${seed} ${config_name} > stdout.txt 2>&1
        cd "${work_dir}"
        if cmp -s "${label}-${available[0]}-whole/${stem}-state-run-1.log" "${label}-${kernel}-whole/${stem}-state-run-1.log"
        then
            echo "    the ${kernel} kernel gives the ${available[0]} kernel's logs"
        else
            echo "    the ${kernel} kernel gives other logs than the ${available[0]} kernel"
        fi
        new_run_dir "${label}-${kernel}"
        cd "${work_dir}/${label}-${kernel}"
        ECOEVOLITY_KERNEL=${kernel} "${phycoeval}" --nthreads 4 --seed ${seed} --checkpoint-every=10 ${config_name} > stdout1.txt 2>&1 &
        pid=$!
        if ! wait_for_line "${stem}-state-run-1.log" "^230	" $pid
        then
            kill -9 $pid
            fail "${kernel}: run did not reach generation 230"
        fi
        kill -KILL $pid
        wait_for_exit $pid
        cd "${work_dir}"
        # Copies of the killed run, to be resumed by the other kernels
        for other in "${available[@]}"
        do
            if [ "${other}" != "${kernel}" ]
            then
                cp -R "${label}-${kernel}" "${label}-${kernel}-under-${other}"
            fi
        done
        cd "${work_dir}/${label}-${kernel}"
        ECOEVOLITY_KERNEL=${kernel} "${phycoeval}" --nthreads 4 --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1
        if [ $? -eq 0 ]
        then
            pass "${kernel}: killed run finished after being resumed"
        else
            fail "${kernel}: resume failed"
        fi
        cd "${work_dir}"
        compare_logs "${kernel}: kill and resume gives the logs of the uninterrupted run with that kernel" "${label}-${kernel}-whole" "${label}-${kernel}"
    done
    for kernel in "${available[@]}"
    do
        for other in "${available[@]}"
        do
            if [ "${other}" = "${kernel}" ]
            then
                continue
            fi
            cd "${work_dir}/${label}-${kernel}-under-${other}"
            ECOEVOLITY_KERNEL=${other} "${phycoeval}" --nthreads 4 --resume=${stem}-checkpoint-run-1.txt ${config_name} > stdout2.txt 2>&1
            status=$?
            cd "${work_dir}"
            if [ ${status} -eq 0 ]
            then
                compare_logs "${kernel} checkpoint resumed by the ${other} kernel: the logs of the uninterrupted ${kernel} run" "${label}-${kernel}-whole" "${label}-${kernel}-under-${other}"
            elif [ "$(uname -m)" = "x86_64" ]
            then
                # The kernels of an x86-64 build never fuse, so a refusal here
                # is a fingerprint that depends on the kernel for no reason
                fail "${kernel} checkpoint resumed by the ${other} kernel: refused, but the kernels of an x86-64 build give the same bits (status ${status})"
            elif grep -q "arithmetic of the build" "${label}-${kernel}-under-${other}/stdout2.txt"
            then
                pass "${kernel} checkpoint resumed by the ${other} kernel: refused, with the arithmetic of the build named"
            else
                fail "${kernel} checkpoint resumed by the ${other} kernel: neither resumed nor refused for its arithmetic (status ${status})"
            fi
        done
    done
}

for case_spec in "${CASES[@]}"
do
    run_case "${case_spec}"
done
run_libm
run_kernels

echo ""
if [ $failures -eq 0 ]
then
    echo "All checks passed."
    rm -rf "${work_dir}"
    exit 0
fi
echo "${failures} check(s) FAILED. Output kept in ${work_dir}"
exit 1
