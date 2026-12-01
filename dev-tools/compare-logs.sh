#!/usr/bin/env bash
# Run two phycoeval executables on the same configs, with the same seed and
# thread counts, and check that the state, tree and operator logs of every run
# are byte-identical.
#
#   dev-tools/compare-logs.sh [-t "1 4 8"] [-g GENERATIONS] [-d DATA_DIR] REF_PHYCOEVAL NEW_PHYCOEVAL
#
# REF_PHYCOEVAL, NEW_PHYCOEVAL  the executables to compare (e.g. the builds of a
#                  commit and of its parent)
# -t THREADS       thread counts to run, each with a separate run of both
#                  executables (default "1 4 8"; the executables must have been
#                  built with threads)
# -g GENERATIONS   run at most this many generations of each config (default
#                  100: one thread takes seconds per generation on the slowest
#                  builds); a multiple of every config's sample_frequency
#                  (10 and 50). 0 uses each config's own chain_length
# -d DATA_DIR      where the configs are (default: test/data of this repository)
# SEED             (environment) --seed of every run (default 4242)
#
# The configs are config-many-patterns.yml (396 patterns, so that every thread
# gets patterns of its own, with missing data and up to 48 alleles) and
# config-checkpoint-resume.yml (small), whichever of them exist in DATA_DIR.
# Both are synthetic data committed to this repository.
#
# Logs are reproducible for one build on one operating system with one thread
# count; they are not meant to match across operating systems or when the
# thread count changes the order of floating-point sums. Hence the same
# thread count is compared between the two executables, and both must come
# from the same machine and compiler, built without fused multiply-adds:
# without that the compiler may fuse multiplies and adds differently in the
# two (always on arm64, on x86-64 when -march enables FMA), and the logs then
# differ in the last bits. Give the compiler the option through CXX:
#
#     CXX="g++ -ffp-contract=off" ./build.sh --threads --prefix DIR
#
# (CMakeLists.txt replaces CMAKE_CXX_FLAGS, so -DCMAKE_CXX_FLAGS has no
# effect, but CMake puts the CXX command first on every compile line.) The same
# recipe builds the code a change starts from, which is how a build of this
# code is compared with one from before it.
#
# Exits 0 if every comparison matched, 1 if any logs differ or any run failed.
set -u

threads="1 4 8"
data_dir_arg=""
generations=100
while getopts "t:g:d:" opt; do
    case "$opt" in
        t) threads="$OPTARG" ;;
        g) generations="$OPTARG" ;;
        d) data_dir_arg="$OPTARG" ;;
        *) sed -n '2,/^set -u/p' "$0" | sed '$d' >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))
if [ $# -ne 2 ]; then
    sed -n '2,/^set -u/p' "$0" | sed '$d' >&2
    exit 2
fi
ref_exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
new_exe=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
seed=${SEED:-4242}
data_dir=$(cd "${data_dir_arg:-$(dirname "$0")/../test/data}" && pwd)

for exe in "$ref_exe" "$new_exe"; do
    [ -x "$exe" ] || { echo "not an executable: $exe" >&2; exit 2; }
done

configs=""
for c in config-many-patterns.yml config-checkpoint-resume.yml; do
    [ -f "$data_dir/$c" ] && configs="$configs $c"
done
[ -n "$configs" ] || { echo "no configs in $data_dir" >&2; exit 2; }

work=$(mktemp -d "${TMPDIR:-/tmp}/compare-logs.XXXXXX")
trap 'rm -rf "$work"' EXIT

# Start one run in its own directory, in the background
start_run() {
    local which=$1 exe=$2 config=$3 n=$4
    local dir="$work/$config/threads-$n/$which"
    mkdir -p "$dir"
    cp "$data_dir/$config" "$dir/"
    local data
    data=$(sed -n -E 's/^ *path: *"?([^" ]+)"? *$/\1/p' "$data_dir/$config")
    for f in $data; do
        cp "$data_dir/$f" "$dir/"
    done
    if [ "$generations" -gt 0 ]; then
        local own
        own=$(sed -n -E 's/^ *chain_length: *([0-9]+).*/\1/p' "$dir/$config")
        if [ "$own" -gt "$generations" ]; then
            sed -i.bak -E "s/^( *chain_length:).*/\1 $generations/" "$dir/$config"
            rm -f "$dir/$config.bak"
        fi
    fi
    (
        cd "$dir" || exit 1
        "$exe" --seed "$seed" --nthreads "$n" "$config" > run.txt 2> run.err
        echo $? > status
    ) &
}

failed=0
for config in $configs; do
    for n in $threads; do
        start_run ref "$ref_exe" "$config" "$n"
        start_run new "$new_exe" "$config" "$n"
    done
    wait
    for n in $threads; do
        stem="${config%.yml}"
        base="$work/$config/threads-$n"
        for which in ref new; do
            if [ "$(cat "$base/$which/status")" != "0" ]; then
                echo "FAIL $config, $n thread(s): the $which run exited with status $(cat "$base/$which/status")" >&2
                tail -n 5 "$base/$which/run.err" >&2
                failed=1
            fi
        done
        for log in "$stem-state-run-1.log" "$stem-trees-run-1.nex" "$stem-operator-run-1.log"; do
            if [ ! -s "$base/ref/$log" ]; then
                echo "FAIL $config, $n thread(s): no $log from the reference" >&2
                failed=1
            elif ! cmp -s "$base/ref/$log" "$base/new/$log"; then
                echo "FAIL $config, $n thread(s): $log differs" >&2
                failed=1
            else
                echo "ok   $config, $n thread(s): $log identical"
            fi
        done
    done
done
exit "$failed"
