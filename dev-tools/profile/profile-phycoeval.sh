#!/usr/bin/env bash
# Profile phycoeval with Linux perf, from one commit of this repository.
#
#   dev-tools/profile/profile-phycoeval.sh COMMIT DATA_DIR CONFIG OUT_DIR \
#       [THREADS] [GENERATIONS] [SEED]
#
# COMMIT       commit to build (any revision of the repository this script is in)
# DATA_DIR     directory holding CONFIG and the data files it names; copied,
#              never written
# CONFIG       config file name inside DATA_DIR
# OUT_DIR      where the reports go (created; must not exist)
# THREADS      --nthreads (default 8)
# GENERATIONS  chain_length for the profiled run (default 40); sample_frequency
#              becomes GENERATIONS/4 so the run logs a few samples
# SEED         --seed (default 4242)
# EXTRA_FLAGS  (environment) compiler flags appended to the release flags,
#              e.g. EXTRA_FLAGS=-march=x86-64-v3; empty is the release recipe
#
# Needs Docker on a Linux x86-64 host. perf runs in a scratch container with
# CAP_SYS_ADMIN added (not --privileged: no host devices): a Debian kernel
# with kernel.perf_event_paranoid=3 refuses perf to anything without
# CAP_SYS_ADMIN, CAP_PERFMON alone included, and this changes nothing on the
# host. On a shared host run it under nice; it uses THREADS cores for the
# length of the run. To profile a synthetic data set of any size, make one with
# dev-tools/bench/make-benchmark.sh.
#
# Reports in OUT_DIR:
#   self.txt      flat profile: share of samples in each function itself
#   threads.txt   samples per thread; `perf report -i perf.data --tid N
#                 --percentage relative --sort symbol` breaks one thread down
#   run.txt       phycoeval's own output and the wall time
# The raw perf.data (a few MB) is kept for `perf report -i` inside the image.
# There are no call graphs: the release build has no frame pointers, and a
# DWARF call-graph recording of 40 generations at 8 threads was 4.4 GB.
set -euo pipefail

if [ $# -lt 4 ]; then
    sed -n '2,25p' "$0" >&2
    exit 2
fi
commit=$1 data_dir=$(cd "$2" && pwd) config=$3 out_dir=$4
threads=${5:-8} generations=${6:-40} seed=${7:-4242}
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
commit=$(git -C "$repo" rev-parse --verify --quiet "$commit^{commit}") \
    || { echo "no commit $1 in $repo" >&2; exit 2; }

[ -f "$data_dir/$config" ] || { echo "no $config in $data_dir" >&2; exit 2; }
[ ! -e "$out_dir" ] || { echo "$out_dir exists" >&2; exit 2; }
mkdir -p "$out_dir"
out_dir=$(cd "$out_dir" && pwd)

extra_flags=${EXTRA_FLAGS:-}
tag=${commit:0:12}${extra_flags:+-$(printf '%s' "$extra_flags" | tr -c 'A-Za-z0-9.' '_')}
image="phycoeval-profile:$tag"
context=$(mktemp -d)
trap 'rm -rf "$context"' EXIT
git -C "$repo" archive "$commit" | tar -x -C "$context"
docker build -q -t "$image" -f "$here/Dockerfile" \
    --build-arg EXTRA_FLAGS="$extra_flags" "$context" >/dev/null

cp -R "$data_dir"/. "$out_dir"/
sed -i -E \
    -e "s/^( *chain_length:).*/\1 $generations/" \
    -e "s/^( *sample_frequency:).*/\1 $(( generations >= 4 ? generations / 4 : 1 ))/" \
    "$out_dir/$config"
chmod -R a+rwX "$out_dir"

docker run --rm --cap-add SYS_ADMIN --network none -v "$out_dir":/w "$image" bash -c "
    set -e
    start=\$(date +%s.%N)
    perf record -q -F 999 -o perf.data -- \
        phycoeval --seed $seed --nthreads $threads '$config' > run.txt 2>&1
    end=\$(date +%s.%N)
    echo \"wall seconds: \$(echo \"\$end - \$start\" | awk '{print \$1 - \$3}')\" >> run.txt
    perf report -i perf.data --stdio --no-children --sort symbol --percent-limit 0.3 2>> perf-report.log \
        | grep -v -E '^#|^$' | sed -E 's/ +-  +- *$//' > self.txt
    perf report -i perf.data --stdio --no-children --sort pid 2>> perf-report.log \
        | grep -v -E '^#|^$' | sed -E 's/ +-  +- *$//' > threads.txt
    [ -s self.txt ] || { echo 'perf report produced nothing; see perf-report.log' >&2; exit 1; }
"
echo "reports in $out_dir: self.txt threads.txt run.txt (perf warnings: perf-report.log)"
