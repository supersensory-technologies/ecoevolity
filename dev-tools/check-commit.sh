#!/usr/bin/env bash
# The check every commit of this series passes, from a clean build of exactly
# that commit:
#
#   1. a Debug build of the unit test suite and a full run of it;
#   2. a Release build of phycoeval, and of the same for the commit's parent;
#      the state, tree and operator logs of both on the synthetic configs in
#      test/data, at 1, 4 and 8 threads, are byte-identical
#      (dev-tools/compare-logs.sh);
#   3. if the commit has dev-tools/test-checkpoint-resume.sh, that script.
#
#   dev-tools/check-commit.sh [-s] [-n] [COMMIT]
#
# COMMIT   the commit to check (default HEAD); its tree is exported with
#          `git archive`, with the files of each submodule at the commit it
#          is pinned to (run `git submodule update --init` once), so the
#          working tree is neither used nor touched
# -s       skip the unit test suite (step 1)
# -n       skip the comparison with the parent (step 2), for a commit that
#          is meant to change the logs
#
# To check a whole series after the commit that introduced the script, or
# another range, from a clean state:
#
#   git rebase -x 'dev-tools/check-commit.sh' BASE
#
# (use a copy of the script outside the tree for commits that precede it).
#
# A check that is interrupted can leave a stale lock directory named `lock`
# in the tree's directory; remove it.
#
# CHECK_DIR  (environment) where builds and results are kept, per source tree
#            (default ${TMPDIR:-/tmp}/ecoevolity-check). A tree that has passed
#            a step is not checked for it again; remove its directory to
#            repeat it.
# JOBS       (environment) compile jobs (default: all CPUs)
#
# Everything is built and run on this machine with its compiler, so every
# comparison is between builds of one compiler; the logs of different
# operating systems are not expected to match (see CMakeLists.txt).
#
# Every build is configured with CXX="$CXX -ffp-contract=off" ($CXX defaults to
# c++): no fused multiply-add anywhere. The comparison with the parent requires
# bit-identical logs, and without it the compiler fuses multiplies and adds
# differently in code that is reorganised or vectorised, so two commits that
# do the same arithmetic would still differ in the last bits. (CMakeLists.txt
# replaces CMAKE_CXX_FLAGS, so the flag has to go in CXX; this works for
# v1.1.2 as well.)
set -euo pipefail

skip_suite=0
skip_compare=0
while getopts "sn" opt; do
    case "$opt" in
        s) skip_suite=1 ;;
        n) skip_compare=1 ;;
        *) sed -n '2,/^set -eu/p' "$0" | sed '$d' >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))

tools=$(cd "$(dirname "$0")" && pwd)
commit=$(git rev-parse --verify "${1:-HEAD}^{commit}")
cache=${CHECK_DIR:-${TMPDIR:-/tmp}/ecoevolity-check}
jobs=${JOBS:-$(getconf _NPROCESSORS_ONLN)}
mkdir -p "$cache"
cache=$(cd "$cache" && pwd -P)

# Directory holding the exported tree of a commit and its builds
tree_dir() {
    echo "$cache/$(git rev-parse "$1^{tree}")"
}

# Only one process at a time works on a tree
locked() {
    local dir=$1
    shift
    mkdir -p "$dir"
    while ! mkdir "$dir/lock" 2>/dev/null; do
        sleep 5
    done
    local status=0
    "$@" || status=$?
    rmdir "$dir/lock"
    return $status
}

# Run under the tree's lock. The tree counts as exported only once the
# marker written last exists; set -e does not apply in callers' `||`, so
# every step returns on failure.
export_tree() {
    local dir top sha path
    dir=$(tree_dir "$1")
    if [ ! -f "$dir/src/.exported" ]; then
        top=$(git rev-parse --show-toplevel) || return 1
        rm -rf "$dir/src" "$dir/src.partial" || return 1
        mkdir -p "$dir/src.partial" || return 1
        git archive "$1" CMakeLists.txt LICENSE.txt README.md build.sh cmake dependencies src test dev-tools | tar -x -C "$dir/src.partial" || return 1
        # git archive leaves a submodule's directory empty. GIT_DIR is unset
        # because `git rebase -x` sets it in older versions of git.
        while read -r sha path; do
            if ! env -u GIT_DIR -u GIT_WORK_TREE git -C "$top/$path" cat-file -e "$sha^{commit}" 2>/dev/null; then
                echo "FAIL: submodule $path has no commit $sha; run git submodule update --init" >&2
                return 1
            fi
            mkdir -p "$dir/src.partial/$path" || return 1
            env -u GIT_DIR -u GIT_WORK_TREE git -C "$top/$path" archive "$sha" | tar -x -C "$dir/src.partial/$path" || return 1
        done < <(git ls-tree --full-tree -r "$1" src | awk '$2 == "commit" { print $3, $4 }')
        touch "$dir/src.partial/.exported" || return 1
        mv "$dir/src.partial" "$dir/src" || return 1
    fi
}

configure_and_build() {
    local dir=$1 type=$2 target=$3
    local build="$dir/build-$type"
    if [ ! -d "$build" ]; then
        CXX="${CXX:-c++} -ffp-contract=off" cmake -S "$dir/src" -B "$build" -DCMAKE_BUILD_TYPE="$type" -DBUILD_WITH_THREADS=ON > "$dir/cmake-$type.log" 2>&1 || {
            echo "FAIL: configuring ($type) failed; see $dir/cmake-$type.log" >&2
            return 1
        }
    fi
    make -C "$build" -j "$jobs" "$target" > "$dir/make-$type.log" 2>&1 || {
        echo "FAIL: building $target ($type) failed; see $dir/make-$type.log" >&2
        tail -n 30 "$dir/make-$type.log" >&2
        return 1
    }
}

build_phycoeval() {
    local dir
    dir=$(tree_dir "$1")
    locked "$dir" export_tree "$1" || return 1
    locked "$dir" configure_and_build "$dir" Release phycoeval
}

phycoeval_exe() {
    echo "$(tree_dir "$1")/build-Release/src/ecoevolity/phycoeval"
}

suite() {
    local dir
    dir=$(tree_dir "$1")
    if [ -f "$dir/suite.ok" ]; then
        echo "ok   unit test suite (already passed for this tree)"
        return 0
    fi
    configure_and_build "$dir" Debug test_ecoevolity || return 1
    ( cd "$dir/build-Debug/test" && ./test_ecoevolity > "$dir/suite.log" 2>&1 ) || {
        echo "FAIL: the unit test suite failed; see $dir/suite.log" >&2
        tail -n 40 "$dir/suite.log" >&2
        return 1
    }
    grep -q "All tests passed" "$dir/suite.log" || { echo "FAIL: see $dir/suite.log" >&2; return 1; }
    touch "$dir/suite.ok"
    echo "ok   unit test suite: $(grep 'All tests passed' "$dir/suite.log")"
}

dir=$(tree_dir "$commit")
locked "$dir" export_tree "$commit" || exit 1
subject=$(git log -1 --format='%h %s' "$commit")
echo "== $subject"

if [ "$skip_suite" = 0 ]; then
    locked "$dir" suite "$commit" || exit 1
fi

build_phycoeval "$commit" || exit 1
new_exe=$(phycoeval_exe "$commit")

parent=""
if [ "$skip_compare" = 0 ]; then
    parent=$(git rev-parse --verify "$commit^" 2>/dev/null || true)
    if [ -z "$parent" ]; then
        echo "no parent to compare with"
    else
        build_phycoeval "$parent" || exit 1
        marker="$dir/compare-$(git rev-parse "$parent^{tree}").ok"
        if [ -f "$marker" ]; then
            echo "ok   logs identical to the parent's (already compared)"
        else
            "$tools/compare-logs.sh" -d "$dir/src/test/data" "$(phycoeval_exe "$parent")" "$new_exe"
            touch "$marker"
        fi
    fi
fi

if [ -x "$dir/src/dev-tools/test-checkpoint-resume.sh" ]; then
    marker="$dir/checkpoint.ok"
    if [ -f "$marker" ]; then
        echo "ok   checkpoint and resume (already passed for this tree)"
    else
        if [ -n "$parent" ]; then
            "$dir/src/dev-tools/test-checkpoint-resume.sh" "$new_exe" "$(phycoeval_exe "$parent")"
        else
            "$dir/src/dev-tools/test-checkpoint-resume.sh" "$new_exe"
        fi
        touch "$marker"
    fi
fi
echo "PASS $subject"
