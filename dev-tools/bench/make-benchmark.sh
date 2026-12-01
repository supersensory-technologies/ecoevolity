#!/usr/bin/env bash
# Simulate a synthetic data set with simphycoeval, and a phycoeval config for
# it, for timing and profiling. Nothing is downloaded and no real data is
# used: the data set is a function of the options and the seed.
#
#   dev-tools/bench/make-benchmark.sh [-p POPULATIONS] [-c CHARACTERS]
#       [-g GENE_COPIES] [-s SEED] [-n NAME] SIMPHYCOEVAL OUT_DIR
#
# SIMPHYCOEVAL     the simphycoeval executable of any build of this repository
# OUT_DIR          where to write NAME.yml (the phycoeval config) and
#                  NAME-data.yml (the data it names); must exist
# -p POPULATIONS   populations at the tips (default 40)
# -c CHARACTERS    unlinked biallelic characters (default 600)
# -g GENE_COPIES   most gene copies sampled per population (default 1; with
#                  more than 2, some populations have fewer copies in some characters)
# -s SEED          seed of both the missing-data template and the simulation
#                  (default 20261201)
# -n NAME          base name of the files (default benchmark)
#
# The template, a pattern of missing data over the characters, is drawn from
# Python's random module with the seed: each population is absent from a
# character with probability 0.12 and, if GENE_COPIES > 2, has fewer than
# GENE_COPIES copies (2 to GENE_COPIES - 1) with probability 0.18. simphycoeval then simulates a
# tree and the characters on it under a generalized tree model with a random
# starting tree. The result is not meant to look like any particular
# organism, only to have a size and a share of missing data that can be
# chosen. Run phycoeval on it with a fixed --seed and a short chain, e.g.
#
#   phycoeval --seed 1 --nthreads 8 OUT_DIR/benchmark.yml
#
# The test data set test/data/species-8-genomes-6-chars-450-missing-simulated.yml
# is the data file written by
#
#   dev-tools/bench/make-benchmark.sh -p 8 -c 450 -g 6 -n many-patterns SIMPHYCOEVAL OUT_DIR
#
# apart from its header comment.
set -euo pipefail

populations=40
characters=600
copies=1
seed=20261201
name=benchmark
while getopts "p:c:g:s:n:" opt; do
    case "$opt" in
        p) populations="$OPTARG" ;;
        c) characters="$OPTARG" ;;
        g) copies="$OPTARG" ;;
        s) seed="$OPTARG" ;;
        n) name="$OPTARG" ;;
        *) sed -n '2,/^set -euo/p' "$0" | sed '$d' >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))
if [ $# -ne 2 ]; then
    sed -n '2,/^set -euo/p' "$0" | sed '$d' >&2
    exit 2
fi
simphycoeval=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
[ -x "$simphycoeval" ] || { echo "not an executable: $simphycoeval" >&2; exit 2; }
[ -d "$2" ] || { echo "no directory $2" >&2; exit 2; }
out_dir=$(cd "$2" && pwd)

work=$(mktemp -d "${TMPDIR:-/tmp}/make-benchmark.XXXXXX")
trap 'rm -rf "$work"' EXIT

python3 - "$work/template.yml" "$populations" "$characters" "$copies" "$seed" <<'EOF'
import random
import sys
from collections import Counter

path, populations, characters, copies, seed = sys.argv[1:]
populations, characters, copies, seed = int(populations), int(characters), int(copies), int(seed)
random.seed(seed)
labels = ['sp%d' % (i + 1) for i in range(populations)]
columns = []
for _ in range(characters):
    row = []
    for _ in range(populations):
        r = random.random()
        if r < 0.12:
            n = 0
        elif r < 0.30 and copies > 2:
            n = random.choice(range(2, copies))
        else:
            n = copies
        row.append(n)
    if sum(1 for n in row if n > 0) < 2:
        row[0] = copies
        row[1] = copies
    columns.append(tuple(row))
patterns = list(Counter(columns).items())
with open(path, 'w') as f:
    f.write('---\nmarkers_are_dominant: false\npopulation_labels: [%s]\nallele_count_patterns:\n' % ', '.join(labels))
    for row, _ in patterns:
        f.write('    - [%s]\n' % ', '.join('[0, %d]' % n for n in row))
    f.write('pattern_weights: [%s]\n' % ', '.join(str(w) for _, w in patterns))
print('%d patterns, up to %d alleles' % (len(patterns), max(sum(r) for r, _ in patterns)))
EOF

# The simulation's model: the tree and the population sizes are drawn from
# their priors, the other parameters are fixed
cat > "$work/sim-config.yml" <<EOF
---
data:
    ploidy: 2
    constant_sites_removed: false
    yaml_allele_counts:
        path: template.yml
tree_model:
    tree_space: generalized
    starting_tree: random
    tree_prior:
        uniform_root_and_betas:
            parameters:
                root_height:
                    estimate: true
                    prior:
                        gamma_distribution:
                            shape: 10.0
                            mean: 0.05
                alpha_of_node_height_beta_prior:
                    value: 1.0
                    estimate: false
branch_parameters:
    population_size:
        equal_population_sizes: false
        value: 0.004
        estimate: true
        prior:
            gamma_distribution:
                shape: 20.0
                mean: 0.004
mutation_parameters:
    freq_1:
        value: 0.5
        estimate: false
    mutation_rate:
        value: 1.0
        estimate: false
mcmc_settings:
    chain_length: 2000
    sample_frequency: 50
EOF
mkdir "$work/sim"
( cd "$work" && "$simphycoeval" --seed "$seed" -n 1 -o sim sim-config.yml > sim.log 2>&1 ) || { cat "$work/sim.log" >&2; exit 1; }
# The simulated characters are written as a data file named like the template
data="$work/sim/simphycoeval-sim-0-template.yml"
[ -f "$data" ] || { echo "simphycoeval wrote no data" >&2; exit 1; }
cp "$data" "$out_dir/$name-data.yml"

cat > "$out_dir/$name.yml" <<EOF
---
# Generalized-tree-space analysis of the synthetic data set $name-data.yml
# (see dev-tools/bench/make-benchmark.sh). All operators are used, and the
# tunable ones auto-optimize their tuning parameters.
data:
    ploidy: 2
    constant_sites_removed: false
    yaml_allele_counts:
        path: $name-data.yml
tree_model:
    tree_space: generalized
    starting_tree: random
    tree_prior:
        uniform_root_and_betas:
            parameters:
                root_height:
                    estimate: true
                    prior:
                        gamma_distribution:
                            shape: 10.0
                            mean: 0.05
                alpha_of_node_height_beta_prior:
                    value: 1.0
                    estimate: true
                    prior:
                        exponential_distribution:
                            mean: 1.0
branch_parameters:
    population_size:
        equal_population_sizes: false
        value: 0.004
        estimate: true
        prior:
            gamma_distribution:
                shape: 20.0
                mean: 0.004
mutation_parameters:
    freq_1:
        value: 0.5
        estimate: true
        prior:
            beta_distribution:
                alpha: 2.0
                beta: 2.0
    mutation_rate:
        value: 1.0
        estimate: false
mcmc_settings:
    chain_length: 400
    sample_frequency: 10
EOF
echo "wrote $out_dir/$name.yml and $out_dir/$name-data.yml"
