#include "catch.hpp"
#include "ecoevolity/likelihood.hpp"
#include "ecoevolity/tree.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>

namespace {

// root (polytomy) -> a -> (leaf 0, leaf 1); leaf 2; u (one child) -> leaf 3
std::shared_ptr<PopulationNode> build_tree() {
    std::shared_ptr<PopulationNode> root = std::make_shared<PopulationNode>("root", 0.3);
    std::shared_ptr<PopulationNode> a = std::make_shared<PopulationNode>("a", 0.1);
    std::shared_ptr<PopulationNode> u = std::make_shared<PopulationNode>("u", 0.05);
    std::shared_ptr<PopulationNode> leaf0 = std::make_shared<PopulationNode>(0, "leaf 0", 0.0, 3);
    std::shared_ptr<PopulationNode> leaf1 = std::make_shared<PopulationNode>(1, "leaf 1", 0.0, 2);
    std::shared_ptr<PopulationNode> leaf2 = std::make_shared<PopulationNode>(2, "leaf 2", 0.0, 4);
    std::shared_ptr<PopulationNode> leaf3 = std::make_shared<PopulationNode>(3, "leaf 3", 0.0, 1);
    root->add_child(a);
    root->add_child(leaf2);
    root->add_child(u);
    a->add_child(leaf0);
    a->add_child(leaf1);
    u->add_child(leaf3);
    root->set_population_size(0.01);
    a->set_population_size(0.02);
    u->set_population_size(0.004);
    leaf0->set_population_size(0.005);
    leaf1->set_population_size(0.007);
    leaf2->set_population_size(0.003);
    leaf3->set_population_size(0.006);
    root->resize_all();
    return root;
}

bool same_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

} // namespace

TEST_CASE("Testing the likelihood node by node matches pattern by pattern",
        "[likelihood]") {

    SECTION("Testing missing data, a polytomy, a one-child node, sub-ranges and tiles") {
        // Allele counts per leaf (0 is missing), including a pattern where a
        // whole child of the root is missing
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        const double us[] = {1.0, 0.8};
        const double vs[] = {1.0, 1.4};
        const unsigned int ranges[][2] = {{0, 6}, {2, 5}, {5, 6}, {3, 3}};
        // Default budget (one tile here), one pattern per tile, and three
        // patterns per tile (up to 10 alleles, 66 entries of 8 bytes; one
        // per tile when dominant markers double the count)
        const std::size_t tile_budgets[] = {LIKELIHOOD_TILE_BUDGET_BYTES, 1, 3 * 66 * sizeof(double)};

        for (unsigned int dominant = 0; dominant < 2; ++dominant) {
            for (unsigned int rate = 0; rate < 2; ++rate) {
                for (auto & range : ranges) {
                    for (std::size_t tile_budget : tile_budgets) {
                        std::shared_ptr<PopulationNode> by_pattern = build_tree();
                        std::shared_ptr<PopulationNode> by_node = build_tree();
                        const double expected = get_log_likelihood_for_pattern_range(
                                *by_pattern, red_allele_counts, allele_counts, weights,
                                range[0], range[1], us[rate], vs[rate], 1.0, 2.0, dominant == 1);
                        const double got = get_log_likelihood_for_pattern_range_by_node(
                                *by_node, red_allele_counts, allele_counts, weights,
                                range[0], range[1], us[rate], vs[rate], 1.0, 2.0, dominant == 1,
                                tile_budget);
                        REQUIRE(same_bits(got, expected));
                    }
                }
            }
        }
    }
}

TEST_CASE("Testing the likelihood with cached branch partials matches without",
        "[likelihood]") {

    SECTION("Testing reuse through branch, size, order, topology, rate and data changes") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        // One tile, three patterns per tile; a roomy cache, one small
        // enough to evict within a calculation, and one too small for any
        // entry
        const std::size_t tile_budgets[] = {LIKELIHOOD_TILE_BUDGET_BYTES, 3 * 66 * sizeof(double)};
        const std::size_t cache_budgets[] = {LIKELIHOOD_CACHE_BUDGET_BYTES, 4096, 1};

        for (std::size_t tile_budget : tile_budgets) {
            for (std::size_t cache_budget : cache_budgets) {
                std::vector< std::vector<unsigned int> > red_allele_counts = {
                    {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
                std::shared_ptr<PopulationNode> root = build_tree();
                std::shared_ptr<PopulationNode> a = root->get_child(0);
                std::shared_ptr<PopulationNode> leaf2 = root->get_child(1);
                BranchPartialsCache cache;
                double u = 1.0;
                double v = 1.0;

                // Each step changes the tree, then the cached result must
                // match the uncached pattern-by-pattern result on the same
                // tree.
                for (unsigned int step = 0; step < 10; ++step) {
                    if (step == 2) {
                        leaf2->set_population_size(0.0045);
                    }
                    else if (step == 3) {
                        a->set_height(0.12);
                    }
                    else if (step == 4) {
                        // child order: (a, leaf 2, u) -> (leaf 2, u, a)
                        root->remove_child(a);
                        root->add_child(a);
                    }
                    else if (step == 5) {
                        // topology: leaf 2 moves under a
                        root->remove_child(leaf2);
                        a->add_child(leaf2);
                        root->resize_all();
                    }
                    else if (step == 6) {
                        // and back
                        a->remove_child(leaf2);
                        root->add_child(leaf2);
                        root->resize_all();
                    }
                    else if (step == 7) {
                        u = 0.8;
                        v = 1.4;
                    }
                    else if (step == 8) {
                        // data edited in place, same rows and sizes (as
                        // folding a pattern does)
                        red_allele_counts.at(0) = {2, 2, 2, 0};
                    }
                    const double expected = get_log_likelihood_for_pattern_range(
                            *root, red_allele_counts, allele_counts, weights,
                            0, 6, u, v, 1.0, 2.0, false);

                    const double got = get_log_likelihood_for_pattern_range_by_node(
                            *root, red_allele_counts, allele_counts, weights,
                            0, 6, u, v, 1.0, 2.0, false,
                            tile_budget, &cache, cache_budget);

                    REQUIRE(same_bits(got, expected));
                    REQUIRE(cache.get_bytes() <= cache_budget);
                    if (cache_budget == 1) {
                        REQUIRE(cache.get_number_of_entries() == 0);
                    }
                    else {
                        REQUIRE(cache.get_number_of_entries() > 0);
                    }
                }
            }
        }
    }
}

TEST_CASE("Testing the node-by-node likelihood stops at a zero likelihood and falls back after a failed solve",
        "[likelihood]") {

    SECTION("Testing a pattern with zero likelihood in the middle of a tile") {
        // With u = 1 and v = 0 every pattern with both alleles has zero
        // likelihood, and the all-green patterns do not
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 2, 4, 1}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector< std::vector<unsigned int> > green(allele_counts.size(), std::vector<unsigned int>(4, 0));
        const std::vector<unsigned int> weights = {3, 1, 2, 5, 2};
        const std::size_t tile_budgets[] = {LIKELIHOOD_TILE_BUDGET_BYTES, 2 * 66 * sizeof(double), 1};
        const double minus_infinity = -std::numeric_limits<double>::infinity();

        for (unsigned int zero_at = 0; zero_at < allele_counts.size(); ++zero_at) {
            std::vector< std::vector<unsigned int> > red_allele_counts = green;
            red_allele_counts.at(zero_at) = allele_counts.at(zero_at);
            red_allele_counts.at(zero_at).at(0) = std::min(1u, allele_counts.at(zero_at).at(0));
            for (std::size_t tile_budget : tile_budgets) {
                std::shared_ptr<PopulationNode> by_pattern = build_tree();
                std::shared_ptr<PopulationNode> by_node = build_tree();
                BranchPartialsCache cache;
                const double expected = get_log_likelihood_for_pattern_range(
                        *by_pattern, red_allele_counts, allele_counts, weights,
                        0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false);
                REQUIRE(expected == minus_infinity);
                for (BranchPartialsCache * c : {(BranchPartialsCache *)nullptr, &cache}) {
                    const double got = get_log_likelihood_for_pattern_range_by_node(
                            *by_node, red_allele_counts, allele_counts, weights,
                            0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false,
                            tile_budget, c);
                    INFO("zero at " << zero_at << ", tile budget " << tile_budget);
                    REQUIRE(got == minus_infinity);
                }
            }
        }

        // No zero pattern: finite, and the same as pattern by pattern
        std::shared_ptr<PopulationNode> by_pattern = build_tree();
        std::shared_ptr<PopulationNode> by_node = build_tree();
        const double expected = get_log_likelihood_for_pattern_range(
                *by_pattern, green, allele_counts, weights,
                0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false);
        REQUIRE(std::isfinite(expected));
        REQUIRE(same_bits(get_log_likelihood_for_pattern_range_by_node(
                *by_node, green, allele_counts, weights,
                0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false), expected));
    }

    SECTION("Testing a failed solve falls back to the pattern-by-pattern result") {
        // The root's conditionals cannot be solved for 2 or more alleles
        // under these values, so a tile holding the second pattern fails
        // before any likelihood is looked at; the first pattern, one
        // allele at the root, has zero likelihood. Pattern by pattern stops
        // there and never reaches the failure, so the fallback returns
        // -infinity where the tile throws.
        const double u = 6.5048614857721923e+31;
        const double v = 91108795623084.422;
        const double mutation_rate = 4775.3423727389736;
        const double root_size = 15167906408386488.0;
        const std::vector< std::vector<unsigned int> > allele_counts = {{1, 0, 0, 0}, {3, 2, 4, 1}};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {{0, 0, 0, 0}, {1, 1, 2, 0}};
        const std::vector<unsigned int> weights = {1, 1};
        const double minus_infinity = -std::numeric_limits<double>::infinity();
        const std::size_t tile_budgets[] = {LIKELIHOOD_TILE_BUDGET_BYTES, 1};

        std::shared_ptr<PopulationNode> by_pattern = build_tree();
        by_pattern->set_population_size(root_size);
        REQUIRE(get_log_likelihood_for_pattern_range(
                *by_pattern, red_allele_counts, allele_counts, weights,
                0, 2, u, v, mutation_rate, 2.0, false) == minus_infinity);
        REQUIRE_THROWS_AS(get_log_likelihood_for_pattern_range(
                *by_pattern, red_allele_counts, allele_counts, weights,
                1, 2, u, v, mutation_rate, 2.0, false), EcoevolityError);

        for (std::size_t tile_budget : tile_budgets) {
            for (unsigned int with_cache = 0; with_cache < 2; ++with_cache) {
                std::shared_ptr<PopulationNode> by_node = build_tree();
                by_node->set_population_size(root_size);
                BranchPartialsCache cache;
                INFO("tile budget " << tile_budget << ", cache " << with_cache);
                // Both patterns: the fallback finds the zero first
                REQUIRE(get_log_likelihood_for_pattern_range_by_node(
                        *by_node, red_allele_counts, allele_counts, weights,
                        0, 2, u, v, mutation_rate, 2.0, false,
                        tile_budget, with_cache ? &cache : nullptr) == minus_infinity);
                // The failing pattern alone: the fallback fails too
                REQUIRE_THROWS_AS(get_log_likelihood_for_pattern_range_by_node(
                        *by_node, red_allele_counts, allele_counts, weights,
                        1, 2, u, v, mutation_rate, 2.0, false,
                        tile_budget, with_cache ? &cache : nullptr), EcoevolityError);
            }
        }
    }
}

namespace {

bool same_rows(
        const std::vector< std::vector<double> > & got,
        const std::vector< std::vector<double> > & expected,
        const unsigned int N) {
    if ((got.size() < N + 1) || (expected.size() != N + 1)) {
        return false;
    }
    for (unsigned int n = 1; n <= N; ++n) {
        if (got.at(n).size() != expected.at(n).size()) {
            return false;
        }
        for (unsigned int r = 0; r < got.at(n).size(); ++r) {
            if (! same_bits(got.at(n).at(r), expected.at(n).at(r))) {
                return false;
            }
        }
    }
    return true;
}

struct RootParameters {
    double population_size;
    double u;
    double v;
    double mutation_rate;
    double ploidy;
};

const RootParameters root_parameters[] = {
    {0.01, 1.0, 1.0, 1.0, 2.0},
    {0.0003, 0.8, 1.4, 1.0, 2.0},
    {0.5, 1.0, 1.0, 2.5, 1.0},
    {0.02, 1.3, 0.7, 0.9, 2.0},
};

// Reproducible values in [lo, hi) from a counter
double pseudo_random(unsigned int & state, const double lo, const double hi) {
    state = state * 1664525u + 1013904223u;
    return lo + (hi - lo) * ((state >> 8) / 16777216.0);
}

// The previous constant-pattern correction: the root's conditionals computed
// afresh for every pattern
double reference_constant_correction(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> > & unique_allele_counts,
        const std::vector<unsigned int> & weights,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool dominant,
        const bool constrained) {
    double lnl_correction = 0.0;
    for (unsigned int i = 0; i < weights.size(); ++i) {
        std::vector<unsigned int> red_allele_counts(unique_allele_counts.at(i).size(), 0);
        double all_green = compute_pattern_likelihood(root, red_allele_counts,
                unique_allele_counts.at(i), u, v, mutation_rate, ploidy, dominant);
        double all_red = all_green;
        if (! constrained) {
            all_red = compute_pattern_likelihood(root, unique_allele_counts.at(i),
                    unique_allele_counts.at(i), u, v, mutation_rate, ploidy, dominant);
        }
        double variable = 1.0 - all_green - all_red;
        if (variable <= 0.0) {
            return -std::numeric_limits<double>::infinity();
        }
        lnl_correction += (weights.at(i) * std::log(variable));
    }
    return lnl_correction;
}

} // namespace

TEST_CASE("Testing the root conditionals shared by patterns match computing them per pattern",
        "[likelihood]") {

    SECTION("Testing rows for allele counts 1 to 80 asked for in any order") {
        std::vector<unsigned int> ascending;
        std::vector<unsigned int> descending;
        for (unsigned int n = 1; n <= 80; ++n) {
            ascending.push_back(n);
            descending.push_back(81 - n);
        }
        // Growing, shrinking, repeated and tied counts
        const std::vector<unsigned int> mixed = {
            5, 80, 3, 40, 80, 1, 41, 2, 2, 17, 18, 79, 6, 64, 72, 73, 7, 80, 12};
        const std::vector< std::vector<unsigned int> > orders = {ascending, descending, mixed};
        for (const RootParameters & p : root_parameters) {
            std::vector< std::vector< std::vector<double> > > expected(81);
            for (unsigned int n = 1; n <= 80; ++n) {
                expected.at(n) = compute_root_probabilities(
                        n, p.population_size, p.u, p.v, p.mutation_rate, p.ploidy);
            }
            for (const std::vector<unsigned int> & order : orders) {
                RootConditionals conditionals(
                        p.population_size, p.u, p.v, p.mutation_rate, p.ploidy);
                unsigned int largest = 0;
                for (unsigned int n : order) {
                    const std::vector< std::vector<double> > & got = conditionals.get(n);
                    largest = std::max(largest, n);
                    REQUIRE(conditionals.get_allele_count() == largest);
                    // Rows 1..n are bitwise those of the direct computation
                    // for n, and the table is the direct one for the largest
                    // count so far
                    REQUIRE(same_rows(got, expected.at(n), n));
                    REQUIRE(same_rows(got, expected.at(largest), largest));
                }
            }
        }
    }

    SECTION("Testing the root likelihood, with the clamps and NaN handling") {
        for (const RootParameters & p : root_parameters) {
            RootConditionals conditionals(
                    p.population_size, p.u, p.v, p.mutation_rate, p.ploidy);
            unsigned int state = 12345;
            const unsigned int counts[] = {
                30, 2, 1, 80, 17, 64, 3, 80, 5, 72, 9, 1, 44, 45, 8, 80, 23, 11};
            unsigned int kind = 0;
            for (unsigned int N : counts) {
                for (unsigned int k = 0; k < 6; ++k, ++kind) {
                    std::vector<double> probs(((N + 1) * (N + 2)) / 2 - 1);
                    for (double & x : probs) {
                        x = pseudo_random(state, 0.0, 1.0);
                    }
                    if (k == 1) {
                        // a negative sum
                        for (double & x : probs) {
                            x = -x;
                        }
                    }
                    else if (k == 2) {
                        probs.at(probs.size() / 2) = std::numeric_limits<double>::quiet_NaN();
                    }
                    else if (k == 3) {
                        // underflow: tiny values
                        for (double & x : probs) {
                            x *= 1e-300;
                        }
                    }
                    else if (k == 4) {
                        probs.assign(probs.size(), 0.0);
                    }
                    else if (k == 5) {
                        // a mix of signs, as numerical error leaves
                        for (unsigned int i = 0; i < probs.size(); i += 3) {
                            probs.at(i) = -probs.at(i);
                        }
                    }
                    BiallelicPatternProbabilityMatrix m(N, probs);
                    const double expected = compute_root_likelihood(m,
                            p.population_size, p.u, p.v, p.mutation_rate, p.ploidy);
                    const double got = compute_root_likelihood(m, conditionals);
                    REQUIRE(same_bits(got, expected));
                    if (k == 1 || k == 2) {
                        REQUIRE(got == 0.0);
                    }
                }
            }
        }
    }

    SECTION("Testing the root of a one-allele pattern and an empty root") {
        RootConditionals conditionals(0.01, 1.0, 1.0, 1.0, 2.0);
        // The direct computation has no rows for an empty root; so does this
        // (with or without a table already held)
        REQUIRE_THROWS(compute_root_probabilities(0, 0.01, 1.0, 1.0, 1.0, 2.0));
        REQUIRE_THROWS(conditionals.get(0));
        conditionals.get(10);
        REQUIRE_THROWS(conditionals.get(0));
        REQUIRE(same_rows(conditionals.get(1),
                compute_root_probabilities(1, 0.01, 1.0, 1.0, 1.0, 2.0), 1));
    }

    SECTION("Testing node by node over tiles of growing, shrinking and mixed allele counts") {
        std::vector< std::vector<unsigned int> > allele_counts = {
            {5, 4, 6, 3}, {20, 15, 18, 12}, {2, 1, 1, 1}, {0, 10, 25, 7},
            {30, 0, 30, 10}, {8, 8, 8, 8}, {1, 0, 0, 1}, {0, 0, 40, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2, 4, 1};
        // Ascending, descending and as given
        std::vector< std::vector< std::vector<unsigned int> > > data_sets;
        data_sets.push_back(allele_counts);
        std::sort(allele_counts.begin(), allele_counts.end(),
                [](const std::vector<unsigned int> & a, const std::vector<unsigned int> & b) {
                    return std::accumulate(a.begin(), a.end(), 0u) < std::accumulate(b.begin(), b.end(), 0u);
                });
        data_sets.push_back(allele_counts);
        std::reverse(allele_counts.begin(), allele_counts.end());
        data_sets.push_back(allele_counts);
        // One pattern per tile, a few per tile, and all in one tile
        const std::size_t tile_budgets[] = {1, 3 * 1891 * sizeof(double), LIKELIHOOD_TILE_BUDGET_BYTES};

        for (const std::vector< std::vector<unsigned int> > & counts : data_sets) {
            std::vector< std::vector<unsigned int> > red_counts;
            for (unsigned int i = 0; i < counts.size(); ++i) {
                std::vector<unsigned int> red;
                for (unsigned int c : counts.at(i)) {
                    red.push_back((c * (i % 3 + 1)) / 4);
                }
                red_counts.push_back(red);
            }
            for (unsigned int dominant = 0; dominant < 2; ++dominant) {
                for (std::size_t tile_budget : tile_budgets) {
                    std::shared_ptr<PopulationNode> by_pattern = build_tree();
                    std::shared_ptr<PopulationNode> by_node = build_tree();
                    const double expected = get_log_likelihood_for_pattern_range(
                            *by_pattern, red_counts, counts, weights,
                            0, counts.size(), 1.0, 1.0, 1.0, 2.0, dominant == 1);
                    const double got = get_log_likelihood_for_pattern_range_by_node(
                            *by_node, red_counts, counts, weights,
                            0, counts.size(), 1.0, 1.0, 1.0, 2.0, dominant == 1,
                            tile_budget);
                    REQUIRE(same_bits(got, expected));
                }
            }
        }
    }

    SECTION("Testing the constant-pattern correction") {
        const std::vector< std::vector<unsigned int> > unique_allele_counts = {
            {5, 4, 6, 3}, {20, 15, 18, 12}, {2, 1, 1, 1}, {0, 10, 25, 7},
            {30, 0, 30, 10}, {1, 0, 0, 1}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        const double us[] = {1.0, 0.8};
        const double vs[] = {1.0, 1.4};
        for (unsigned int rate = 0; rate < 2; ++rate) {
            for (unsigned int dominant = 0; dominant < 2; ++dominant) {
                for (unsigned int constrained = 0; constrained < 2; ++constrained) {
                    std::shared_ptr<PopulationNode> expected_root = build_tree();
                    std::shared_ptr<PopulationNode> got_root = build_tree();
                    const double expected = reference_constant_correction(
                            *expected_root, unique_allele_counts, weights,
                            us[rate], vs[rate], 1.0, 2.0, dominant == 1, constrained == 1);
                    double got = 0.0;
                    compute_constant_pattern_log_likelihood_correction(
                            *got_root, unique_allele_counts, weights,
                            us[rate], vs[rate], 1.0, 2.0, dominant == 1, constrained == 1, got);
                    REQUIRE(same_bits(got, expected));
                }
            }
        }
    }
}

namespace {

// merge_top_of_branch_partials() as it was before its loop was rewritten
// with raw pointers: checked indexing, the same statements
void reference_merge_top_of_branch_partials(
        const unsigned int allele_count_child1,
        const unsigned int allele_count_child2,
        std::vector<double> & top_partials_child1,
        std::vector<double> & top_partials_child2,
        unsigned int & merged_allele_count,
        std::vector<double> & merged_pattern_probs) {
    for (unsigned int n = 1; n <= allele_count_child1; ++n) {
        double b_nr = 1.0;
        for (unsigned int r = 0; r <= n; ++r) {
            top_partials_child1.at(((n*(n+1))/2)-1+r) *= b_nr;
            b_nr *= ((double)n - r)/(r+1);
        }
    }

    for (unsigned int n = 1; n <= allele_count_child2; ++n) {
        double b_nr = 1.0;
        for (unsigned int r = 0; r <= n; ++r) {
            top_partials_child2.at(((n*(n+1))/2)-1+r) *= b_nr;
            b_nr *= ((double)n - r)/(r+1);
        }
    }

    unsigned int allele_count = allele_count_child1 + allele_count_child2;
    merged_pattern_probs.assign(
            ((((allele_count + 1) * (allele_count + 2))/2) - 1),
            0);
    for (unsigned int n1 = 1; n1 <= allele_count_child1; ++n1) {
        for (unsigned int r1 = 0; r1 <= n1; ++r1) {
            double f11 = top_partials_child1.at(n1*(n1+1)/2-1+r1);
            for (unsigned int n2 = 1; n2 <= allele_count_child2; ++n2) {
                for (unsigned int r2 = 0; r2 <= n2; ++r2) {
                    merged_pattern_probs.at((n1+n2)*(n1+n2+1)/2-1+(r1+r2)) += f11 * top_partials_child2.at(n2*(n2+1)/2-1+r2);
                }
            }
        }
    }

    for (unsigned int n = 1; n <= allele_count; ++n) {
        double b_nr = 1.0;
        for (unsigned int r = 0; r <= n; ++r) {
            double f_nr = merged_pattern_probs.at(n*(n+1)/2-1+r);
            f_nr /= b_nr;
            f_nr = std::max(f_nr, 0.0);
            merged_pattern_probs.at(n*(n+1)/2-1+r) = f_nr;
            b_nr *= ((double)n - r)/(r+1);

        }
    }
    merged_allele_count = allele_count;
}

// merge_child_partials() on top of the reference merge
BiallelicPatternProbabilityMatrix reference_merge_child_partials(
        const std::vector<const BiallelicPatternProbabilityMatrix *>& child_top_partials) {
    std::vector<unsigned int> with_alleles;
    for (unsigned int i = 0; i < child_top_partials.size(); ++i) {
        if (child_top_partials.at(i)->get_allele_count() > 0) {
            with_alleles.push_back(i);
        }
    }
    if (with_alleles.size() < 1) {
        return BiallelicPatternProbabilityMatrix(0, 0);
    }
    if (with_alleles.size() == 1) {
        return BiallelicPatternProbabilityMatrix(*child_top_partials.at(with_alleles.at(0)));
    }
    unsigned int merged_allele_count = child_top_partials.at(with_alleles.at(0))->get_allele_count();
    std::vector<double> merged = child_top_partials.at(with_alleles.at(0))->get_pattern_prob_matrix();
    for (unsigned int i = 1; i < with_alleles.size(); ++i) {
        std::vector<double> probs1 = merged;
        unsigned int count1 = merged_allele_count;
        unsigned int count2 = child_top_partials.at(with_alleles.at(i))->get_allele_count();
        std::vector<double> probs2 = child_top_partials.at(with_alleles.at(i))->get_pattern_prob_matrix();
        reference_merge_top_of_branch_partials(count1, count2, probs1, probs2,
                merged_allele_count, merged);
    }
    return BiallelicPatternProbabilityMatrix(merged_allele_count, merged);
}

bool same_vector_bits(const std::vector<double> & a, const std::vector<double> & b) {
    return (a.size() == b.size()) &&
            (a.empty() || (std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0));
}

// Every kernel this CPU has merges exactly as the
// checked-indexing reference does, in the merged vector, the count and the
// children's in-place scaled partials
void require_merge_matches_reference(
        const unsigned int a1,
        const unsigned int a2,
        const std::vector<double> & p1,
        const std::vector<double> & p2) {
    std::vector<double> expected1 = p1;
    std::vector<double> expected2 = p2;
    std::vector<double> expected_merged(3, 7.0);
    unsigned int expected_count = 0;
    reference_merge_top_of_branch_partials(a1, a2, expected1, expected2,
            expected_count, expected_merged);

    std::vector<double> first_merged;
    std::vector<double> first1;
    std::vector<double> first2;
    bool have_first = false;
    for (const kernel_dispatch::Kernel & kernel : kernel_dispatch::available_kernels()) {
        std::vector<double> got1 = p1;
        std::vector<double> got2 = p2;
        std::vector<double> got_merged(5, 3.0);
        unsigned int got_count = 0;
        merge_top_of_branch_partials(a1, a2, got1, got2, got_count, got_merged, kernel);
        INFO("kernel " << kernel.name() << ", " << a1 << " and " << a2 << " alleles");
        REQUIRE(got_count == expected_count);
        REQUIRE(same_vector_bits(got_merged, expected_merged));
        REQUIRE(same_vector_bits(got1, expected1));
        REQUIRE(same_vector_bits(got2, expected2));
        // and every kernel gives the bits of every other, not only the reference's
        if (have_first) {
            REQUIRE(same_vector_bits(got_merged, first_merged));
            REQUIRE(same_vector_bits(got1, first1));
            REQUIRE(same_vector_bits(got2, first2));
        }
        else {
            first_merged = got_merged;
            first1 = got1;
            first2 = got2;
            have_first = true;
        }
    }
}

std::vector<double> random_partials(
        const unsigned int allele_count,
        unsigned int & state,
        const unsigned int kind) {
    std::vector<double> probs(((allele_count + 1) * (allele_count + 2)) / 2 - 1);
    for (double & x : probs) {
        x = pseudo_random(state, 0.0, 1.0);
        if (kind == 1) {
            // numerical error leaves small negatives, and zeros
            const double y = pseudo_random(state, 0.0, 1.0);
            if (y < 0.2) {
                x = -x * 1e-12;
            }
            else if (y < 0.4) {
                x = 0.0;
            }
        }
        else if (kind == 2) {
            x *= 1e-200;
        }
    }
    if (kind == 3 && ! probs.empty()) {
        probs.at(probs.size() / 3) = std::numeric_limits<double>::quiet_NaN();
    }
    else if (kind == 4 && ! probs.empty()) {
        probs.at(probs.size() / 2) = std::numeric_limits<double>::infinity();
    }
    else if (kind == 5) {
        // large enough that scaling by the binomials overflows
        for (std::size_t i = 0; i < probs.size(); i += 5) {
            probs.at(i) *= 1e305;
        }
    }
    return probs;
}

} // namespace

namespace {

// Exact doubles, written as hex strings (C99 hex floats, read by strtod);
// the arithmetic of the likelihood is plain IEEE multiplies, adds and
// divides in a fixed order, so these are the same on every compiler and
// target as long as nothing fuses a multiply and an add
double hex_double(const char * text) {
    return std::strtod(text, nullptr);
}

} // namespace

TEST_CASE("Testing a merge and a matrix exponential against fixed bits",
        "[likelihood]") {

    // Every other test compares two paths compiled into the same binary, so
    // a build that fuses multiplies and adds (no -ffp-contract=off) would
    // pass them all with different numbers. These expected values were
    // produced with -ffp-contract=off and are checked on arm64 (Clang) and
    // x86-64 (GCC), every merge kernel included.
    SECTION("Testing the merge of a 4- and a 3-allele branch") {
        static const char * const expected_text[] = {
    "0x0p+0", "0x0p+0", "0x1.d41d41d41d41dp-7",
    "0x1.7c57c57c57c58p-7", "0x1.3333333333333p-7", "0x1.427a8e0f475aep-6",
    "0x1.11b781de844eap-6", "0x1.d28b34ab5006cp-7", "0x1.8ef606a63bd81p-7",
    "0x1.4d880bb3ee722p-6", "0x1.24801f0c2e338p-6", "0x1.01875e4758d2ap-6",
    "0x1.c70987de4f596p-7", "0x1.933774a12e257p-7", "0x1.a166e33b007cdp-7",
    "0x1.7639f2fb58ab5p-7", "0x1.50ebff74d40f7p-7", "0x1.308ba224123e2p-7",
    "0x1.145597cd2fb11p-7", "0x1.f754e7fa4b2c8p-8", "0x1.82d82d82d82d8p-8",
    "0x1.602f9c9362cfbp-8", "0x1.41b4b03d0d1ffp-8", "0x1.26cc5fbd9b092p-8",
    "0x1.0ef5a8ca71d7bp-8", "0x1.f388e10cab529p-9", "0x1.cdbb1cdbb1cdcp-9",
    "0x1.111111111111p-9", "0x1.f81f81f81f81ep-10", "0x1.d2880f2f5ddc8p-10",
    "0x1.b0ca97a229ad9p-10", "0x1.926b97fdd5f6ep-10", "0x1.77017eb8d59bep-10",
    "0x1.5e31ae713611ep-10", "0x1.47ae147ae147bp-10",
        };
        std::vector<double> top1(14);
        std::vector<double> top2(9);
        for (unsigned int i = 0; i < top1.size(); ++i) {
            top1.at(i) = 1.0 / (i + 3.0);
        }
        for (unsigned int i = 0; i < top2.size(); ++i) {
            top2.at(i) = 0.3 / (i + 7.0);
        }
        for (const kernel_dispatch::Kernel & kernel : kernel_dispatch::available_kernels()) {
            std::vector<double> p1 = top1;
            std::vector<double> p2 = top2;
            std::vector<double> merged;
            unsigned int allele_count = 0;
            merge_top_of_branch_partials(4, 3, p1, p2, allele_count, merged, kernel);
            INFO("kernel " << kernel.name());
            REQUIRE(allele_count == 7);
            REQUIRE(merged.size() == 35);
            for (unsigned int i = 0; i < merged.size(); ++i) {
                INFO("entry " << i);
                REQUIRE(same_bits(merged.at(i), hex_double(expected_text[i])));
            }
        }
    }

    SECTION("Testing the top of a branch with 4 alleles") {
        static const char * const expected_text[] = {
    "0x1.e48915dc6eb16p-2", "0x1.8c53731f3f2b2p-2", "0x1.1508470876627p-5",
    "0x1.eb88ebb2d88fdp-6", "0x1.b8c67e1e9ae1dp-6", "0x1.14b489f0f33e6p-13",
    "0x1.fde45297c3096p-14", "0x1.d888e59d6a09bp-14", "0x1.b8223a3875e8fp-14",
    "0x1.70d44b6c4e6cp-26", "0x1.5af61a874d34p-26", "0x1.478ba8a14ce8p-26",
    "0x1.3630db73ece8p-26", "0x1.2695d2b8cb6cp-26",
        };
        std::vector<double> bottom_values(14);
        for (unsigned int i = 0; i < bottom_values.size(); ++i) {
            bottom_values.at(i) = 1.0 / (i + 5.0);
        }
        const BiallelicPatternProbabilityMatrix bottom(4, bottom_values);
        // Once with new solve factors, once reusing them
        QMatrixSolveCache solve_cache;
        for (unsigned int round = 0; round < 2; ++round) {
            const BiallelicPatternProbabilityMatrix top = get_top_of_branch_partials(
                    bottom, 0.01, 0.05, 0.8, 1.4, 1.0, 2.0, solve_cache);
            REQUIRE(top.get_allele_count() == 4);
            REQUIRE(top.get_pattern_prob_matrix().size() == 14);
            for (unsigned int i = 0; i < 14; ++i) {
                INFO("entry " << i << ", round " << round);
                REQUIRE(same_bits(top.get_pattern_prob_matrix().at(i), hex_double(expected_text[i])));
            }
        }
    }
}

TEST_CASE("Testing the merge of two branches' partials matches the checked-indexing loop",
        "[likelihood]") {

    SECTION("Testing allele counts 0 to 80 for both children, with edge values") {
        unsigned int state = 99;
        std::vector<unsigned int> counts;
        for (unsigned int n = 0; n <= 80; ++n) {
            counts.push_back(n);
        }
        for (unsigned int a1 : counts) {
            for (unsigned int a2 : counts) {
                // every small pair, and a spread of larger ones
                if (((a1 > 12) || (a2 > 12)) && (((a1 * 7 + a2 * 3) % 11) != 0)) {
                    continue;
                }
                const unsigned int kind = (a1 + 2 * a2) % 6;
                require_merge_matches_reference(a1, a2, random_partials(a1, state, kind),
                        random_partials(a2, state, (kind + 1) % 6));
            }
        }
    }

    SECTION("Testing every pair up to 48 alleles, whose rows fit the vector kernels' registers or not") {
        unsigned int state = 7;
        for (unsigned int a1 = 0; a1 <= 48; ++a1) {
            for (unsigned int a2 = 0; a2 <= 48; ++a2) {
                if ((a1 + a2) < 20) {
                    continue;
                }
                if (((a1 * 5 + a2) % 4) != 0) {
                    continue;
                }
                require_merge_matches_reference(a1, a2, random_partials(a1, state, 0),
                        random_partials(a2, state, 0));
            }
        }
    }

    SECTION("Testing counts that fill several vectors, several rows of registers, and the binomial table's limit") {
        unsigned int state = 5;
        const unsigned int pairs[][2] = {
            {60, 60}, {80, 80}, {79, 81}, {100, 3}, {3, 100}, {1, 150}, {150, 1},
            {255, 1}, {1, 255}, {250, 6}, {2, 255}, {255, 2}, {200, 1},
            {120, 8}, {8, 130}, {140, 40}};
        for (const auto & pair : pairs) {
            // The reference is cubic in the counts' squares, so skip the
            // largest pairs for the kinds that are not worth a second run
            const unsigned int kinds = ((pair[0] * pair[1]) > 4000) ? 1 : 6;
            for (unsigned int kind = 0; kind < kinds; ++kind) {
                require_merge_matches_reference(pair[0], pair[1], random_partials(pair[0], state, kind),
                        random_partials(pair[1], state, (kind + 1) % 6));
            }
        }
    }

    SECTION("Testing partials too short for the allele counts are refused") {
        std::vector<double> p1(((3 + 1) * (3 + 2)) / 2 - 1, 0.5);
        std::vector<double> p2(((2 + 1) * (2 + 2)) / 2 - 2, 0.5);
        std::vector<double> merged;
        unsigned int count = 0;
        REQUIRE_THROWS_AS(merge_top_of_branch_partials(3, 2, p1, p2, count, merged), EcoevolityError);
        p2.push_back(0.5);
        p1.pop_back();
        REQUIRE_THROWS_AS(merge_top_of_branch_partials(3, 2, p1, p2, count, merged), EcoevolityError);
    }

    SECTION("Testing polytomies, missing children and dominant markers through real branch partials") {
        const double us[] = {1.0, 0.8};
        const double vs[] = {1.0, 1.4};
        const unsigned int leaf_counts[][5] = {
            {3, 2, 4, 1, 0}, {0, 0, 5, 0, 0}, {0, 0, 0, 0, 0}, {10, 7, 0, 12, 9},
            {1, 1, 1, 1, 1}, {20, 0, 14, 8, 0}, {30, 25, 0, 0, 3}};
        unsigned int variant = 0;
        for (unsigned int dominant = 0; dominant < 2; ++dominant) {
            for (unsigned int rate = 0; rate < 2; ++rate) {
                for (const auto & counts : leaf_counts) {
                    ++variant;
                    // a polytomy of up to five children, each a leaf behind a branch
                    std::vector<BiallelicPatternProbabilityMatrix> tops;
                    QMatrixSolveCache solve_cache;
                    for (unsigned int i = 0; i < 5; ++i) {
                        const unsigned int red = (counts[i] * ((variant + i) % 3)) / 2;
                        BiallelicPatternProbabilityMatrix leaf = get_leaf_partials(red, counts[i], dominant == 1);
                        tops.push_back(get_top_of_branch_partials(leaf,
                                0.003 + 0.002 * i, 0.05 + 0.01 * i,
                                us[rate], vs[rate], 1.0, 2.0, solve_cache));
                    }
                    for (unsigned int number_of_children = 1; number_of_children <= 5; ++number_of_children) {
                        std::vector<const BiallelicPatternProbabilityMatrix *> children;
                        for (unsigned int i = 0; i < number_of_children; ++i) {
                            children.push_back(&tops.at(i));
                        }
                        const BiallelicPatternProbabilityMatrix expected = reference_merge_child_partials(children);
                        const BiallelicPatternProbabilityMatrix got = merge_child_partials(children);
                        REQUIRE(got.get_allele_count() == expected.get_allele_count());
                        REQUIRE(same_vector_bits(got.get_pattern_prob_matrix(), expected.get_pattern_prob_matrix()));
                    }
                }
            }
        }
    }
}

#ifdef BUILD_WITH_THREADS

namespace {

// The threaded total, summed in its order: the last share, then the others
// in turn, each from the pattern-by-pattern reference.
double reference_threaded_log_likelihood(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_counts,
        const std::vector< std::vector<unsigned int> >& allele_counts,
        const std::vector<unsigned int>& weights,
        unsigned int nthreads,
        double u,
        double v) {
    const unsigned int n = weights.size();
    const unsigned int batch = n / nthreads;
    double total = 0.0;
    total += get_log_likelihood_for_pattern_range(root, red_allele_counts,
            allele_counts, weights, (nthreads - 1) * batch, n, u, v, 1.0, 2.0, false);
    for (unsigned int i = 0; i < (nthreads - 1); ++i) {
        total += get_log_likelihood_for_pattern_range(root, red_allele_counts,
                allele_counts, weights, i * batch, (i + 1) * batch, u, v, 1.0, 2.0, false);
    }
    return total;
}

} // namespace

TEST_CASE("Testing the likelihood with kept worker threads matches the reference",
        "[likelihood]") {

    SECTION("Testing a workspace kept through tree, rate, data and thread count changes") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0},
            {2, 2, 4, 1}, {3, 2, 3, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2, 4, 1};
        std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0},
            {1, 1, 2, 0}, {0, 1, 1, 0}};
        std::shared_ptr<PopulationNode> root = build_tree();
        std::shared_ptr<PopulationNode> a = root->get_child(0);
        std::shared_ptr<PopulationNode> leaf2 = root->get_child(1);
        std::shared_ptr<PopulationNode> u_node = root->get_child(2);
        LikelihoodWorkspace workspace;
        double u = 1.0;
        double v = 1.0;
        unsigned int nthreads = 3;
        double correction = 0.0;

        for (unsigned int step = 0; step < 14; ++step) {
            if (step == 1) {
                leaf2->set_population_size(0.0045);
            }
            else if (step == 2) {
                a->set_height(0.12);
            }
            else if (step == 3) {
                // child order
                root->remove_child(a);
                root->add_child(a);
            }
            else if (step == 4) {
                // topology: leaf 2 moves under a
                root->remove_child(leaf2);
                a->add_child(leaf2);
                root->resize_all();
            }
            else if (step == 5) {
                // and back
                a->remove_child(leaf2);
                root->add_child(leaf2);
                root->resize_all();
            }
            else if (step == 6) {
                u = 0.8;
                v = 1.4;
            }
            else if (step == 7) {
                red_allele_counts.at(0) = {2, 2, 2, 0};
            }
            else if (step == 8) {
                // the root's height parameter replaced, as restoring does
                root->set_height_parameter(std::make_shared<PositiveRealParameter>(0.35));
            }
            else if (step == 9) {
                nthreads = 4;
            }
            else if (step == 10) {
                u_node->set_population_size(0.009);
            }
            else if (step == 11) {
                nthreads = 2;
            }
            else if (step == 12) {
                nthreads = 3;
            }
            const double expected = reference_threaded_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights, nthreads, u, v);
            const double got = get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, u, v, 1.0, 2.0, false, false, false,
                    correction, nthreads, &workspace);
            REQUIRE(same_bits(got, expected));
            // And again, unchanged
            const double again = get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, u, v, 1.0, 2.0, false, false, false,
                    correction, nthreads, &workspace);
            REQUIRE(same_bits(again, expected));
            // And without a workspace
            const double alone = get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, u, v, 1.0, 2.0, false, false, false,
                    correction, nthreads);
            REQUIRE(same_bits(alone, expected));
        }

        // One thread through the same workspace
        const double single_expected = get_log_likelihood_for_pattern_range(
                *root, red_allele_counts, allele_counts, weights, 0, 8, u, v, 1.0, 2.0, false);
        const double single = get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, u, v, 1.0, 2.0, false, false, false,
                correction, 1, &workspace);
        REQUIRE(same_bits(single, single_expected));
    }

    SECTION("Testing the constant pattern correction runs on the calling thread") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
        std::shared_ptr<PopulationNode> root = build_tree();
        double expected_correction = 0.0;
        compute_constant_pattern_log_likelihood_correction(*root, allele_counts, weights,
                1.0, 1.0, 1.0, 2.0, false, false, expected_correction);
        const double expected = reference_threaded_log_likelihood(
                *root, red_allele_counts, allele_counts, weights, 3, 1.0, 1.0);
        LikelihoodWorkspace workspace;
        double correction = 0.0;
        const double got = get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, true,
                correction, 3, &workspace);
        REQUIRE(same_bits(got, expected));
        REQUIRE(same_bits(correction, expected_correction));
    }

    SECTION("Testing a failure on any thread propagates, waits for the others, and leaves the workspace usable") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
        std::shared_ptr<PopulationNode> root = build_tree();
        std::shared_ptr<PopulationNode> u_node = root->get_child(2);
        std::shared_ptr<PopulationNode> leaf3 = u_node->get_child(0);
        LikelihoodWorkspace workspace;
        double correction = 0.0;
        const double expected = reference_threaded_log_likelihood(
                *root, red_allele_counts, allele_counts, weights, 3, 1.0, 1.0);
        for (unsigned int round = 0; round < 3; ++round) {
            // A leaf with no column in the data: every thread fails
            leaf3->set_index(9);
            REQUIRE_THROWS_AS(get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                    correction, 3, &workspace), std::out_of_range);
            leaf3->set_index(3);
            const double got = get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                    correction, 3, &workspace);
            REQUIRE(same_bits(got, expected));
        }
    }

    SECTION("Testing a copy of a workspace starts empty and a workspace can be reset") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}};
        std::shared_ptr<PopulationNode> root = build_tree();
        double correction = 0.0;
        LikelihoodWorkspace workspace;
        workspace.set_keep_workers(true);
        const double expected = reference_threaded_log_likelihood(
                *root, red_allele_counts, allele_counts, weights, 2, 1.0, 1.0);
        REQUIRE(same_bits(get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                correction, 2, &workspace), expected));
        REQUIRE(workspace.caches.size() == 2);
        REQUIRE((workspace.pool != nullptr));

        LikelihoodWorkspace copy(workspace);
        REQUIRE(copy.caches.empty());
        REQUIRE(! copy.pool);
        REQUIRE(same_bits(get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                correction, 2, &copy), expected));

        LikelihoodWorkspace assigned;
        assigned = workspace;
        REQUIRE(assigned.caches.empty());
        REQUIRE(! assigned.pool);

        workspace.reset();
        REQUIRE(workspace.caches.empty());
        REQUIRE(! workspace.pool);
        REQUIRE(same_bits(get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                correction, 2, &workspace), expected));
    }
}

#endif

namespace {

// Both clades have the same shape, leaf indices, heights and population
// sizes, bit for bit
void require_same_clade(const PopulationNode& x, const PopulationNode& y) {
    REQUIRE(x.get_number_of_children() == y.get_number_of_children());
    REQUIRE(x.get_height() == y.get_height());
    REQUIRE(x.get_population_size() == y.get_population_size());
    if (x.is_leaf()) {
        REQUIRE(x.get_index() == y.get_index());
    }
    for (unsigned int i = 0; i < x.get_number_of_children(); ++i) {
        require_same_clade(*x.get_child(i), *y.get_child(i));
    }
}

} // namespace

TEST_CASE("Test worker clade clones of PopulationNode", "[PopulationNode]") {

    SECTION("Testing a clone shares nothing and is kept in step with its source") {
        std::shared_ptr<PopulationNode> root = std::make_shared<PopulationNode>("root", 1.0);
        std::shared_ptr<PopulationNode> a = std::make_shared<PopulationNode>("a", 0.5);
        std::shared_ptr<PopulationNode> b = std::make_shared<PopulationNode>("b", 0.25);
        std::shared_ptr<PopulationNode> leaf0 = std::make_shared<PopulationNode>(0, "leaf 0", 0.0);
        std::shared_ptr<PopulationNode> leaf1 = std::make_shared<PopulationNode>(1, "leaf 1", 0.0);
        std::shared_ptr<PopulationNode> leaf2 = std::make_shared<PopulationNode>(2, "leaf 2", 0.0);
        std::shared_ptr<PopulationNode> leaf3 = std::make_shared<PopulationNode>(3, "leaf 3", 0.0);
        root->add_child(a);
        root->add_child(b);
        a->add_child(leaf0);
        a->add_child(leaf1);
        b->add_child(leaf2);
        b->add_child(leaf3);
        root->set_population_size(0.01);
        a->set_population_size(0.02);
        b->set_population_size(0.03);
        leaf0->set_population_size(0.004);
        leaf1->set_population_size(0.005);
        leaf2->set_population_size(0.006);
        leaf3->set_population_size(0.007);

        std::shared_ptr<PopulationNode> clone = root->get_worker_clade_clone();
        REQUIRE(clone != root);
        REQUIRE(clone->is_root());
        require_same_clade(*root, *clone);
        REQUIRE(clone->get_height_parameter() != root->get_height_parameter());
        REQUIRE(clone->get_population_size_parameter() != root->get_population_size_parameter());
        REQUIRE(clone->get_child(0)->get_parent() == clone);
        REQUIRE(clone->get_child(0)->get_length() == root->get_child(0)->get_length());

        // Nothing is shared: changing the source does not move the clone
        a->set_height(0.4);
        leaf3->set_population_size(0.5);
        REQUIRE(clone->get_child(0)->get_height() == 0.5);
        REQUIRE(clone->get_child(1)->get_child(1)->get_population_size() == 0.007);

        // Values are copied across, and the nodes are the ones already there
        std::vector< std::shared_ptr<PopulationNode> > before;
        before.push_back(clone);
        before.push_back(clone->get_child(0));
        before.push_back(clone->get_child(1));
        before.push_back(clone->get_child(0)->get_child(0));
        before.push_back(clone->get_child(1)->get_child(1));
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);
        REQUIRE(clone == before.at(0));
        REQUIRE(clone->get_child(0) == before.at(1));
        REQUIRE(clone->get_child(1) == before.at(2));
        REQUIRE(clone->get_child(0)->get_child(0) == before.at(3));
        REQUIRE(clone->get_child(1)->get_child(1) == before.at(4));

        // Child order and leaf indices follow the source
        root->remove_child(a);
        root->add_child(a);
        leaf0->set_index(5);
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);
        // (nodes are matched by position, so these are the same nodes, with
        // the other children's values now)
        REQUIRE(clone->get_child(0) == before.at(1));
        REQUIRE(clone->get_child(1) == before.at(2));

        // A leaf moves under another node and back: the nodes whose number
        // of children changed get new children, the rest are kept
        b->remove_child(leaf3);
        a->add_child(leaf3);
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);
        REQUIRE(clone->get_child(0)->get_number_of_children() == 1);
        REQUIRE(clone->get_child(1)->get_number_of_children() == 3);
        REQUIRE(clone->get_child(0)->get_parent() == clone);
        a->remove_child(leaf3);
        b->add_child(leaf3);
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);

        // A node loses its children altogether, then gets them back
        a->remove_child(leaf0);
        a->remove_child(leaf1);
        a->set_index(7);
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);
        REQUIRE(clone->get_child(1)->is_leaf());
        a->add_child(leaf0);
        a->add_child(leaf1);
        clone->copy_clade_values_from(*root);
        require_same_clade(*root, *clone);
        REQUIRE(clone->get_child(1)->get_number_of_children() == 2);
    }
}

namespace {

// Puts the process-wide cache budget back when a test ends, however it ends
struct CacheBudgetGuard {
    std::size_t saved;
    CacheBudgetGuard() : saved(BranchCacheLedger::get_total_budget()) { }
    ~CacheBudgetGuard() { BranchCacheLedger::set_total_budget(saved); }
};

std::size_t sum_of_cache_bytes(const std::vector<LikelihoodWorkspace> & workspaces) {
    std::size_t total = 0;
    for (const LikelihoodWorkspace & workspace : workspaces) {
        for (const BranchPartialsCache & cache : workspace.caches) {
            total += cache.get_bytes();
        }
    }
    return total;
}

} // namespace

TEST_CASE("Testing the branch caches of several trees share one budget",
        "[likelihood]") {

    SECTION("Testing the bytes held by the caches of six trees together") {
        CacheBudgetGuard guard;
        const std::size_t baseline = BranchCacheLedger::get_bytes_held();
        const unsigned int baseline_caches = BranchCacheLedger::get_number_of_caches();
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0},
            {2, 2, 4, 1}, {3, 2, 3, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2, 4, 1};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0},
            {1, 1, 2, 0}, {0, 1, 1, 0}};
        const unsigned int number_of_trees = 6;
        std::vector< std::shared_ptr<PopulationNode> > roots;
        for (unsigned int t = 0; t < number_of_trees; ++t) {
            roots.push_back(build_tree());
        }

        // Every tree calculates a likelihood, with its own population sizes
        // and thread count. The result must not depend on the cache, the
        // caches together must hold what the ledger says, and with `strict`
        // (a budget in force from the start) never more than the total.
        // After a budget is lowered, caches give back their bytes only as
        // each calculates in turn, so the total holds at the end of a round.
        auto calculate_all = [&](std::vector<LikelihoodWorkspace> & workspaces,
                unsigned int step, const bool strict) {
            for (unsigned int t = 0; t < number_of_trees; ++t) {
                roots.at(t)->get_child(1)->set_population_size(0.003 + (0.0001 * (t + step)));
                const unsigned int nthreads = 1 + (t % 3);
                double correction = 0.0;
                const double expected = get_log_likelihood(
                        *roots.at(t), red_allele_counts, allele_counts, weights,
                        allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                        correction, nthreads);
                const double got = get_log_likelihood(
                        *roots.at(t), red_allele_counts, allele_counts, weights,
                        allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                        correction, nthreads, &workspaces.at(t));
                REQUIRE(same_bits(got, expected));
                REQUIRE(BranchCacheLedger::get_bytes_held() - baseline == sum_of_cache_bytes(workspaces));
                if (strict) {
                    REQUIRE(BranchCacheLedger::get_bytes_held() <= BranchCacheLedger::get_total_budget());
                }
            }
            REQUIRE(BranchCacheLedger::get_bytes_held() <= BranchCacheLedger::get_total_budget());
        };

        // Roomy: every tree keeps what it computes
        std::size_t roomy = 0;
        {
            std::vector<LikelihoodWorkspace> workspaces(number_of_trees);
            BranchCacheLedger::set_total_budget(baseline + LIKELIHOOD_CACHE_BUDGET_BYTES);
            calculate_all(workspaces, 0, true);
            calculate_all(workspaces, 1, true);
            roomy = BranchCacheLedger::get_bytes_held() - baseline;
            REQUIRE(roomy > 0);
            REQUIRE(BranchCacheLedger::get_number_of_caches() > baseline_caches);
        }
        REQUIRE(BranchCacheLedger::get_bytes_held() == baseline);

        // A third of that, in force from the start: the trees together stay
        // within it at every moment, though each of them would hold more,
        // and still hold something
        const std::size_t tight = roomy / 3;
        {
            std::vector<LikelihoodWorkspace> workspaces(number_of_trees);
            BranchCacheLedger::set_total_budget(baseline + tight);
            for (unsigned int step = 0; step < 4; ++step) {
                calculate_all(workspaces, step, true);
                REQUIRE(BranchCacheLedger::get_bytes_held() > baseline);
            }
        }
        REQUIRE(BranchCacheLedger::get_bytes_held() == baseline);

        // A budget lowered while the caches are full: each gives back what
        // it holds as it calculates, down to nothing when no entry fits
        {
            std::vector<LikelihoodWorkspace> workspaces(number_of_trees);
            BranchCacheLedger::set_total_budget(baseline + LIKELIHOOD_CACHE_BUDGET_BYTES);
            calculate_all(workspaces, 0, true);
            BranchCacheLedger::set_total_budget(baseline + tight);
            calculate_all(workspaces, 1, false);
            REQUIRE(BranchCacheLedger::get_bytes_held() > baseline);
            BranchCacheLedger::set_total_budget(baseline + 1);
            calculate_all(workspaces, 2, false);
            REQUIRE(BranchCacheLedger::get_bytes_held() == baseline);
            BranchCacheLedger::set_total_budget(baseline + tight);
            calculate_all(workspaces, 3, true);
            REQUIRE(BranchCacheLedger::get_bytes_held() > baseline);
        }

        // Destroying the workspaces gives back their bytes and caches
        REQUIRE(BranchCacheLedger::get_bytes_held() == baseline);
        REQUIRE(BranchCacheLedger::get_number_of_caches() == baseline_caches);
    }

    SECTION("Testing a cache's share is an even part of the total") {
        CacheBudgetGuard guard;
        const unsigned int baseline_caches = BranchCacheLedger::get_number_of_caches();
        BranchCacheLedger::set_total_budget(1 << 20);
        {
            std::vector<BranchPartialsCache> caches(7);
            REQUIRE(BranchCacheLedger::get_number_of_caches() == baseline_caches + 7);
            REQUIRE(BranchCacheLedger::get_share() == (std::size_t)(1 << 20) / (baseline_caches + 7));
        }
        REQUIRE(BranchCacheLedger::get_number_of_caches() == baseline_caches);
    }
}

TEST_CASE("Testing solve factors outlive a stored copy of the tree",
        "[likelihood]") {

    SECTION("Testing take_scratch_from() matches nodes by position") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        std::shared_ptr<PopulationNode> root = build_tree();
        const double expected = get_log_likelihood_for_pattern_range(
                *root, red_allele_counts, allele_counts, weights, 0, 6, 1.0, 1.0, 1.0, 2.0, false);
        std::shared_ptr<PopulationNode> a = root->get_child(0);
        std::shared_ptr<PopulationNode> leaf2 = root->get_child(1);
        std::shared_ptr<PopulationNode> u = root->get_child(2);
        std::shared_ptr<PopulationNode> leaf0 = a->get_child(0);
        for (std::shared_ptr<PopulationNode> node : {a, leaf2, u, leaf0}) {
            REQUIRE(node->get_solve_cache().get_number_of_slots() > 0);
        }

        // A stored copy starts without tables ...
        std::shared_ptr<PopulationNode> copy = root->get_copy();
        for (unsigned int i = 0; i < 3; ++i) {
            REQUIRE(copy->get_child(i)->get_solve_cache().get_number_of_slots() == 0);
        }
        // ... and takes them over, where a node of the copy has a partner
        // with as many children; below a node that has not, nothing moves
        copy->get_child(0)->remove_child(1);
        copy->take_scratch_from(*root);
        REQUIRE(copy->get_child(0)->get_solve_cache().get_number_of_slots() > 0);
        REQUIRE(copy->get_child(1)->get_solve_cache().get_number_of_slots() > 0);
        REQUIRE(copy->get_child(2)->get_solve_cache().get_number_of_slots() > 0);
        REQUIRE(copy->get_child(2)->get_child(0)->get_solve_cache().get_number_of_slots() > 0);
        REQUIRE(copy->get_child(0)->get_child(0)->get_solve_cache().get_number_of_slots() == 0);
        REQUIRE(a->get_solve_cache().get_number_of_slots() == 0);
        REQUIRE(leaf2->get_solve_cache().get_number_of_slots() == 0);
        REQUIRE(u->get_solve_cache().get_number_of_slots() == 0);
        REQUIRE(leaf0->get_solve_cache().get_number_of_slots() > 0);

        // The tables are only reused for the inputs they were made for, so
        // wherever they went the result is the same
        std::shared_ptr<PopulationNode> full_copy = root->get_copy();
        full_copy->take_scratch_from(*root);
        full_copy->resize_all();
        const double got = get_log_likelihood_for_pattern_range(
                *full_copy, red_allele_counts, allele_counts, weights, 0, 6, 1.0, 1.0, 1.0, 2.0, false);
        REQUIRE(same_bits(got, expected));
    }

    SECTION("Testing the tree the likelihood is calculated on keeps its tables when a move is rejected") {
        BasePopulationTree tree("data/hemi129.nex", ' ', true, true);
        tree.set_root_height(0.01);
        tree.set_all_population_sizes(0.002);
        const double first = tree.compute_log_likelihood(1);
        PopulationNode & root = tree.get_mutable_root();
        REQUIRE(root.get_number_of_children() == 2);
        const unsigned int slots0 = root.get_child(0)->get_solve_cache().get_number_of_slots();
        const unsigned int slots1 = root.get_child(1)->get_solve_cache().get_number_of_slots();
        REQUIRE(slots0 > 0);
        REQUIRE(slots1 > 0);

        // A proposal that changes the root only, rejected: the stored copy
        // that replaces the tree has the tables the tree had
        tree.store_parameters();
        tree.get_mutable_root().set_population_size(0.003);
        tree.compute_log_likelihood(1);
        tree.restore_parameters();
        PopulationNode & restored_root = tree.get_mutable_root();
        REQUIRE(restored_root.get_child(0)->get_solve_cache().get_number_of_slots() == slots0);
        REQUIRE(restored_root.get_child(1)->get_solve_cache().get_number_of_slots() == slots1);
        REQUIRE(same_bits(tree.compute_log_likelihood(1), first));
    }
}

#ifdef BUILD_WITH_THREADS

TEST_CASE("Testing trees keep no worker threads unless asked to",
        "[likelihood]") {

    SECTION("Testing a comparison tree starts its workers for one calculation only") {
        ComparisonPopulationTree comparison("data/hemi129.nex", ' ', true, true);
        comparison.set_root_height(0.01);
        comparison.set_all_population_sizes(0.002);
        const double alone = comparison.compute_log_likelihood(1);
        REQUIRE(std::isfinite(alone));
        const double threaded = comparison.compute_log_likelihood(3);
        REQUIRE(std::fabs(threaded - alone) < 1e-9 * std::fabs(alone));
        REQUIRE(! comparison.get_likelihood_workspace().pool);
        REQUIRE(comparison.get_likelihood_workspace().caches.size() == 3);

        // The setting survives copying the tree
        ComparisonPopulationTree copy(comparison);
        REQUIRE(! copy.get_likelihood_workspace().keeps_workers());

        comparison.set_keep_likelihood_workers(true);
        comparison.compute_log_likelihood(3);
        REQUIRE((comparison.get_likelihood_workspace().pool != nullptr));
    }

    SECTION("Testing the relative-root comparison tree of ecoevolity keeps none either") {
        ComparisonRelativeRootPopulationTree comparison("data/hemi129.nex", ' ', true, true);
        REQUIRE(! comparison.get_likelihood_workspace().keeps_workers());
        comparison.set_root_height(0.01);
        comparison.set_all_population_sizes(0.002);
        REQUIRE(std::isfinite(comparison.compute_log_likelihood(3)));
        REQUIRE(! comparison.get_likelihood_workspace().pool);
    }

    SECTION("Testing a tree keeps its workers when asked to") {
        PopulationTree tree("data/hemi129.nex", ' ', true, true);
        REQUIRE(! tree.get_likelihood_workspace().keeps_workers());
        tree.set_keep_likelihood_workers(true);
        tree.set_root_height(0.01);
        tree.set_all_population_sizes(0.002);
        const double log_likelihood = tree.compute_log_likelihood(3);
        REQUIRE(std::isfinite(log_likelihood));
        REQUIRE((tree.get_likelihood_workspace().pool != nullptr));
    }
}

#endif
