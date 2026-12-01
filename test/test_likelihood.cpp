#include "catch.hpp"
#include "ecoevolity/likelihood.hpp"

#include <algorithm>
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

// Both trees hold identical partials, node for node
void require_same_partials(const PopulationNode& x, const PopulationNode& y) {
    REQUIRE(x.get_bottom_pattern_probs().get_allele_count() == y.get_bottom_pattern_probs().get_allele_count());
    REQUIRE(x.get_bottom_pattern_probs().get_pattern_prob_matrix() == y.get_bottom_pattern_probs().get_pattern_prob_matrix());
    REQUIRE(x.get_top_pattern_probs().get_allele_count() == y.get_top_pattern_probs().get_allele_count());
    REQUIRE(x.get_top_pattern_probs().get_pattern_prob_matrix() == y.get_top_pattern_probs().get_pattern_prob_matrix());
    REQUIRE(x.get_number_of_children() == y.get_number_of_children());
    for (unsigned int i = 0; i < x.get_number_of_children(); ++i) {
        require_same_partials(*x.get_child(i), *y.get_child(i));
    }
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
                        require_same_partials(*by_node, *by_pattern);
                    }
                }
            }
        }
    }
}

namespace {

void collect_partials(const PopulationNode& node,
        std::vector<BiallelicPatternProbabilityMatrix>& partials) {
    partials.push_back(node.get_bottom_pattern_probs());
    partials.push_back(node.get_top_pattern_probs());
    for (unsigned int i = 0; i < node.get_number_of_children(); ++i) {
        collect_partials(*node.get_child(i), partials);
    }
}

} // namespace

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

                // Each step changes the tree, then the cached result and
                // final partials must match the uncached pattern-by-pattern
                // result on the same tree.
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
                    std::vector<BiallelicPatternProbabilityMatrix> expected_partials;
                    collect_partials(*root, expected_partials);

                    const double got = get_log_likelihood_for_pattern_range_by_node(
                            *root, red_allele_counts, allele_counts, weights,
                            0, 6, u, v, 1.0, 2.0, false,
                            tile_budget, &cache, cache_budget);
                    std::vector<BiallelicPatternProbabilityMatrix> got_partials;
                    collect_partials(*root, got_partials);

                    REQUIRE(same_bits(got, expected));
                    REQUIRE(got_partials.size() == expected_partials.size());
                    for (unsigned int i = 0; i < got_partials.size(); ++i) {
                        REQUIRE(got_partials.at(i).get_allele_count() == expected_partials.at(i).get_allele_count());
                        REQUIRE(got_partials.at(i).get_pattern_prob_matrix() == expected_partials.at(i).get_pattern_prob_matrix());
                    }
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
                    require_same_partials(*by_node, *by_pattern);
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
                    require_same_partials(*got_root, *expected_root);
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
    return probs;
}

} // namespace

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
                const unsigned int kind = (a1 + 2 * a2) % 4;
                const std::vector<double> p1 = random_partials(a1, state, kind);
                const std::vector<double> p2 = random_partials(a2, state, (kind + 1) % 4);

                std::vector<double> expected1 = p1;
                std::vector<double> expected2 = p2;
                std::vector<double> expected_merged(3, 7.0);
                unsigned int expected_count = 0;
                reference_merge_top_of_branch_partials(a1, a2, expected1, expected2,
                        expected_count, expected_merged);

                std::vector<double> got1 = p1;
                std::vector<double> got2 = p2;
                std::vector<double> got_merged(5, 3.0);
                unsigned int got_count = 0;
                merge_top_of_branch_partials(a1, a2, got1, got2,
                        got_count, got_merged);

                REQUIRE(got_count == expected_count);
                REQUIRE(same_vector_bits(got_merged, expected_merged));
                // the children's partials are scaled in place, too
                REQUIRE(same_vector_bits(got1, expected1));
                REQUIRE(same_vector_bits(got2, expected2));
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
