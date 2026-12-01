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
                const double expected = get_log_likelihood_for_pattern_range(
                        *by_pattern, red_allele_counts, allele_counts, weights,
                        0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false);
                REQUIRE(expected == minus_infinity);
                const double got = get_log_likelihood_for_pattern_range_by_node(
                        *by_node, red_allele_counts, allele_counts, weights,
                        0, allele_counts.size(), 1.0, 0.0, 1.0, 2.0, false,
                        tile_budget);
                INFO("zero at " << zero_at << ", tile budget " << tile_budget);
                REQUIRE(got == minus_infinity);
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
            std::shared_ptr<PopulationNode> by_node = build_tree();
            by_node->set_population_size(root_size);
            INFO("tile budget " << tile_budget);
            // Both patterns: the fallback finds the zero first
            REQUIRE(get_log_likelihood_for_pattern_range_by_node(
                    *by_node, red_allele_counts, allele_counts, weights,
                    0, 2, u, v, mutation_rate, 2.0, false,
                    tile_budget) == minus_infinity);
            // The failing pattern alone: the fallback fails too
            REQUIRE_THROWS_AS(get_log_likelihood_for_pattern_range_by_node(
                    *by_node, red_allele_counts, allele_counts, weights,
                    1, 2, u, v, mutation_rate, 2.0, false,
                    tile_budget), EcoevolityError);
        }
    }
}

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
    // x86-64 (GCC).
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
        std::vector<double> p1 = top1;
        std::vector<double> p2 = top2;
        std::vector<double> merged;
        unsigned int allele_count = 0;
        merge_top_of_branch_partials(4, 3, p1, p2, allele_count, merged);
        REQUIRE(allele_count == 7);
        REQUIRE(merged.size() == 35);
        for (unsigned int i = 0; i < merged.size(); ++i) {
            INFO("entry " << i);
            REQUIRE(same_bits(merged.at(i), hex_double(expected_text[i])));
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

TEST_CASE("Testing the threaded likelihood matches the reference",
        "[likelihood]") {

    SECTION("Testing tree, rate, data and thread count changes") {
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
                    correction, nthreads);
            REQUIRE(same_bits(got, expected));
        }

        // One thread
        const double single_expected = get_log_likelihood_for_pattern_range(
                *root, red_allele_counts, allele_counts, weights, 0, 8, u, v, 1.0, 2.0, false);
        const double single = get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, u, v, 1.0, 2.0, false, false, false,
                correction, 1);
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
        double correction = 0.0;
        const double got = get_log_likelihood(
                *root, red_allele_counts, allele_counts, weights,
                allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, true,
                correction, 3);
        REQUIRE(same_bits(got, expected));
        REQUIRE(same_bits(correction, expected_correction));
    }

    SECTION("Testing a failure on any thread propagates and waits for the others") {
        const std::vector< std::vector<unsigned int> > allele_counts = {
            {3, 2, 4, 1}, {0, 2, 4, 1}, {3, 0, 0, 1}, {0, 0, 4, 0}, {1, 1, 1, 1}, {3, 2, 4, 0}};
        const std::vector<unsigned int> weights = {3, 1, 2, 1, 5, 2};
        const std::vector< std::vector<unsigned int> > red_allele_counts = {
            {1, 0, 2, 1}, {0, 2, 1, 0}, {3, 0, 0, 0}, {0, 0, 2, 0}, {0, 1, 0, 1}, {2, 2, 0, 0}};
        std::shared_ptr<PopulationNode> root = build_tree();
        std::shared_ptr<PopulationNode> u_node = root->get_child(2);
        std::shared_ptr<PopulationNode> leaf3 = u_node->get_child(0);
        double correction = 0.0;
        const double expected = reference_threaded_log_likelihood(
                *root, red_allele_counts, allele_counts, weights, 3, 1.0, 1.0);
        for (unsigned int round = 0; round < 3; ++round) {
            // A leaf with no column in the data: every thread fails
            leaf3->set_index(9);
            REQUIRE_THROWS_AS(get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                    correction, 3), std::out_of_range);
            leaf3->set_index(3);
            const double got = get_log_likelihood(
                    *root, red_allele_counts, allele_counts, weights,
                    allele_counts, weights, 1.0, 1.0, 1.0, 2.0, false, false, false,
                    correction, 3);
            REQUIRE(same_bits(got, expected));
        }
    }
}

#endif
