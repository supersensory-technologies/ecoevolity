#include "catch.hpp"
#include "ecoevolity/likelihood.hpp"

#include <cstring>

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
