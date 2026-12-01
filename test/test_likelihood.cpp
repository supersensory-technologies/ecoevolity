#include "catch.hpp"
#include "ecoevolity/likelihood.hpp"

#include <cstdlib>
#include <cstring>
#include <vector>

namespace {

bool same_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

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
        // The population size 0.01, branch length 0.05, mutation rate 1 and
        // ploidy 2 of a branch, as the likelihood turns them into theta and
        // the length of the exponential
        const double theta = 2 * 2.0 * 0.01 * 1.0;
        const double length = 0.05 * 1.0;
        const MatrixExponentiator exponentiator;
        // Once with new solve factors, once reusing them
        QMatrixSolveCache solve_cache;
        for (unsigned int round = 0; round < 2; ++round) {
            const BiallelicPatternProbabilityMatrix top = exponentiator.expQTtx(
                    4, 0.8, 1.4, theta, length, bottom, solve_cache);
            REQUIRE(top.get_allele_count() == 4);
            REQUIRE(top.get_pattern_prob_matrix().size() == 14);
            for (unsigned int i = 0; i < 14; ++i) {
                INFO("entry " << i << ", round " << round);
                REQUIRE(same_bits(top.get_pattern_prob_matrix().at(i), hex_double(expected_text[i])));
            }
        }
    }
}
