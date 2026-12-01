#include <cstring>
#include <memory>

#include "catch.hpp"
#include "ecoevolity/matrix.hpp"

TEST_CASE("Testing constructors of BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing bare constructor") {
        BiallelicPatternProbabilityMatrix m;
        REQUIRE(m.get_allele_count() == 0);
        std::vector<double> expected_prob_matrix;
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        m.set_pattern_probability(0, 0, 1.0);
        REQUIRE(m.get_pattern_probability(0, 0) == 1.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(1, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(1, 0, 1.0), std::out_of_range &);

        m.resize(1);
        REQUIRE(m.get_allele_count() == 1);
        REQUIRE(m.get_pattern_probability(1, 0) == 0.0);
        REQUIRE(m.get_pattern_probability(1, 1) == 0.0);
        expected_prob_matrix.push_back(0.0);
        expected_prob_matrix.push_back(0.0);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        m.set_pattern_probability(1, 0, 1.0);
        REQUIRE(m.get_pattern_probability(1, 0) == 1.0);
        REQUIRE(m.get_pattern_probability(1, 1) == 0.0);
        expected_prob_matrix.at(0) = 1.0;
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        m.set_pattern_probability(1, 1, 1.0);
        REQUIRE(m.get_pattern_probability(1, 0) == 1.0);
        REQUIRE(m.get_pattern_probability(1, 1) == 1.0);
        expected_prob_matrix.at(1) = 1.0;
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        m.resize(1);
        REQUIRE(m.get_allele_count() == 1);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(2, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(2, 0, 1.0), std::out_of_range &);

        m.reset(2);
        REQUIRE(m.get_allele_count() == 2);
        expected_prob_matrix.clear();
        expected_prob_matrix = {0.0, 0.0, 0.0, 0.0, 0.0};
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(1, 0) == 0.0);
        REQUIRE(m.get_pattern_probability(1, 1) == 0.0);
        REQUIRE(m.get_pattern_probability(2, 0) == 0.0);
        REQUIRE(m.get_pattern_probability(2, 1) == 0.0);
        REQUIRE(m.get_pattern_probability(2, 2) == 0.0);

        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(3, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(3, 0, 1.0), std::out_of_range &);

        BiallelicPatternProbabilityMatrix m2;
        m2.copy(m);

        REQUIRE(m2.get_allele_count() == 2);
        expected_prob_matrix.clear();
        expected_prob_matrix = {0.0, 0.0, 0.0, 0.0, 0.0};
        REQUIRE(m2.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m2.get_pattern_probability(1, 0) == 0.0);
        REQUIRE(m2.get_pattern_probability(1, 1) == 0.0);
        REQUIRE(m2.get_pattern_probability(2, 0) == 0.0);
        REQUIRE(m2.get_pattern_probability(2, 1) == 0.0);
        REQUIRE(m2.get_pattern_probability(2, 2) == 0.0);

        REQUIRE(m2.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m2.get_pattern_probability(3, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m2.set_pattern_probability(3, 0, 1.0), std::out_of_range &);

        m2.set_pattern_probability(2, 2, 1.0);
        REQUIRE(m2.get_pattern_probability(2, 2) == 1.0);
        REQUIRE(m.get_pattern_probability(2, 2) == 0.0);

        m2.resize(1);
        REQUIRE(m2.get_allele_count() == 1);
        REQUIRE(m.get_allele_count() == 2);

    }

    SECTION("Testing allele count constructor") {
        BiallelicPatternProbabilityMatrix m(1);
        REQUIRE(m.get_allele_count() == 1);
        std::vector<double> expected_prob_matrix = {0.0, 0.0};
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(1, 0) == 0.0);
        REQUIRE(m.get_pattern_probability(1, 1) == 0.0);

        // missing pattern probability should be zero
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        m.set_pattern_probability(0, 0, 1.0);
        REQUIRE(m.get_pattern_probability(0, 0) == 1.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(2, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(2, 0, 1.0), std::out_of_range &);
    }

    SECTION("Testing copy constructor") {
        BiallelicPatternProbabilityMatrix m(2);
        REQUIRE(m.get_allele_count() == 2);
        m.set_pattern_probability(2, 2, 1.0);
        std::vector<double> expected_prob_matrix = {0.0, 0.0, 0.0, 0.0, 1.0};
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        BiallelicPatternProbabilityMatrix m2;
        m2.copy(m);
        REQUIRE(m2.get_allele_count() == 2);
        REQUIRE(m2.get_pattern_prob_matrix() == expected_prob_matrix);

        m.set_pattern_probability(2, 1, 1.0);
        REQUIRE(m2.get_pattern_prob_matrix() == expected_prob_matrix);
        expected_prob_matrix.clear();
        expected_prob_matrix = {0.0, 0.0, 0.0, 1.0, 1.0};
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
    }

    SECTION("Testing allele count and vector constructor") {
        std::vector<double> expected_prob_matrix = {0.0, 0.5, 0.0, 0.0, 0.5};
        BiallelicPatternProbabilityMatrix m(2, expected_prob_matrix);
        REQUIRE(m.get_allele_count() == 2);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        expected_prob_matrix.at(1) = 0.0;
        expected_prob_matrix.at(4) = 1.0;
        REQUIRE(m.get_pattern_prob_matrix() != expected_prob_matrix);

        REQUIRE_THROWS_AS(BiallelicPatternProbabilityMatrix m2(1, expected_prob_matrix),
                EcoevolityError &);
        REQUIRE_THROWS_AS(BiallelicPatternProbabilityMatrix m3(3, expected_prob_matrix),
                EcoevolityError &);
    }
}

TEST_CASE("Testing copy operator of BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing copy operator") {
        BiallelicPatternProbabilityMatrix m;
        m.resize(3);
        m.set_pattern_probability(1, 1, 0.5);
        m.set_pattern_probability(3, 2, 0.5);

        std::vector<double> expected_prob_matrix;
        expected_prob_matrix = {0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0};

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        BiallelicPatternProbabilityMatrix m2;
        m2 = m;
        m2.reset(2);
        m2.set_pattern_probability(2, 0, 1.0);
        std::vector<double> expected_prob_matrix2;
        expected_prob_matrix2 = {0.0, 0.0, 1.0, 0.0, 0.0};

        REQUIRE(&m != &m2);

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        REQUIRE(m2.get_allele_count() == 2);
        REQUIRE(m2.get_pattern_prob_matrix() == expected_prob_matrix2);
        REQUIRE(m2.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m2.get_pattern_probability(3, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m2.set_pattern_probability(3, 0, 1.0), std::out_of_range &);
    }
}

TEST_CASE("Testing clone method of BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing clone method") {
        BiallelicPatternProbabilityMatrix m;
        m.resize(3);
        m.set_pattern_probability(1, 1, 0.5);
        m.set_pattern_probability(3, 2, 0.5);

        std::vector<double> expected_prob_matrix;
        expected_prob_matrix = {0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0};

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        BiallelicPatternProbabilityMatrix * m2;
        m2 = m.clone();
        m2->reset(2);
        m2->set_pattern_probability(2, 0, 1.0);
        std::vector<double> expected_prob_matrix2;
        expected_prob_matrix2 = {0.0, 0.0, 1.0, 0.0, 0.0};

        REQUIRE(&m != m2);

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        REQUIRE(m2->get_allele_count() == 2);
        REQUIRE(m2->get_pattern_prob_matrix() == expected_prob_matrix2);
        REQUIRE(m2->get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m2->get_pattern_probability(3, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m2->set_pattern_probability(3, 0, 1.0), std::out_of_range &);

        delete m2;
    }
}

TEST_CASE("Testing copy method of BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing copy method") {
        BiallelicPatternProbabilityMatrix m;
        m.resize(3);
        m.set_pattern_probability(1, 1, 0.5);
        m.set_pattern_probability(3, 2, 0.5);

        std::vector<double> expected_prob_matrix;
        expected_prob_matrix = {0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0};

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        BiallelicPatternProbabilityMatrix m2;
        m2.copy(m);
        m2.reset(2);
        m2.set_pattern_probability(2, 0, 1.0);
        std::vector<double> expected_prob_matrix2;
        expected_prob_matrix2 = {0.0, 0.0, 1.0, 0.0, 0.0};

        REQUIRE(&m != &m2);

        REQUIRE(m.get_allele_count() == 3);
        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m.get_pattern_probability(4, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m.set_pattern_probability(4, 0, 1.0), std::out_of_range &);

        REQUIRE(m2.get_allele_count() == 2);
        REQUIRE(m2.get_pattern_prob_matrix() == expected_prob_matrix2);
        REQUIRE(m2.get_pattern_probability(0, 0) == 0.0);
        REQUIRE_THROWS_AS(m2.get_pattern_probability(3, 0), std::out_of_range &);
        REQUIRE_THROWS_AS(m2.set_pattern_probability(3, 0, 1.0), std::out_of_range &);
    }
}

TEST_CASE("Testing get_pattern_prob_matrix of BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing get_pattern_prob_matrix") {
        BiallelicPatternProbabilityMatrix m;
        m.resize(3);
        m.set_pattern_probability(1, 1, 0.5);
        m.set_pattern_probability(3, 2, 0.5);

        std::vector<double> expected_prob_matrix;
        expected_prob_matrix = {0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0};

        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);

        std::vector<double> m_copy = m.get_pattern_prob_matrix();
        m_copy.at(0) = 0.1;

        std::vector<double> expected_copy;
        expected_copy = {0.1, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0};

        REQUIRE(m.get_pattern_prob_matrix() == expected_prob_matrix);
        REQUIRE(m.get_pattern_prob_matrix() != expected_copy);

        REQUIRE(m_copy == expected_copy);
        REQUIRE(m_copy != expected_prob_matrix);
    }
}

TEST_CASE("Testing expQTtx with a shared solve cache matches without",
        "[MatrixExponentiator]") {

    SECTION("Testing reuse and every input change, bit for bit") {
        const MatrixExponentiator exponentiator;
        QMatrixSolveCache cache;

        // allele count, u, v, population size, time; repeats exercise reuse,
        // alternating counts exercise extending the factors (missing data),
        // and u or v of 0, or a count over the memory budget (72), takes the
        // uncached solve
        const unsigned int ns[] =   {5,    5,    5,    5,    5,    3,    7,    3,    5,    8,    5,    5,    80,   5};
        const double us[] =         {1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  0.8,  2.0,  0.0,  1.0,  1.0};
        const double vs[] =         {1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.0,  1.4,  0.0,  1.0,  1.0,  1.0};
        const double sizes[] =      {0.01, 0.01, 0.01, 0.02, 0.02, 0.02, 0.02, 0.02, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01};
        const double times[] =      {0.1,  0.1,  0.3,  0.3,  0.3,  0.3,  0.3,  0.3,  0.1,  0.2,  0.1,  0.1,  0.1,  0.1};

        for (unsigned int i = 0; i < 14; ++i) {
            const unsigned int n = ns[i];
            std::vector<double> probs;
            for (unsigned int j = 0; j < (((n + 1) * (n + 2)) / 2) - 1; ++j) {
                probs.push_back((double)((j * 7 + i) % 11) / 11.0);
            }
            const BiallelicPatternProbabilityMatrix x(n, probs);
            const std::vector<double> expected = exponentiator.expQTtx(
                    n, us[i], vs[i], sizes[i], times[i], x).get_pattern_prob_matrix();
            const std::vector<double> got = exponentiator.expQTtx(
                    n, us[i], vs[i], sizes[i], times[i], x, cache).get_pattern_prob_matrix();
            REQUIRE(got.size() == expected.size());
            REQUIRE(std::memcmp(got.data(), expected.data(), got.size() * sizeof(double)) == 0);
        }
    }
}

TEST_CASE("Testing copying BiallelicPatternProbabilityMatrix",
        "[BiallelicPatternProbabilityMatrix]") {

    SECTION("Testing copy assignment brings the missing-data probability along") {
        BiallelicPatternProbabilityMatrix missing(0, 0);
        BiallelicPatternProbabilityMatrix two(2, 1);
        BiallelicPatternProbabilityMatrix m(3, std::vector<double>(9, 0.25));

        m = missing;
        REQUIRE(m.get_allele_count() == 0);
        REQUIRE(m.get_pattern_prob_matrix().empty());
        REQUIRE(m.get_pattern_probability(0, 0) == 1.0);

        m = two;
        REQUIRE(m.get_allele_count() == 2);
        REQUIRE(m.get_pattern_prob_matrix() == two.get_pattern_prob_matrix());
        REQUIRE(m.get_pattern_probability(0, 0) == 0.0);
    }
}
