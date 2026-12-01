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

namespace {

// The exponential as it was computed before the conjugate poles shared one
// solve each: every one of the 12 poles solved on its own, in order, with
// the constants of MatrixExponentiator. The new path must equal this bit for
// bit.
std::vector<double> twelve_solve_expQTtx(
        unsigned int N,
        double u,
        double v,
        double population_size,
        double t,
        const std::vector<double>& probs,
        QMatrixSolveCache * cache) {
    static const double ci_real[12] = {
            0.000818433612497, -0.068571505514864, 1.319411815998137,
            -8.238258033274786, 18.785982629476070, -11.799383335697918,
            -11.799383335697890, 18.785982629476067, -8.238258033274763,
            1.319411815998138, -0.068571505514865, 0.000818433612497};
    static const double ci_imag[12] = {
            0.000581353207069, -0.038419074245887, 0.183523497750480,
            2.796192505614474, -20.237292093573895, 46.411650777279597,
            -46.411650777279569, 20.237292093573895, -2.796192505614448,
            -0.183523497750480, 0.038419074245888, -0.000581353207069};
    static const double zi_real[12] = {
            -6.998688082445778, -2.235968223749446, 0.851707264834878,
            2.917868800307170, 4.206124506834328, 4.827493775040721,
            4.827493775040721, 4.206124506834328, 2.917868800307170,
            0.851707264834878, -2.235968223749446, -6.998688082445778};
    static const double zi_imag[12] = {
            -13.995917029301355, -11.109296400461870, -8.503832905826961,
            -6.017345968518187, -3.590920783130140, -1.193987999180278,
            1.193987999180278, 3.590920783130140, 6.017345968518187,
            8.503832905826961, 11.109296400461870, 13.995917029301355};

    std::vector<double> v_in(probs.size() + 1, 0.0);
    for (unsigned int i = 0; i < probs.size(); ++i) {
        v_in.at(i + 1) = probs.at(i);
    }
    const unsigned int n = v_in.size();
    std::vector<double> w = v_in;
    if (t != 0) {
        std::unique_ptr<QMatrix> Q;
        if (cache) {
            Q.reset(new QMatrix(N, u, v, population_size, t, *cache));
        }
        else {
            Q.reset(new QMatrix(N, u, v, population_size));
        }
        std::vector<Complex> xc (n, Complex());
        std::vector<Complex> wc (n, Complex());
        std::vector<Complex> vc (n, Complex());
        for (unsigned int i = 1; i < n; ++i) {
            wc.at(i) = Complex(v_in.at(i), 0.0);
        }
        const double stepsize = t / 1.0;
        for (unsigned int i = 1; i < n; ++i) {
            vc.at(i).re_ = wc.at(i).re_ / stepsize;
            vc.at(i).im_ = wc.at(i).im_ / stepsize;
            wc.at(i).re_ = 0.0;
            wc.at(i).im_ = 0.0;
        }
        for (unsigned int i = 0; i < 12; ++i) {
            Complex offset = Complex(-zi_real[i] / stepsize, -zi_imag[i] / stepsize);
            Q->solve(vc, offset, xc);
            Complex c_i = Complex(ci_real[i], ci_imag[i]);
            for (unsigned int j = 1; j < n; ++j) {
                wc.at(j).muladd(c_i, xc.at(j));
            }
        }
        for (unsigned int i = 1; i < n; ++i) {
            w.at(i) = wc.at(i).re_;
        }
    }
    return std::vector<double>(w.begin() + 1, w.end());
}

// Inputs of the kinds the likelihood passes: dense probabilities, and the
// one-hot vectors of observed leaves (first, middle and last element).
std::vector< std::vector<double> > conjugate_test_inputs(unsigned int n) {
    const std::size_t size = ((((std::size_t)n + 1) * ((std::size_t)n + 2)) / 2) - 1;
    std::vector< std::vector<double> > inputs;
    std::vector<double> dense(size);
    for (std::size_t j = 0; j < size; ++j) {
        dense[j] = (double)((j * 7 + n) % 11) / 11.0;
    }
    inputs.push_back(dense);
    for (std::size_t hot : {(std::size_t)0, size / 2, size - 1}) {
        std::vector<double> one_hot(size, 0.0);
        one_hot[hot] = 1.0;
        inputs.push_back(one_hot);
    }
    return inputs;
}

bool same_bits_vector(const std::vector<double>& a, const std::vector<double>& b) {
    return (a.size() == b.size()) &&
            (std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

}

TEST_CASE("Testing the conjugate poles of MatrixExponentiator",
        "[MatrixExponentiator]") {

    SECTION("Testing the poles are exact conjugate pairs") {
        const MatrixExponentiator exponentiator;
        REQUIRE(exponentiator.has_exact_conjugate_poles());
    }

    SECTION("Testing expQTtx equals the twelve-solve exponential, uncached and cached") {
        const MatrixExponentiator exponentiator;
        const double us[] =    {1.0, 0.8, 0.0, 1.0};
        const double vs[] =    {1.0, 1.4, 1.0, 0.0};
        const double sizes[] = {0.01, 0.5, 0.02, 0.3};
        const double times[] = {0.1, 0.02, 0.3, 1.7};
        for (unsigned int n = 1; n <= 80; ++n) {
            const std::size_t size = ((((std::size_t)n + 1) * ((std::size_t)n + 2)) / 2) - 1;
            // all rate settings at small counts, the general one throughout
            const unsigned int settings = (n <= 12) ? 4 : 1;
            for (unsigned int s = 0; s < settings; ++s) {
                for (const std::vector<double> & probs : conjugate_test_inputs(n)) {
                    REQUIRE(probs.size() == size);
                    const BiallelicPatternProbabilityMatrix x(n, probs);
                    const std::vector<double> expected = twelve_solve_expQTtx(
                            n, us[s], vs[s], sizes[s], times[s], probs, nullptr);
                    const std::vector<double> got = exponentiator.expQTtx(
                            n, us[s], vs[s], sizes[s], times[s], x).get_pattern_prob_matrix();
                    REQUIRE(same_bits_vector(got, expected));
                    // one cache reused for the four inputs of this count
                    QMatrixSolveCache cache;
                    const std::vector<double> got_cached = exponentiator.expQTtx(
                            n, us[s], vs[s], sizes[s], times[s], x, cache).get_pattern_prob_matrix();
                    REQUIRE(same_bits_vector(got_cached, expected));
                    const std::vector<double> got_cached_again = exponentiator.expQTtx(
                            n, us[s], vs[s], sizes[s], times[s], x, cache).get_pattern_prob_matrix();
                    REQUIRE(same_bits_vector(got_cached_again, expected));
                    // the twelve-solve exponential through the cache too
                    QMatrixSolveCache reference_cache;
                    REQUIRE(same_bits_vector(
                            twelve_solve_expQTtx(n, us[s], vs[s], sizes[s], times[s], probs, &reference_cache),
                            expected));
                }
            }
        }
    }

    SECTION("Testing zero time returns the input") {
        const MatrixExponentiator exponentiator;
        for (unsigned int n = 1; n <= 80; n += 7) {
            for (const std::vector<double> & probs : conjugate_test_inputs(n)) {
                const BiallelicPatternProbabilityMatrix x(n, probs);
                QMatrixSolveCache cache;
                REQUIRE(same_bits_vector(
                        exponentiator.expQTtx(n, 1.0, 1.0, 0.01, 0.0, x).get_pattern_prob_matrix(),
                        probs));
                REQUIRE(same_bits_vector(
                        exponentiator.expQTtx(n, 1.0, 1.0, 0.01, 0.0, x, cache).get_pattern_prob_matrix(),
                        probs));
            }
        }
    }

    SECTION("Testing a shared cache across alternating allele counts") {
        // The patterns of a node with missing data alternate counts and
        // extend the cached factors
        const MatrixExponentiator exponentiator;
        QMatrixSolveCache cache;
        const unsigned int counts[] = {30, 26, 28, 22, 30, 5, 80, 17, 30, 1, 2, 26};
        for (unsigned int n : counts) {
            for (const std::vector<double> & probs : conjugate_test_inputs(n)) {
                const BiallelicPatternProbabilityMatrix x(n, probs);
                const std::vector<double> expected = twelve_solve_expQTtx(
                        n, 1.0, 1.0, 0.01, 0.2, probs, nullptr);
                REQUIRE(same_bits_vector(
                        exponentiator.expQTtx(n, 1.0, 1.0, 0.01, 0.2, x, cache).get_pattern_prob_matrix(),
                        expected));
            }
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
