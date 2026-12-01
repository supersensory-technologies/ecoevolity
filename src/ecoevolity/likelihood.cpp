/******************************************************************************
 * Copyright (C) 2015-2016 Jamie R. Oaks.
 *
 * This file is part of Ecoevolity.
 *
 * Ecoevolity is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.
 *
 * Ecoevolity is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
 * more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with Ecoevolity.  If not, see <http://www.gnu.org/licenses/>.
******************************************************************************/

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <sstream>
#include <string>

#include "likelihood.hpp"
#include "checkpoint.hpp"

#ifdef BUILD_WITH_THREADS
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#endif

const static MatrixExponentiator matrix_exponentiator;

std::string get_arithmetic_fingerprint(const kernel_dispatch::Kernel & kernel) {
    checkpoint::Hash hash;
    auto add = [&hash](const double x) {
        hash.update(reinterpret_cast<const char *>(&x), sizeof(x));
    };
    // The merge of the partials of a branch with 4 alleles and one with 3
    // (pinned by test/test_likelihood.cpp), and of larger ones, which fill the
    // widest vectors of the merge kernels, through the kernel given and
    // through the scalar kernel, whose code the likelihood also takes beyond
    // 256 alleles and for partials that are not finite
    const unsigned int merge_allele_counts[2][2] = {{4, 3}, {13, 10}};
    const kernel_dispatch::Kernel scalar_kernel =
            kernel_dispatch::Kernel::resolve(kernel_dispatch::KernelKind::scalar);
    for (const auto & counts : merge_allele_counts) {
        for (const kernel_dispatch::Kernel * merge_kernel : {&kernel, &scalar_kernel}) {
            const std::size_t size1 = (((std::size_t)counts[0] + 1) * ((std::size_t)counts[0] + 2)) / 2 - 1;
            const std::size_t size2 = (((std::size_t)counts[1] + 1) * ((std::size_t)counts[1] + 2)) / 2 - 1;
            std::vector<double> top1(size1);
            std::vector<double> top2(size2);
            for (unsigned int i = 0; i < top1.size(); ++i) {
                top1.at(i) = 1.0 / (i + 3.0);
            }
            for (unsigned int i = 0; i < top2.size(); ++i) {
                top2.at(i) = 0.3 / (i + 7.0);
            }
            std::vector<double> merged;
            unsigned int merged_allele_count = 0;
            merge_top_of_branch_partials(
                    counts[0], counts[1], top1, top2, merged_allele_count, merged,
                    *merge_kernel);
            for (double x : merged) {
                add(x);
            }
        }
    }
    // The matrix exponential as the likelihood takes it: expQTtx_patterns()
    // with a solve cache and the kernel given, for patterns of two allele
    // counts. The inputs are the same for every kernel, so that kernels that
    // give the same bits give the same fingerprint, and the groups are sized
    // so that every width of every kernel is taken, whole (a group of exactly
    // that many patterns takes that width) and part-filled: the widths are
    // 4, 8, 16 and 32.
    const unsigned int group_sizes[] = {1, 3, 4, 7, 8, 15, 16, 31, 32};
    for (unsigned int allele_count : {4u, 11u}) {
        const std::size_t size = ((((std::size_t)allele_count + 1) * ((std::size_t)allele_count + 2)) / 2) - 1;
        for (unsigned int group_size : group_sizes) {
            std::vector<BiallelicPatternProbabilityMatrix> patterns;
            for (unsigned int p = 0; p < group_size; ++p) {
                std::vector<double> values(size);
                for (unsigned int i = 0; i < size; ++i) {
                    values.at(i) = 1.0 / (i + 5.0 + 3.0 * p);
                }
                patterns.push_back(BiallelicPatternProbabilityMatrix(allele_count, values));
            }
            std::vector<const BiallelicPatternProbabilityMatrix *> inputs;
            for (const BiallelicPatternProbabilityMatrix & pattern : patterns) {
                inputs.push_back(&pattern);
            }
            QMatrixSolveCache solve_cache;
            std::vector<BiallelicPatternProbabilityMatrix> outputs;
            matrix_exponentiator.expQTtx_patterns(
                    allele_count, 0.8, 1.4, 2 * 2.0 * 0.01 * 1.0, 0.05 * 1.0,
                    inputs, solve_cache, outputs, kernel);
            for (const BiallelicPatternProbabilityMatrix & output : outputs) {
                for (double x : output.get_pattern_prob_matrix()) {
                    add(x);
                }
            }
        }
    }
    // The scalar solve, which the likelihood takes whatever the kernel for
    // more than 72 alleles and at zero time
    {
        std::vector<double> values(14);
        for (unsigned int i = 0; i < values.size(); ++i) {
            values.at(i) = 1.0 / (i + 5.0);
        }
        QMatrixSolveCache solve_cache;
        const BiallelicPatternProbabilityMatrix top = matrix_exponentiator.expQTtx(
                4, 0.8, 1.4, 2 * 2.0 * 0.01 * 1.0, 0.05 * 1.0,
                BiallelicPatternProbabilityMatrix(4, values),
                solve_cache);
        for (double x : top.get_pattern_prob_matrix()) {
            add(x);
        }
    }
    // The C library's log, exp and pow. glibc picks an FMA or a baseline
    // version of each by the CPU's features, and the two give different last
    // bits for a small fraction of arguments (about 1 in 70,000 for log, 1 in
    // 1,400 for exp and for pow), so a probe that is not one of those cannot
    // tell them apart. These are such arguments. Each function was run over
    // a scan of N arguments (index i from 0 to N - 1, doubles as in C, the
    // result compared bit for bit):
    //   log: N = 4,100,000; i = 100000 e + m, x = ldexp(1 + m/100000.0, e - 20),
    //        e from 0 to 40, m from 0 to 99999;
    //   exp: N = 4,000,000; x = -100 + 200 i / 4000000.0;
    //   pow: N = 3,400,000; i = 200000 e + m, x = ldexp(1 + m/200000.0, e - 10),
    //        e from 0 to 16, m from 0 to 199999, y = -3 + 6 (t - floor(t))
    //        with t = 0.6180339887498949 (i + 1).
    // Each scan ran once with the CPU's FMA and AVX features hidden from glibc
    // (GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F) and once without,
    // on glibc 2.35 and on 2.39. A hit is an index where the two results
    // differ on both versions (60 for log, 2833 for exp, 2363 for pow). The
    // scan is cut into 8 segments, [s N/8, (s + 1) N/8) in integer
    // arithmetic, and a segment's argument is its hit nearest the middle index
    // (lo + hi) / 2, trying the lower index first when two are as near. Log
    // has no hit in segment 0. Each argument is followed by its index. The
    // arguments are volatile so that the compiler cannot fold the calls.
    const double log_inputs[] = {
        9.550964355468751e-05,  // index 656483
        0.039152187499999998,  // index 1525287
        0.22660750000000002,  // index 1781286
        6.6906800000000004,  // index 2267267
        249.72672,  // index 2795099
        5772.4518399999997,  // index 3240929
        370532.67968};  // index 3841347
    for (volatile double argument : log_inputs) {
        add(std::log(argument));
    }
    const double exp_inputs[] = {
        -87.489450000000005,  // index 250211
        -62.49315,  // index 750137
        -37.453699999999998,  // index 1250926
        -12.499849999999995,  // index 1750003
        12.527600000000007,  // index 2250552
        37.501499999999993,  // index 2750030
        62.645900000000012,  // index 3252918
        87.675600000000003};  // index 3753512
    for (volatile double argument : exp_inputs) {
        add(std::exp(argument));
    }
    const double pow_inputs[][2] = {
        {0.0020560449218749999, 2.2559484172670636},  // index 210539
        {0.0092751562499999995, 1.0557520603761077},  // index 637444
        {0.040964218750000003, -0.61260927957482636},  // index 1062171
        {0.17934375, -1.4543661300558597},  // index 1486950
        {0.773505, 2.7133260928094387},  // index 1909402
        {3.3875999999999999, 1.737376157194376},  // index 2338760
        {14.48484, -1.3375569772906601},  // index 2762121
        {61.911680000000004, 1.8144749323837459}};  // index 3186948
    for (const auto & input : pow_inputs) {
        volatile double argument = input[0];
        volatile double exponent = input[1];
        add(std::pow(argument, exponent));
    }
    // A broader sample of arguments, which need not tell the versions apart
    volatile double argument = 1.0;
    for (unsigned int i = 0; i < 256; ++i) {
        argument = std::ldexp(1.0 + (i / 257.0), static_cast<int>(i % 41) - 20);
        add(std::log(argument));
        argument = (static_cast<double>(i) - 128.0) / 3.1;
        add(std::exp(argument));
    }
    return hash.hex();
}

BiallelicPatternProbabilityMatrix get_leaf_partials(
        const unsigned int red_allele_count,
        const unsigned int allele_count,
        const bool markers_are_dominant
        ) {
    if (allele_count == 0) {
        BiallelicPatternProbabilityMatrix m(0, 0);
        return m;
    }
    if (markers_are_dominant) {
        unsigned int n = allele_count;
        unsigned int n_reds = red_allele_count;
        const unsigned int a_count = allele_count * 2;
        if (red_allele_count > 0) {
            BiallelicPatternProbabilityMatrix m(a_count);
            double p_r_k_n = 1.0;
            for (unsigned int r = 1; r <= n_reds; ++r) {
                p_r_k_n = (p_r_k_n * 2.0 * (n - r + 1.0)) / ((2.0 * n) - r + 1.0);
            }
            for (unsigned int k = n_reds; k <= (2 * n_reds); ++k) {
                if (k > n_reds) {
                    p_r_k_n = (p_r_k_n * ((2.0 * n_reds) - k + 1) * k) /
                              (2.0 * ( k - n_reds) * ((2.0 * n) - k + 1.0));
                }
                m.set_pattern_probability(a_count, k, p_r_k_n);
            }
            return m;
        }
        BiallelicPatternProbabilityMatrix m(a_count, n_reds);
        return m;
    }
    BiallelicPatternProbabilityMatrix m(allele_count, red_allele_count);
    return m;
}

void compute_leaf_partials(
        PopulationNode& node,
        const unsigned int red_allele_count,
        const unsigned int allele_count,
        const bool markers_are_dominant
        ) {
    node.copy_bottom_pattern_probs(get_leaf_partials(
            red_allele_count,
            allele_count,
            markers_are_dominant));
}

BiallelicPatternProbabilityMatrix get_top_of_branch_partials(
        const BiallelicPatternProbabilityMatrix& bottom_partials,
        const double population_size,
        const double branch_length,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        QMatrixSolveCache& solve_cache
        ) {
    if (bottom_partials.get_allele_count() == 0) {
        return BiallelicPatternProbabilityMatrix(bottom_partials);
    }

    // Nested for loops here over discrete lengths and pop sizes (percentiles
    // of discretized distributions). Average the probs inside the
    // internal for loop, and sum averaged probs in outer for loop
    double theta = 2 * ploidy * population_size * mutation_rate;
    double length = branch_length * mutation_rate;
    return matrix_exponentiator.expQTtx(
            bottom_partials.get_allele_count(),
            u,
            v,
            theta,
            length,
            bottom_partials,
            solve_cache);
}

void compute_top_of_branch_partials(
        PopulationNode& node,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        ) {
    // Get average probs after outer for loop finishes, and copy
    // the final average probs to the top patterns
    node.copy_top_pattern_probs(get_top_of_branch_partials(
            node.get_bottom_pattern_probs(),
            node.get_population_size(),
            node.get_length(),
            u,
            v,
            mutation_rate,
            ploidy,
            node.get_solve_cache()));
}

void get_top_of_branch_partials_for_patterns(
        const std::vector<BiallelicPatternProbabilityMatrix>& bottom_partials,
        const double population_size,
        const double branch_length,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        QMatrixSolveCache& solve_cache,
        std::vector<BiallelicPatternProbabilityMatrix>& top_partials
        ) {
    top_partials.clear();
    top_partials.resize(bottom_partials.size());
    // Patterns with the same allele count share Q, so they are solved
    // together; with missing data a branch has several counts.
    std::map<unsigned int, std::vector<unsigned int> > patterns_by_allele_count;
    for (unsigned int p = 0; p < bottom_partials.size(); ++p) {
        const unsigned int n = bottom_partials.at(p).get_allele_count();
        if (n == 0) {
            top_partials.at(p).copy(bottom_partials.at(p));
            continue;
        }
        patterns_by_allele_count[n].push_back(p);
    }
    double theta = 2 * ploidy * population_size * mutation_rate;
    double length = branch_length * mutation_rate;
    std::vector<const BiallelicPatternProbabilityMatrix *> inputs;
    std::vector<BiallelicPatternProbabilityMatrix> outputs;
    for (auto & group : patterns_by_allele_count) {
        inputs.clear();
        for (unsigned int p : group.second) {
            inputs.push_back(&bottom_partials.at(p));
        }
        matrix_exponentiator.expQTtx_patterns(
                group.first,
                u,
                v,
                theta,
                length,
                inputs,
                solve_cache,
                outputs);
        for (unsigned int i = 0; i < group.second.size(); ++i) {
            top_partials.at(group.second.at(i)) = std::move(outputs.at(i));
        }
    }
}

// The vector kernels hold FMA-capable code (the avx512 kernel is compiled for a
// target with FMA), so on x86-64 this file must be compiled with
// -ffp-contract=off: one binary picks its kernel by the CPU at run time, and a
// kernel free to fuse would give results that depend on the CPU, so a
// checkpoint could not be resumed on another one. CMake does that, and defines
// ECOEVOLITY_X86_KERNELS_UNFUSED, whatever flags the user adds
// (cmake/modules/StrictX86Kernels.cmake); any other way of building this file
// for x86 or x86-64 stops here.
#if defined(ECOEVOLITY_KERNEL_X86_TARGET) && ! defined(ECOEVOLITY_X86_KERNELS_UNFUSED)
#error "likelihood.cpp has to be compiled with -ffp-contract=off and ECOEVOLITY_X86_KERNELS_UNFUSED defined on x86 and x86-64; CMake does both for GCC, Clang and Apple Clang (cmake/modules/StrictX86Kernels.cmake), so build with CMake or pass both yourself"
#endif

// Merging two children's partials (see merge_top_of_branch_partials()).
//
// The convolution is the hot loop of the likelihood. Every kernel below does
// exactly the reference's floating-point operations, in the reference's order
// for every output element: the output (n, r) gathers its terms
// f1(n1, r1) * f2(n2, r2), n1 + n2 = n, r1 + r2 = r, in order of n1, then r1,
// one multiply and one add each, never fused or reassociated. A resumed chain
// recomputes its likelihood and compares it with the saved one, so the kernels
// have to agree to the bit.
//
// "Never fused" is a property of the build. On x86-64 it is always so (see
// above). Elsewhere it holds with -ffp-contract=off: a default arm64 build
// lets the compiler fuse the multiply and the add into one FMA (GCC across
// statements, Clang within an expression; arm64 always has FMA), which rounds
// once and so changes the last bits (not the model or the statistics). The
// scalar and the vector paths are the same operations in different code, so
// the compiler can fuse them differently, and in such a build the kernels can
// give different last bits (a checkpoint says which, in its arithmetic
// fingerprint). Nothing here calls the C library's log or exp.
//
// The vector kernels hold a whole output row n in registers and, for each
// (n1, n2), run over the shorter child's entries s once: the lanes are
// consecutive output entries and the child's entry is broadcast against a
// shifted load of the longer child's row (multiplication commutes exactly).
// Lanes that have no term for an entry load zero padding, and adding the
// resulting +-0.0 to an accumulator that is never -0.0 changes nothing, but
// only while every partial is finite; otherwise the scalar kernel runs.
namespace {

#if defined(ECOEVOLITY_KERNEL_VECTORS)
#define ECOEVOLITY_MERGE_INLINE inline __attribute__((always_inline))
#define ECOEVOLITY_RESTRICT __restrict
#else
#define ECOEVOLITY_RESTRICT
#endif

// Largest total allele count served by the binomial table and the vector
// kernels; larger merges recompute the binomials row by row and take the
// scalar kernel
const unsigned int merge_table_max_allele_count = 256;

// Index of entry (n, 0) of a partials vector, n >= 1
inline std::size_t merge_row_index(const std::size_t n) {
    return ((n * (n + 1)) / 2) - 1;
}

// b(n, r), computed as the reference computes it, laid out like a partials
// vector, with trailing ones so that vector loads may run past the last row
struct MergeBinomials {
    std::vector<double> values;
    MergeBinomials() : values(merge_row_index(merge_table_max_allele_count + 1) + 64, 1.0) {
        for (unsigned int n = 1; n <= merge_table_max_allele_count; ++n) {
            double b_nr = 1.0;
            for (unsigned int r = 0; r <= n; ++r) {
                values[merge_row_index(n) + r] = b_nr;
                b_nr *= ((double)n - r)/(r+1);
            }
        }
    }
};

const double * merge_binomials() {
    static const MergeBinomials binomials;
    return binomials.values.data();
}

// True if every value is finite
bool merge_all_finite(const double * values, const std::size_t size) {
    std::uint64_t non_finite = 0;
    for (std::size_t i = 0; i < size; ++i) {
        std::uint64_t bits;
        std::memcpy(&bits, values + i, sizeof(bits));
        non_finite |= (((bits >> 52) & 0x7ff) == 0x7ff);
    }
    return non_finite == 0;
}

// The reference loop nest, with hoisted row bases. The innermost loop needs
// restrict-qualified pointers to vectorise (merged and the children never alias).
void merge_convolve_scalar(
        const double * const ECOEVOLITY_RESTRICT f1,
        const unsigned int allele_count1,
        const double * const ECOEVOLITY_RESTRICT f2,
        const unsigned int allele_count2,
        double * const ECOEVOLITY_RESTRICT merged) {
    for (unsigned int n1 = 1; n1 <= allele_count1; ++n1) {
        const double * const row1 = f1 + merge_row_index(n1);
        for (unsigned int r1 = 0; r1 <= n1; ++r1) {
            const double f11 = row1[r1];
            for (unsigned int n2 = 1; n2 <= allele_count2; ++n2) {
                const double * const row2 = f2 + merge_row_index(n2);
                double * const out = merged + merge_row_index(n1 + n2) + r1;
                for (unsigned int r2 = 0; r2 <= n2; ++r2) {
                    out[r2] += f11 * row2[r2];
                }
            }
        }
    }
}

typedef void (*MergeConvolveFunction)(
        const double *, unsigned int, const double *, unsigned int,
        const double *, double *);

#if defined(ECOEVOLITY_KERNEL_VECTORS)

// The vector kernels return vectors only from functions that are always
// inlined into a caller of the same target; GCC warns about the ABI anyway
#if defined(__GNUC__) && ! defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpsabi"
#endif

template <int W>
struct MergeVector {
    typedef double D __attribute__((vector_size(8 * W)));
    typedef long long I __attribute__((vector_size(8 * W)));
};

template <int W>
ECOEVOLITY_MERGE_INLINE typename MergeVector<W>::D merge_load(const double * p) {
    typename MergeVector<W>::D v;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

template <int W>
ECOEVOLITY_MERGE_INLINE void merge_store(double * p, const typename MergeVector<W>::D v) {
    std::memcpy(p, &v, sizeof(v));
}

// Rows of the padded copies of a child's partials: row n starts at
// merge_padded_row(n, gap) and has `gap` zeros before and after it (shared
// with the neighbouring rows)
inline std::size_t merge_padded_row(const std::size_t n, const std::size_t gap) {
    return (n * gap) + ((n * (n - 1)) / 2) + (n - 1);
}

inline std::size_t merge_padded_size(const std::size_t allele_count, const std::size_t gap) {
    return (allele_count == 0) ? gap : (merge_padded_row(allele_count, gap) + allele_count + 1 + gap);
}

// Everything needed to compute W * GROUPS consecutive entries of row n of the
// merged partials, starting at entry first
struct MergeRow {
    const double * f1;
    const double * padded1;
    const double * f2;
    const double * padded2;
    std::size_t gap;
    int n1_first;
    int n1_last;
    int n;
    int first;
    int lanes;
    const double * binomials;
    double * out;
};

// For each of `steps` entries s of the shorter child's row (s_values points
// at the first, and moves on by STEP), in turn: acc[g] += s * the W entries
// at shifted + g * W of the longer child's padded row (shifted moves the
// other way by STEP)
template <int W, int GROUPS, int STEP>
ECOEVOLITY_MERGE_INLINE void merge_run(
        typename MergeVector<W>::D * const acc,
        const double * s_values,
        const double * shifted,
        const int steps) {
    typedef typename MergeVector<W>::D D;
    // x - 0.0 is x for every x; GCC turns this into one broadcast, which
    // an element-wise initialiser or a helper function does not
    const D no_change = {};
    for (int k = steps; k > 0; --k) {
        const D broadcast = *s_values - no_change;
        for (int g = 0; g < GROUPS; ++g) {
            acc[g] = acc[g] + (broadcast * merge_load<W>(shifted + (g * W)));
        }
        s_values += STEP;
        shifted -= STEP;
    }
}

template <int W, int GROUPS>
ECOEVOLITY_MERGE_INLINE void merge_row_vector(const MergeRow & row) {
    typedef typename MergeVector<W>::D D;
    typedef typename MergeVector<W>::I I;
    const D zero = {};
    D acc[GROUPS];
    for (int g = 0; g < GROUPS; ++g) {
        acc[g] = zero;
    }
    for (int n1 = row.n1_first; n1 <= row.n1_last; ++n1) {
        const int n2 = row.n - n1;
        // Run over the shorter child's entries s (r1 up, or r2 down: either
        // way r1 ascends for every output entry)
        const double * s_values;
        const double * longer;
        int shorter_max, longer_max, step;
        if (n1 <= n2) {
            s_values = row.f1 + merge_row_index(n1);
            shorter_max = n1;
            longer = row.padded2 + merge_padded_row(n2, row.gap);
            longer_max = n2;
            step = 1;
        }
        else {
            s_values = row.f2 + merge_row_index(n2);
            shorter_max = n2;
            longer = row.padded1 + merge_padded_row(n1, row.gap);
            longer_max = n1;
            step = -1;
        }
        // Entries with no lane that takes a term are left out
        const int s_low = std::max(0, row.first - longer_max);
        const int s_high = std::min(shorter_max, row.first + (GROUPS * W) - 1);
        if (s_low > s_high) {
            continue;
        }
        const int steps = s_high - s_low + 1;
        if (step > 0) {
            merge_run<W, GROUPS, 1>(acc, s_values + s_low, longer + row.first - s_low, steps);
        }
        else {
            merge_run<W, GROUPS, -1>(acc, s_values + s_high, longer + row.first - s_high, steps);
        }
    }
    for (int g = 0; g < GROUPS; ++g) {
        // f_nr /= b_nr; f_nr = std::max(f_nr, 0.0);
        D f_nr = acc[g] / merge_load<W>(row.binomials + merge_row_index(row.n) + row.first + (g * W));
        const I negative = (I)(f_nr < zero);
        f_nr = (D)((I)f_nr & ~negative);
        const int first = row.first + (g * W);
        const int valid = std::min(W, row.lanes - first);
        if (valid >= W) {
            merge_store<W>(row.out + first, f_nr);
        }
        else {
            double tail[W];
            merge_store<W>(tail, f_nr);
            // A loop bounded by valid alone is turned by GCC 12 into a memcpy
            // whose size it cannot bound (-Warray-bounds on tail)
            for (int i = 0; i < W; ++i) {
                if (i < valid) {
                    row.out[first + i] = tail[i];
                }
            }
        }
    }
}

template <int W, int GROUPS_MAX, int GROUPS>
struct MergeRowDispatch {
    static ECOEVOLITY_MERGE_INLINE void run(const int groups, const MergeRow & row) {
        if (groups == GROUPS) {
            merge_row_vector<W, GROUPS>(row);
        }
        else {
            MergeRowDispatch<W, GROUPS_MAX, GROUPS - 1>::run(groups, row);
        }
    }
};
template <int W, int GROUPS_MAX>
struct MergeRowDispatch<W, GROUPS_MAX, 0> {
    static ECOEVOLITY_MERGE_INLINE void run(const int, const MergeRow &) { }
};

// Convolve the (finite, binomially scaled) partials of two children with W
// doubles per vector and up to GROUPS_MAX vectors of one output row in
// registers; merged receives the final, divided and clamped, values
template <int W, int GROUPS_MAX>
ECOEVOLITY_MERGE_INLINE void merge_convolve_vector(
        const double * const f1,
        const unsigned int allele_count1,
        const double * const f2,
        const unsigned int allele_count2,
        const double * const binomials,
        double * const merged) {
    // The lanes of a row's first group run left of the row by up to one whole
    // output row, and right of it by as much
    const std::size_t gap = (GROUPS_MAX * W) - 1;
    const std::size_t size1 = merge_padded_size(allele_count1, gap);
    const std::size_t size2 = merge_padded_size(allele_count2, gap);
    double stack_scratch[8192];
    std::vector<double> heap_scratch;
    double * scratch = stack_scratch;
    if ((size1 + size2) > (sizeof(stack_scratch) / sizeof(double))) {
        heap_scratch.resize(size1 + size2);
        scratch = heap_scratch.data();
    }
    std::memset(scratch, 0, (size1 + size2) * sizeof(double));
    double * const padded1 = scratch;
    double * const padded2 = scratch + size1;
    for (unsigned int n = 1; n <= allele_count1; ++n) {
        std::memcpy(padded1 + merge_padded_row(n, gap), f1 + merge_row_index(n), (n + 1) * sizeof(double));
    }
    for (unsigned int n = 1; n <= allele_count2; ++n) {
        std::memcpy(padded2 + merge_padded_row(n, gap), f2 + merge_row_index(n), (n + 1) * sizeof(double));
    }

    MergeRow row;
    row.f1 = f1;
    row.padded1 = padded1;
    row.f2 = f2;
    row.padded2 = padded2;
    row.gap = gap;
    row.binomials = binomials;
    const int total = (int)(allele_count1 + allele_count2);
    for (int n = 1; n <= total; ++n) {
        row.n = n;
        row.n1_first = std::max(1, n - (int)allele_count2);
        row.n1_last = std::min((int)allele_count1, n - 1);
        row.lanes = n + 1;
        row.out = merged + merge_row_index(n);
        for (int first = 0; first < row.lanes; first += (GROUPS_MAX * W)) {
            row.first = first;
            MergeRowDispatch<W, GROUPS_MAX, GROUPS_MAX>::run(
                    std::min(GROUPS_MAX, (row.lanes - first + W - 1) / W),
                    row);
        }
    }
}

void merge_convolve_generic(
        const double * const f1, const unsigned int allele_count1,
        const double * const f2, const unsigned int allele_count2,
        const double * const binomials, double * const merged) {
    merge_convolve_vector<2, 12>(f1, allele_count1, f2, allele_count2, binomials, merged);
}

#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
__attribute__((target("avx2")))
void merge_convolve_avx2(
        const double * const f1, const unsigned int allele_count1,
        const double * const f2, const unsigned int allele_count2,
        const double * const binomials, double * const merged) {
    merge_convolve_vector<4, 12>(f1, allele_count1, f2, allele_count2, binomials, merged);
}

__attribute__((target("avx512f")))
void merge_convolve_avx512(
        const double * const f1, const unsigned int allele_count1,
        const double * const f2, const unsigned int allele_count2,
        const double * const binomials, double * const merged) {
    merge_convolve_vector<8, 6>(f1, allele_count1, f2, allele_count2, binomials, merged);
}
#endif

#if defined(__GNUC__) && ! defined(__clang__)
#pragma GCC diagnostic pop
#endif

#endif // ECOEVOLITY_KERNEL_VECTORS

// The vector kernel of a kernel, or null for the scalar path
MergeConvolveFunction merge_convolve_function(const kernel_dispatch::KernelKind kind) {
    switch (kind) {
#if defined(ECOEVOLITY_KERNEL_VECTORS)
        case kernel_dispatch::KernelKind::generic:
            return merge_convolve_generic;
#endif
#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
        case kernel_dispatch::KernelKind::avx2:
            return merge_convolve_avx2;
        case kernel_dispatch::KernelKind::avx512:
            return merge_convolve_avx512;
#endif
        default:
            return nullptr;
    }
}

} // namespace

void merge_top_of_branch_partials(
        const unsigned int allele_count_child1,
        const unsigned int allele_count_child2,
        std::vector<double> & top_partials_child1,
        std::vector<double> & top_partials_child2,
        unsigned int & merged_allele_count,
        std::vector<double> & merged_pattern_probs,
        const kernel_dispatch::Kernel & kernel) {
    // Entries (n, r) of a partials vector are at n(n+1)/2-1+r for
    // 1 <= n <= allele count, 0 <= r <= n
    const std::size_t size1 = (((std::size_t)allele_count_child1 + 1) * ((std::size_t)allele_count_child1 + 2)) / 2 - 1;
    const std::size_t size2 = (((std::size_t)allele_count_child2 + 1) * ((std::size_t)allele_count_child2 + 2)) / 2 - 1;
    if ((top_partials_child1.size() < size1) || (top_partials_child2.size() < size2)) {
        std::ostringstream message;
        message << "merge_top_of_branch_partials(): partials of "
                << top_partials_child1.size() << " and "
                << top_partials_child2.size() << " values are too short for "
                << allele_count_child1 << " and " << allele_count_child2
                << " alleles";
        throw EcoevolityError(message.str());
    }
    double * const f1 = top_partials_child1.data();
    double * const f2 = top_partials_child2.data();
    const unsigned int allele_count = allele_count_child1 + allele_count_child2;
    const std::size_t merged_size = ((((std::size_t)allele_count + 1) * ((std::size_t)allele_count + 2)) / 2) - 1;

    if (allele_count > merge_table_max_allele_count) {
        // Beyond the binomial table: the binomials are recomputed row by row
        for (unsigned int n = 1; n <= allele_count_child1; ++n) {
            double * const row = f1 + merge_row_index(n);
            double b_nr = 1.0;
            for (unsigned int r = 0; r <= n; ++r) {
                row[r] *= b_nr;
                b_nr *= ((double)n - r)/(r+1);
            }
        }
        for (unsigned int n = 1; n <= allele_count_child2; ++n) {
            double * const row = f2 + merge_row_index(n);
            double b_nr = 1.0;
            for (unsigned int r = 0; r <= n; ++r) {
                row[r] *= b_nr;
                b_nr *= ((double)n - r)/(r+1);
            }
        }
        merged_pattern_probs.assign(merged_size, 0);
        double * const merged = merged_pattern_probs.data();
        merge_convolve_scalar(f1, allele_count_child1, f2, allele_count_child2, merged);
        for (unsigned int n = 1; n <= allele_count; ++n) {
            double * const row = merged + merge_row_index(n);
            double b_nr = 1.0;
            for (unsigned int r = 0; r <= n; ++r) {
                double f_nr = row[r];
                f_nr /= b_nr;
                // TODO: better way to fix this?
                f_nr = std::max(f_nr, 0.0);
                row[r] = f_nr;
                b_nr *= ((double)n - r)/(r+1);
            }
        }
        merged_allele_count = allele_count;
        return;
    }

    const double * const binomials = merge_binomials();
    {
        double * const ECOEVOLITY_RESTRICT scaled1 = f1;
        double * const ECOEVOLITY_RESTRICT scaled2 = f2;
        const double * const ECOEVOLITY_RESTRICT b = binomials;
        for (std::size_t i = 0; i < size1; ++i) {
            scaled1[i] *= b[i];
        }
        for (std::size_t i = 0; i < size2; ++i) {
            scaled2[i] *= b[i];
        }
    }

    MergeConvolveFunction convolve = merge_convolve_function(kernel.kind());
    // The vector kernels add zero for every lane without a term, which only
    // leaves the sums alone while the partials are finite
    if ((convolve != nullptr) &&
            (! (merge_all_finite(f1, size1) && merge_all_finite(f2, size2)))) {
        convolve = nullptr;
    }
    if (convolve != nullptr) {
        merged_pattern_probs.resize(merged_size);
        convolve(f1, allele_count_child1, f2, allele_count_child2, binomials,
                merged_pattern_probs.data());
    }
    else {
        merged_pattern_probs.assign(merged_size, 0);
        double * const merged = merged_pattern_probs.data();
        merge_convolve_scalar(f1, allele_count_child1, f2, allele_count_child2, merged);
        for (std::size_t i = 0; i < merged_size; ++i) {
            double f_nr = merged[i];
            f_nr /= binomials[i];
            // TODO: better way to fix this?
            f_nr = std::max(f_nr, 0.0);
            merged[i] = f_nr;
        }
    }
    merged_allele_count = allele_count;
}

BiallelicPatternProbabilityMatrix merge_child_partials(
        const std::vector<const BiallelicPatternProbabilityMatrix *>& child_top_partials) {
    unsigned int number_of_children_with_alleles = 0;
    std::vector<unsigned int> indices_of_children_with_alleles;
    for (unsigned int child_idx = 0; child_idx < child_top_partials.size(); ++child_idx) {
        if (child_top_partials.at(child_idx)->get_allele_count() > 0) {
            ++number_of_children_with_alleles;
            indices_of_children_with_alleles.push_back(child_idx);
        }
    }
    if (number_of_children_with_alleles < 1) {
        // std::ostringstream message;
        // message << "compute_internal_partials; "
        //         << "no children have alleles!";
        // throw EcoevolityError(message.str());
        BiallelicPatternProbabilityMatrix m(0, 0);
        return m;
    }
    if (number_of_children_with_alleles == 1) {
        return BiallelicPatternProbabilityMatrix(*child_top_partials.at(indices_of_children_with_alleles.at(0)));
    }

    unsigned int merged_allele_count = child_top_partials.at(indices_of_children_with_alleles.at(0))->get_allele_count();

    std::vector<double> merged_pattern_probs = child_top_partials.at(indices_of_children_with_alleles.at(0))->get_pattern_prob_matrix();

    for (unsigned int i = 1; i < number_of_children_with_alleles; ++i) {
        // merge_top_of_branch_partials() scales its inputs in place and then
        // refills merged_pattern_probs, so the running result is handed over
        std::vector<double> pattern_probs_child1 = std::move(merged_pattern_probs);
        unsigned int allele_count_child1 = merged_allele_count;
        unsigned int allele_count_child2 = child_top_partials.at(indices_of_children_with_alleles.at(i))->get_allele_count();
        std::vector<double> pattern_probs_child2 = child_top_partials.at(
                indices_of_children_with_alleles.at(i))->get_pattern_prob_matrix();
        merge_top_of_branch_partials(
                allele_count_child1,
                allele_count_child2,
                pattern_probs_child1,
                pattern_probs_child2,
                merged_allele_count,
                merged_pattern_probs);
    }
    BiallelicPatternProbabilityMatrix m(merged_allele_count, std::move(merged_pattern_probs));
    return m;
}

void compute_internal_partials(
        PopulationNode& node) {
    // A child's top partials always have its bottom partials' allele count
    std::vector<const BiallelicPatternProbabilityMatrix *> child_top_partials;
    for (unsigned int child_idx = 0; child_idx < node.get_number_of_children(); ++child_idx) {
        child_top_partials.push_back(&node.get_child(child_idx)->get_top_pattern_probs());
    }
    node.copy_bottom_pattern_probs(merge_child_partials(child_top_partials));
}

void compute_pattern_partials(
        PopulationNode& node,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        ) {
    ECOEVOLITY_ASSERT(red_allele_counts.size() == allele_counts.size());
    if (node.is_leaf()) {
        compute_leaf_partials(
                node,
                red_allele_counts.at(node.get_index()),
                allele_counts.at(node.get_index()),
                markers_are_dominant);
        return;
    }
    else if (node.get_number_of_children() == 1) {
        compute_pattern_partials(*node.get_child(0),
                red_allele_counts,
                allele_counts,
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant);
        compute_top_of_branch_partials(*node.get_child(0), u, v, mutation_rate, ploidy);
        compute_internal_partials(node);
        return;
    }
    else if (node.get_number_of_children() > 1) {
        for (unsigned int child_idx = 0; child_idx < node.get_number_of_children(); ++child_idx) {
            compute_pattern_partials(*node.get_child(child_idx),
                    red_allele_counts,
                    allele_counts,
                    u,
                    v,
                    mutation_rate,
                    ploidy,
                    markers_are_dominant);
            compute_top_of_branch_partials(*node.get_child(child_idx), u, v, mutation_rate, ploidy);
        }
        compute_internal_partials(node);
        return;
    }
    std::ostringstream message;
    message << "compute_pattern_partials(); "
            << "unexpected number of children: "
            << node.get_number_of_children();
    throw EcoevolityError(message.str());
}

std::vector< std::vector<double> > compute_root_probabilities(
        const unsigned int N,
        const double population_size,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        ) {
    std::vector< std::vector<double> > x (N + 1); 
    QMatrix q = QMatrix(
            N,
            u,
            v,
            2 * ploidy * population_size * mutation_rate);
    std::vector<double> xcol = q.find_orthogonal_vector();

    // ECOEVOLITY_DEBUG(
    //     std::cerr << "xcol = [";
    //     for (unsigned int i = 0; i < xcol.size(); ++i) {
    //         std::cerr << xcol.at(i) << " ";
    //     }
    //     std::cerr << "]" << std::endl;
    // )

    unsigned int index = 1;
    for (unsigned int n = 1; n <= N; ++n) {
        x.at(n).resize(n + 1, 0.0);
        double row_sum = 0.0;
        for (unsigned int r = 0; r <= n; ++r) {
            double xcol_index = std::max(xcol.at(index), 0.0);
            row_sum += xcol_index;
            x.at(n).at(r) = xcol_index;
            index++;
        }
        for (unsigned int r = 0; r <= n; ++r) {
            x.at(n).at(r) = x.at(n).at(r) / row_sum;
        }
    }
    return x;
}

std::vector< std::vector<double> > compute_root_probabilities(
        const PopulationNode& root,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        ) {
    return compute_root_probabilities(
            root.get_allele_count(),
            root.get_population_size(),
            u,
            v,
            mutation_rate,
            ploidy);
}

namespace {

// The sum over the root's bottom partials weighted by its conditionals, with
// the same statements however the conditionals (rows 1..N at least) were
// obtained
double root_likelihood_from_conditionals(
        const unsigned int N,
        const std::vector< std::vector<double> > & conditionals,
        const BiallelicPatternProbabilityMatrix& root_bottom_partials
        ) {

    // ECOEVOLITY_DEBUG(
    //     for (unsigned int n = 1; n <= N; ++n) {
    //         for (unsigned int r = 0; r <= n; ++r) {
    //             std::cerr << "root height: " << root.get_height() << std::endl;
    //             std::cerr << "conditional[" << n << ", " << r << "] = " << conditionals.at(n).at(r) << std::endl;
    //             std::cerr << "bottom_pattern_probs[" << n << ", " << r << "] = " << root.get_bottom_pattern_probability(n, r) << std::endl;
    //         }
    //     }
    // )

    // NOTE about analytically integrating over pop sizes using a discretized
    // distibution: To integrate over pop size of the root branch, before this
    // point, we need to sum over `condtionals`. The bottom pattern probs
    // (`root.get_bottom_pattern_probability(n, r)`) should already be
    // integrated over pop sizes up to the bottom of the root branch, so only
    // the `conditionals` need to be integrated here.
    double sum = 0.0;
    for (unsigned int n = 1; n <= N; ++n) {
        for (unsigned int r = 0; r <= n; ++r) {
            double term = conditionals.at(n).at(r) * root_bottom_partials.get_pattern_probability(n, r);
            sum += term;
            // if (sum < 0.0) {
            //     std::ostringstream message;
            //     message << "compute_root_likelihood(): Numerical error; "
            //             << "root likelihood is negative: "
            //             << sum;
            //     throw EcoevolityError(message.str());
            // }
        }
    }

    // ECOEVOLITY_DEBUG(
    //     std::cerr << "root likelihood: " << sum << std::endl;
    // )
    if (sum < 0.0) {
        return 0.0;
    }
    // TODO: There's probably a better way to deal with NANs before this point
    // This is likely the result of underflow when probabilities are getting
    // extremely small.
    // When conditionals are on the order of 1e-305, the bottom pattern probs
    // can be NAN or -NAN.
    if (std::isnan(sum)) {
        return 0.0;
    }
    return sum;
}

} // namespace

double compute_root_likelihood(
        const BiallelicPatternProbabilityMatrix& root_bottom_partials,
        const double root_population_size,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        ) {
    const unsigned int N = root_bottom_partials.get_allele_count();
    const std::vector< std::vector<double> > conditionals = compute_root_probabilities(N, root_population_size, u, v, mutation_rate, ploidy);
    return root_likelihood_from_conditionals(N, conditionals, root_bottom_partials);
}

const std::vector< std::vector<double> > & RootConditionals::get(const unsigned int N) {
    if ((! this->held_) || (N == 0) || (N > this->allele_count_)) {
        this->conditionals_ = compute_root_probabilities(
                N,
                this->population_size_,
                this->u_,
                this->v_,
                this->mutation_rate_,
                this->ploidy_);
        this->allele_count_ = N;
        this->held_ = true;
    }
    return this->conditionals_;
}

double compute_root_likelihood(
        const BiallelicPatternProbabilityMatrix& root_bottom_partials,
        RootConditionals& root_conditionals
        ) {
    const unsigned int N = root_bottom_partials.get_allele_count();
    return root_likelihood_from_conditionals(N, root_conditionals.get(N), root_bottom_partials);
}

double compute_root_likelihood(
        const PopulationNode& root,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        ) {
    return compute_root_likelihood(
            root.get_bottom_pattern_probs(),
            root.get_population_size(),
            u,
            v,
            mutation_rate,
            ploidy);
}

double compute_pattern_likelihood(
        PopulationNode& root,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        ) {
    compute_pattern_partials(root,
            red_allele_counts,
            allele_counts,
            u,
            v,
            mutation_rate,
            ploidy,
            markers_are_dominant);
    return compute_root_likelihood(root, u, v, mutation_rate, ploidy);
}

double compute_pattern_likelihood(
        PopulationNode& root,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        RootConditionals& root_conditionals
        ) {
    compute_pattern_partials(root,
            red_allele_counts,
            allele_counts,
            u,
            v,
            mutation_rate,
            ploidy,
            markers_are_dominant);
    return compute_root_likelihood(root.get_bottom_pattern_probs(), root_conditionals);
}

void compute_constant_pattern_log_likelihood_correction(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> > & unique_allele_counts,
        const std::vector<unsigned int> & unique_allele_count_weights,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const bool state_frequencies_are_constrained,
        double& constant_log_likelihood_correction 
        ) {
    double lnl_correction = 0.0;
    RootConditionals root_conditionals(
            root.get_population_size(),
            u,
            v,
            mutation_rate,
            ploidy);
    for (unsigned int pattern_idx = 0;
            pattern_idx < unique_allele_count_weights.size();
            ++pattern_idx) {
        std::vector<unsigned int> red_allele_counts (
                unique_allele_counts.at(pattern_idx).size(),
                0); 
        double all_green_likelihood = compute_pattern_likelihood(root,
                red_allele_counts,
                unique_allele_counts.at(pattern_idx),
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant,
                root_conditionals);
        double all_red_likelihood = all_green_likelihood;
        if (! state_frequencies_are_constrained) {
            all_red_likelihood = compute_pattern_likelihood(root,
                    unique_allele_counts.at(pattern_idx),
                    unique_allele_counts.at(pattern_idx),
                    u,
                    v,
                    mutation_rate,
                    ploidy,
                    markers_are_dominant,
                    root_conditionals);
        }
        double variable_likelihood = 1.0 - all_green_likelihood - all_red_likelihood;
        if (variable_likelihood <= 0.0) {
            lnl_correction = -std::numeric_limits<double>::infinity();
            break;
        }
        lnl_correction += (unique_allele_count_weights.at(pattern_idx) *
                std::log(variable_likelihood));
    }
    constant_log_likelihood_correction = lnl_correction;
}

double get_log_likelihood_for_pattern_range(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const unsigned int start_index,
        const unsigned int stop_index,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        ) {
    ECOEVOLITY_ASSERT((red_allele_count_matrix.size() == allele_count_matrix.size()) &&
                      (red_allele_count_matrix.size() == pattern_weights.size()));
    double log_likelihood = 0.0;
    for (unsigned int pattern_idx = start_index;
            pattern_idx < stop_index;
            ++pattern_idx) {
        double pattern_likelihood = compute_pattern_likelihood(root,
                red_allele_count_matrix.at(pattern_idx),
                allele_count_matrix.at(pattern_idx),
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant);
        if (pattern_likelihood <= 0.0) {
            return -std::numeric_limits<double>::infinity();
        }
        double weight = (double) pattern_weights.at(pattern_idx);
        log_likelihood += weight * std::log(pattern_likelihood);
    }
    return log_likelihood;
}

namespace {

// The ledger's state lives in function-local statics so that caches made
// during static initialisation find it ready.
std::atomic<std::size_t>& ledger_total_budget() {
    static std::atomic<std::size_t> total(LIKELIHOOD_CACHE_BUDGET_BYTES);
    return total;
}

std::atomic<std::size_t>& ledger_bytes_held() {
    static std::atomic<std::size_t> held(0);
    return held;
}

std::atomic<unsigned int>& ledger_number_of_caches() {
    static std::atomic<unsigned int> caches(0);
    return caches;
}

} // namespace

std::size_t BranchCacheLedger::get_total_budget() {
    return ledger_total_budget().load();
}

void BranchCacheLedger::set_total_budget(std::size_t bytes) {
    ledger_total_budget().store(bytes);
}

std::size_t BranchCacheLedger::get_bytes_held() {
    return ledger_bytes_held().load();
}

unsigned int BranchCacheLedger::get_number_of_caches() {
    return ledger_number_of_caches().load();
}

std::size_t BranchCacheLedger::get_share() {
    return get_total_budget() / std::max(1u, get_number_of_caches());
}

bool BranchCacheLedger::try_reserve(std::size_t bytes) {
    std::atomic<std::size_t>& held = ledger_bytes_held();
    std::size_t current = held.load();
    for (;;) {
        if (bytes > get_total_budget() || current > get_total_budget() - bytes) {
            return false;
        }
        if (held.compare_exchange_weak(current, current + bytes)) {
            return true;
        }
    }
}

void BranchCacheLedger::release(std::size_t bytes) {
    ledger_bytes_held().fetch_sub(bytes);
}

void BranchCacheLedger::add_cache() {
    ledger_number_of_caches().fetch_add(1);
}

void BranchCacheLedger::remove_cache() {
    ledger_number_of_caches().fetch_sub(1);
}

void BranchPartialsCache::begin(
        const std::vector<uint64_t>& shared_key,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        unsigned int start_index,
        unsigned int stop_index,
        std::size_t budget_bytes) {
    const unsigned int number_of_patterns = stop_index - start_index;
    bool same = (shared_key == this->shared_key_) &&
            (this->allele_counts_.size() == number_of_patterns);
    for (unsigned int i = 0; same && (i < number_of_patterns); ++i) {
        same = (red_allele_count_matrix.at(start_index + i) == this->red_allele_counts_.at(i)) &&
               (allele_count_matrix.at(start_index + i) == this->allele_counts_.at(i));
    }
    if (! same) {
        this->clear();
        this->shared_key_ = shared_key;
        this->red_allele_counts_.assign(
                red_allele_count_matrix.begin() + start_index,
                red_allele_count_matrix.begin() + stop_index);
        this->allele_counts_.assign(
                allele_count_matrix.begin() + start_index,
                allele_count_matrix.begin() + stop_index);
    }
    this->budget_bytes_ = budget_bytes;
    while (this->bytes_ > this->budget_bytes_) {
        this->evict_least_recently_used();
    }
}

std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> > BranchPartialsCache::find(
        const std::vector<uint64_t>& key) {
    std::map<std::vector<uint64_t>, Entry>::iterator it = this->entries_.find(key);
    if (it == this->entries_.end()) {
        return std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> >();
    }
    this->recency_.splice(this->recency_.begin(), this->recency_, it->second.recency);
    return it->second.top_partials;
}

namespace {

// Approximate heap bytes of one allocation: rounded to 16 with a 16-byte
// header, which is close for both the macOS and glibc allocators.
std::size_t allocation_bytes(std::size_t requested) {
    if (requested == 0) {
        return 0;
    }
    return (((requested + 15) / 16) * 16) + 16;
}

std::size_t matrix_heap_bytes(const BiallelicPatternProbabilityMatrix& m) {
    return allocation_bytes(m.get_pattern_prob_matrix().capacity() * sizeof(double));
}

} // namespace

void BranchPartialsCache::insert(
        const std::vector<uint64_t>& key,
        const std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> >& top_partials) {
    // What the entry holds on the heap: its map node with the key and the
    // shared vector of matrices with their values, so the budget bounds
    // memory rather than values alone.
    std::size_t bytes = allocation_bytes(sizeof(Entry) + sizeof(key) + 64) +
            allocation_bytes(key.capacity() * sizeof(uint64_t)) +
            allocation_bytes(64) +
            allocation_bytes(top_partials->capacity() * sizeof(BiallelicPatternProbabilityMatrix));
    for (const BiallelicPatternProbabilityMatrix & m : *top_partials) {
        bytes += matrix_heap_bytes(m);
    }
    if (bytes > this->budget_bytes_) {
        return;
    }
    std::map<std::vector<uint64_t>, Entry>::iterator existing = this->entries_.find(key);
    if (existing != this->entries_.end()) {
        this->bytes_ -= existing->second.bytes;
        BranchCacheLedger::release(existing->second.bytes);
        this->recency_.erase(existing->second.recency);
        this->entries_.erase(existing);
    }
    while (this->bytes_ + bytes > this->budget_bytes_) {
        this->evict_least_recently_used();
    }
    // Within this cache's limit, but the caches together must stay within
    // the process-wide total: give up the oldest entries, and the new one
    // if that is not enough.
    while (! BranchCacheLedger::try_reserve(bytes)) {
        if (this->entries_.empty()) {
            return;
        }
        this->evict_least_recently_used();
    }
    Entry & entry = this->entries_[key];
    entry.top_partials = top_partials;
    entry.bytes = bytes;
    this->recency_.push_front(&this->entries_.find(key)->first);
    entry.recency = this->recency_.begin();
    this->bytes_ += bytes;
}

void BranchPartialsCache::evict_least_recently_used() {
    ECOEVOLITY_ASSERT(! this->recency_.empty());
    std::map<std::vector<uint64_t>, Entry>::iterator it = this->entries_.find(*this->recency_.back());
    this->bytes_ -= it->second.bytes;
    BranchCacheLedger::release(it->second.bytes);
    this->recency_.pop_back();
    this->entries_.erase(it);
}

void BranchPartialsCache::clear() {
    this->entries_.clear();
    this->recency_.clear();
    BranchCacheLedger::release(this->bytes_);
    this->bytes_ = 0;
    this->shared_key_.clear();
    this->red_allele_counts_.clear();
    this->allele_counts_.clear();
}

namespace {

struct PostOrderNode {
    PopulationNode * node;
    std::vector<unsigned int> children;  // positions in the post-order list
};

unsigned int add_post_order(
        PopulationNode& node,
        std::vector<PostOrderNode>& nodes) {
    PostOrderNode n;
    n.node = &node;
    for (unsigned int child_idx = 0; child_idx < node.get_number_of_children(); ++child_idx) {
        n.children.push_back(add_post_order(*node.get_child(child_idx), nodes));
    }
    nodes.push_back(n);
    return nodes.size() - 1;
}

void append_bits(std::vector<uint64_t>& key, const double x) {
    uint64_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    key.push_back(bits);
}

double get_log_likelihood_for_pattern_range_by_node_unguarded(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const unsigned int start_index,
        const unsigned int stop_index,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const std::size_t tile_budget_bytes,
        BranchPartialsCache * cache,
        const std::size_t cache_budget_bytes
        ) {
    if (stop_index <= start_index) {
        return 0.0;
    }
    std::vector<PostOrderNode> nodes;
    add_post_order(root, nodes);
    const unsigned int root_position = nodes.size() - 1;

    // Patterns go through the tree in tiles, each tile node by node, so the
    // partials held at once stay within a budget whatever the allele count.
    // The log likelihood is one running sum over patterns in order, carried
    // across tiles, as in the pattern-by-pattern computation.
    std::size_t max_entries = 1;
    for (unsigned int pattern_idx = start_index; pattern_idx < stop_index; ++pattern_idx) {
        std::size_t n = 0;
        for (unsigned int count : allele_count_matrix.at(pattern_idx)) {
            n += count;
        }
        if (markers_are_dominant) {
            n *= 2;
        }
        max_entries = std::max(max_entries, ((n + 1) * (n + 2)) / 2);
    }
    const std::size_t tile_bytes = std::max(tile_budget_bytes, (std::size_t)1);
    const std::size_t tile_patterns = std::max((std::size_t)1, tile_bytes / (max_entries * sizeof(double)));
    const unsigned int tile_size = (unsigned int)std::min(tile_patterns, (std::size_t)(stop_index - start_index));

    // With a cache, each branch's key: the subtree below the top of the
    // branch (child order, leaves, and every population size and branch
    // length in it) bit for bit; the shared parameters and data are the
    // cache's shared key.
    std::vector< std::vector<uint64_t> > node_keys;
    if (cache) {
        std::vector<uint64_t> shared_key;
        append_bits(shared_key, u);
        append_bits(shared_key, v);
        append_bits(shared_key, mutation_rate);
        append_bits(shared_key, ploidy);
        shared_key.push_back(markers_are_dominant ? 1 : 0);
        cache->begin(shared_key, red_allele_count_matrix, allele_count_matrix,
                start_index, stop_index, cache_budget_bytes);
        node_keys.resize(nodes.size());
        for (unsigned int position = 0; position < nodes.size(); ++position) {
            const PopulationNode& node = *nodes.at(position).node;
            std::vector<uint64_t>& key = node_keys.at(position);
            if (node.is_leaf()) {
                key.push_back(1);
                key.push_back((uint64_t)(int64_t)node.get_index());
            }
            else {
                key.push_back(2);
                key.push_back(nodes.at(position).children.size());
                for (unsigned int child : nodes.at(position).children) {
                    key.push_back(node_keys.at(child).size());
                    key.insert(key.end(), node_keys.at(child).begin(), node_keys.at(child).end());
                }
            }
            if (position != root_position) {
                append_bits(key, node.get_population_size());
                append_bits(key, node.get_length());
            }
        }
    }

    // Top partials of each node for every pattern of a tile, kept until its
    // parent has merged them (and by the cache), and the root's bottom
    // partials for the tile.
    std::vector< std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> > > top_partials(nodes.size());
    std::vector<BiallelicPatternProbabilityMatrix> root_bottom_partials;
    std::vector<const BiallelicPatternProbabilityMatrix *> child_top_partials;
    std::vector<uint64_t> cache_key;
    double log_likelihood = 0.0;
    RootConditionals root_conditionals(
            root.get_population_size(),
            u,
            v,
            mutation_rate,
            ploidy);

    for (unsigned int tile_start = start_index; tile_start < stop_index; tile_start += tile_size) {
        const unsigned int number_of_patterns = std::min(tile_size, stop_index - tile_start);
        root_bottom_partials.clear();
        for (unsigned int position = 0; position < nodes.size(); ++position) {
            PopulationNode& node = *nodes.at(position).node;
            const std::vector<unsigned int>& children = nodes.at(position).children;
            const bool is_root = (position == root_position);
            std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> > node_top_partials;
            if (cache && (! is_root)) {
                cache_key = node_keys.at(position);
                cache_key.push_back(tile_start);
                cache_key.push_back(tile_start + number_of_patterns);
                node_top_partials = cache->find(cache_key);
            }
            if (! node_top_partials) {
                std::vector<BiallelicPatternProbabilityMatrix> node_bottom_partials(number_of_patterns);
                for (unsigned int p = 0; p < number_of_patterns; ++p) {
                    const unsigned int pattern_idx = tile_start + p;
                    if (node.is_leaf()) {
                        node_bottom_partials.at(p) = get_leaf_partials(
                                red_allele_count_matrix.at(pattern_idx).at(node.get_index()),
                                allele_count_matrix.at(pattern_idx).at(node.get_index()),
                                markers_are_dominant);
                    }
                    else {
                        child_top_partials.clear();
                        for (unsigned int child : children) {
                            child_top_partials.push_back(&top_partials.at(child)->at(p));
                        }
                        node_bottom_partials.at(p) = merge_child_partials(child_top_partials);
                    }
                }
                if (is_root) {
                    root_bottom_partials.swap(node_bottom_partials);
                }
                else {
                    std::shared_ptr<std::vector<BiallelicPatternProbabilityMatrix> > computed =
                            std::make_shared<std::vector<BiallelicPatternProbabilityMatrix> >();
                    get_top_of_branch_partials_for_patterns(
                            node_bottom_partials,
                            node.get_population_size(),
                            node.get_length(),
                            u,
                            v,
                            mutation_rate,
                            ploidy,
                            node.get_solve_cache(),
                            *computed);
                    if (cache) {
                        cache->insert(cache_key, computed);
                    }
                    node_top_partials = computed;
                }
            }
            for (unsigned int child : children) {
                top_partials.at(child).reset();
            }
            top_partials.at(position) = node_top_partials;
        }

        // The root's conditionals do not depend on the pattern: one table at
        // the tile's largest allele count serves every pattern in it.
        unsigned int tile_root_allele_count = 0;
        for (unsigned int p = 0; p < number_of_patterns; ++p) {
            tile_root_allele_count = std::max(tile_root_allele_count,
                    root_bottom_partials.at(p).get_allele_count());
        }
        if (tile_root_allele_count > 0) {
            root_conditionals.get(tile_root_allele_count);
        }

        for (unsigned int p = 0; p < number_of_patterns; ++p) {
            const unsigned int pattern_idx = tile_start + p;
            double pattern_likelihood = compute_root_likelihood(
                    root_bottom_partials.at(p),
                    root_conditionals);
            if (pattern_likelihood <= 0.0) {
                return -std::numeric_limits<double>::infinity();
            }
            double weight = (double) pattern_weights.at(pattern_idx);
            log_likelihood += weight * std::log(pattern_likelihood);
        }
    }
    return log_likelihood;
}

} // namespace

double get_log_likelihood_for_pattern_range_by_node(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const unsigned int start_index,
        const unsigned int stop_index,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const std::size_t tile_budget_bytes,
        BranchPartialsCache * cache,
        const std::size_t cache_budget_bytes
        ) {
    ECOEVOLITY_ASSERT((red_allele_count_matrix.size() == allele_count_matrix.size()) &&
                      (red_allele_count_matrix.size() == pattern_weights.size()));
    try {
        return get_log_likelihood_for_pattern_range_by_node_unguarded(
                root,
                red_allele_count_matrix,
                allele_count_matrix,
                pattern_weights,
                start_index,
                stop_index,
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant,
                tile_budget_bytes,
                cache,
                cache_budget_bytes);
    }
    catch (EcoevolityError &) {
        // A failed solve: the pattern-by-pattern computation may have
        // stopped at an earlier zero-likelihood pattern instead of reaching
        // the failing one, so it decides between returning and throwing.
        return get_log_likelihood_for_pattern_range(
                root,
                red_allele_count_matrix,
                allele_count_matrix,
                pattern_weights,
                start_index,
                stop_index,
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant);
    }
}

#ifdef BUILD_WITH_THREADS

/**
 * Worker threads that wait between likelihood calculations. Worker i keeps
 * a copy of the tree in clones_[i] (made and freed by that worker, which
 * brings it up to date at the start of each job), so its allocations stay
 * with its thread and its scratch survives from one calculation to the
 * next.
 *
 * run() hands the same job to every worker, runs main_job on the calling
 * thread meanwhile, and returns only when every worker has finished, so
 * everything a job refers to need only outlive the call, and a failure on
 * any thread leaves no worker running. Destroying the pool stops and joins
 * the workers; none is ever detached.
 */
class LikelihoodPool {
    public:
        typedef std::function<double(unsigned int, std::shared_ptr<PopulationNode>&)> WorkerJob;

        explicit LikelihoodPool(unsigned int number_of_workers) :
                clones_(number_of_workers),
                results_(number_of_workers, 0.0),
                errors_(number_of_workers) {
            try {
                for (unsigned int i = 0; i < number_of_workers; ++i) {
                    this->threads_.emplace_back(&LikelihoodPool::work, this, i);
                }
            }
            catch (...) {
                this->stop();
                throw;
            }
        }
        LikelihoodPool(const LikelihoodPool&) = delete;
        LikelihoodPool& operator=(const LikelihoodPool&) = delete;
        ~LikelihoodPool() {
            this->stop();
        }

        unsigned int get_number_of_workers() const {
            return this->clones_.size();
        }

        // The sum, in the order main, worker 0, worker 1, ...
        double run(
                const WorkerJob& worker_job,
                const std::function<double()>& main_job) {
            {
                std::lock_guard<std::mutex> lock(this->mutex_);
                this->job_ = &worker_job;
                this->pending_ = this->threads_.size();
                ++this->epoch_;
            }
            this->work_cv_.notify_all();

            double main_result = 0.0;
            std::exception_ptr main_error;
            try {
                main_result = main_job();
            }
            catch (...) {
                main_error = std::current_exception();
            }

            {
                std::unique_lock<std::mutex> lock(this->mutex_);
                this->done_cv_.wait(lock, [this] { return this->pending_ == 0; });
                this->job_ = nullptr;
            }
            std::exception_ptr worker_error;
            for (std::exception_ptr& e : this->errors_) {
                if (e && (! worker_error)) {
                    worker_error = e;
                }
                e = nullptr;
            }
            if (main_error) {
                std::rethrow_exception(main_error);
            }
            if (worker_error) {
                std::rethrow_exception(worker_error);
            }
            double log_likelihood = 0.0;
            log_likelihood += main_result;
            for (double r : this->results_) {
                log_likelihood += r;
            }
            return log_likelihood;
        }

    private:
        void work(unsigned int index) {
            unsigned long seen_epoch = 0;
            for (;;) {
                const WorkerJob * job = nullptr;
                {
                    std::unique_lock<std::mutex> lock(this->mutex_);
                    this->work_cv_.wait(lock, [this, seen_epoch] {
                            return this->stopping_ || (this->epoch_ != seen_epoch);
                    });
                    if (this->stopping_) {
                        break;
                    }
                    seen_epoch = this->epoch_;
                    job = this->job_;
                }
                double result = 0.0;
                std::exception_ptr error;
                try {
                    result = (*job)(index, this->clones_.at(index));
                }
                catch (...) {
                    error = std::current_exception();
                }
                {
                    std::lock_guard<std::mutex> lock(this->mutex_);
                    this->results_.at(index) = result;
                    this->errors_.at(index) = error;
                    --this->pending_;
                    if (this->pending_ == 0) {
                        this->done_cv_.notify_one();
                    }
                }
            }
            // Freed by the thread that allocated it
            this->clones_.at(index).reset();
        }

        void stop() {
            {
                std::lock_guard<std::mutex> lock(this->mutex_);
                this->stopping_ = true;
            }
            this->work_cv_.notify_all();
            for (std::thread& t : this->threads_) {
                if (t.joinable()) {
                    t.join();
                }
            }
            this->threads_.clear();
        }

        std::vector<std::thread> threads_;
        std::vector< std::shared_ptr<PopulationNode> > clones_;
        std::vector<double> results_;
        std::vector<std::exception_ptr> errors_;
        std::mutex mutex_;
        std::condition_variable work_cv_;
        std::condition_variable done_cv_;
        const WorkerJob * job_ = nullptr;
        unsigned long epoch_ = 0;
        std::size_t pending_ = 0;
        bool stopping_ = false;
};

#else

class LikelihoodPool { };

#endif

LikelihoodWorkspace::LikelihoodWorkspace() { }

LikelihoodWorkspace::LikelihoodWorkspace(const LikelihoodWorkspace& other) :
        keep_workers_(other.keep_workers_) { }

LikelihoodWorkspace& LikelihoodWorkspace::operator=(const LikelihoodWorkspace& other) {
    this->reset();
    this->keep_workers_ = other.keep_workers_;
    return * this;
}

LikelihoodWorkspace::~LikelihoodWorkspace() { }

void LikelihoodWorkspace::reset() {
    this->pool.reset();
    this->caches.clear();
}

double get_log_likelihood(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const std::vector< std::vector<unsigned int> > & unique_allele_counts,
        const std::vector<unsigned int> & unique_allele_count_weights,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const bool state_frequencies_are_constrained,
        const bool constant_sites_removed,
        double& constant_log_likelihood_correction,
        unsigned int nthreads,
        LikelihoodWorkspace * workspace
        ) {
    std::vector<BranchPartialsCache> * caches = workspace ? &workspace->caches : nullptr;
#ifdef BUILD_WITH_THREADS
    if (nthreads < 2) {
#endif
        if (constant_sites_removed) {
            compute_constant_pattern_log_likelihood_correction(
                    root,
                    unique_allele_counts,
                    unique_allele_count_weights,
                    u,
                    v,
                    mutation_rate,
                    ploidy,
                    markers_are_dominant,
                    state_frequencies_are_constrained,
                    constant_log_likelihood_correction);
        }
        if (caches && (caches->size() != 1)) {
            caches->resize(1);
        }
        // Every cache in the process gets an even share of one budget
        const std::size_t cache_budget_bytes = BranchCacheLedger::get_share();
        return get_log_likelihood_for_pattern_range_by_node(
                root,
                red_allele_count_matrix,
                allele_count_matrix,
                pattern_weights,
                0,
                pattern_weights.size(),
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant,
                LIKELIHOOD_TILE_BUDGET_BYTES,
                caches ? &caches->at(0) : nullptr,
                cache_budget_bytes);
#ifdef BUILD_WITH_THREADS
    }
    const unsigned int npatterns = pattern_weights.size();
    if (npatterns < nthreads) {
        nthreads = npatterns;
    }
    const unsigned int batch_size = npatterns / nthreads;
    const unsigned int number_of_workers = nthreads - 1;
    // One cache per worker, sized before any worker starts (resizing
    // would move caches a running worker uses).
    if (caches && (caches->size() != nthreads)) {
        caches->resize(nthreads);
    }
    const std::size_t cache_budget_bytes = BranchCacheLedger::get_share();
    // Without a workspace to keep them in, or when it keeps no workers, the
    // workers last for this call only.
    LikelihoodWorkspace temporary_workspace;
    LikelihoodWorkspace& pool_owner =
            (workspace && workspace->keeps_workers()) ? *workspace : temporary_workspace;
    if ((! pool_owner.pool) || (pool_owner.pool->get_number_of_workers() != number_of_workers)) {
        pool_owner.pool.reset();
        pool_owner.pool.reset(new LikelihoodPool(number_of_workers));
    }

    // Worker i takes patterns [i * batch_size, (i + 1) * batch_size) and the
    // calling thread the rest, as ever; the total is summed in the same
    // order.
    LikelihoodPool::WorkerJob worker_job = [&](
            unsigned int i,
            std::shared_ptr<PopulationNode>& clone) {
        if (clone) {
            clone->copy_clade_values_from(root);
        }
        else {
            clone = root.get_worker_clade_clone();
        }
        return get_log_likelihood_for_pattern_range_by_node(
                *clone,
                red_allele_count_matrix,
                allele_count_matrix,
                pattern_weights,
                i * batch_size,
                (i + 1) * batch_size,
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant,
                LIKELIHOOD_TILE_BUDGET_BYTES,
                caches ? &caches->at(i) : nullptr,
                cache_budget_bytes);
    };
    // The calling thread is the last worker
    std::function<double()> main_job = [&]() {
        if (constant_sites_removed) {
            compute_constant_pattern_log_likelihood_correction(
                    root,
                    unique_allele_counts,
                    unique_allele_count_weights,
                    u,
                    v,
                    mutation_rate,
                    ploidy,
                    markers_are_dominant,
                    state_frequencies_are_constrained,
                    constant_log_likelihood_correction);
        }
        return get_log_likelihood_for_pattern_range_by_node(
                root,
                red_allele_count_matrix,
                allele_count_matrix,
                pattern_weights,
                number_of_workers * batch_size,
                pattern_weights.size(),
                u,
                v,
                mutation_rate,
                ploidy,
                markers_are_dominant,
                LIKELIHOOD_TILE_BUDGET_BYTES,
                caches ? &caches->at(nthreads - 1) : nullptr,
                cache_budget_bytes);
    };
    return pool_owner.pool->run(worker_job, main_job);
#endif
}
