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

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "solve_kernels.hpp"
#include "error.hpp"

// The vector kernels hold FMA-capable code (the avx512 kernels are compiled for
// a target with FMA), so on x86-64 this file must be compiled with
// -ffp-contract=off: one binary picks its kernel by the CPU at run time, and
// kernels that fuse would give results that depend on the CPU, so a checkpoint
// could not be resumed on another one. CMake does that, and defines
// ECOEVOLITY_X86_KERNELS_UNFUSED, whatever flags the user adds
// (cmake/modules/StrictX86Kernels.cmake); any other way of building this file
// for x86 or x86-64 stops here.
#if defined(ECOEVOLITY_KERNEL_X86_TARGET) && ! defined(ECOEVOLITY_X86_KERNELS_UNFUSED)
#error "solve_kernels.cpp has to be compiled with -ffp-contract=off and ECOEVOLITY_X86_KERNELS_UNFUSED defined on x86 and x86-64; CMake does both for GCC, Clang and Apple Clang (cmake/modules/StrictX86Kernels.cmake), so build with CMake or pass both yourself"
#endif

// The matrix exponential of many patterns at once. Every kernel below computes,
// for each pattern, exactly what QMatrix::solve() and
// MatrixExponentiator::cf_expmvCOMPLEX() compute with cached elimination
// factors: the same IEEE operations in the same order for every element,
// nothing fused, reassociated or replaced by a reciprocal, so the complex
// divisions stay divisions. A vector register holds one value of each of
// several patterns (its lanes); a lane never sees another lane's value, and no
// operation depends on the values (the checks that can throw happen when the
// factors are computed), so every lane gives the scalar result. Nothing here
// calls the C library's log or exp, so this holds on every CPU.
//
// "Nothing fused" is a property of the build. On x86-64 it is always so (see
// above). Elsewhere it holds with -ffp-contract=off: a default arm64 build
// lets the compiler fuse a multiply and an add into one FMA (GCC across
// statements, Clang within an expression; arm64 always has FMA), which rounds
// once and so changes the last bits (not the model or the statistics). The
// scalar and the vector paths are the same operations in different code, so
// the compiler can fuse them differently, and in such a build the kernels can
// give different last bits (a checkpoint says which, in its arithmetic
// fingerprint).
//
// Instead of solving the six poles one after the other over the whole vector
// the kernel goes block by block (the vector is a stack of blocks, see
// QMatrix::solve()), solving all six poles' system for a block together and
// adding up the exponential's twelve terms for the block's entries at once:
// only the previous block's solutions need to be kept, the six independent
// chains of dependent divisions overlap, and nothing but the final sums
// leaves the kernel. Each entry's twelve terms are still added in the order
// of cf_expmvCOMPLEX(): the six poles in turn, then their conjugates from the
// last pole back. cf_expmvCOMPLEX() also sums the imaginary parts, which
// nothing reads once its single step is taken, so they are not summed here.
namespace {

#if defined(ECOEVOLITY_KERNEL_VECTORS)
#define ECOEVOLITY_SOLVE_INLINE inline __attribute__((always_inline))
// Keeps the compiler from turning a loop into AVX-512 gathers or scatters,
// which are slow
#define ECOEVOLITY_SOLVE_NO_VECTOR __asm__ volatile("")
#endif

// Scratch kept by each thread, aligned for the widest vectors; its values are
// all written before they are read, so reusing it changes nothing
double * solve_scratch(const std::size_t doubles) {
    thread_local std::vector<double> storage;
    if (storage.size() < doubles + 8) {
        storage.resize(doubles + 8);
    }
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(storage.data());
    return reinterpret_cast<double *>((address + 63) & ~static_cast<std::uintptr_t>(63));
}

#if defined(ECOEVOLITY_KERNEL_VECTORS)

// The vector kernels return vectors only from functions that are always
// inlined into a caller of the same target; GCC warns about the ABI anyway.
// GCC reports that warning at the end of the translation unit, where a
// diagnostic pragma that was popped is no longer in effect, so the ignore
// stays until the end of the file.
#if defined(__GNUC__) && ! defined(__clang__)
#pragma GCC diagnostic ignored "-Wpsabi"
#endif

template <int W>
struct SolveVector {
    typedef double D __attribute__((vector_size(8 * W)));
};

template <int W>
ECOEVOLITY_SOLVE_INLINE typename SolveVector<W>::D solve_load(const double * p) {
    typename SolveVector<W>::D v;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

template <int W>
ECOEVOLITY_SOLVE_INLINE void solve_store(double * p, const typename SolveVector<W>::D & v) {
    std::memcpy(p, &v, sizeof(v));
}

// *p in every lane. GCC 12 compiles every way of writing this in the
// vector extensions (x - 0.0, an initialiser, a loop over the elements) to
// eight masked broadcasts with AVX-512 once the kernel around it is big
// enough; on x86-64 it is one instruction, which the optimiser cannot be
// trusted to find, so it is written as one.
// Not for Clang: it checks the size of an inline-asm operand against the
// vector width the whole translation unit may use (SSE2 on x86-64) rather
// than that of the function with the target attribute, and rejects these
// ("invalid output size for constraint '=x'"). Clang compiles the loop to a
// broadcast without help, so it takes the generic version, which gives the
// same values.
template <int W>
ECOEVOLITY_SOLVE_INLINE typename SolveVector<W>::D solve_broadcast(const double * const p) {
    typename SolveVector<W>::D broadcast;
    for (int i = 0; i < W; ++i) {
        broadcast[i] = *p;
    }
    return broadcast;
}

#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH) && !defined(__clang__)
template <>
ECOEVOLITY_SOLVE_INLINE SolveVector<4>::D solve_broadcast<4>(const double * const p) {
    SolveVector<4>::D broadcast;
    __asm__("vbroadcastsd %1, %0" : "=x"(broadcast) : "m"(*p));
    return broadcast;
}

template <>
ECOEVOLITY_SOLVE_INLINE SolveVector<8>::D solve_broadcast<8>(const double * const p) {
    SolveVector<8>::D broadcast;
    __asm__("vbroadcastsd %1, %0" : "=v"(broadcast) : "m"(*p));
    return broadcast;
}
#endif

// Complex::divide(numerator, divisor) in every lane, for a divisor that is
// the same in every lane (the factors come from the cache) and its f, the
// squared magnitude computed as divide() does
template <int W, int NV>
ECOEVOLITY_SOLVE_INLINE void solve_divide(
        const typename SolveVector<W>::D * const num_re,
        const typename SolveVector<W>::D * const num_im,
        const Complex & divisor,
        const double & f,
        typename SolveVector<W>::D * const quotient_re,
        typename SolveVector<W>::D * const quotient_im) {
    typedef typename SolveVector<W>::D D;
    const D fv = solve_broadcast<W>(&f);
    const D dr = solve_broadcast<W>(&divisor.re_);
    const D di = solve_broadcast<W>(&divisor.im_);
    for (int g = 0; g < NV; ++g) {
        const D re = (num_re[g] * dr + num_im[g] * di) / fv;
        const D im = (num_im[g] * dr - num_re[g] * di) / fv;
        quotient_re[g] = re;
        quotient_im[g] = im;
    }
}

// W doubles per vector and NV vectors per entry: W * NV patterns at a time
template <int W, int NV>
ECOEVOLITY_SOLVE_INLINE void solve_kernel_vector(const SolveKernelInput & in) {
    typedef typename SolveVector<W>::D D;
    const int LW = W * NV;
    const int P = SOLVE_KERNEL_POLES;
    // Doubles in one complex entry of all lanes (the real parts, then the
    // imaginary parts) and in the entries of the six poles at one position
    const int ENTRY = 2 * LW;
    const std::size_t POSITION = (std::size_t)P * ENTRY;

    if ((in.lanes == 0) || (in.lanes > (unsigned int)LW) || (in.allele_count == 0)) {
        throw EcoevolityError("solve_kernel(): need 1 to its lane count of patterns, of at least one allele");
    }
    const unsigned int N = in.allele_count;
    const double v = in.v;
    const double coalescence_rate = in.coalescence_rate;

    // Per pole, the solution of the last block solved (x) and the forward
    // eliminated right-hand side of the current block (e), at each position
    // of the block; and the current block's right-hand side (vc)
    const std::size_t x_size = ((std::size_t)N + 2) * POSITION;
    const std::size_t e_size = ((std::size_t)N + 1) * POSITION;
    const std::size_t vc_size = ((std::size_t)N + 1) * LW;
    // and the values the vector code broadcasts, per position of the block
    const std::size_t table_size = (std::size_t)(N + 1) * (3 + P);
    double * const X = solve_scratch(x_size + e_size + vc_size + table_size);
    double * const E = X + x_size;
    double * const VC = E + e_size;
    double * const scale_table = VC + vc_size;
    double * const f1_table = scale_table + (N + 1);
    double * const f2_table = f1_table + (N + 1);
    double * const f_table = f2_table + (N + 1);

    const double * probs[LW];
    for (int p = 0; p < LW; ++p) {
        probs[p] = in.probs[((unsigned int)p < in.lanes) ? p : 0];
    }
    const D zero = {};
    const D stepsize = solve_broadcast<W>(&in.stepsize);
    // The imaginary part of the right-hand side is the same everywhere
    const double vc_im_value = 0.0 / in.stepsize;
    const D vc_im = solve_broadcast<W>(&vc_im_value);

    for (unsigned int n = N; n >= 1; --n) {
        // The entries of block n are those from n(n+1)/2-1
        const std::size_t start = (((std::size_t)n * (n + 1)) / 2) - 1;
        const Complex * d[P];
        const Complex * m[P];
        for (int i = 0; i < P; ++i) {
            d[i] = in.pivots[i] + start;
            m[i] = in.multipliers[i] + start;
        }

        for (unsigned int r = 0; r <= n; ++r) {
            if (n < N) {
                f1_table[r] = (coalescence_rate*(double)(n-r)*(n+1.0)/2.0);
                f2_table[r] = (coalescence_rate*(double)r*(n+1.0)/2.0);
            }
            scale_table[r] = (double)(n-r)*v;
            for (int i = 0; i < P; ++i) {
                f_table[(std::size_t)r * P + i] = d[i][r].re_ * d[i][r].re_ + d[i][r].im_ * d[i][r].im_;
            }
        }
        // The patterns' entries for this block, one pattern at a time and
        // in no vector, then divided by the step size
        for (int p = 0; p < LW; ++p) {
            const double * const source = probs[p] + start;
            for (unsigned int r = 0; r <= n; ++r) {
                VC[(std::size_t)r * LW + p] = source[r];
                ECOEVOLITY_SOLVE_NO_VECTOR;
            }
        }
        for (unsigned int r = 0; r <= n; ++r) {
            double * const row = VC + (std::size_t)r * LW;
            for (int g = 0; g < NV; ++g) {
                solve_store<W>(row + g * W, solve_load<W>(row + g * W) / stepsize);
            }
        }

        // Eliminate downwards: e[r] = y[r] - m[r] * e[r-1], where y is the
        // right-hand side less what the block above it contributes
        for (unsigned int r = 0; r <= n; ++r) {
            D vc[NV];
            for (int g = 0; g < NV; ++g) {
                vc[g] = solve_load<W>(VC + (std::size_t)r * LW + g * W);
            }
            D f1v = zero;
            D f2v = zero;
            if (n < N) {
                f1v = solve_broadcast<W>(f1_table + r);
                f2v = solve_broadcast<W>(f2_table + r);
            }
            for (int i = 0; i < P; ++i) {
                D y_re[NV];
                D y_im[NV];
                if (n == N) {
                    for (int g = 0; g < NV; ++g) {
                        y_re[g] = vc[g];
                        y_im[g] = vc_im;
                    }
                }
                else {
                    const double * const x1 = X + (std::size_t)r * POSITION + (std::size_t)i * ENTRY;
                    const double * const x2 = X + ((std::size_t)r + 1) * POSITION + (std::size_t)i * ENTRY;
                    for (int g = 0; g < NV; ++g) {
                        const D up_re = f1v * solve_load<W>(x1 + g * W) + f2v * solve_load<W>(x2 + g * W);
                        const D up_im = f1v * solve_load<W>(x1 + LW + g * W) + f2v * solve_load<W>(x2 + LW + g * W);
                        y_re[g] = vc[g] - up_re;
                        y_im[g] = vc_im - up_im;
                    }
                }
                double * const e = E + (std::size_t)r * POSITION + (std::size_t)i * ENTRY;
                if (r == 0) {
                    for (int g = 0; g < NV; ++g) {
                        solve_store<W>(e + g * W, y_re[g]);
                        solve_store<W>(e + LW + g * W, y_im[g]);
                    }
                    continue;
                }
                const double * const e_before = e - POSITION;
                const D m_re = solve_broadcast<W>(&m[i][r].re_);
                const D m_im = solve_broadcast<W>(&m[i][r].im_);
                for (int g = 0; g < NV; ++g) {
                    const D b_re = solve_load<W>(e_before + g * W);
                    const D b_im = solve_load<W>(e_before + LW + g * W);
                    const D t_re = b_re * m_re - b_im * m_im;
                    const D t_im = b_re * m_im + b_im * m_re;
                    solve_store<W>(e + g * W, y_re[g] - t_re);
                    solve_store<W>(e + LW + g * W, y_im[g] - t_im);
                }
            }
        }

        // Substitute back upwards, over the previous block's solutions
        {
            D q_re[NV];
            D q_im[NV];
            for (int i = 0; i < P; ++i) {
                const double * const e = E + (std::size_t)n * POSITION + (std::size_t)i * ENTRY;
                D n_re[NV];
                D n_im[NV];
                for (int g = 0; g < NV; ++g) {
                    n_re[g] = solve_load<W>(e + g * W);
                    n_im[g] = solve_load<W>(e + LW + g * W);
                }
                solve_divide<W, NV>(n_re, n_im, d[i][n], f_table[(std::size_t)n * P + i], q_re, q_im);
                double * const x = X + (std::size_t)n * POSITION + (std::size_t)i * ENTRY;
                for (int g = 0; g < NV; ++g) {
                    solve_store<W>(x + g * W, q_re[g]);
                    solve_store<W>(x + LW + g * W, q_im[g]);
                }
            }
        }
        for (unsigned int xr = n; xr >= 1; --xr) {
            const unsigned int r = xr - 1;
            const D scale = solve_broadcast<W>(scale_table + r);
            for (int i = 0; i < P; ++i) {
                const double * const e = E + (std::size_t)r * POSITION + (std::size_t)i * ENTRY;
                const double * const x_after = X + ((std::size_t)r + 1) * POSITION + (std::size_t)i * ENTRY;
                D n_re[NV];
                D n_im[NV];
                for (int g = 0; g < NV; ++g) {
                    n_re[g] = solve_load<W>(e + g * W) - scale * solve_load<W>(x_after + g * W);
                    n_im[g] = solve_load<W>(e + LW + g * W) - scale * solve_load<W>(x_after + LW + g * W);
                }
                D q_re[NV];
                D q_im[NV];
                solve_divide<W, NV>(n_re, n_im, d[i][r], f_table[(std::size_t)r * P + i], q_re, q_im);
                double * const x = X + (std::size_t)r * POSITION + (std::size_t)i * ENTRY;
                for (int g = 0; g < NV; ++g) {
                    solve_store<W>(x + g * W, q_re[g]);
                    solve_store<W>(x + LW + g * W, q_im[g]);
                }
            }
        }

        // The exponential's terms for the block's entries
        for (unsigned int r = 0; r <= n; ++r) {
            const double * const x = X + (std::size_t)r * POSITION;
            D sum[NV];
            for (int g = 0; g < NV; ++g) {
                sum[g] = zero;
            }
            // Complex::muladd(c, solution): re += s.re * c.re - s.im * c.im
            for (int i = 0; i < P; ++i) {
                const D c_re = solve_broadcast<W>(in.term_real + i);
                const D c_im = solve_broadcast<W>(in.term_imag + i);
                for (int g = 0; g < NV; ++g) {
                    const D s_re = solve_load<W>(x + (std::size_t)i * ENTRY + g * W);
                    const D s_im = solve_load<W>(x + (std::size_t)i * ENTRY + LW + g * W);
                    sum[g] = sum[g] + (s_re * c_re - s_im * c_im);
                }
            }
            // and the other poles' terms with the conjugates of their
            // partners' solutions, as Complex(partner.re, -partner.im)
            for (int i = P; i < 2 * P; ++i) {
                const int partner = 2 * P - 1 - i;
                const D c_re = solve_broadcast<W>(in.term_real + i);
                const D c_im = solve_broadcast<W>(in.term_imag + i);
                for (int g = 0; g < NV; ++g) {
                    const D s_re = solve_load<W>(x + (std::size_t)partner * ENTRY + g * W);
                    const D s_im = -solve_load<W>(x + (std::size_t)partner * ENTRY + LW + g * W);
                    sum[g] = sum[g] + (s_re * c_re - s_im * c_im);
                }
            }
            // the right-hand side of this block is no longer needed
            for (int g = 0; g < NV; ++g) {
                solve_store<W>(VC + (std::size_t)r * LW + g * W, sum[g]);
            }
        }
        for (unsigned int p = 0; p < in.lanes; ++p) {
            double * const result = in.results[p] + start;
            for (unsigned int r = 0; r <= n; ++r) {
                result[r] = VC[(std::size_t)r * LW + p];
                ECOEVOLITY_SOLVE_NO_VECTOR;
            }
        }
    }
}

// The compiler's baseline vectors: SSE2 on x86-64, NEON on arm64
void solve_kernel_generic_8(const SolveKernelInput & in) {
    solve_kernel_vector<2, 4>(in);
}

void solve_kernel_generic_4(const SolveKernelInput & in) {
    solve_kernel_vector<2, 2>(in);
}

#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
__attribute__((target("avx2")))
void solve_kernel_avx2_16(const SolveKernelInput & in) {
    solve_kernel_vector<4, 4>(in);
}

__attribute__((target("avx2")))
void solve_kernel_avx2_8(const SolveKernelInput & in) {
    solve_kernel_vector<4, 2>(in);
}

__attribute__((target("avx2")))
void solve_kernel_avx2_4(const SolveKernelInput & in) {
    solve_kernel_vector<4, 1>(in);
}

__attribute__((target("avx512f")))
void solve_kernel_avx512_32(const SolveKernelInput & in) {
    solve_kernel_vector<8, 4>(in);
}

__attribute__((target("avx512f")))
void solve_kernel_avx512_16(const SolveKernelInput & in) {
    solve_kernel_vector<8, 2>(in);
}

__attribute__((target("avx512f")))
void solve_kernel_avx512_8(const SolveKernelInput & in) {
    solve_kernel_vector<8, 1>(in);
}
#endif

#endif // ECOEVOLITY_KERNEL_VECTORS

// The functions a kernel solves with, widest first; none for scalar. Wider
// groups amortise more of the work that does not depend on the patterns and
// overlap more of the divisions, but keep more per-pattern state (a group of 32 at 45 alleles holds half a
// megabyte), and a group costs about as much with one pattern as with all of
// its lanes, so the narrower parts take what is left over.
SolveKernelPlan solve_kernel_plan_of(const kernel_dispatch::KernelKind kind) {
    SolveKernelPlan plan;
    switch (kind) {
#if defined(ECOEVOLITY_KERNEL_VECTORS)
        case kernel_dispatch::KernelKind::generic:
            plan.number_of_parts = 2;
            plan.parts[0] = {solve_kernel_generic_8, 8};
            plan.parts[1] = {solve_kernel_generic_4, 4};
            break;
#endif
#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
        case kernel_dispatch::KernelKind::avx2:
            plan.number_of_parts = 3;
            plan.parts[0] = {solve_kernel_avx2_16, 16};
            plan.parts[1] = {solve_kernel_avx2_8, 8};
            plan.parts[2] = {solve_kernel_avx2_4, 4};
            break;
        case kernel_dispatch::KernelKind::avx512:
            plan.number_of_parts = 3;
            plan.parts[0] = {solve_kernel_avx512_32, 32};
            plan.parts[1] = {solve_kernel_avx512_16, 16};
            plan.parts[2] = {solve_kernel_avx512_8, 8};
            break;
#endif
        default:
            break;
    }
    return plan;
}

} // namespace

SolveKernelPlan get_solve_kernel_plan(const kernel_dispatch::Kernel & kernel) {
    return solve_kernel_plan_of(kernel.kind());
}
