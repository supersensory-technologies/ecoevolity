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

#ifndef ECOEVOLITY_SOLVE_KERNELS_HPP
#define ECOEVOLITY_SOLVE_KERNELS_HPP

#include <string>

#include "complex.hpp"
#include "kernel_dispatch.hpp"

/**
 * The code MatrixExponentiator::expQTtx_patterns() solves with: a kernel of
 * kernel_dispatch.hpp (the environment variable ECOEVOLITY_KERNEL picks the
 * one used when none is given). Every kernel does for every pattern the
 * operations of the scalar path (the same IEEE operations in the same order
 * for every element; no reciprocals), so they differ only in speed when
 * nothing is fused: in a build with -ffp-contract=off, and on x86-64 in the
 * default build (no FMA in the baseline instruction set). solve_kernels.cpp is
 * always compiled unfused on x86-64, but the scalar path is not, so with an
 * FMA-enabling -march it can differ from the kernels. A default arm64 build
 * lets the compiler fuse a multiply and an add (see solve_kernels.cpp), which
 * changes the last bits, and the kernels can differ from the scalar path.
 */

// Poles solved per matrix exponential (the other six are their conjugates),
// and the number of terms the exponential sums
const unsigned int SOLVE_KERNEL_POLES = 6;
const unsigned int SOLVE_KERNEL_TERMS = 2 * SOLVE_KERNEL_POLES;
// Most patterns one kernel call solves
const unsigned int SOLVE_KERNEL_MAX_LANES = 32;

/**
 * Everything a kernel needs to take the matrix exponential of up to
 * SOLVE_KERNEL_MAX_LANES vectors (patterns) with the same allele count at
 * once: the cached elimination factors of the SOLVE_KERNEL_POLES solves (see
 * QMatrixSolveCache), laid out as there, and the sum's coefficients.
 */
struct SolveKernelInput {
    unsigned int allele_count;
    double v;
    double coalescence_rate;
    double stepsize;
    const Complex * pivots[SOLVE_KERNEL_POLES];
    const Complex * multipliers[SOLVE_KERNEL_POLES];
    double term_real[SOLVE_KERNEL_TERMS];
    double term_imag[SOLVE_KERNEL_TERMS];
    // The patterns, each of (N+1)(N+2)/2 - 1 values, and where to put their
    // exponentials, each of the same size; the number of patterns is the
    // lane count of the kernel call that gets this input, or fewer
    unsigned int lanes;
    const double * probs[SOLVE_KERNEL_MAX_LANES];
    double * results[SOLVE_KERNEL_MAX_LANES];
};

typedef void (*SolveKernelFunction)(const SolveKernelInput &);

// A kernel function and how many patterns it solves per call
struct SolveKernelPart {
    SolveKernelFunction function;
    unsigned int lanes;
};

/**
 * The functions a kernel solves with, widest first (none for the scalar
 * kernel). A group of patterns takes the narrowest part that holds it, or
 * the widest part if none does.
 */
struct SolveKernelPlan {
    static const unsigned int max_parts = 3;
    unsigned int number_of_parts = 0;
    SolveKernelPart parts[max_parts] = {{nullptr, 0}, {nullptr, 0}, {nullptr, 0}};

    const SolveKernelPart & part_for(const unsigned int patterns) const {
        unsigned int chosen = 0;
        for (unsigned int i = 1; i < this->number_of_parts; ++i) {
            if (this->parts[i].lanes >= patterns) {
                chosen = i;
            }
        }
        return this->parts[chosen];
    }
};

// The plan for a kernel: no parts for the scalar kernel
SolveKernelPlan get_solve_kernel_plan(const kernel_dispatch::Kernel & kernel);

#endif
