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

#ifndef ECOEVOLITY_KERNEL_DISPATCH_HPP
#define ECOEVOLITY_KERNEL_DISPATCH_HPP

#include <cstdlib>
#include <ostream>
#include <string>
#include <vector>

#include "error.hpp"

// What the code with vector kernels (the matrix exponential's solve and the
// merge of branch partials) shares: which kernels this build and CPU can run,
// and how the environment variable ECOEVOLITY_KERNEL picks one.
//
// The vector path is enabled from GCC 7, Clang 7 and Apple Clang 17. The
// versions it was run with are GCC 7, 8, 11, 12, 13 and 14 and Clang 7 and
// 11 on x86-64; GCC 7, 8, 11, 12 and 13 and Clang 11 on arm64 Linux; and
// Apple Clang 21 on arm64 macOS. Earlier versions, other compilers and
// Intel's compilers (which default to fast floating point; none was tried)
// build the scalar kernel only. The AVX2 and AVX-512 kernels are compiled
// with function-level target attributes on x86-64 and chosen at run time by
// the CPU's features.
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
    // scalar only
#elif defined(__clang__)
#   if defined(__apple_build_version__)
#       if (__apple_build_version__ >= 17000000)
#           define ECOEVOLITY_KERNEL_VECTORS 1
#       endif
#   elif (__clang_major__ >= 7)
#       define ECOEVOLITY_KERNEL_VECTORS 1
#   endif
#elif defined(__GNUC__) && (__GNUC__ >= 7)
#   define ECOEVOLITY_KERNEL_VECTORS 1
#endif

#if defined(ECOEVOLITY_KERNEL_VECTORS) && defined(__x86_64__)
#define ECOEVOLITY_KERNEL_X86_DISPATCH 1
#endif

// The files with the kernels must not be compiled with fused multiply-adds
// on x86 or x86-64 (see cmake/modules/StrictX86Kernels.cmake)
#if defined(ECOEVOLITY_KERNEL_VECTORS) && (defined(__x86_64__) || defined(__i386__))
#define ECOEVOLITY_KERNEL_X86_TARGET 1
#endif

namespace kernel_dispatch {

/**
 * The code a kernel runs: scalar is the plain loops, generic the compiler's
 * baseline vectors (SSE2 on x86-64, NEON on arm64), avx2 and avx512 are
 * x86-64 only.
 */
enum class KernelKind {
    scalar,
    generic,
    avx2,
    avx512
};

inline const char * kernel_name(const KernelKind kind) {
    switch (kind) {
        case KernelKind::scalar:
            return "scalar";
        case KernelKind::generic:
            return "generic";
        case KernelKind::avx2:
            return "avx2";
        default:
            return "avx512";
    }
}

/**
 * Whether this build has code for the kind and this CPU runs it. Scalar
 * always does.
 */
inline bool kernel_runs_here(const KernelKind kind) {
    switch (kind) {
#if defined(ECOEVOLITY_KERNEL_VECTORS)
        case KernelKind::generic:
            return true;
#endif
#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
        case KernelKind::avx2:
            return __builtin_cpu_supports("avx2");
        case KernelKind::avx512:
            return __builtin_cpu_supports("avx512f");
#endif
        case KernelKind::scalar:
            return true;
        default:
            return false;
    }
}

/**
 * A kernel that this build and CPU run. Only Kernel::resolve() makes one, so
 * a function that is handed a Kernel never has to ask whether it can run it,
 * and a kernel that was asked for and is not there is an error at the
 * request, not a quiet change to another kernel further down.
 */
class Kernel {
    private:
        KernelKind kind_;
        explicit Kernel(const KernelKind kind) : kind_(kind) { }

    public:
        KernelKind kind() const { return this->kind_; }
        const char * name() const { return kernel_name(this->kind_); }
        bool operator==(const Kernel & other) const { return this->kind_ == other.kind_; }
        bool operator!=(const Kernel & other) const { return this->kind_ != other.kind_; }

        /**
         * The kernel of this kind. Throws EcoevolityError if this build or
         * CPU does not run it.
         */
        static Kernel resolve(const KernelKind kind) {
            if (! kernel_runs_here(kind)) {
                throw EcoevolityError(
                        std::string("this build or CPU does not run the ") +
                        kernel_name(kind) + " kernel");
            }
            return Kernel(kind);
        }

        /**
         * The kernel named `requested` (scalar, generic, avx2 or avx512); if
         * nothing is asked for (null, or an empty string), the widest this
         * CPU runs. Throws EcoevolityError, naming the value, if it is not
         * the name of a kernel or names one this build or CPU does not run.
         */
        static Kernel resolve(const char * requested) {
            const KernelKind named[] = {
                KernelKind::scalar, KernelKind::generic, KernelKind::avx2, KernelKind::avx512};
            if ((requested != nullptr) && (requested[0] != '\0')) {
                const std::string name(requested);
                for (KernelKind kind : named) {
                    if (name == kernel_name(kind)) {
                        return resolve(kind);
                    }
                }
                throw EcoevolityError(
                        "\"" + name + "\" is not a kernel; use scalar, generic, avx2 or avx512");
            }
            const KernelKind widest[] = {KernelKind::avx512, KernelKind::avx2, KernelKind::generic};
            for (KernelKind kind : widest) {
                if (kernel_runs_here(kind)) {
                    return Kernel(kind);
                }
            }
            return Kernel(KernelKind::scalar);
        }
};

/**
 * Every kernel this build and CPU run, scalar first.
 */
inline std::vector<Kernel> available_kernels() {
    std::vector<Kernel> kernels;
    for (KernelKind kind : {KernelKind::scalar, KernelKind::generic,
            KernelKind::avx2, KernelKind::avx512}) {
        if (kernel_runs_here(kind)) {
            kernels.push_back(Kernel::resolve(kind));
        }
    }
    return kernels;
}

/**
 * The kernel that code which is not handed one uses: the one the environment
 * variable ECOEVOLITY_KERNEL names, otherwise the widest this CPU runs,
 * resolved on first use. Throws EcoevolityError for a value that
 * Kernel::resolve() rejects (on every call: a failed initialisation of the
 * static is retried).
 */
inline const Kernel & automatic_kernel() {
    static const Kernel kernel = []() -> Kernel {
        try {
            return Kernel::resolve(std::getenv("ECOEVOLITY_KERNEL"));
        }
        catch (EcoevolityError & e) {
            throw EcoevolityError(std::string("ECOEVOLITY_KERNEL: ") + e.what());
        }
    }();
    return kernel;
}

/**
 * The programs call this once at start up, before any work: it throws for
 * an ECOEVOLITY_KERNEL that names no available kernel, and, only if the
 * variable is set, writes one line saying which kernel runs.
 */
inline void report_kernel_choice(std::ostream & out) {
    const Kernel & kernel = automatic_kernel();
    const char * requested = std::getenv("ECOEVOLITY_KERNEL");
    if ((requested != nullptr) && (requested[0] != '\0')) {
        out << "Kernel: " << kernel.name() << " (set by ECOEVOLITY_KERNEL)" << std::endl;
    }
}

} // namespace kernel_dispatch

#endif
