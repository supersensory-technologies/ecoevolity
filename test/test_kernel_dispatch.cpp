#include <cstdlib>
#include <sstream>

#include "catch.hpp"
#include "ecoevolity/kernel_dispatch.hpp"

using kernel_dispatch::Kernel;
using kernel_dispatch::KernelKind;

namespace {

const KernelKind named_kernels[] = {
    KernelKind::scalar, KernelKind::generic, KernelKind::avx2, KernelKind::avx512};

}

TEST_CASE("Testing which kernels this build and CPU run", "[kernel_dispatch]") {

    SECTION("Testing names") {
        REQUIRE(std::string(kernel_dispatch::kernel_name(KernelKind::scalar)) == "scalar");
        REQUIRE(std::string(kernel_dispatch::kernel_name(KernelKind::generic)) == "generic");
        REQUIRE(std::string(kernel_dispatch::kernel_name(KernelKind::avx2)) == "avx2");
        REQUIRE(std::string(kernel_dispatch::kernel_name(KernelKind::avx512)) == "avx512");
    }

    SECTION("Testing scalar always runs, and what does not is named") {
        REQUIRE(kernel_dispatch::kernel_runs_here(KernelKind::scalar));
        for (KernelKind kind : named_kernels) {
            if (! kernel_dispatch::kernel_runs_here(kind)) {
                WARN("kernel " << kernel_dispatch::kernel_name(kind) <<
                        " is not available on this build or CPU and is NOT tested");
            }
        }
#if defined(ECOEVOLITY_KERNEL_X86_DISPATCH)
        // wider code needs the CPU feature
        if (kernel_dispatch::kernel_runs_here(KernelKind::avx512)) {
            REQUIRE(kernel_dispatch::kernel_runs_here(KernelKind::avx2));
        }
#else
        REQUIRE(! kernel_dispatch::kernel_runs_here(KernelKind::avx2));
        REQUIRE(! kernel_dispatch::kernel_runs_here(KernelKind::avx512));
#endif
#if ! defined(ECOEVOLITY_KERNEL_VECTORS)
        REQUIRE(! kernel_dispatch::kernel_runs_here(KernelKind::generic));
#endif
    }

    SECTION("Testing the available kernels are those that run, scalar first") {
        const std::vector<Kernel> kernels = kernel_dispatch::available_kernels();
        REQUIRE(! kernels.empty());
        REQUIRE(kernels.front().kind() == KernelKind::scalar);
        std::size_t expected = 0;
        for (KernelKind kind : named_kernels) {
            if (kernel_dispatch::kernel_runs_here(kind)) {
                REQUIRE(kernels.at(expected).kind() == kind);
                ++expected;
            }
        }
        REQUIRE(kernels.size() == expected);
    }
}

TEST_CASE("Testing how a kernel is asked for", "[kernel_dispatch]") {

    SECTION("Testing nothing asked for, or an empty value, gives the widest kernel that runs") {
        const Kernel widest = Kernel::resolve(static_cast<const char *>(nullptr));
        REQUIRE(kernel_dispatch::kernel_runs_here(widest.kind()));
        REQUIRE(Kernel::resolve("") == widest);
        REQUIRE(kernel_dispatch::available_kernels().back() == widest);
    }

    SECTION("Testing every name resolves to its kernel, or fails if this build or CPU does not run it") {
        for (KernelKind kind : named_kernels) {
            const char * name = kernel_dispatch::kernel_name(kind);
            if (kernel_dispatch::kernel_runs_here(kind)) {
                REQUIRE(Kernel::resolve(name).kind() == kind);
                REQUIRE(Kernel::resolve(kind).kind() == kind);
                REQUIRE(std::string(Kernel::resolve(name).name()) == name);
            }
            else {
                REQUIRE_THROWS_AS(Kernel::resolve(name), EcoevolityError);
                REQUIRE_THROWS_AS(Kernel::resolve(kind), EcoevolityError);
            }
        }
    }

    SECTION("Testing values that are not kernel names fail, whatever their case or spacing") {
        const char * bad[] = {"AVX2", "avx", "avx2 ", " scalar", "automatic", "avx-512", "1"};
        for (const char * value : bad) {
            INFO("value \"" << value << "\"");
            REQUIRE_THROWS_AS(Kernel::resolve(value), EcoevolityError);
        }
    }

    SECTION("Testing the error names the value, and the kernel a build or CPU does not run") {
        try {
            Kernel::resolve("avx3");
            FAIL("no exception");
        }
        catch (EcoevolityError & e) {
            REQUIRE(std::string(e.what()).find("avx3") != std::string::npos);
        }
        for (KernelKind kind : named_kernels) {
            if (! kernel_dispatch::kernel_runs_here(kind)) {
                try {
                    Kernel::resolve(kernel_dispatch::kernel_name(kind));
                    FAIL("no exception");
                }
                catch (EcoevolityError & e) {
                    REQUIRE(std::string(e.what()).find(kernel_dispatch::kernel_name(kind)) !=
                            std::string::npos);
                }
            }
        }
    }
}

TEST_CASE("Testing the kernel code that is not handed one uses", "[kernel_dispatch]") {

    SECTION("Testing the environment variable, if it is set, or the widest kernel") {
        const char * requested = std::getenv("ECOEVOLITY_KERNEL");
        const Kernel & kernel = kernel_dispatch::automatic_kernel();
        REQUIRE(kernel == Kernel::resolve(requested));
    }

    SECTION("Testing the line that reports the choice is written only if the variable is set") {
        std::ostringstream out;
        kernel_dispatch::report_kernel_choice(out);
        const char * requested = std::getenv("ECOEVOLITY_KERNEL");
        if ((requested != nullptr) && (requested[0] != '\0')) {
            REQUIRE(out.str() == std::string("Kernel: ") +
                    kernel_dispatch::automatic_kernel().name() +
                    " (set by ECOEVOLITY_KERNEL)\n");
        }
        else {
            REQUIRE(out.str().empty());
        }
    }
}
