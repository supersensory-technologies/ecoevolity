# The vector kernels (solve_kernels.cpp and likelihood.cpp) are compiled on x86
# and x86-64 without fused multiply-adds, whatever flags the user adds.
#
# One x86-64 binary holds an AVX-512, an AVX2 and a baseline kernel and picks
# one by the CPU it finds at run time. The AVX-512 kernels are compiled for a
# target that has FMA, so a compiler free to contract would fuse their
# multiplies and adds and leave the others unfused. The chain would then
# depend on the CPU the program runs on, and a checkpoint written on one CPU
# could not be resumed on another (the resume recomputes the likelihood and
# compares it with the saved one). With -ffp-contract=off every kernel does
# the same IEEE operations in the same order, as v1.1.2 and every earlier
# x86-64 build did.
#
# The rule also defines ECOEVOLITY_X86_KERNELS_UNFUSED for those files, which
# they check: a build of them that did not go through this rule (the target
# architecture given to the compiler rather than to CMake, say) stops with an
# #error instead of building kernels that fuse.
#
# This covers the kernel files and what they instantiate from headers (the
# scalar solve, QMatrix, Complex), which the likelihood alone uses. The rest of
# the program is compiled with the user's flags; with an FMA-enabling -march on
# x86-64 it fuses and its results differ from a build with -ffp-contract=off in
# the last bits, but the kernels and the scalar paths they are compared with
# stay unfused. arm64 is not touched: its kernels and its scalar code are
# compiled with the same flags, which fuse, but they are different code and can
# be fused differently, so they can differ in the last bits (a checkpoint
# records which, in its arithmetic fingerprint). Its binaries have one kernel
# set whatever the CPU.

# ecoevolity_targets_x86(<variable>)
# Whether the code is built for x86 or x86-64. On Apple the architectures the
# build asks for decide (CMAKE_OSX_ARCHITECTURES: a universal build counts as
# x86-64 when x86_64 is one of them, because the x86-64 slice needs the flag),
# otherwise the target processor does (CMAKE_SYSTEM_PROCESSOR is that of the
# target when cross-compiling).
function(ecoevolity_targets_x86 result)
    set(targets_x86 FALSE)
    if (APPLE AND CMAKE_OSX_ARCHITECTURES)
        foreach(arch ${CMAKE_OSX_ARCHITECTURES})
            if (arch MATCHES "^(x86_64|x86_64h|i386)$")
                set(targets_x86 TRUE)
            endif()
        endforeach()
    elseif (CMAKE_SYSTEM_PROCESSOR MATCHES "^([xX]86_64|[aA][mM][dD]64|[xX]86|i[3-6]86)$")
        set(targets_x86 TRUE)
    endif()
    set(${result} ${targets_x86} PARENT_SCOPE)
endfunction()

# ecoevolity_compile_x86_kernels_unfused(<source> ...)
# On x86 or x86-64 compile the given kernel sources with -ffp-contract=off
# (and the define they check). A source file's flags come after
# CMAKE_CXX_FLAGS and the build type's flags on the compile line, so a
# -ffp-contract=fast the user passes cannot override it. The properties belong
# to the directory this is called from, and a source that is #included into
# another one (as libecoevolity.cpp does) does not get them: the kernel
# sources must be compiled as sources of their own.
function(ecoevolity_compile_x86_kernels_unfused)
    ecoevolity_targets_x86(targets_x86)
    if (targets_x86 AND (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR
            CMAKE_CXX_COMPILER_ID STREQUAL "Clang" OR
            CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang"))
        set_source_files_properties(${ARGN} PROPERTIES
            COMPILE_FLAGS "-ffp-contract=off -DECOEVOLITY_X86_KERNELS_UNFUSED")
    endif()
endfunction()
