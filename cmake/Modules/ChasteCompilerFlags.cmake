message(STATUS "Adding compiler flags...")

# default flags added to all compilers
set(default_flags "-Wall")
if (Chaste_ERROR_ON_WARNING)
    set(default_flags "${default_flags} -Werror")
endif()

set(default_exe_linker_flags "")
if (CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    set(default_shared_link_flags "-Wl,-undefined,error")
else()
    set(default_shared_link_flags "-Wl,--no-undefined")
endif()

if (Chaste_COVERAGE)
    message(STATUS "adding --coverage to CXX flags for coverage checking")
    #--coverage seems to be the preferred flag
    #set(default_flags "${default_flags} -fprofile-arcs -ftest-coverage")
    #set(default_exe_linker_flags "${default_exe_linker_flags} -fprofile-arcs -ftest-coverage")
    set(default_flags "${default_flags} --coverage")
    set(default_shared_link_flags "${default_shared_link_flags} --coverage")
    set(default_exe_linker_flags "${default_exe_linker_flags} --coverage")
endif()

if (Chaste_PROFILE_GPROF)
    message(STATUS "adding -Og and -pg to CXX flags for Gprof profiling")
    set(default_flags "${default_flags} -Og -pg -Wno-array-bounds")
    set(default_shared_link_flags "${default_shared_link_flags} -pg")
    set(default_exe_linker_flags "${default_exe_linker_flags} -pg")
endif()


if (Chaste_PROFILE_GPERFTOOLS)
    message(STATUS "adding -O3 to CXX flags for Gperftools profiling")
    set(default_flags "${default_flags} -O3")
endif()

# Project-wide linker flags, set after the options above have added to them. The shared ones
# are a list, as target_link_options would pass a space-separated string as a single argument.
separate_arguments(Chaste_SHARED_LINKER_FLAGS UNIX_COMMAND "${default_shared_link_flags}")
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${default_exe_linker_flags}")

# Allow easier checks in source files for specific compilers. See here for possible
# values: https://cmake.org/cmake/help/latest/variable/CMAKE_LANG_COMPILER_ID.html
add_compile_definitions(Chaste_COMPILER_IS_${CMAKE_CXX_COMPILER_ID})

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "\t... for GNU compiler, version ${CMAKE_CXX_COMPILER_VERSION}")
    # -Wimplicit-fallthrough=2: see https://developers.redhat.com/blog/2017/03/10/wimplicit-fallthrough-in-gcc-7/
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${default_flags} -Wnon-virtual-dtor -Woverloaded-virtual -Wextra -Wno-attributes -Wno-unused-parameter -Wvla -Wimplicit-fallthrough=2")

    # The following flags allow us to ignore (in a judicious manner) some spurious GCC warnings about potentially
    # uninitialised c_vectors in Release mode. See https://github.com/Chaste/Chaste/issues/231 for full details.
    if (CMAKE_BUILD_TYPE MATCHES "Release|RelWithDebInfo|MinSizeRel"
            AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 9.4
            AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 16)

        if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 11.1)
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-maybe-uninitialized -Wno-array-bounds -Wno-stringop-overflow")
        else ()
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-maybe-uninitialized -Wno-array-bounds -Wno-stringop-overflow -Wno-stringop-overread")
        endif ()
    endif ()

    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${default_flags} -Wextra -Wno-unused-parameter -Wvla")
elseif (CMAKE_CXX_COMPILER_ID IN_LIST Chaste_CLANG_FAMILY_COMPILER_IDS)
    message(STATUS "\t... for ${CMAKE_CXX_COMPILER_ID} compiler, version ${CMAKE_CXX_COMPILER_VERSION}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${default_flags} -Wnon-virtual-dtor -Woverloaded-virtual -Wextra -Wno-unused-parameter -Wno-unused-variable -Wno-undefined-var-template -Wno-unknown-warning-option -Wno-tautological-constant-compare")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${default_flags} -Wextra -Wno-unused-parameter -Wno-unused-variable")
    if (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Rno-debug-disables-optimization -Wno-unused-but-set-variable")
        option(Chaste_USE_INTEL_PRECISE_FP_MODEL "Use Intel -fp-model precise" ON)
        if (Chaste_USE_INTEL_PRECISE_FP_MODEL)
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fp-model precise")
            message(STATUS
                    "Using Intel floating point model \"precise\". "
                    "To use the default fast floating point model, set -DChaste_USE_INTEL_PRECISE_FP_MODEL=OFF. "
                    "Note that this may reduce the precision of calculations and change other behaviour.")
        endif ()
    endif ()
else()
    # Unrecognised compiler (ChasteSupportedCompilers has already warned): just the common flags
    message(STATUS "\t... for unrecognised ${CMAKE_CXX_COMPILER_ID} compiler, version ${CMAKE_CXX_COMPILER_VERSION}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${default_flags}")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${default_flags}")
endif()

################################
#  Faster linker (optional)   #
################################
# Chaste links each test individually. mold/lld are substantially faster than the
# system default linker. Chaste_FAST_LINKER selects which to use:
#   AUTO    (default) - mold if available and new enough, else lld, else the default linker
#   MOLD    - require mold (>= Chaste_MOLD_MIN_VERSION); error if unavailable
#   LLD     - require lld; error if unavailable
#   DEFAULT - always use the system default linker
# The selected linker is applied via CMake's native linker-selection mechanism
# (CMAKE_LINKER_TYPE, CMake >= 3.29) or by passing -fuse-ld= flags directly on older
# CMake / on compilers CMake doesn't document LINKER_TYPE support for (IntelLLVM, CrayClang).
if (CMAKE_CXX_COMPILER_ID IN_LIST Chaste_SUPPORTED_COMPILER_IDS)
    set(Chaste_FAST_LINKER "AUTO" CACHE STRING "Linker to use: AUTO, MOLD, LLD, or DEFAULT")
    set_property(CACHE Chaste_FAST_LINKER PROPERTY STRINGS AUTO MOLD LLD DEFAULT)

    if (NOT Chaste_FAST_LINKER STREQUAL "DEFAULT")
        find_program(MOLD_EXECUTABLE mold)
        find_program(LLD_EXECUTABLE ld.lld)

        # Older mold releases (e.g. 1.0.3, as shipped by some distros' package managers)
        # are known to produce binaries that crash at runtime. Require at least the
        # version shipped with Ubuntu 24.04 (Noble), which is known to be reliable.
        # On ARM64, mold < 2.42.0 can also crash linking large binaries with an
        # internal "max_thunk_size" assertion in its range-extension-thunk code
        # (mold issue #1538, fixed by mold commit 5beb02714c); require that floor
        # there instead.
        if (CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$")
            set(Chaste_MOLD_MIN_VERSION 2.42.0)
        else ()
            set(Chaste_MOLD_MIN_VERSION 2.30.0)
        endif ()
        set(Chaste_mold_new_enough FALSE)
        if (MOLD_EXECUTABLE)
            execute_process(COMMAND ${MOLD_EXECUTABLE} --version OUTPUT_VARIABLE Chaste_mold_version_output)
            string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" Chaste_mold_version "${Chaste_mold_version_output}")
            if (Chaste_mold_version VERSION_GREATER_EQUAL Chaste_MOLD_MIN_VERSION)
                set(Chaste_mold_new_enough TRUE)
            endif ()
        endif ()

        set(Chaste_LINKER_TYPE "")
        if (Chaste_FAST_LINKER STREQUAL "MOLD")
            if (NOT Chaste_mold_new_enough)
                message(FATAL_ERROR "Chaste_FAST_LINKER=MOLD, but no suitable mold (>= ${Chaste_MOLD_MIN_VERSION}) was found")
            endif ()
            set(Chaste_LINKER_TYPE "MOLD")
            message(STATUS "Using mold ${Chaste_mold_version} as the linker")
        elseif (Chaste_FAST_LINKER STREQUAL "LLD")
            if (NOT LLD_EXECUTABLE)
                message(FATAL_ERROR "Chaste_FAST_LINKER=LLD, but lld was not found")
            endif ()
            set(Chaste_LINKER_TYPE "LLD")
            message(STATUS "Using lld as the linker")
        else () # AUTO
            if (Chaste_mold_new_enough)
                set(Chaste_LINKER_TYPE "MOLD")
                message(STATUS "Using mold ${Chaste_mold_version} as the linker")
            elseif (MOLD_EXECUTABLE)
                message(STATUS "Found mold ${Chaste_mold_version}, older than the required ${Chaste_MOLD_MIN_VERSION}; ignoring it")
            endif ()

            if (NOT Chaste_LINKER_TYPE AND LLD_EXECUTABLE)
                set(Chaste_LINKER_TYPE "LLD")
                message(STATUS "Using lld as the linker")
            endif ()

            if (NOT Chaste_LINKER_TYPE)
                message(STATUS "No suitable fast linker found; using the default linker. "
                                "Install one with 'sudo apt install mold' or 'sudo apt install lld'.")
            endif ()
        endif ()

        if (Chaste_LINKER_TYPE)
            if (CMAKE_VERSION VERSION_GREATER_EQUAL 3.29 AND CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
                # Native mechanism: CMake picks the right invocation for the active
                # compiler/toolchain and applies it to every target's LINKER_TYPE.
                set(CMAKE_LINKER_TYPE "${Chaste_LINKER_TYPE}")
                message(STATUS "Selected via CMAKE_LINKER_TYPE (CMake ${CMAKE_VERSION})")
            else ()
                # Pre-3.29 CMake (or IntelLLVM/CrayClang, undocumented for LINKER_TYPE): pass
                # the flag directly, as before.
                string(TOLOWER "${Chaste_LINKER_TYPE}" Chaste_fast_linker_suffix)
                set(Chaste_FAST_LINKER_FLAG "-fuse-ld=${Chaste_fast_linker_suffix}")
                set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${Chaste_FAST_LINKER_FLAG}")
                set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} ${Chaste_FAST_LINKER_FLAG}")
                set(CMAKE_MODULE_LINKER_FLAGS "${CMAKE_MODULE_LINKER_FLAGS} ${Chaste_FAST_LINKER_FLAG}")
                message(STATUS "Selected via -fuse-ld= linker flags (CMake ${CMAKE_VERSION} / ${CMAKE_CXX_COMPILER_ID})")
            endif ()
        endif ()
    endif ()
endif ()

set(Chaste_SHARED_LINKER_FLAGS "${Chaste_SHARED_LINKER_FLAGS}" CACHE STRING "Project-wide shared linker flags" FORCE)
