# Copyright (c) 2005-2026, University of Oxford.
# All rights reserved.
#
# University of Oxford means the Chancellor, Masters and Scholars of the
# University of Oxford, having an administrative office at Wellington
# Square, Oxford OX1 2JD, UK.
#
# This file is part of Chaste.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#  * Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#  * Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#  * Neither the name of the University of Oxford nor the names of its
#    contributors may be used to endorse or promote products derived from this
#    software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
# GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
# HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
# LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
# OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#


# The compilers Chaste knows how to configure, as CMAKE_<LANG>_COMPILER_ID values (see
# https://cmake.org/cmake/help/latest/variable/CMAKE_LANG_COMPILER_ID.html). Compiler-specific
# settings elsewhere should use these lists rather than repeating compiler names.
#   GNU, Clang: tested in CI
#   AppleClang: macOS
#   IntelLLVM:  Intel oneAPI icx/icpx, tested in CI
#   CrayClang:  Cray CCE 17 and later; not tested, configured as for Clang
set(Chaste_CLANG_FAMILY_COMPILER_IDS Clang AppleClang IntelLLVM CrayClang)
set(Chaste_SUPPORTED_COMPILER_IDS GNU ${Chaste_CLANG_FAMILY_COMPILER_IDS})

foreach (lang C CXX)
    if (NOT CMAKE_${lang}_COMPILER_ID IN_LIST Chaste_SUPPORTED_COMPILER_IDS)
        list(JOIN Chaste_SUPPORTED_COMPILER_IDS ", " Chaste_supported_compilers_str)
        set(Chaste_compiler_hint "")
        if (CMAKE_${lang}_COMPILER_ID STREQUAL "Intel")
            set(Chaste_compiler_hint " Intel's classic compilers are discontinued: use icx/icpx (IntelLLVM) instead.")
        elseif (CMAKE_${lang}_COMPILER_ID STREQUAL "Cray")
            set(Chaste_compiler_hint " Cray's classic compiler is discontinued: use CCE 17 or later (CrayClang), with CMake 3.28 or later.")
        endif ()
        message(WARNING
                "Chaste does not recognise the ${lang} compiler '${CMAKE_${lang}_COMPILER}' "
                "(ID '${CMAKE_${lang}_COMPILER_ID}', version ${CMAKE_${lang}_COMPILER_VERSION}). "
                "Supported compilers are: ${Chaste_supported_compilers_str}. "
                "The build will continue with generic settings, but is untested and may fail or give wrong results."
                "${Chaste_compiler_hint}")
    endif ()
endforeach ()

# Flags are chosen by the C++ compiler and applied to C sources too, so the two should match
if (NOT CMAKE_C_COMPILER_ID STREQUAL CMAKE_CXX_COMPILER_ID)
    message(WARNING
            "The C compiler (${CMAKE_C_COMPILER_ID}, ${CMAKE_C_COMPILER}) and C++ compiler "
            "(${CMAKE_CXX_COMPILER_ID}, ${CMAKE_CXX_COMPILER}) are from different families. "
            "Chaste chooses its flags from the C++ compiler, so set CC and CXX to a matching pair.")
endif ()
