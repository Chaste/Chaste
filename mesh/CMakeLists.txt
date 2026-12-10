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


find_package(Chaste COMPONENTS ${Chaste_DEPENDS_mesh})
#Define TETLIBRARY: prevents Tetgen from including main() method
add_definitions(-DTETLIBRARY)
add_definitions(-DANSI_DECLARATORS -DTRILIBRARY)

chaste_do_component(mesh)

# Set compiler flags for specific third party source files
set(PREDICATES_FLAGS "")
set(TETGEN_FLAGS "")
set(TRIANGLE_FLAGS "")

if (${CMAKE_CXX_COMPILER_ID} STREQUAL "Cray")
    set(PREDICATES_FLAGS "-Wno-error -O0")
    set(TETGEN_FLAGS "-Wno-error -O0")
    set(TRIANGLE_FLAGS "-Wno-error -Wno-strict-overflow")
elseif (${CMAKE_CXX_COMPILER_ID} STREQUAL "GNU")
    # The exact arithmetic geometric predicates in these files need every multiply and add to be
    # rounded separately, in the order written. -ffp-contract=off stops them being fused into FMA
    # instructions, which happens whenever FMA is available (e.g. -march=native, or a compiler
    # defaulting to x86-64-v3 as on Ubuntu's amd64v3 variant) and can make Triangle loop forever
    # (#698). -fno-fast-math stops any fast-math flags set for the whole build from reordering them.
    # Together these guarantee exact IEEE semantics at any optimisation level, so no -O0 (#699).
    set(PREDICATES_FLAGS "-Wno-error -fno-fast-math -ffp-contract=off")
    set(TETGEN_FLAGS "-Wno-error -fno-fast-math -ffp-contract=off")
    set(TRIANGLE_FLAGS "-Wno-error -Wno-strict-overflow -fno-fast-math -ffp-contract=off")
elseif (${CMAKE_CXX_COMPILER_ID} STREQUAL "Clang" OR ${CMAKE_CXX_COMPILER_ID} STREQUAL "AppleClang"  OR ${CMAKE_CXX_COMPILER_ID} STREQUAL "IntelLLVM")
    # See the GNU case above. Clang fuses within expressions even at -O0, so -O0 alone is not enough.
    # -fno-fast-math also overrides icx's default -fp-model=fast.
    set(PREDICATES_FLAGS "-Wno-error -fno-fast-math -ffp-contract=off")
    set(TETGEN_FLAGS "-Wno-error -Wno-unused-but-set-variable -fno-fast-math -ffp-contract=off")
    set(TRIANGLE_FLAGS "-Wno-error -Wno-unused-but-set-variable -Wno-strict-overflow -fno-fast-math -ffp-contract=off")
elseif (${CMAKE_CXX_COMPILER_ID} STREQUAL "Intel")
    set(PREDICATES_FLAGS "-Wno-error -O0")
    set(TETGEN_FLAGS "-Wno-error -O0")
    set(TRIANGLE_FLAGS "-Wno-error")
endif()

set_source_files_properties(src/3rdparty/tetgen1.4.2/predicates.cpp PROPERTIES COMPILE_FLAGS "${PREDICATES_FLAGS}")
set_source_files_properties(src/3rdparty/tetgen1.4.2/tetgen.cpp PROPERTIES COMPILE_FLAGS "${TETGEN_FLAGS}")
set_source_files_properties(src/3rdparty/triangle/triangle.cpp PROPERTIES COMPILE_FLAGS "${TRIANGLE_FLAGS}")
