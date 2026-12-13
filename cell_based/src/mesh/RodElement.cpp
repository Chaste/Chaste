/*

Copyright (c) 2005-2026, University of Oxford.
All rights reserved.

University of Oxford means the Chancellor, Masters and Scholars of the
University of Oxford, having an administrative office at Wellington
Square, Oxford OX1 2JD, UK.

This file is part of Chaste.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.
 * Neither the name of the University of Oxford nor the names of its
   contributors may be used to endorse or promote products derived from this
   software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/
#include "RodElement.hpp" 

#include <cassert>
#include <cfloat>

template<unsigned SPACE_DIM>
RodElement<SPACE_DIM>::RodElement(unsigned index,
                                  const std::vector<Node<SPACE_DIM>*>& rNodes)
    : MutableElement<1, SPACE_DIM>(index, rNodes)
{
    // A rod is defined by two distinct end nodes
    assert(rNodes.size() == 2);
    assert(rNodes[0] != rNodes[1]);

    // Register element with nodes
    this->RegisterWithNodes();
}

template<unsigned SPACE_DIM>
RodElement<SPACE_DIM>::~RodElement()
{
}

template<unsigned SPACE_DIM>
double RodElement<SPACE_DIM>::GetLength() const
{
    c_vector<double, SPACE_DIM> node_0_to_node_1 = this->GetNodeLocation(1) - this->GetNodeLocation(0);
    return norm_2(node_0_to_node_1);
}

template<unsigned SPACE_DIM>
c_vector<double, SPACE_DIM> RodElement<SPACE_DIM>::GetUnitVector() const
{
    c_vector<double, SPACE_DIM> node_0_to_node_1 = this->GetNodeLocation(1) - this->GetNodeLocation(0);
    double length = norm_2(node_0_to_node_1);

    // The direction of a rod of zero length is undefined
    assert(length >= DBL_EPSILON && "Cannot compute the unit vector of a rod element with zero length");

    return node_0_to_node_1 / length;
}

template<unsigned SPACE_DIM>
c_vector<double, SPACE_DIM> RodElement<SPACE_DIM>::GetMidpoint() const
{
    return 0.5 * (this->GetNodeLocation(0) + this->GetNodeLocation(1));
}

// Explicit instantiation
template class RodElement<2>;
template class RodElement<3>;
