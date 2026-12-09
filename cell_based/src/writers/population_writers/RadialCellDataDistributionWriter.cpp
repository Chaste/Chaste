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

#include "RadialCellDataDistributionWriter.hpp"

#include <algorithm>
#include <cassert>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "MeshBasedCellPopulation.hpp"
#include "CaBasedCellPopulation.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "PottsBasedCellPopulation.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "ImmersedBoundaryCellPopulation.hpp"

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::RadialCellDataDistributionWriter()
    : AbstractCellPopulationWriter<ELEMENT_DIM, SPACE_DIM>("radial_dist.dat"),
      mVariableName(""),
      mNumRadialBins(UNSIGNED_UNSET)
{
}

namespace
{

/**
 * Write the average of a CellData item over the cells in each of a number of equal-width radial
 * intervals, from the centroid of the cell population outward. Shared by all population types: a
 * template because MeshBasedCellPopulation<ELEMENT_DIM, SPACE_DIM> is not an
 * AbstractCellPopulation<SPACE_DIM, SPACE_DIM> when ELEMENT_DIM < SPACE_DIM.
 *
 * @param pCellPopulation the population
 * @param rVariableName the name of the CellData item to average
 * @param numRadialBins the number of radial intervals
 * @param rOutStream the stream to write each interval's upper radius and average to
 */
template <class POPULATION>
void WriteRadialAverages(POPULATION* pCellPopulation, const std::string& rVariableName, unsigned numRadialBins, std::ostream& rOutStream)
{
    assert(numRadialBins > 0);

    // Calculate the centre of the cell population
    const auto centre = pCellPopulation->GetCentroidOfCellPopulation();

    // Distance of each cell from the centre, with its CellData value. A vector, not a map keyed
    // by distance, so cells at the same distance all count.
    std::vector<std::pair<double, double> > distance_value_pairs;
    double max_distance_from_centre = 0.0;
    for (auto cell_iter = pCellPopulation->Begin(); cell_iter != pCellPopulation->End(); ++cell_iter)
    {
        double distance = norm_2(pCellPopulation->GetLocationOfCellCentre(*cell_iter) - centre);
        distance_value_pairs.emplace_back(distance, cell_iter->GetCellData()->GetItem(rVariableName));
        max_distance_from_centre = std::max(max_distance_from_centre, distance);
    }

    // Upper radius of each of the equal-width radial intervals
    std::vector<double> upper_radii(numRadialBins);
    for (unsigned i = 0; i < numRadialBins; i++)
    {
        upper_radii[i] = max_distance_from_centre * static_cast<double>(i + 1) / static_cast<double>(numRadialBins);
    }

    // Single pass: interval i holds distances in (upper_radii[i-1], upper_radii[i]], i.e. it is the
    // first interval whose upper radius is not below the distance. The clamp keeps the farthest
    // cells in the last interval if rounding leaves its upper radius just short of the maximum.
    std::vector<double> totals(numRadialBins, 0.0);
    std::vector<unsigned> counts(numRadialBins, 0u);
    for (const auto& r_distance_value : distance_value_pairs)
    {
        auto it = std::lower_bound(upper_radii.begin(), upper_radii.end(), r_distance_value.first);
        unsigned bin = std::min(static_cast<unsigned>(it - upper_radii.begin()), numRadialBins - 1);
        totals[bin] += r_distance_value.second;
        counts[bin]++;
    }

    // Write each interval's upper radius and average value (0 if the interval is empty)
    for (unsigned i = 0; i < numRadialBins; i++)
    {
        double average = (counts[i] == 0) ? 0.0 : totals[i] / static_cast<double>(counts[i]);
        rOutStream << upper_radii[i] << " " << average << " ";
    }
}

} // namespace

template <unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::VisitAnyPopulation(AbstractCellPopulation<SPACE_DIM, SPACE_DIM>* pCellPopulation)
{
    WriteRadialAverages(pCellPopulation, mVariableName, mNumRadialBins, *this->mpOutStream);
}

template <unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(MeshBasedCellPopulation<ELEMENT_DIM, SPACE_DIM>* pCellPopulation)
{
    WriteRadialAverages(pCellPopulation, mVariableName, mNumRadialBins, *this->mpOutStream);
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(CaBasedCellPopulation<SPACE_DIM>* pCellPopulation)
{
    VisitAnyPopulation(pCellPopulation);
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(NodeBasedCellPopulation<SPACE_DIM>* pCellPopulation)
{
    VisitAnyPopulation(pCellPopulation);
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(PottsBasedCellPopulation<SPACE_DIM>* pCellPopulation)
{
    VisitAnyPopulation(pCellPopulation);
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(VertexBasedCellPopulation<SPACE_DIM>* pCellPopulation)
{
    VisitAnyPopulation(pCellPopulation);
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(ImmersedBoundaryCellPopulation<SPACE_DIM>* pCellPopulation)
{
    VisitAnyPopulation(pCellPopulation);
}


template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::SetVariableName(std::string variableName)
{
    mVariableName = variableName;
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
std::string RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::GetVariableName() const
{
    return mVariableName;
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::SetNumRadialBins(unsigned numRadialBins)
{
    mNumRadialBins = numRadialBins;
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
unsigned RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::GetNumRadialBins() const
{
    return mNumRadialBins;
}

// Explicit instantiation
template class RadialCellDataDistributionWriter<1,1>;
template class RadialCellDataDistributionWriter<1,2>;
template class RadialCellDataDistributionWriter<2,2>;
template class RadialCellDataDistributionWriter<1,3>;
template class RadialCellDataDistributionWriter<2,3>;
template class RadialCellDataDistributionWriter<3,3>;

#include "SerializationExportWrapperForCpp.hpp"
// Declare identifier for the serializer
EXPORT_TEMPLATE_CLASS_ALL_DIMS(RadialCellDataDistributionWriter)

