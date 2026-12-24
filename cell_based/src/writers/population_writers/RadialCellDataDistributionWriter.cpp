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
#include "MeshBasedCellPopulation.hpp"
#include "CaBasedCellPopulation.hpp"
#include "NodeBasedCellPopulation.hpp"
#include "PottsBasedCellPopulation.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "ImmersedBoundaryCellPopulation.hpp"
#include "SemBasedCellPopulation.hpp"

#include <algorithm>
#include <iterator>
#include <utility>
#include <vector>

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::RadialCellDataDistributionWriter()
    : AbstractCellPopulationWriter<ELEMENT_DIM, SPACE_DIM>("radial_dist.dat"),
      mVariableName(""),
      mNumRadialBins(UNSIGNED_UNSET)
{
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::VisitAnyPopulation(AbstractCellPopulation<SPACE_DIM, SPACE_DIM>* pCellPopulation)
{
    // Calculate the centre of the cell population
    c_vector<double, SPACE_DIM> centre = pCellPopulation->GetCentroidOfCellPopulation();

    // Calculate the distance between each node and the centre of the cell population, as well as the maximum of these.
    // Store these in a vector rather than a map keyed by distance, so that cells at equal distances are all counted.
    std::vector<std::pair<double, CellPtr> > radius_cell_pairs;
    double max_distance_from_centre = 0.0;
    for (typename AbstractCellPopulation<SPACE_DIM, SPACE_DIM>::Iterator cell_iter = pCellPopulation->Begin();
         cell_iter != pCellPopulation->End();
         ++cell_iter)
    {
        double distance = norm_2(pCellPopulation->GetLocationOfCellCentre(*cell_iter) - centre);
        radius_cell_pairs.emplace_back(distance, *cell_iter);
        max_distance_from_centre = std::max(max_distance_from_centre, distance);
    }

    // Create vector of radius intervals
    std::vector<double> radius_intervals(mNumRadialBins);
    for (unsigned i = 0; i < mNumRadialBins; i++)
    {
        radius_intervals[i] = max_distance_from_centre * static_cast<double>(i + 1) / static_cast<double>(mNumRadialBins);
    }

    // Calculate the average of the CellData item in each radial interval, in a single pass. A cell belongs to the
    // first interval whose upper radius is not below its distance, so a cell at the centre is in the first interval.
    // The last interval also takes the farthest cells if rounding leaves its upper radius just short of the maximum.
    std::vector<double> average_solutions(mNumRadialBins, 0.0);
    std::vector<unsigned> counters(mNumRadialBins, 0u);
    for (const auto& r_radius_cell : radius_cell_pairs)
    {
        auto p_interval = std::lower_bound(radius_intervals.begin(), radius_intervals.end(), r_radius_cell.first);
        unsigned interval = std::min(static_cast<unsigned>(std::distance(radius_intervals.begin(), p_interval)), mNumRadialBins - 1);
        average_solutions[interval] += r_radius_cell.second->GetCellData()->GetItem(mVariableName);
        counters[interval]++;
    }

    for (unsigned i = 0; i < mNumRadialBins; i++)
    {
        if (counters[i] != 0)
        {
            average_solutions[i] /= static_cast<double>(counters[i]);
        }

        // Write results to file
        *this->mpOutStream << radius_intervals[i] << " " << average_solutions[i] << " ";
    }
}

template<unsigned ELEMENT_DIM, unsigned SPACE_DIM>
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(MeshBasedCellPopulation<ELEMENT_DIM, SPACE_DIM>* pCellPopulation)
{
    // Calculate the centre of the cell population
    c_vector<double, SPACE_DIM> centre = pCellPopulation->GetCentroidOfCellPopulation();

    // Calculate the distance between each node and the centre of the cell population, as well as the maximum of these.
    // Store these in a vector rather than a map keyed by distance, so that cells at equal distances are all counted.
    std::vector<std::pair<double, CellPtr> > radius_cell_pairs;
    double max_distance_from_centre = 0.0;
    for (typename AbstractCellPopulation<ELEMENT_DIM, SPACE_DIM>::Iterator cell_iter = pCellPopulation->Begin();
         cell_iter != pCellPopulation->End();
         ++cell_iter)
    {
        double distance = norm_2(pCellPopulation->GetLocationOfCellCentre(*cell_iter) - centre);
        radius_cell_pairs.emplace_back(distance, *cell_iter);
        max_distance_from_centre = std::max(max_distance_from_centre, distance);
    }

    // Create vector of radius intervals
    std::vector<double> radius_intervals(mNumRadialBins);
    for (unsigned i = 0; i < mNumRadialBins; i++)
    {
        radius_intervals[i] = max_distance_from_centre * static_cast<double>(i + 1) / static_cast<double>(mNumRadialBins);
    }

    // Calculate the average of the CellData item in each radial interval, in a single pass. A cell belongs to the
    // first interval whose upper radius is not below its distance, so a cell at the centre is in the first interval.
    // The last interval also takes the farthest cells if rounding leaves its upper radius just short of the maximum.
    std::vector<double> average_solutions(mNumRadialBins, 0.0);
    std::vector<unsigned> counters(mNumRadialBins, 0u);
    for (const auto& r_radius_cell : radius_cell_pairs)
    {
        auto p_interval = std::lower_bound(radius_intervals.begin(), radius_intervals.end(), r_radius_cell.first);
        unsigned interval = std::min(static_cast<unsigned>(std::distance(radius_intervals.begin(), p_interval)), mNumRadialBins - 1);
        average_solutions[interval] += r_radius_cell.second->GetCellData()->GetItem(mVariableName);
        counters[interval]++;
    }

    for (unsigned i = 0; i < mNumRadialBins; i++)
    {
        if (counters[i] != 0)
        {
            average_solutions[i] /= static_cast<double>(counters[i]);
        }

        // Write results to file
        *this->mpOutStream << radius_intervals[i] << " " << average_solutions[i] << " ";
    }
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
void RadialCellDataDistributionWriter<ELEMENT_DIM, SPACE_DIM>::Visit(SemBasedCellPopulation<SPACE_DIM>* pCellPopulation)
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

