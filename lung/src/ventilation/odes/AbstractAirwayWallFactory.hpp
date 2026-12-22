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


#ifndef ABSTRACTAIRWAYWALLFACTORY_HPP_
#define ABSTRACTAIRWAYWALLFACTORY_HPP_

#include "AbstractAirwayWall.hpp"
#include "AbstractTetrahedralMesh.hpp"

/**
 * A factory to ease creating airway wall objects for use in a ventilation simulation.
 *
 * The user should implement their own concrete class, in particular implementing
 * CreateAirwayWallForElement(Element*), which should return the airway wall corresponding to a
 * given element.
 */
class AbstractAirwayWallFactory
{
private:
    /** The mesh is automatically set in VentilationProblem
     *  This member variable should be accessed through GetMesh(), which will check if it has been set before
     *  and throw an exception otherwise.*/
    AbstractTetrahedralMesh<1,3>* mpMesh;

public:
    /**
     * @return a newly airway wall object for the given node.
     *
     * @param pNode  Pointer to node object.
     */
    [[nodiscard]] virtual AbstractAirwayWall* CreateAirwayWallForElement(Element<1, 3>* pElement) = 0;

    /**
     * @return  The number of airways
     */
    virtual unsigned GetNumberOfAirways()
    {
        return mpMesh->GetNumElements();
    };

    /**
     *
     * @param time The current time in seconds
     * @param pNode Pointer to node object.
     * @return The pleural pressure at the given node at the given time
     */
    virtual double GetPleuralPressureForAirway(double time, Element<1,3>* pElement) = 0;

    /**
     * Default constructor.
     */
    AbstractAirwayWallFactory() : mpMesh(nullptr)
    {

    }

    /**
     * Destructor
     */
    virtual ~AbstractAirwayWallFactory()
    {}

    /**
     * @param pMesh  the mesh for which to create acinar units.
     */
    virtual void SetMesh(AbstractTetrahedralMesh<1,3>* pMesh)
    {
        mpMesh = pMesh;
    }

    /**
     * @return  the mesh used to create the acinar.
     */
    AbstractTetrahedralMesh<1,3>* GetMesh()
    {
        return mpMesh;
    }
};

#endif /*ABSTRACTAIRWAYWALLFACTORY_HPP_*/
