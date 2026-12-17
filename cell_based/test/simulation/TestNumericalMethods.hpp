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

#ifndef TESTNUMERICALMETHODS_HPP_
#define TESTNUMERICALMETHODS_HPP_

#include <cxxtest/TestSuite.h>

#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>

#include "CellsGenerator.hpp"
#include "FixedG1GenerationalCellCycleModel.hpp"
#include "MeshBasedCellPopulation.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "NodeBasedCellPopulationWithParticles.hpp"
#include "NodeBasedCellPopulationWithBuskeUpdate.hpp"
#include "ImmersedBoundaryCellPopulation.hpp"
#include "ImmersedBoundaryPalisadeMeshGenerator.hpp"
#include "LinearSpringForce.hpp"
#include "HoneycombMeshGenerator.hpp"
#include "HoneycombVertexMeshGenerator.hpp"
#include "AbstractCellBasedTestSuite.hpp"
#include "ArchiveOpener.hpp"
#include "ApcOneHitCellMutationState.hpp"
#include "ApcTwoHitCellMutationState.hpp"
#include "BetaCateninOneHitCellMutationState.hpp"
#include "WildTypeCellMutationState.hpp"
#include "CellLabel.hpp"
#include "CellAncestor.hpp"
#include "CellId.hpp"
#include "CellPropertyRegistry.hpp"
#include "SmartPointers.hpp"
#include "FileComparison.hpp"
#include "PopulationTestingForce.hpp"
#include "PlaneBoundaryCondition.hpp"
#include "ForwardEulerNumericalMethod.hpp"
#include "RK4NumericalMethod.hpp"
#include "NoNumericalMethod.hpp"
#include "StepSizeException.hpp"
#include "Warnings.hpp"


#include "PetscSetupAndFinalize.hpp"

/**
 * Helper class used only by TestNumericalMethods::TestDetectStepSizeExceptionsWithNonTerminalException
 * to force AbstractNumericalMethod::DetectStepSizeExceptions() to catch a non-terminal
 * StepSizeException, regardless of the behaviour of any real cell population.
 */
class MeshBasedCellPopulationWithNonTerminalStepSizeException : public MeshBasedCellPopulation<2>
{
public:

    MeshBasedCellPopulationWithNonTerminalStepSizeException(MutableMesh<2,2>& rMesh, std::vector<CellPtr>& rCells)
        : MeshBasedCellPopulation<2>(rMesh, rCells)
    {
    }

    void CheckForStepSizeException(unsigned nodeIndex, c_vector<double,2>& rDisplacement, double dt) override
    {
        throw StepSizeException(0.5*dt, "Non-terminal step size exception for testing.", false);
    }
};

class TestNumericalMethods : public AbstractCellBasedTestSuite
{
public:

    void TestMethodsAndExceptions()
    {

        EXIT_IF_PARALLEL;    // HoneycombMeshGenerator doesn't work in parallel.

        {
            unsigned cells_across = 7;
            unsigned cells_up = 5;

            HoneycombMeshGenerator generator(cells_across, cells_up, 0);
            boost::shared_ptr<MutableMesh<2,2> > p_mesh = generator.GetMesh();

            // Create cells
            std::vector<CellPtr> cells;
            CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
            cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

            // Create cell population
            MeshBasedCellPopulation<2> cell_population(*p_mesh, cells);

            // Create a force collection
            std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
            MAKE_PTR(PopulationTestingForce<2>, p_test_force);
            force_collection.push_back(p_test_force);

            // Create Numerical method
            ForwardEulerNumericalMethod<2> numerical_method;

            numerical_method.SetCellPopulation(&cell_population);
            numerical_method.SetForceCollection(&force_collection);
            numerical_method.SetUseAdaptiveTimestep(true);

            std::vector<c_vector<double, 2> > saved_locations;

            saved_locations = numerical_method.SaveCurrentLocations();

            TS_ASSERT_EQUALS(saved_locations.size(), cell_population.GetNumRealCells());
        }

        // This tests the enforced pairing between NoNumericalMethod and populations that
        // manage their own node position updates (here, NodeBasedCellPopulationWithBuskeUpdate)
        {
            // Create a simple mesh
            TrianglesMeshReader<2,2> mesh_reader("mesh/test/data/square_4_elements");
            MutableMesh<2,2> generating_mesh;
            generating_mesh.ConstructFromMeshReader(mesh_reader);

            // Convert this to a NodesOnlyMesh
            NodesOnlyMesh<2> mesh;
            mesh.ConstructNodesWithoutMesh(generating_mesh, 1.2);

            std::vector<CellPtr> cells;
            CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
            cells_generator.GenerateBasic(cells, mesh.GetNumNodes());

            // Create a cell population, with no ghost nodes at the moment
            NodeBasedCellPopulationWithBuskeUpdate<2> cell_population(mesh, cells);

            // A numerical method that does its own integration must not be paired with a
            // population that manages its own updates
            ForwardEulerNumericalMethod<2> fe_method;
            TS_ASSERT_THROWS_THIS(fe_method.SetCellPopulation(&cell_population),
                "NoNumericalMethod must be used if and only if the cell population manages its own "
                "node position updates (currently NodeBasedCellPopulationWithBuskeUpdate and "
                "ImmersedBoundaryCellPopulation).");

            // NoNumericalMethod is the correct pairing, and should not throw
            NoNumericalMethod<2> no_method;
            TS_ASSERT_THROWS_NOTHING(no_method.SetCellPopulation(&cell_population));
        }

        // This tests the same enforced pairing for ImmersedBoundaryCellPopulation, the other
        // population type that manages its own node position updates
        {
            EXIT_IF_PARALLEL;    // ImmersedBoundaryPalisadeMeshGenerator doesn't work in parallel.

            ImmersedBoundaryPalisadeMeshGenerator gen(5, 100, 0.2, 2.0, 0.15, true);
            ImmersedBoundaryMesh<2,2>* p_mesh = gen.GetMesh();

            std::vector<CellPtr> cells;
            CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
            cells_generator.GenerateBasic(cells, p_mesh->GetNumElements());

            ImmersedBoundaryCellPopulation<2> cell_population(*p_mesh, cells);

            // A numerical method that does its own integration must not be paired with a
            // population that manages its own updates
            RK4NumericalMethod<2> rk4_method;
            TS_ASSERT_THROWS_THIS(rk4_method.SetCellPopulation(&cell_population),
                "NoNumericalMethod must be used if and only if the cell population manages its own "
                "node position updates (currently NodeBasedCellPopulationWithBuskeUpdate and "
                "ImmersedBoundaryCellPopulation).");

            // NoNumericalMethod is the correct pairing, and should not throw
            NoNumericalMethod<2> no_method;
            TS_ASSERT_THROWS_NOTHING(no_method.SetCellPopulation(&cell_population));
        }
    }

    void TestApplyingBoundaryConditions()
    {

        EXIT_IF_PARALLEL;    // HoneycombMeshGenerator doesn't work in parallel.

        unsigned cells_across = 7;
        unsigned cells_up = 5;

        HoneycombMeshGenerator generator(cells_across, cells_up, 0);
        boost::shared_ptr<MutableMesh<2,2> > p_mesh = generator.GetMesh();

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

        // Create cell population
        MeshBasedCellPopulation<2> cell_population(*p_mesh, cells);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create a Boundary condition collection
        std::vector<boost::shared_ptr<AbstractCellPopulationBoundaryCondition<2,2> > > boundary_condition_collection;
        c_vector<double,2> point = zero_vector<double>(2);
        point(1) = 0.5;
        c_vector<double,2> normal = zero_vector<double>(2);
        normal(1) = -1.0;
        MAKE_PTR_ARGS(PlaneBoundaryCondition<2>, p_test_bcs, (&cell_population, point, normal)); // y>0.5
        boundary_condition_collection.push_back(p_test_bcs);

        // Create Numerical method
        ForwardEulerNumericalMethod<2> numerical_method;

        numerical_method.SetCellPopulation(&cell_population);
        numerical_method.SetForceCollection(&force_collection);
        numerical_method.SetUseAdaptiveTimestep(true);
        numerical_method.SetBoundaryConditions(&boundary_condition_collection);

        std::map<Node<2>*, c_vector<double, 2> > saved_locations;
        saved_locations = numerical_method.SaveCurrentNodeLocations();
        TS_ASSERT_EQUALS(saved_locations.size(), cell_population.GetNumRealCells());

        numerical_method.ImposeBoundaryConditions(saved_locations);

        std::map<Node<2>*, c_vector<double, 2> > new_locations;
        new_locations = numerical_method.SaveCurrentNodeLocations();
        TS_ASSERT_EQUALS(new_locations.size(), saved_locations.size());

        // Check the bcs has been imposed
        for (unsigned node_index=0; node_index<p_mesh->GetNumNodes(); node_index++)
        {
            TS_ASSERT_DELTA(new_locations[cell_population.GetNode(node_index)](0), saved_locations[cell_population.GetNode(node_index)](0), 1e-3);

            if (node_index<7) // These nodes moved by BCS
            {
                TS_ASSERT_DELTA(new_locations[cell_population.GetNode(node_index)](1), 0.5, 1e-3);
            }
            else
            {
                TS_ASSERT_DELTA(new_locations[cell_population.GetNode(node_index)](1), saved_locations[cell_population.GetNode(node_index)](1), 1e-3);
            }
        }
    }

    void TestUpdateAllNodePositionsWithMeshBased()
    {
        // Create a simple mesh
        TrianglesMeshReader<2,2> mesh_reader("mesh/test/data/square_4_elements");
        MutableMesh<2,2> mesh;
        mesh.ConstructFromMeshReader(mesh_reader);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, mesh.GetNumNodes());

        // Create a cell population, with no ghost nodes at the moment
        MeshBasedCellPopulation<2> cell_population(mesh, cells);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical method for testing
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);

        double dt = 0.01;

        p_fe_method->SetCellPopulation(&cell_population);
        p_fe_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        p_fe_method->UpdateAllNodePositions(dt);

        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

            double damping =  cell_population.GetDampingConstant(j);
            c_vector<double, 2> expectedLocation;
            expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);

            TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-6);
        }
    }

    void TestUpdateAllNodePositionsWithMeshBasedWithGhosts()
    {
        EXIT_IF_PARALLEL;    // HoneycombMeshGenerator doesn't work in parallel.

        HoneycombMeshGenerator generator(3, 3, 1);
        boost::shared_ptr<MutableMesh<2,2> > p_mesh = generator.GetMesh();
        std::vector<unsigned> location_indices = generator.GetCellLocationIndices();

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, location_indices.size());

        MeshBasedCellPopulationWithGhostNodes<2> cell_population(*p_mesh, cells, location_indices);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical methods for testing
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);

        double dt = 0.01;

        p_fe_method->SetCellPopulation(&cell_population);
        p_fe_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions
        p_fe_method->UpdateAllNodePositions(dt);

        //Check the answer (for cell associated nodes only)
        for (AbstractCellPopulation<2>::Iterator cell_iter = cell_population.Begin();
            cell_iter != cell_population.End();
            ++cell_iter)
        {
            int j = cell_population.GetLocationIndexUsingCell(*cell_iter);
            c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

            double damping =  cell_population.GetDampingConstant(j);
            c_vector<double, 2> expectedLocation;
            expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);
            TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-9);
        }
    }

    void TestUpdateAllNodePositionsWithNodeBased()
    {
        EXIT_IF_PARALLEL;    // This test doesn't work in parallel.

        HoneycombMeshGenerator generator(3, 3, 0);
        boost::shared_ptr<TetrahedralMesh<2,2> > p_generating_mesh = generator.GetMesh();

        // Convert this to a NodesOnlyMesh
        MAKE_PTR(NodesOnlyMesh<2>, p_mesh);
        p_mesh->ConstructNodesWithoutMesh(*p_generating_mesh, 2.0);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

        NodeBasedCellPopulation<2> cell_population(*p_mesh, cells);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical method for testing
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);

        double dt = 0.01;

        p_fe_method->SetCellPopulation(&cell_population);
        p_fe_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        p_fe_method->UpdateAllNodePositions(dt);

        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

            double damping =  cell_population.GetDampingConstant(j);
            c_vector<double, 2> expectedLocation;
            expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);

            TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-12);
        }
    }

    void TestUpdateAllNodePositionsWithNodeBasedWithBuskeUpdate()
    {
        EXIT_IF_PARALLEL;    // This test doesn't work in parallel.

        HoneycombMeshGenerator generator(3, 3, 0);
        boost::shared_ptr<TetrahedralMesh<2,2> > p_generating_mesh = generator.GetMesh();

        // Convert this to a NodesOnlyMesh
        MAKE_PTR(NodesOnlyMesh<2>, p_mesh);
        p_mesh->ConstructNodesWithoutMesh(*p_generating_mesh, 2.0);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

        NodeBasedCellPopulationWithBuskeUpdate<2> cell_population(*p_mesh, cells);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical method for testing: NodeBasedCellPopulationWithBuskeUpdate manages
        // its own node position updates, so NoNumericalMethod is the required pairing
        MAKE_PTR(NoNumericalMethod<2>, p_no_method);

        double dt = 0.01;

        p_no_method->SetCellPopulation(&cell_population);
        p_no_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        // Currently this throws an error as not set up correctly as it is in a simulation #2087
        TS_ASSERT_THROWS_THIS(p_no_method->UpdateAllNodePositions(dt),"You must provide a rowPreallocation argument for a large sparse system");

        // for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        // {
        //     c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

        //     double damping =  cell_population.GetDampingConstant(j);
        //     c_vector<double, 2> expectedLocation;
        //     expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);

        //     TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-12);
        // }
    }

    void TestUpdateAllNodePositionsWithNodeBasedWithParticles()
    {
        EXIT_IF_PARALLEL;    // This test doesn't work in parallel.

        HoneycombMeshGenerator generator(3, 3, 1);
        boost::shared_ptr<TetrahedralMesh<2,2> > p_generating_mesh = generator.GetMesh();

        // Convert this to a NodesOnlyMesh
        MAKE_PTR(NodesOnlyMesh<2>, p_mesh);
        p_mesh->ConstructNodesWithoutMesh(*p_generating_mesh, 2.0);

        std::vector<unsigned> location_indices = generator.GetCellLocationIndices();

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, location_indices.size());


        NodeBasedCellPopulationWithParticles<2> cell_population(*p_mesh, cells, location_indices);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical method for testing
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);

        double dt = 0.01;

        p_fe_method->SetCellPopulation(&cell_population);
        p_fe_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        p_fe_method->UpdateAllNodePositions(dt);

        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

            double damping =  cell_population.GetDampingConstant(j);
            c_vector<double, 2> expectedLocation;
            expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);

            TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-12);
        }
    }

    void TestUpdateAllNodePositionsWithVertexBased()
    {
        // Create a simple 2D VertexMesh
        HoneycombVertexMeshGenerator generator(5, 3);
        boost::shared_ptr<MutableVertexMesh<2,2> > p_mesh = generator.GetMesh();

        // Impose a larger cell rearrangement threshold so that motion is uninhibited (see #1376)
        p_mesh->SetCellRearrangementThreshold(0.1);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumElements());

        // Create a cell population
        VertexBasedCellPopulation<2> cell_population(*p_mesh, cells);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create numerical methods for testing
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);

        double dt = 0.01;

        p_fe_method->SetCellPopulation(&cell_population);
        p_fe_method->SetForceCollection(&force_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        p_fe_method->UpdateAllNodePositions(dt);

        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            c_vector<double, 2> actualLocation = cell_population.GetNode(j)->rGetLocation();

            double damping =  cell_population.GetDampingConstant(j);
            c_vector<double, 2> expectedLocation;
            expectedLocation = p_test_force->GetExpectedOneStepLocationFE(j, damping, old_posns[j], dt);

            TS_ASSERT_DELTA(norm_2(actualLocation - expectedLocation), 0, 1e-12);
        }
    }

    void TestSettingAndGettingFlags()
    {
        // Ordinary numerical methods do their own integration
        MAKE_PTR(ForwardEulerNumericalMethod<2>, p_fe_method);
        TS_ASSERT(!(p_fe_method->DelegatesToPopulation()));

        MAKE_PTR(RK4NumericalMethod<2>, p_rk4_method);
        TS_ASSERT(!(p_rk4_method->DelegatesToPopulation()));

        // NoNumericalMethod always delegates to the cell population
        MAKE_PTR(NoNumericalMethod<2>, p_no_method);
        TS_ASSERT(p_no_method->DelegatesToPopulation());

        // NoNumericalMethod never throws a StepSizeException, so adaptive timestepping could
        // never have any effect; disabling it is a no-op, but enabling it should throw rather
        // than silently doing nothing
        TS_ASSERT_THROWS_NOTHING(p_no_method->SetUseAdaptiveTimestep(false));
        TS_ASSERT_THROWS_THIS(p_no_method->SetUseAdaptiveTimestep(true),
            "NoNumericalMethod never throws a StepSizeException, so adaptive timestepping "
            "would have no effect. This is not currently supported.");
    }

    void TestUpdateAllNodePositionsRK4WithMeshBased()
    {
        // Create a simple mesh
        TrianglesMeshReader<2,2> mesh_reader("mesh/test/data/square_4_elements");
        MutableMesh<2,2> mesh;
        mesh.ConstructFromMeshReader(mesh_reader);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, mesh.GetNumNodes());

        // Create a cell population
        MeshBasedCellPopulation<2> cell_population(mesh, cells);
        cell_population.SetDampingConstantNormal(1.1);

        // Create a force collection
        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        // Create an empty boundary condition collection
        std::vector<boost::shared_ptr<AbstractCellPopulationBoundaryCondition<2,2> > > boundary_condition_collection;

        // Create RK4 numerical method for testing
        MAKE_PTR(RK4NumericalMethod<2>, p_rk4_method);

        double dt = 0.01;

        p_rk4_method->SetCellPopulation(&cell_population);
        p_rk4_method->SetForceCollection(&force_collection);
        p_rk4_method->SetBoundaryConditions(&boundary_condition_collection);

        // Save starting positions
        std::vector<c_vector<double, 2> > old_posns(cell_population.GetNumNodes());
        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            old_posns[j][0] = cell_population.GetNode(j)->rGetLocation()[0];
            old_posns[j][1] = cell_population.GetNode(j)->rGetLocation()[1];
        }

        // Update positions and check the answer
        p_rk4_method->UpdateAllNodePositions(dt);

        for (unsigned j=0; j<cell_population.GetNumNodes(); j++)
        {
            c_vector<double, 2> actual_location = cell_population.GetNode(j)->rGetLocation();

            double damping = cell_population.GetDampingConstant(j);
            c_vector<double, 2> expected_location;
            expected_location = p_test_force->GetExpectedOneStepLocationRK4(j, damping, old_posns[j], dt);

            TS_ASSERT_DELTA(norm_2(actual_location - expected_location), 0, 1e-6);
        }
    }

    void TestRK4UpdateAllNodePositionsWithNodeBasedWithBuskeUpdate()
    {
        EXIT_IF_PARALLEL;    // This test doesn't work in parallel.

        HoneycombMeshGenerator generator(3, 3, 0);
        boost::shared_ptr<TetrahedralMesh<2,2> > p_generating_mesh = generator.GetMesh();

        // Convert this to a NodesOnlyMesh
        MAKE_PTR(NodesOnlyMesh<2>, p_mesh);
        p_mesh->ConstructNodesWithoutMesh(*p_generating_mesh, 2.0);

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

        NodeBasedCellPopulationWithBuskeUpdate<2> cell_population(*p_mesh, cells);

        // Create numerical method for testing
        MAKE_PTR(RK4NumericalMethod<2>, p_rk4_method);

        // RK4NumericalMethod does its own integration, so it cannot be paired with a population
        // that manages its own node position updates; the exception is thrown as soon as the
        // population is set, regardless of which concrete non-delegating method is used
        TS_ASSERT_THROWS_THIS(p_rk4_method->SetCellPopulation(&cell_population),
            "NoNumericalMethod must be used if and only if the cell population manages its own "
            "node position updates (currently NodeBasedCellPopulationWithBuskeUpdate and "
            "ImmersedBoundaryCellPopulation).");
    }

    void TestRK4ArchivingOfNumericalMethod()
    {
        EXIT_IF_PARALLEL;

        OutputFileHandler handler("archive", false);
        std::string archive_filename = handler.GetOutputDirectoryFullPath() + "RK4NumericalMethod.arch";

        {
            RK4NumericalMethod<2> rk4_method;
            rk4_method.SetUseAdaptiveTimestep(true);

            std::ofstream ofs(archive_filename.c_str());
            boost::archive::text_oarchive output_arch(ofs);

            output_arch << static_cast<const RK4NumericalMethod<2>&>(rk4_method);
        }

        {
            RK4NumericalMethod<2> rk4_method;

            std::ifstream ifs(archive_filename.c_str(), std::ios::binary);
            boost::archive::text_iarchive input_arch(ifs);

            input_arch >> rk4_method;

            TS_ASSERT_EQUALS(rk4_method.HasAdaptiveTimestep(), true);
        }
    }

    void TestDetectStepSizeExceptionsWithNonTerminalException()
    {
        EXIT_IF_PARALLEL;    // HoneycombMeshGenerator doesn't work in parallel.

        Warnings::QuietDestroy();

        // Create a simple mesh
        HoneycombMeshGenerator generator(3, 3, 0);
        boost::shared_ptr<MutableMesh<2,2> > p_mesh = generator.GetMesh();

        // Create cells
        std::vector<CellPtr> cells;
        CellsGenerator<FixedG1GenerationalCellCycleModel, 2> cells_generator;
        cells_generator.GenerateBasic(cells, p_mesh->GetNumNodes());

        // Create a cell population that always throws a non-terminal StepSizeException
        MeshBasedCellPopulationWithNonTerminalStepSizeException cell_population(*p_mesh, cells);

        std::vector<boost::shared_ptr<AbstractForce<2,2> > > force_collection;
        MAKE_PTR(PopulationTestingForce<2>, p_test_force);
        force_collection.push_back(p_test_force);

        ForwardEulerNumericalMethod<2> numerical_method;
        numerical_method.SetCellPopulation(&cell_population);
        numerical_method.SetForceCollection(&force_collection);

        c_vector<double, 2> displacement = zero_vector<double>(2);
        double dt = 0.01;

        // With adaptivity switched off, a non-terminal StepSizeException should just be
        // converted into a single WARN_ONCE_ONLY warning rather than being rethrown, even
        // when the check is triggered more than once.
        TS_ASSERT_EQUALS(numerical_method.HasAdaptiveTimestep(), false);

        TS_ASSERT_THROWS_NOTHING(numerical_method.DetectStepSizeExceptions(0, displacement, dt));
        TS_ASSERT_EQUALS(Warnings::Instance()->GetNumWarnings(), 1u);

        TS_ASSERT_THROWS_NOTHING(numerical_method.DetectStepSizeExceptions(0, displacement, dt));
        TS_ASSERT_EQUALS(Warnings::Instance()->GetNumWarnings(), 1u);

        TS_ASSERT_EQUALS(Warnings::Instance()->GetNextWarningMessage(), "Non-terminal step size exception for testing.");

        Warnings::QuietDestroy();

        // With adaptivity switched on, the same non-terminal StepSizeException should be
        // rethrown so that the adaptive timestep loop can catch it and retry with a smaller step.
        numerical_method.SetUseAdaptiveTimestep(true);
        TS_ASSERT_THROWS(numerical_method.DetectStepSizeExceptions(0, displacement, dt), StepSizeException&);
        TS_ASSERT_EQUALS(Warnings::Instance()->GetNumWarnings(), 0u);
    }

    void TestNoNumericalMethodArchiving()
    {
        EXIT_IF_PARALLEL;

        OutputFileHandler handler("archive", false);
        std::string archive_filename = handler.GetOutputDirectoryFullPath() + "NoNumericalMethod.arch";

        {
            // Archive a NoNumericalMethod through a pointer to the abstract base class, as
            // happens when an OffLatticeSimulation with an immersed boundary or Buske
            // population is saved.
            AbstractNumericalMethod<2,2>* const p_method = new NoNumericalMethod<2,2>();

            // Give a base-class member a non-default value so we can check it round-trips
            // (mGhostNodeForcesEnabled is initialised to true in the constructor).
            p_method->mGhostNodeForcesEnabled = false;

            std::ofstream ofs(archive_filename.c_str());
            boost::archive::text_oarchive output_arch(ofs);

            output_arch << p_method;

            delete p_method;
        }

        {
            AbstractNumericalMethod<2,2>* p_method;

            std::ifstream ifs(archive_filename.c_str(), std::ios::binary);
            boost::archive::text_iarchive input_arch(ifs);

            input_arch >> p_method;

            // The restored object should still be a NoNumericalMethod, and hence delegate
            // node position updates to the cell population.
            TS_ASSERT((dynamic_cast<NoNumericalMethod<2,2>*>(p_method) != nullptr));
            TS_ASSERT_EQUALS(p_method->DelegatesToPopulation(), true);
            TS_ASSERT_EQUALS(p_method->HasAdaptiveTimestep(), false);

            // The base-class member serialised via NoNumericalMethod::serialize() should have
            // been restored.
            TS_ASSERT_EQUALS(p_method->mGhostNodeForcesEnabled, false);

            delete p_method;
        }
    }
};

#endif /*TESTMESHBASEDCELLPOPULATION_HPP_*/
