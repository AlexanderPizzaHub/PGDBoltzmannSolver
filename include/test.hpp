#pragma once

#include "mfem.hpp"
#include "boltzpgd.hpp"
#include "fileio.hpp"
#include "spatiovelmesh.hpp"
#include "quadrature.hpp"
#include "sptangsolver.hpp"
#include "velsolver.hpp"

namespace test
{
    int test_sptangsolver()
    {
        YAML::Node config = YAML::LoadFile("../config.yaml");
        SpatioVelMesh spatiovel_mesh(config);

        std::cout << "SpatioVelMesh initialized." << std::endl;

        SpatioAngularSolver sptang_solver(config, &spatiovel_mesh);

        sptang_solver.Initialize();

        std::cout << "SpatioAngularSolver initialized." << std::endl;

        std::vector<DenseMatrix> velocity_modes;
        velocity_modes.push_back(DenseMatrix(spatiovel_mesh.N_vr, spatiovel_mesh.N_vz));
        for (int i = 0; i < spatiovel_mesh.N_vr; i++)
        {
            for (int j = 0; j < spatiovel_mesh.N_vz; j++)
            {
                velocity_modes[0](i, j) = 1.0;
            }
        }
        sptang_solver.UpdateVelHist(&velocity_modes);
        //sptang_solver.UpdateConstants();

        sptang_solver.SolveNewMode();
        return 0;
    }
}
