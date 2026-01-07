#pragma once

#include "mfem.hpp"

#include "sptangsolver.hpp"
#include "velsolver.hpp"

#include "yaml-cpp/yaml.h"
class BoltzmannPGD
{
    public:
        BoltzmannPGD(const YAML::Node &config);
        ~BoltzmannPGD();

        void SolveNewMode();

    private:
        YAML::Node config;

        /*
        solvers for spatio-angular modes and velocity modes
        */
        SpatioAngularSolver *sptang_solver;
        VelocitySolver *vel_solver;

        /*
        store all macro property modes
        */
        std::vector<GridFunction> Y_modes;
        std::vector<real_t> U_modes;
        std::vector<real_t> Q_modes;
        int N_modes;
        
        /*
        iteration settings
        */
        int max_modes;
        real_t tol;
        int max_iter;

};