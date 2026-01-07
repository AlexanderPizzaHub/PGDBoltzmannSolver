/*
Solve the velocity modes in Boltzmann PGD
*/
#pragma once

#include "mfem.hpp"

#include "spatiovelmesh.hpp"
#include "quadrature.hpp"
#include "yaml-cpp/yaml.h"

#include <vector>

using namespace mfem;
class VelocitySolver
{
public:
    VelocitySolver(YAML::Node &config);
    ~VelocitySolver();

    void Initialize();
    void UpdateSptangHist(std::vector<GridFunction> *spatio_angular_modes_new);
    void UpdateConstants();
    void SolveNewMode();

private:
    YAML::Node config;

    /*
    Linear system G
    */
    DenseMatrix *Gmat;

    /*
    Velocity modes
    */
    std::vector<DenseMatrix> velocity_modes; // [N_vr, N_vz]

    /*
    Spatio-angular mode information --> accept from boltzpgd
    */
    std::vector<GridFunction> *spatio_angular_modes;

    /*
    history of all constants needed in PGD
    */
    std::vector<real_t> alpha;
    std::vector<real_t> beta;
    std::vector<real_t> gamma;
    real_t sigma;

    void AddNewMode();
};