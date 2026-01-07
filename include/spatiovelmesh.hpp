/*
1. integration in theta and v --> midpoint rule
2. macro property modes
*/
#pragma once
#include "mfem.hpp"

#include <vector>
#include <cassert>

#include "yaml-cpp/yaml.h"

using namespace mfem;

class SpatioVelMesh 
{
public:
    SpatioVelMesh(YAML::Node &config);
    ~SpatioVelMesh();

    YAML::Node config;

    std::vector<real_t> theta;
    std::vector<real_t> vr;
    std::vector<real_t> vz;

    int N_theta;
    int N_vr;
    int N_vz;

    /*
    spatio mesh
    */
    Mesh *mesh;
    int dim;
    int fem_order;
    FiniteElementSpace *fes;
    DG_FECollection *fec;
    
    /*
    Velocity mesh. Cartesian grid in vr, vz
    */
    std::vector<real_t> vr_grids;
    std::vector<real_t> vz_grids;
    real_t vr_min, vr_max;
    real_t vz_min, vz_max;

    real_t dtheta; 
    real_t dvr;
    real_t dvz;

    std::vector<VectorFunctionCoefficient*> unit_velocity;
};
