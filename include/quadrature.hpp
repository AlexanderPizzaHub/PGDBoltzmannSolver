#pragma once
#include "mfem.hpp"

#include "spatiovelmesh.hpp"

class Quadrature
{
public:
    friend class SpatioVelMesh;

    Quadrature(SpatioVelMesh *spatiovel_mesh_new);
    ~Quadrature();

    void IntegrateDTheta(
        const std::vector<GridFunction> &integrand,
        GridFunction &result);

    void IntegrateDTheta(
        const std::vector<DenseMatrix> &integrand,
        DenseMatrix &result);

    void IntegrateDVrDVz(
        const DenseMatrix &integrand,
        real_t &result);
    
    void IntegrateDVrDVz(
        const SparseMatrix &integrand,
        real_t &result);

    void UpdateMacroPropertyMode(
        const std::vector<GridFunction> &spatio_angular_modes,
        const DenseMatrix &velocity_mode,
        GridFunction &Y_mode,
        real_t U_mode,
        real_t Q_mode);

    void UpdateMacroPropertyModeAll(
        const std::vector<std::vector<GridFunction>> &spatio_angular_modes,
        const std::vector<DenseMatrix> &velocity_modes,
        std::vector<GridFunction> &Y_modes,
        std::vector<real_t> &U_modes,
        std::vector<real_t> &Q_modes);

    void UpdateMacroProperty(
        const std::vector<GridFunction> &Y_modes,
        const std::vector<real_t> &U_modes,
        const std::vector<real_t> &Q_modes,
        GridFunction &u,
        GridFunction &q);

private:
    SpatioVelMesh *spatiovel_mesh;
    DenseMatrix temp_matrix;
    SparseMatrix temp_sparsematrix;
    GridFunction temp_gf;
};