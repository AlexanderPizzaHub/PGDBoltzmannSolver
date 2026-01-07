/*
1. integration in theta and v --> midpoint rule
2. macro property modes
*/
#pragma once
#include "mfem.hpp"

#include <vector>

namespace numerical
{
    using namespace mfem;
    void IntegrateDTheta(const std::vector<real_t> &theta,
                         const std::vector<GridFunction> &integrand,
                         GridFunction &result);

    void IntegrateDTheta(const std::vector<real_t> &theta,
                         const std::vector<Matrix> &integrand,
                         GridFunction &result);

    void IntegrateDVrDVz(const std::vector<real_t> &vr,
                         const std::vector<real_t> &vz,
                         const Matrix &integrand,
                         real_t &result);

    void UpdateMacroPropertyMode(
        const std::vector<real_t> &theta,
        const std::vector<real_t> &vr,
        const std::vector<real_t> &vz,
        const std::vector<GridFunction> &spatio_angular_modes,
        const Matrix &velocity_mode,
        GridFunction &Y_mode,
        real_t U_mode,
        real_t Q_mode);

    void UpdateMacroPropertyModeAll(
        const std::vector<real_t> &theta,
        const std::vector<real_t> &vr,
        const std::vector<real_t> &vz,
        const std::vector<std::vector<GridFunction>> &spatio_angular_modes,
        const std::vector<Matrix> &velocity_modes,
        std::vector<GridFunction> &Y_modes,
        std::vector<real_t> &U_modes,
        std::vector<real_t> &Q_modes);
    
    void UpdateMacroProperty(
        const std::vector<GridFunction> &Y_modes,
        const std::vector<real_t> &U_modes,
        const std::vector<real_t> &Q_modes,
        GridFunction &u,
        GridFunction &q);

    

}
