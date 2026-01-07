#include "numerical.hpp"

namespace numerical
{
    using namespace mfem;

    void IntegrateDTheta(const std::vector<real_t> &theta,
                         const std::vector<GridFunction> &integrand,
                         GridFunction &result)
    {
        int N_theta = static_cast<int>(theta.size());
        result = 0.0;
        for (int n = 0; n < N_theta - 1; n++)
        {
            result += 0.5 * (theta[n + 1] - theta[n]) * (integrand[n + 1] + integrand[n]);
        }
    }

    void IntegrateDTheta(const std::vector<real_t> &theta,
                         const std::vector<Matrix> &integrand,
                         GridFunction &result)
    {
        int N_theta = static_cast<int>(theta.size());
        result = 0.0;
        for (int n = 0; n < N_theta - 1; n++)
        {
            result += 0.5 * (theta[n + 1] - theta[n]) * (integrand[n + 1] + integrand[n]);
        }
    }

    void IntegrateDVrDVz(const std::vector<real_t> &vr,
                         const std::vector<real_t> &vz,
                         const Matrix &integrand,
                         real_t &result)
    {
        int N_vr = static_cast<int>(vr.size());
        int N_vz = static_cast<int>(vz.size());
        result = 0.0;
        std::vector<real_t> temp_integrand(N_vr, 0.0);
        for (int i = 0; i < N_vr - 1; i++)
        {
            for (int j = 0; j < N_vz - 1; j++)
            {

                real_t dvz = vz[j + 1] - vz[j];
                temp_integrand[i] += 0.5 * dvz * (integrand(i, j + 1) + integrand(i, j));
            }
        }
        for (int i = 0; i < N_vr - 1; i++)
        {
            real_t dvr = vr[i + 1] - vr[i];
            result += 0.5 * dvr * (temp_integrand[i + 1] + temp_integrand[i]);
        }
    }

    void UpdateMacroPropertyMode(
        const std::vector<real_t> &theta,
        const std::vector<real_t> &vr,
        const std::vector<real_t> &vz,
        const std::vector<GridFunction> &spatio_angular_modes,
        const Matrix &velocity_mode,
        GridFunction &Y_mode,
        real_t U_mode,
        real_t Q_mode)
    {
        Y_mode = 0.0;
        IntegrateDTheta(
            theta,
            spatio_angular_modes,
            Y_mode);

        U_mode = 0.0;
        
    }