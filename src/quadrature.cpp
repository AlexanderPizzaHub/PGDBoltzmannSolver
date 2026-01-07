#include "quadrature.hpp"

Quadrature::Quadrature(SpatioVelMesh *spatiovel_mesh_new)
    : spatiovel_mesh(spatiovel_mesh_new)
{
    temp_matrix.SetSize(spatiovel_mesh->N_vr, spatiovel_mesh->N_vz);
    temp_gf = GridFunction(spatiovel_mesh->fes);
}

Quadrature::~Quadrature()
{
}

void Quadrature::IntegrateDTheta(
    const std::vector<GridFunction> &integrand,
    GridFunction &result)
{
    std::vector<real_t> &theta = spatiovel_mesh->theta;
    int N_theta = static_cast<int>(theta.size());
    result = 0.0;
    for (int n = 0; n < N_theta - 1; n++)
    {
        // result += 0.5 * (theta[n + 1] - theta[n]) * (integrand[n + 1] + integrand[n]);
        result += integrand[n];
    }
    result *= (theta[1] - theta[0]);
}

void Quadrature::IntegrateDTheta(
    const std::vector<DenseMatrix> &integrand,
    DenseMatrix &result)
{
    std::vector<real_t> &theta = spatiovel_mesh->theta;
    int N_theta = static_cast<int>(theta.size());
    result = 0.0;
    for (int n = 0; n < N_theta - 1; n++)
    {
        // result += 0.5 * (theta[n + 1] - theta[n]) * (integrand[n + 1] + integrand[n]);
        result += integrand[n];
    }
    result *= (theta[1] - theta[0]);
}

void Quadrature::IntegrateDVrDVz(
    const DenseMatrix &integrand,
    real_t &result)
{
    std::vector<real_t> &vr = spatiovel_mesh->vr;
    std::vector<real_t> &vz = spatiovel_mesh->vz;
    int N_vr = spatiovel_mesh->N_vr;
    int N_vz = spatiovel_mesh->N_vz;
    // std::vector<real_t> temp_integrand(N_vr, 0.0);
    std::vector<real_t> temp_integrand;
    temp_integrand.resize(N_vr);
    for (int i = 0; i < N_vr; i++)
    {
        temp_integrand[i] = 0.0;
        for (int j = 0; j < N_vz - 1; j++)
        {

            real_t dvz = vz[j + 1] - vz[j];
            temp_integrand[i] += 0.5 * dvz * (integrand(i, j + 1) + integrand(i, j));
        }
    }

    result = 0.0;
    for (int i = 0; i < N_vr - 1; i++)
    {
        real_t dvr = vr[i + 1] - vr[i];
        result += 0.5 * dvr * (temp_integrand[i + 1] + temp_integrand[i]);
    }
}

void Quadrature::IntegrateDVrDVz(
    const SparseMatrix &integrand,
    real_t &result)
{
    std::vector<real_t> &vr = spatiovel_mesh->vr;
    std::vector<real_t> &vz = spatiovel_mesh->vz;
    int N_vr = static_cast<int>(vr.size());
    int N_vz = static_cast<int>(vz.size());
    result = 0.0;
    std::vector<real_t> temp_integrand(N_vr, 0.0);
    for (int i = 0; i < N_vr - 1; i++)
    {
        for (int j = 0; j < N_vz - 1; j++)
        {

            real_t dvz = vz[j + 1] - vz[j];
            temp_integrand[i] += 0.5 * dvz * (integrand.Elem(i, j + 1) + integrand.Elem(i, j));
        }
    }
    for (int i = 0; i < N_vr - 1; i++)
    {
        real_t dvr = vr[i + 1] - vr[i];
        result += 0.5 * dvr * (temp_integrand[i + 1] + temp_integrand[i]);
    }
}

void Quadrature::UpdateMacroPropertyMode(
    const std::vector<GridFunction> &spatio_angular_modes,
    const DenseMatrix &velocity_mode,
    GridFunction &Y_mode,
    real_t U_mode,
    real_t Q_mode)
{
    std::vector<real_t> &theta = spatiovel_mesh->theta;
    std::vector<real_t> &vr = spatiovel_mesh->vr;
    std::vector<real_t> &vz = spatiovel_mesh->vz;

    Y_mode = 0.0;
    IntegrateDTheta(
        spatio_angular_modes,
        Y_mode);

    U_mode = 0.0;
    temp_matrix = 0.0;
    for (int i = 0; i < velocity_mode.Height(); i++)
    {
        for (int j = 0; j < velocity_mode.Width(); j++)
        {
            temp_matrix(i, j) = velocity_mode(i, j) * vr[i] * vz[j];
        }
    }
    IntegrateDVrDVz(
        temp_matrix,
        U_mode);

    Q_mode = 0.0;
    temp_matrix = 0.0;
    for (int i = 0; i < velocity_mode.Height(); i++)
    {
        for (int j = 0; j < velocity_mode.Width(); j++)
        {
            temp_matrix(i, j) = velocity_mode(i, j) * vr[i] * vz[j] * (vr[i] * vr[i] + vz[j] * vz[j] - 2.5);
        }
    }
    IntegrateDVrDVz(
        temp_matrix,
        Q_mode);
}

void Quadrature::UpdateMacroPropertyModeAll(
    const std::vector<std::vector<GridFunction>> &spatio_angular_modes,
    const std::vector<DenseMatrix> &velocity_modes,
    std::vector<GridFunction> &Y_modes,
    std::vector<real_t> &U_modes,
    std::vector<real_t> &Q_modes)
{
    int N_modes = static_cast<int>(velocity_modes.size());
    Y_modes.resize(N_modes);
    U_modes.resize(N_modes);
    Q_modes.resize(N_modes);

    for (int m = 0; m < N_modes; m++)
    {
        UpdateMacroPropertyMode(
            spatio_angular_modes[m],
            velocity_modes[m],
            Y_modes[m],
            U_modes[m],
            Q_modes[m]);
    }
}

void Quadrature::UpdateMacroProperty(
    const std::vector<GridFunction> &Y_modes,
    const std::vector<real_t> &U_modes,
    const std::vector<real_t> &Q_modes,
    GridFunction &u,
    GridFunction &q)
{
    int N_modes = static_cast<int>(Y_modes.size());
    u = 0.0;
    q = 0.0;
    for (int m = 0; m < N_modes; m++)
    {
        temp_gf = Y_modes[m];
        temp_gf *= U_modes[m];
        u += temp_gf;

        temp_gf = Y_modes[m];
        temp_gf *= Q_modes[m];
        q += temp_gf;
    }
}