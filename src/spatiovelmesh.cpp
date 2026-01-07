#include "spatiovelmesh.hpp"

using namespace mfem;

SpatioVelMesh::SpatioVelMesh(YAML::Node &config)
{
    std::string mesh_file = config["Mesh"]["file"].as<std::string>();

    std::cout << "Loading mesh from " << mesh_file << " ..." << std::endl;

    mesh = new Mesh(mesh_file.c_str(), 1, 1);
    dim = mesh->Dimension();

    fem_order = config["SpatioAngularSolver"]["FEM_order"].as<int>();

    fec = new DG_FECollection(fem_order, dim);
    fes = new FiniteElementSpace(mesh, fec);

    std::cout << "Number of unknowns: " << fes->GetVSize() << std::endl;

    N_theta = config["SpatioAngularSolver"]["N_theta"].as<int>();

    N_vr = config["VelocitySolver"]["N_vr"].as<int>();
    N_vz = config["VelocitySolver"]["N_vz"].as<int>();

     /*
    initialize angular discretization
    */
    theta.resize(N_theta);
    dtheta = 2.0*M_PI / N_theta;
    for (int i = 0; i < N_theta; i++)
    {
        theta[i] = i * dtheta;
    }

    unit_velocity.resize(N_theta);
    for (int i = 0; i < N_theta; i++)
    {
        unit_velocity[i] = new VectorFunctionCoefficient(
            dim,
            [this, i](const Vector &x, Vector &u)
            {
                u(0) = std::cos(theta[i]);
                u(1) = std::sin(theta[i]);
                if (dim == 3)
                {
                    u(2) = 0.0;
                }
            });
    }

    /*
    initialize velocity discretization
    */
    vr.resize(N_vr);
    vz.resize(N_vz);
    vr_min = config["VelocitySolver"]["vr_min"].as<real_t>();
    vr_max = config["VelocitySolver"]["vr_max"].as<real_t>();
    vz_min = config["VelocitySolver"]["vz_min"].as<real_t>();
    vz_max = config["VelocitySolver"]["vz_max"].as<real_t>();
    dvr = (vr_max - vr_min) / N_vr;
    dvz = (vz_max - vz_min) / N_vz;

    for (int i = 0; i < N_vr; i++)
    {
        vr[i] = vr_min + (i + 0.5) * dvr;
    }
    for (int j = 0; j < N_vz; j++)
    {
        vz[j] = vz_min + (j + 0.5) * dvz;
    }

}

SpatioVelMesh::~SpatioVelMesh()
{
}


