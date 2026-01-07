#include "sptangsolver.hpp"

SpatioAngularSolver::SpatioAngularSolver(YAML::Node &config, SpatioVelMesh *spatiovel_mesh_new) : config(config), spatiovel_mesh(spatiovel_mesh_new)
{
    fes = spatiovel_mesh->fes;
    fec = spatiovel_mesh->fec;
    delta = config["PhysicalParam"]["delta"].as<real_t>();
    quadrature = new Quadrature(spatiovel_mesh);
    dim = spatiovel_mesh->dim;

    max_iter = config["SpatioAngularSolver"]["max_iter"].as<int>();
    tol = config["SpatioAngularSolver"]["tol"].as<real_t>();

    temp_dense_matrix.SetSize(spatiovel_mesh->N_vr, spatiovel_mesh->N_vz);

    boundary = new FunctionCoefficient(boundary_condition);

    temp_gf = GridFunction(fes);
    temp_gf2 = GridFunction(fes);
    temp_gf3 = GridFunction(fes);

    // gmres_solver.SetPreconditioner(preconditioner);
    gmres_solver.SetRelTol(1e-12);
    gmres_solver.SetMaxIter(1000);
    gmres_solver.SetPrintLevel(0);
}

SpatioAngularSolver::~SpatioAngularSolver()
{
}

void SpatioAngularSolver::Initialize()
{
    /*
    initialize hyperbolic solver
    */
    M = new BilinearForm(fes);
    M->AddDomainIntegrator(new MassIntegrator());
    M->Assemble();
    // M->Finalize();

    int N_theta = spatiovel_mesh->N_theta;
    std::vector<real_t> &theta = spatiovel_mesh->theta;

    for (int i = 0; i < N_theta; i++)
    {
        BilinearForm *K = new BilinearForm(fes);
        // add stiffness term
        real_t mu = std::cos(theta[i]);
        real_t eta = std::sin(theta[i]);
        VectorFunctionCoefficient velocity(dim,
                                           [mu, eta](const Vector &x, Vector &v)
                                           {
                                               v(0) = mu;
                                               v(1) = eta;
                                           });

        K->AddDomainIntegrator(new ConvectionIntegrator(velocity, 1.0));
        K->AddInteriorFaceIntegrator(
            new NonconservativeDGTraceIntegrator(velocity, 1.0));
        K->AddBdrFaceIntegrator(
            new NonconservativeDGTraceIntegrator(velocity, 1.0));
        K->Assemble();
        // K->Finalize();

        K_list.push_back(K);

        LinearForm *RHS = new LinearForm(fes);
        RHS_list.push_back(RHS);
    }
}

void SpatioAngularSolver::SetIntegrator(Quadrature *quadrature)
{
    this->quadrature = quadrature;
}

void SpatioAngularSolver::UpdateVelHist(std::vector<DenseMatrix> *velocity_modes)
{
    this->velocity_modes = velocity_modes;
}

void SpatioAngularSolver::UpdateConstants()
{
    assert((*velocity_modes).size() == spatio_angular_modes.size() && "Velocity modes size and spatio-angular modes size do not match.");
    auto &vr = spatiovel_mesh->vr;
    auto &theta = spatiovel_mesh->theta;
    auto &vz = spatiovel_mesh->vz;
    int N_vr = spatiovel_mesh->N_vr;
    int N_vz = spatiovel_mesh->N_vz;

    real_t result;
    real_t temp_scalar;

    std::cout << "Updating constants..." << std::endl;
    for (int mode = 0; mode < spatio_angular_modes.size(); mode++)
    {
        temp_dense_matrix = 0.0;
        result = 0.0;
        // std::cout<< "vel mode 0 size: " << velocity_modes->at(0).Height() << " x " << velocity_modes->at(0).Width() << std::endl;
        for (int i = 0; i < N_vr; i++)
        {
            for (int j = 0; j < N_vz; j++)
            {
                temp_scalar = velocity_modes->at(mode)(i, j) * velocity_modes->at(N_modes - 1)(i, j) * vr[i];

                temp_dense_matrix(i, j) = temp_scalar;
            }
        }
        std::cout << " Integrating alpha for mode " << mode << "..." << std::endl;
        quadrature->IntegrateDVrDVz(
            temp_dense_matrix,
            result);
        alpha[mode] = result;

        result = 0.0;
        for (int i = 0; i < N_vr; i++)
        {
            for (int j = 0; j < N_vz; j++)
            {
                temp_dense_matrix(i, j) *= vr[i];
            }
        }
        std::cout << " Integrating beta for mode " << mode << "..." << std::endl;
        quadrature->IntegrateDVrDVz(
            temp_dense_matrix,
            result);
        beta[mode] = result;
    }

    result = 0.0;
    temp_dense_matrix = 0.0;
    for (int i = 0; i < N_vr; i++)
    {
        for (int j = 0; j < N_vz; j++)
        {
            Maxwellian(vr[i], vz[j], temp_scalar);
            temp_dense_matrix(i, j) = temp_scalar * velocity_modes->at(N_modes - 1)(i, j) * vr[i] * vz[j];
        }
    }
    std::cout << " Integrating gamma..." << std::endl;
    quadrature->IntegrateDVrDVz(
        temp_dense_matrix,
        result);
    gamma = result;

    result = 0.0;
    temp_dense_matrix = 0.0;
    for (int i = 0; i < N_vr; i++)
    {
        for (int j = 0; j < N_vz; j++)
        {
            Maxwellian(vr[i], vz[j], temp_scalar);
            temp_dense_matrix(i, j) = temp_scalar * velocity_modes->at(N_modes - 1)(i, j) * vr[i] * vz[j] * (vr[i] * vr[i] + vz[j] * vz[j] - 2.5);
        }
    }
    std::cout << " Integrating kappa..." << std::endl;
    quadrature->IntegrateDVrDVz(
        temp_dense_matrix,
        result);
    kappa = result;

    result = 0.0;
    temp_dense_matrix = 0.0;
    for (int i = 0; i < N_vr; i++)
    {
        for (int j = 0; j < N_vz; j++)
        {
            sa(vr[i], vz[j], temp_scalar);
            temp_dense_matrix(i, j) = temp_scalar * velocity_modes->at(N_modes - 1)(i, j) * vr[i];
        }
    }
    sigma = result;
}

void SpatioAngularSolver::AddNewMode()
{
    int N_theta = spatiovel_mesh->N_theta;
    std::vector<GridFunction> new_mode(N_theta, GridFunction(fes));
    spatio_angular_modes.push_back(new_mode);
    N_modes += 1;
    u_list.push_back(0.0);
    q_list.push_back(0.0);
    Y_list.push_back(GridFunction(fes));
    alpha.push_back(0.0);
    beta.push_back(0.0);
}

void SpatioAngularSolver::SolveNewMode()
{
    std::cout << "Solving for new spatio-angular mode..." << std::endl;

    int N_theta = spatiovel_mesh->N_theta;

    AddNewMode();

    std::vector<GridFunction> &new_mode = spatio_angular_modes[N_modes - 1];

    // solve for new mode
    std::vector<GridFunction> temp_mode(N_theta, GridFunction(fes));

    // initialize this mode
    std::cout << "Initializing spatio-angular mode..." << std::endl;
    for (int n = 0; n < N_theta; n++)
    {
        new_mode[n] = 1.0;
        temp_mode[n] = 1.0;
    }

    // start iteration
    std::cout << "Starting iteration for spatio-angular mode..." << std::endl;
    real_t residual = 9999.0;
    int iter = 0;
    for (; iter < max_iter && residual > tol; iter++)
    {
        // update constants
        UpdateConstants();

        std::cout << " constants updated. " << std::endl;

        quadrature->UpdateMacroPropertyModeAll(
            spatio_angular_modes,
            *velocity_modes,
            Y_list,
            u_list,
            q_list);

        std::cout << " macro properties updated. " << std::endl;

        /*
        solve the system for each theta
        */
        // compute the shared values for all theta
        std::cout << " Assembling shared RHS terms..." << std::endl;
        {
            temp_gf = 0.0;
            temp_gf2 = 0.0;
            temp_gf3 = 0.0;
            quadrature->IntegrateDTheta(
                new_mode,
                temp_gf);

            temp_gf *= (2.0 * delta * gamma * u_list[N_modes - 1] + 4.0 / 15.0 * kappa * delta * q_list[N_modes - 1]);

            temp_gf2 = sigma;
            SparseMatrix &Mmat = M->SpMat();
            Mmat.Mult(temp_gf2, temp_gf3);
            temp_gf -= temp_gf3;

            for (int j = 0; j < N_modes - 1; j++)
            {
                // currently dont consider this. we only solve the first mode
            }
        }

        // solve for each theta
        std::cout << " Solving linear systems for each theta..." << std::endl;
        {
            std::vector<VectorFunctionCoefficient *> &unit_velocity = spatiovel_mesh->unit_velocity;
            // for (int n = 0; n < N_theta; n++)
            for (int n = 0; n < N_theta; n++)
            {
                std::cout << "  Solving for theta index " << n << "..." << std::endl;
                std::cout << "constants are: " << delta << ", " << alpha[N_modes - 1] << ", " << beta[N_modes - 1] << std::endl;
                // assemble system matrix on LHS
                system_matrix = (M->SpMat());
                system_matrix *= (delta * alpha[N_modes - 1]);
                std::cout << "  Assembling stiffness matrix..." << std::endl;
                temp_sparse_matrix = K_list[n]->SpMat();
                // temp_sparse_matrix *= beta[N_modes - 1];
                temp_sparse_matrix *= beta[N_modes - 1];
                std::cout << "  Combining to system matrix..." << std::endl;
                system_matrix += temp_sparse_matrix;

                // assemble RHS and apply boundary condition
                std::cout << "  Assembling RHS..." << std::endl;
                *RHS_list[n] = temp_gf;
                std::cout << "  Applying boundary condition..." << std::endl;
                RHS_list[n]->AddBdrFaceIntegrator(
                    new BoundaryFlowIntegrator(*boundary, *(unit_velocity[n]), -1.0));
                RHS_list[n]->Assemble();

                // solve linear system
                std::cout << "  Solving linear system..." << std::endl;
                gmres_solver.SetOperator(system_matrix);
                gmres_solver.Mult((*RHS_list[n]), new_mode[n]);
            }
        }

        // update residual
        residual = 0.0;
        for (int n = 0; n < N_theta; n++)
        {
            temp_mode[n] -= new_mode[n];
            residual += temp_mode[n].Norml2();
            temp_mode[n] = new_mode[n];
        }
    }
}
