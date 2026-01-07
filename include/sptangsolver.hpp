/*
Solve the spatio-angular modes in Boltzmann PGD
*/
#pragma once

#include "mfem.hpp"

#include "spatiovelmesh.hpp"
#include "quadrature.hpp"
#include "functions.hpp"
#include "yaml-cpp/yaml.h"


using namespace mfem;
class SpatioAngularSolver
{
    public:
        SpatioAngularSolver(YAML::Node &config, SpatioVelMesh *spatiovel_mesh_new);
        ~SpatioAngularSolver();

        void SetIntegrator(Quadrature *quadrature);

        void Initialize();
        void UpdateVelHist(std::vector<DenseMatrix> *velocity_modes);
        void UpdateConstants();
        void SolveNewMode();


    private:
        YAML::Node config;

        SpatioVelMesh *spatiovel_mesh;
        FiniteElementSpace *fes;
        DG_FECollection *fec;

        int dim; 

        /*
        linear systems
        */
        BilinearForm *M;
        std::vector<BilinearForm*> K_list; // [N_theta]
        SparseMatrix  system_matrix;

        std::vector<LinearForm*> RHS_list;

        /*
        boundary conditions
        */
        FunctionCoefficient *boundary;

        /*
        Matrix solver setting
        */
        GMRESSolver gmres_solver;
        DSmoother preconditioner;

        /*
        spatio-angular modes, i.e. the solution from all linear systems
        */
        std::vector<std::vector<GridFunction>> spatio_angular_modes; // [N_modes, N_theta]
        int N_modes;

        /*
        velocity information --> accept from boltzpgd
        */
        std::vector<DenseMatrix> *velocity_modes;

        /*
        history of all constants needed in PGD
        */
        std::vector<real_t> alpha;
        std::vector<real_t> beta;
        real_t gamma;
        real_t kappa;
        real_t sigma;

        /*
        macro properties
        */
        std::vector<real_t> u_list; 
        std::vector<real_t> q_list;
        std::vector<GridFunction> Y_list;

        /*
        Integrator 
        */
        Quadrature *quadrature;
        DenseMatrix temp_dense_matrix;
        SparseMatrix temp_sparse_matrix;

        /*
        physical param
        */
        real_t delta;

        /*
        intermediate value
        */
        GridFunction temp_gf;
        GridFunction temp_gf2;
        GridFunction temp_gf3;

        /*
        iteration param
        */
        int max_iter;
        real_t tol;


        void AddNewMode();

};