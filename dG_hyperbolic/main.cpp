#include <iostream>
#include <cmath>
#include <cstdlib>
#include "dGSpace.hpp"
// #include "finite_element.hpp"
#include "field.hpp"
// #include "computeSolution.hpp"
#include "legendre_polynomial.hpp"
#include "tchebychev_polynomial.hpp"
// #include "mesh_1d.hpp"
// #include "gauss_integrator.hpp"
#include "solver.hpp"
#include "output_writer.hpp"
// #include "convergence.hpp"
// #include "physical_flux.hpp"
#include "burgers_flux.hpp"
#include "BBM_flux.hpp"
#include "LF_flux.hpp"
#include "local_LF_flux.hpp"
#include "time_loop.hpp"
#include "explicit_euler.hpp"
#include "gauss_legendre_integrator.hpp"

double gauss_bell(double x)
{
    return std::exp(- x * x);
}


int main()
{
   
    // ----------------------------------Test FiniteElement-------------------------------------

    // size_t order = 3;
    // double x_left = 0.;
    // double x_right = 1.;
    // size_t n_cells = 1;
    
    // mesh<double> msh(x_left,x_right,n_cells);
    // gauss_integrator gauss(-1,1,nullptr);


    // msh.print();
    // std::cout << std::endl;

    // FiniteElement<LegendrePolynomial,double> FE(order, msh, 0);
    // dGSpace<LegendrePolynomial,double> space(order,msh);
    // burgers_flux<double> flux;
    // LF_flux<LegendrePolynomial,double> num_flux;
    // field<LegendrePolynomial,double> uh(gauss_bell, space, gauss);

    // Eigen::VectorXd volumic = FE.local_volumic(gauss,flux,uh);
    // Eigen::VectorXd left_face = FE.left_face(flux,num_flux,uh);
    // Eigen::VectorXd right_face = FE.right_face(flux,num_flux,uh);
    // Eigen::SparseMatrix<double> mass = FE.local_mass(gauss);

    // std::cout << "Local volumic vector : " << std::endl;
    // for(auto ii=0; ii<= FE.getOrder(); ii++)
    // {
    //     std::cout << volumic(ii) << ", ";
    //     std::cout << std::endl;
    // }
    // std::cout << std::endl; 

    // std::cout << "Local Mass Matrix : " << std::endl;
    // for(auto ii=0; ii<= FE.getOrder(); ii++)
    // {
    //     for(auto jj=0; jj<= FE.getOrder(); jj++)
    //     {
    //         std::cout << mass.coeffRef(ii,jj) << ", ";
    //     }
    //     std::cout << std::endl;
    // }
    // std::cout << std::endl;

    // std::cout << "Left face contribution : " << std::endl;
    // for(auto ii=0; ii<=FE.getOrder(); ii++)
    // {
    //     std::cout << left_face(ii) << ", " << std::endl;
    // }
    // std::cout << std::endl;

    // std::cout << "Right face contribution : " << std::endl;
    // for(auto ii=0; ii<=FE.getOrder(); ii++)
    // {
    //     std::cout << right_face(ii) << ", " << std::endl;
    // }

    // ---------------------------------------Test dGSpace----------------------------------

    // size_t order = 1;
    // double x_left = 0.;
    // double x_right = 1.;
    // size_t n_cells = 2;
    // mesh<double> msh(x_left,x_right,n_cells);
    // msh.print();

    // dGSpace<LegendrePolynomial,double> space(order,msh);
    // gauss_integrator gauss(-1,1,nullptr);
    // burgers_flux<double> flux;
    // LF_flux<LegendrePolynomial,double> num_flux;

    // field<LegendrePolynomial,double> uh(gauss_bell, space, gauss);

    

    // Eigen::SparseMatrix<double> global_mass = space.assembleMassMatrix(gauss);
    // Eigen::VectorXd global_volumic = space.assembleVolumicVector(gauss,flux,uh);
    // Eigen::VectorXd global_interface = space.assembleInterfaceVector(flux,num_flux,uh);
    // Eigen::VectorXd residual = space.assembleResidual(gauss,flux,num_flux,uh);
    // // Eigen::VectorXd load = FEM.assembleLoadVector(f,gauss);

    // std::cout << "Global mass matrix : " << std::endl;
    // for(auto ii=0; ii<space.getNumDof(); ii++)
    // {
    //     for(auto jj=0; jj<space.getNumDof(); jj++)
    //     {
    //         std::cout << global_mass.coeffRef(ii,jj) << ", ";
    //     }
    //     std::cout << std::endl;
    // }

    // std::cout << std::endl;

    // std::cout << "Global volumic vector : " << std::endl;
    // for(auto ii=0; ii<space.getNumDof(); ii++)
    // {
    //     std::cout << global_volumic(ii) << ", ";
    //     std::cout << std::endl;
    // }

    // std::cout << std::endl;

    // std::cout << "Global interface vector : " << std::endl;
    // for(auto ii=0; ii<space.getNumDof(); ii++)
    // {
    //     std::cout << global_interface(ii) << ", ";
    //     std::cout << std::endl;
    // }

    // std::cout << std::endl;

    // std::cout << "Residual vector : " << std::endl;
    // for(auto ii=0; ii<space.getNumDof(); ii++)
    // {
    //     std::cout << residual(ii) << ", " << std::endl;
    // }


    // std::cout << std::endl;

    // std::cout << "Global load vector : " << std::endl;
    // for(auto ii=0; ii < FEM.getNumDof(); ii++)
    // {
    //     std::cout << load(ii) << ", " << std::endl;
    // }



    //---------------------------------Résolution du problème -------------------------------

    // Paramètres :
    double x_left = -10;
    double x_right = 10;
    size_t n_cells = 1000;
    size_t order = 4;
    size_t n_quad = 5;
    double final_time = 0.8;
    // double penalty = 10.;


    // Maillage, espace, et quadrature :
    mesh<double> msh(x_left,x_right,n_cells);
    dGSpace<tchebychevPolynomial,double> space(order,msh);
    gauss_legendre_integrator gauss(-1,1,n_quad,nullptr);

    // Choix des flux physiques et numériques :
    // burgers_flux<double> flux;
    BBM_flux<double> flux;
    LF_flux<tchebychevPolynomial,double> num_flux;

    // Condition initiale :
    field<tchebychevPolynomial,double> uh(gauss_bell, space, gauss);

    // Définition du problème :
    // Eigen::SparseMatrix<double> StiffnessMatrix = FEM.assembleSIPMatrix(gauss,penalty);
    // Eigen::VectorXd LoadVector = FEM.assembleLoadVector(gauss_bell,gauss);
    // FEM.applyDirichletCondition(LoadVector,penalty,g_l,g_r);
    // std::cout << "||load|| = " << LoadVector.norm() << std::endl;
    // std::cout << "sum load = " << LoadVector.sum() << std::endl;

    output_writer<tchebychevPolynomial,double> output(msh,"Burgers");
    output.write_solution(uh,"initial");

    // Choix de l'intégrateur temporel et boucle :
    ExplicitEuler<double,Eigen::VectorXd> scheme;
    time_loop<tchebychevPolynomial,double> loop(msh,space,gauss,flux,num_flux,final_time);
    loop.run(uh,scheme);


    // Export :
    output.write_solution(uh,"solution");


    // // Paramètres :
    // double x_left = -10;
    // double x_right = 10;
    // size_t n_cells = 10;
    // size_t order = 2;

    // // Conditions de Dirichlet :
    // double g_l = 0;
    // double g_r = 0;

    // // Maillage & espace dG :
    // mesh<double> msh(x_left,x_right,n_cells);
    // dGSpace<LegendrePolynomial,double> FEM(order,msh);

    // // Méthode système linéaire :
    // std::string method = "LU";

    // // Résolution
    // std::vector<double> solution = computeSolution<LegendrePolynomial,double>(FEM,load,method,g_l,g_r);

    // // Export
    // output_writer<LegendrePolynomial,double> output(FEM.getMesh(),"Poisson");
    // output.write_solution(solution,FEM,"solution");


    // // size_t nb_raf = 4;

    // // convergence<tchebychevPolynomial, double> conv(u_exact,msh,order,g_l,g_r,load,method,nb_raf);
    // // conv.compute_L2_error();


    return 0;
}
