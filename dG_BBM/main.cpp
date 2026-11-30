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

double soliton(double x)
{
    double c = 1.2; //Celerity
    double a = 3 * (c-1.); //Amplitude
    double delta = -5; //Phase shift

    double X = 0.5 * std::sqrt((c - 1.)/c) * (x - delta) ; //Argument

    double sech = 1/std::cosh(X);
    return  a * sech * sech ;
}

int main()
{
    //---------------------------------Résolution du problème -------------------------------

    // Paramètres :
    double x_left = -30;
    double x_right = 50;
    size_t n_cells = 1000;
    size_t order = 3;
    size_t n_quad = 5;
    double final_time = 15;
    double SIP_penalty = 10.;


    // Mesh, space and quadrature :
    mesh<double> msh(x_left,x_right,n_cells);
    dGSpace<LegendrePolynomial,double> space(order,msh);
    gauss_legendre_integrator gauss(-1,1,n_quad,nullptr);

    // Physics and numerical fluxes :
    // burgers_flux<double> flux;
    BBM_flux<double> flux;
    LF_flux<LegendrePolynomial,double> num_flux;

    // Initial data :
    field<LegendrePolynomial,double> uh(soliton, space, gauss);

    output_writer<LegendrePolynomial,double> output(msh,"BBM");
    output.write_solution(uh,"initial");

    // Time integrator and loop :
    ExplicitEuler<double,Eigen::VectorXd> scheme;
    time_loop<LegendrePolynomial,double> loop(msh,space,gauss,flux,num_flux,final_time);
    loop.run(uh,scheme,SIP_penalty);


    // Export :
    output.write_solution(uh,"final");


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
