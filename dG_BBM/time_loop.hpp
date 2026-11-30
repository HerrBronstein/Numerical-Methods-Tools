#pragma once
#include "field.hpp"
#include "dGSpace.hpp"
#include "abstract_scheme.hpp"
#include "gauss_integrator.hpp"
#include "gauss_legendre_integrator.hpp"

template<typename P,typename T>
class time_loop
{
    public:

    time_loop(mesh<T> const& msh, dGSpace<P,T> const& space, gauss_legendre_integrator& integ, physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, T final_time)
    :mesh_(msh),space_(space),integ_(integ),flux_(flux),num_flux_(num_flux),final_time_(final_time){};

    ~time_loop(){};

    const T final_time() const {return final_time_;};
    void run(field<P,T>& uh, AbstractScheme<T,Eigen::VectorXd>& scheme, double SIP_penalty);
    void compute_dt(field<P,T>& uh);

    protected:

    size_t iteration_counter_{0};
    T dt_{0.};
    T physical_time_{0.};
    T final_time_{0.};
    bool last_iteration_{false};
    double cfl_number_ = 0.2 ;

    mesh<T> const& mesh_;
    dGSpace<P,T> space_;
    physical_flux<T> const& flux_;
    numerical_flux<P,T>& num_flux_;
    gauss_legendre_integrator& integ_;


};


template<typename P, typename T>
void time_loop<P,T>::compute_dt(field<P,T>& uh)
{
    T max = 0;
    mesh<T> msh = uh.getMesh();

    for(auto cell=0; cell<uh.n_cells(); cell++)
    {
        if(max <= uh.max_in_cell(cell,flux_) )
        {
            max = uh.max_in_cell(cell,flux_);
        }
    }

    dt_ = cfl_number_ * mesh_.dx() / (max * (2 * uh.order() + 1));    
}


template<typename P, typename T>
void time_loop<P,T>::run(field<P,T>& uh, AbstractScheme<T,Eigen::VectorXd>& scheme, double SIP_penalty)
{

    Eigen::SparseMatrix<double> mass = space_.assembleMassMatrix(integ_);
    Eigen::SparseMatrix<double> sip = space_.assembleSIPMatrix(integ_,SIP_penalty);
    Eigen::SparseMatrix<double> K = mass + sip;
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;

    solver.compute(K);

    if(solver.info() != Eigen::Success)
        throw std::runtime_error("Mass matrix factorization failed");

    while( physical_time_ < final_time() )
    {
        compute_dt(uh);
        if( physical_time_ + dt_ >= final_time() )
        {
            dt_ = final_time() - physical_time_;
            last_iteration_ = true;
        }


        Eigen::VectorXd res = space_.assembleResidual(integ_, flux_, num_flux_, uh);
        Eigen::VectorXd residual = solver.solve(res);

        if (solver.info() != Eigen::Success)
            throw std::runtime_error("Mass matrix solve failed");

        uh() += scheme.step(physical_time_,dt_, residual);

        physical_time_ += dt_;
        iteration_counter_ += 1;

        if(last_iteration_) break;

    }

}