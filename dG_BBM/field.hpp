#pragma once
#include <functional>
#include "mesh_1d.hpp"
#include "dGSpace.hpp"
#include "solver.hpp"
#include "gauss_legendre_integrator.hpp"
 
template<typename P,typename T>
class field
{
    public:

    field(std::function<T(T)> initial_value, dGSpace<P,T> const& space, gauss_legendre_integrator& integ);

    const size_t n_cells() const {return mesh_.n_cells();};

    Eigen::Matrix<T, Eigen::Dynamic, 1> const& operator()() const {return values_;};
    Eigen::Matrix<T, Eigen::Dynamic, 1>& operator()(){return values_;};

    double operator()(size_t ii) const {return values_(ii);};
    double& operator()(size_t ii) { return values_(ii);};

    const size_t Dof() const {return (order_ + 1) * n_cells();};
    const size_t localDof() const {return order() + 1;};

    const size_t getGlobalDof(size_t cell, size_t ii) const {return cell * localDof() + ii;};
    
    size_t order() const {return order_;};

    const mesh<T>& getMesh() const {return mesh_;};

    T reconstruction(T x) const;
    T cell_reconstruction(size_t cell, T x) const;
    T cell_left_trace(size_t cell) const;
    T cell_right_trace(size_t cell) const;

    T max_in_cell(size_t cell, physical_flux<T> const& flux) const;


    protected:
    Eigen::Matrix<T, Eigen::Dynamic, 1> values_;
    const mesh<T>& mesh_;
    size_t order_;
    referenceElement<P> reference_;
    gauss_legendre_integrator& integ_;
};

template<typename P, typename T>
field<P,T>::field(std::function<T(T)> initial_value, dGSpace<P,T> const& space, gauss_legendre_integrator& integ):order_(space.getOrder()),mesh_(space.getMesh()),reference_(order_),integ_(integ)
{
    values_.resize(Dof());


    for(auto cell=0; cell<n_cells(); cell++)
    {
        Eigen::SparseMatrix<double> loc_mass = space.getElement(cell).local_mass(integ_);
        Eigen::VectorXd B(space.numLocalDof());

        FiniteElement<P,T> const& element = space.getElement(cell);
        double J = 0.5 * mesh_.dx();

        for(auto jj=0; jj<space.numLocalDof(); jj++)
        {
           
            polynomial const& basis = element.getBasis(jj);

            std::function<T(T)> initial_entry = [&initial_value, &element, &basis,J] (T x)
            {
                return J * initial_value(element.mapToReal(x)) * basis(x);
            };

            integ_.change_integrand(initial_entry);
            B(jj) = integ_.compute_integral(1);
        }

        LinearSolver Solver(loc_mass,"LU");

        Eigen::Matrix<T, Eigen::Dynamic, 1> sol = Solver.solve(B);

        for(auto ii=0; ii<space.numLocalDof(); ii++)
        {
            values_(space.getGlobalDof(cell,ii)) = sol(ii);
        }


    }
}

template<typename P, typename T>
T field<P,T>::reconstruction(T x) const
{
    T uh_reconstructed = 0;
    size_t cell = getMesh().getMesh(x);
    T dx = getMesh().dx();
    T xL = getMesh().xc(cell) - 0.5 * dx;

    T x_mapped = 2*(x - xL)/dx - 1;
    
    for(auto ii=0; ii<localDof(); ii++)
    {
        uh_reconstructed += (*this)(getGlobalDof(cell,ii)) * reference_.getBasis(ii)(x_mapped);
    }

    return uh_reconstructed;
}

template<typename P, typename T>
T field<P,T>::cell_reconstruction(size_t cell, T x) const
{
    T uh_reconstructed = 0;
    T dx = getMesh().dx();
    T xL = getMesh().xc(cell) - 0.5 * dx;
    T x_mapped = 2*(x - xL)/dx - 1;

    for(auto ii=0; ii<localDof(); ii++)
    {
        uh_reconstructed += (*this)(getGlobalDof(cell,ii)) * reference_.getBasis(ii)(x_mapped);
    }

    return uh_reconstructed;
}

template<typename P, typename T>
T field<P,T>::cell_left_trace(size_t cell) const
{
    T uh_trace = 0;
    
    for(auto ii=0; ii<localDof(); ii++)
    {
        uh_trace += (*this)(getGlobalDof(cell,ii)) * reference_.getBasis(ii)(-1);
    }

    return uh_trace;
}

template<typename P, typename T>
T field<P,T>::cell_right_trace(size_t cell) const
{
    T uh_trace = 0;
    
    for(auto ii=0; ii<localDof(); ii++)
    {
        uh_trace += (*this)(getGlobalDof(cell,ii)) * reference_.getBasis(ii)(1);
    }

    return uh_trace;
}

template<typename P,typename T>
T field<P,T>::max_in_cell(size_t cell, physical_flux<T> const& flux) const
{
    T xc = getMesh().xc(cell);

    if(order() == 0)
    {
        return std::abs( flux.derivative(cell_reconstruction(cell,xc)));
    }
 
    T max{(T)0};

    T dx = getMesh().dx();
    T xL = xc - 0.5*dx;
    T xR = xc + 0.5*dx;

    for(auto ii=0; ii<integ_.order(); ii++)
    {
        T x = xc + 0.5 * dx * integ_.node(ii);
        if( std::abs( flux.derivative(cell_reconstruction(cell,x)) ) >= max )
        {
            max = std::abs( flux.derivative(cell_reconstruction(cell,x)) );
        }
    }
    if(std::abs( flux.derivative(cell_reconstruction(cell,xL))) >= max)
    {
        max = std::abs( flux.derivative(cell_reconstruction(cell,xL)));
    }
    if(std::abs( flux.derivative(cell_reconstruction(cell,xR))) >= max)
    {
        max = std::abs( flux.derivative(cell_reconstruction(cell,xR)));
    }

    return max;
}