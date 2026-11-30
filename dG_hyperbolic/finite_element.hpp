#pragma once
#include "abstract_polynomial.hpp"
#include "reference_element.hpp"
#include "mesh_1d.hpp"
#include "gauss_legendre_integrator.hpp"
#include <Eigen/Sparse>
// #include "field.hpp"
#include "physical_flux.hpp"
#include "numerical_flux.hpp"

template<typename P,typename T>
class field; 

template<typename P,typename T>
class FiniteElement
{
    public:

    FiniteElement(size_t order,mesh<T> const& msh,size_t cell);
    ~FiniteElement(){};

    double mapToReference(double x) const;
    double mapToReal(double xi) const;
    double evaluate(size_t ii, double x) const;

    polynomial reconstruction(field<P,T> const& uh) const;

    polynomial derivative(size_t ii) const;

    T getLeft() const {return x_left_;};
    T getRight() const {return x_right_;};
    const P& getBasis(size_t ii) const {return reference_.getBasis(ii);};
    const size_t& getOrder() const {return order_;};

    const size_t Dof() const {return order_ + 1;};
    const size_t globalDof(size_t cell,size_t ii) const {return cell * Dof() + ii;};
    const size_t cell() const {return cell_;};

    T CellReconstruction(field<P,T> const& uh, size_t cell, T x) const;

    void changeCell(size_t newCell);

    Eigen::SparseMatrix<double> local_mass(gauss_legendre_integrator& integ) const;
    // Eigen::VectorXd local_load(std::function<double(double)> const& source_term, gauss_integrator& integ) const;
    
    Eigen::VectorXd local_volumic(gauss_legendre_integrator& integ, physical_flux<T> const& flux, field<P,T> const& uh) const;
    Eigen::VectorXd left_face(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const;
    Eigen::VectorXd right_face(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const;

    private:

    const referenceElement<P> reference_; 
    size_t order_;
    const mesh<T>& mesh_;

    size_t cell_;
    T x_left_;
    T x_right_;
};

template<typename P,typename T>
FiniteElement<P,T>::FiniteElement(size_t order, mesh<T> const& msh, size_t cell):reference_(order),order_(order),mesh_(msh),cell_(cell)
{
    x_left_ = msh.xc(cell) - 0.5*msh.dx();
    x_right_ = msh.xc(cell) + 0.5*msh.dx();
}

template<typename P,typename T>
void FiniteElement<P,T>::changeCell(size_t newCell)
{
    cell_ = newCell;
    x_left_ = mesh_.xc(newCell) - 0.5*mesh_.dx();
    x_right_ = mesh_.xc(newCell) + 0.5*mesh_.dx();
}

template<typename P, typename T>
double FiniteElement<P,T>::mapToReference(double x) const
{
    return 2*(x - x_left_)/mesh_.dx() - 1;
}

template<typename P, typename T>
double FiniteElement<P,T>::mapToReal(double xi) const
{
    return mesh_.xc(cell_) + 0.5 * mesh_.dx() * xi ;
}

template<typename P, typename T>
double FiniteElement<P,T>::evaluate(size_t ii, double x) const
{
    return reference_.getBasis(ii)(mapToReference(x));
}

template<typename P, typename T>
polynomial FiniteElement<P,T>::derivative(size_t ii) const
{
    return 2/mesh_.dx() * reference_.getBasis(ii).derivative();
}
 

template<typename P, typename T>
polynomial FiniteElement<P,T>::reconstruction(field<P,T> const& uh) const
{
    polynomial uh_reconstructed(0);

    for(auto ii=0; ii<Dof(); ii++)
    {
        uh_reconstructed += uh(cell() * Dof() + ii) * getBasis(ii);
    }

    return uh_reconstructed;
}

template<typename P, typename T>
T FiniteElement<P,T>::CellReconstruction(field<P,T> const& uh, size_t cell, T x) const
{
    T sum=0;

    for(auto ii=0; ii<Dof(); ii++)
    {
        sum += uh(globalDof(cell,ii)) * evaluate(ii,x);
    }

    return sum;
}

template<typename P,typename T>
Eigen::VectorXd FiniteElement<P,T>::local_volumic(gauss_legendre_integrator& integ, physical_flux<T> const& flux, field<P,T> const& uh) const
{
    Eigen::VectorXd F(Dof());
    double J = 0.5 * mesh_.dx();

    polynomial uh_projected(0);

    for(auto ii=0; ii<Dof(); ii++)
    {
        uh_projected += uh(cell_ * Dof() + ii)*reference_.getBasis(ii);
    }

    for(auto ii=0; ii<Dof(); ii++)
    {
        polynomial dphi = derivative(ii);
        std::function<T(T)> flux_entry = [&flux, &uh_projected, &dphi, J, this, ii](T x)
        {
            return J * flux( uh_projected(x) ) * dphi(x);
        }; 
        integ.change_integrand(flux_entry);
        F(ii) = integ.compute_integral(1);
    }

    return F;
}

template<typename P, typename T>
Eigen::SparseMatrix<double> FiniteElement<P,T>::local_mass(gauss_legendre_integrator& integ) const
{
    Eigen::SparseMatrix<double> A(Dof(),Dof());
    double J = 0.5 * mesh_.dx();

    for(auto ii=0; ii<Dof(); ii++)
    {
        for(auto jj=0; jj< Dof(); jj++)
        {
            integ.change_integrand(J * reference_.getBasis(ii) * reference_.getBasis(jj));
            A.coeffRef(ii,jj) = integ.compute_integral(1);
        }
    }
    return A;
}

template<typename P, typename T>
Eigen::VectorXd FiniteElement<P,T>::left_face(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const
{
    Eigen::VectorXd face(Dof());

    for(auto ii=0; ii<Dof(); ii++)
    {
        face(ii) = num_flux(uh, cell(), flux) * evaluate(ii,getLeft());
    }

    return face;
}

template<typename P, typename T>
Eigen::VectorXd FiniteElement<P,T>::right_face(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const
{
    Eigen::VectorXd face(Dof());

    for(auto ii=0; ii<Dof(); ii++)
    {
        face(ii) = num_flux(uh, cell()+1, flux) * evaluate(ii,getRight());
    }

    return face;
}

// template<typename P, typename T>
// Eigen::VectorXd FiniteElement<P,T>::local_load(std::function<double(double)> const& source_term, gauss_integrator& integ) const
// {
//     Eigen::VectorXd B(Dof());
//     double J = 0.5 * mesh_.dx();

//     for(auto ii=0; ii< Dof(); ii++)
//     {
//         const P& phi = reference_.getBasis(ii);
//         std::function<double(double)> load_entry = [source_term, &phi, J, this](double x)
//         {
//             return J * source_term(mapToReal(x)) * phi(x);
//         };
//         integ.change_integrand(load_entry);
//         B(ii) = integ.compute_integral(1);
//     }
//     return B;
// }