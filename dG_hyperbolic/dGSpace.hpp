#pragma once
#include "finite_element.hpp"

template<typename P,typename T>
class field;

template<typename P,typename T>
class dGSpace
{
    public:

    dGSpace(size_t order, const mesh<T>& msh);
    ~dGSpace(){};

    const size_t getOrder() const {return order_;};
    const FiniteElement<P,T>& getElement(size_t ii) const {return Elements_[ii];};
    FiniteElement<P,T>& getElement(size_t ii){return Elements_[ii];};
    const mesh<T>& getMesh() const {return mesh_;};

    size_t getGlobalDof(size_t cell, size_t localDof) const {return numLocalDof() * cell + localDof;};
    size_t getNumDof() const {return numLocalDof() * mesh_.n_cells();};
    size_t numLocalDof() const {return order_ + 1;};

    Eigen::SparseMatrix<double> assembleMassMatrix(gauss_legendre_integrator& integ) const;
    Eigen::VectorXd assembleVolumicVector(gauss_legendre_integrator& integ, physical_flux<T> const& flux, field<P,T> const& uh) const;
    Eigen::VectorXd assembleInterfaceVector(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const;
    

    Eigen::VectorXd assembleResidual(gauss_legendre_integrator& integ, physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const;

    // Eigen::VectorXd assembleLoadVector(std::function<double(double)> const& source_term, gauss_integrator& integ) const;

    // void applyDirichletCondition(Eigen::VectorXd& B, double penalty, double x_left,double x_right) const;
    double evaluate_projection(field<P,T> const& uh, size_t cell, double x) const;
    double evaluate_proj_ref(field<P,T> const& uh, size_t cell, double x) const;

    private:

    size_t order_;
    const mesh<T>& mesh_;
    std::vector<FiniteElement<P,T>> Elements_;
};

template<typename P, typename T>
dGSpace<P,T>::dGSpace(size_t order, const mesh<T>& msh):order_(order),mesh_(msh)
{
    FiniteElement<P,T> FE(order,msh,0);
    Elements_.push_back(FE);
    for(auto ii=1; ii<mesh_.n_cells(); ii++)
    {
        FE.changeCell(ii);
        Elements_.push_back(FE);
    }
}

template<typename P,typename T>
double dGSpace<P,T>::evaluate_projection(field<P,T> const& uh,size_t cell, double x) const
{
    double res{0.};

    for(auto ii=0; ii<numLocalDof(); ii++)
    {
        res += uh(getGlobalDof(cell,ii))*Elements_[cell].evaluate(ii,x);
    }

    return res;
}

template<typename P, typename T>
double dGSpace<P,T>::evaluate_proj_ref(field<P,T> const& uh, size_t cell,double x) const
{
    double projection{0.};

    for(auto ii=0; ii<numLocalDof(); ii++)
    {
        projection += uh(getGlobalDof(cell,ii)) * Elements_[cell].getBasis(ii)(x) ;
    }

    return projection;
}

template<typename P, typename T>
Eigen::SparseMatrix<double> dGSpace<P,T>::assembleMassMatrix(gauss_legendre_integrator& integ) const
{
    size_t dof = getNumDof();
    Eigen::SparseMatrix<double> A(dof,dof);

    for(auto cell=0; cell<mesh_.n_cells(); cell++)
    {
        Eigen::SparseMatrix<double> A_loc = Elements_[cell].local_mass(integ);
        for(auto ii=0; ii< numLocalDof(); ii++)
        {
            size_t ii_global = getGlobalDof(cell,ii);
            for(auto jj=0; jj< numLocalDof(); jj++)
            {
                size_t jj_global = getGlobalDof(cell,jj);
                A.coeffRef(ii_global,jj_global) = A_loc.coeffRef(ii,jj);
            }
        }
    }
    return A;
}

template<typename P, typename T>
Eigen::VectorXd dGSpace<P,T>::assembleVolumicVector(gauss_legendre_integrator& integ, physical_flux<T> const& flux, field<P,T> const& uh) const
{
    Eigen::VectorXd volumic(getNumDof());

    for(auto cell=0; cell<mesh_.n_cells(); cell++)
    {
        Eigen::VectorXd local_volumic = Elements_[cell].local_volumic(integ, flux, uh);
        for(auto ii=0; ii<numLocalDof(); ii++)
        {
            size_t ii_global = getGlobalDof(cell,ii);
            volumic(ii_global) =  local_volumic(ii);
        }
    }

    return volumic;
}


template<typename P, typename T>
Eigen::VectorXd dGSpace<P,T>::assembleInterfaceVector(physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const
{

    num_flux.update_vel(uh,flux);

    Eigen::VectorXd interface(getNumDof());


    for(auto cell=0; cell<mesh_.n_cells(); cell++)
    {
        Eigen::VectorXd right_local = Elements_[cell].right_face(flux, num_flux, uh);
        Eigen::VectorXd left_local = Elements_[cell].left_face(flux, num_flux, uh);

        for(auto ii=0; ii<numLocalDof(); ii++)
        {
            size_t ii_global = getGlobalDof(cell,ii);

            interface(ii_global) = right_local(ii) - left_local(ii);
        }
    }

    return interface;
}


template<typename P, typename T>
Eigen::VectorXd dGSpace<P,T>::assembleResidual(gauss_legendre_integrator& integ, physical_flux<T> const& flux, numerical_flux<P,T>& num_flux, field<P,T> const& uh) const
{
    Eigen::VectorXd volumic_contribution = assembleVolumicVector(integ, flux, uh);
    Eigen::VectorXd interface_contribution = assembleInterfaceVector(flux, num_flux, uh);

    return volumic_contribution - interface_contribution;
}


// template<typename P, typename T>
// Eigen::VectorXd dGSpace<P,T>::assembleLoadVector(std::function<double(double)> const& source_term, gauss_integrator& integ) const
// {
//     size_t dof = getNumDof();
//     Eigen::VectorXd B(dof);

//     for(auto cell=0; cell<mesh_.n_cells(); cell++)
//     {
//         Eigen::VectorXd B_loc = Elements_[cell].local_load(source_term, integ);
//         for(auto ii=0; ii< numLocalDof(); ii++)
//         {
//             size_t ii_global = getGlobalDof(cell,ii);
//             B(ii_global) = B_loc(ii);
//         }
//     }
//     return B;
// }

// template<typename P, typename T>
// void dGSpace<P,T>::applyDirichletCondition(Eigen::VectorXd& B, double penalty, double g_l,double g_r) const
// {
//     FiniteElement<P,T> Element_l = Elements_[0];
//     FiniteElement<P,T> Element_r = Elements_[mesh_.n_cells()-1];

//     double x_l = Element_l.getLeft();
//     double x_r = Element_r.getRight();

//     for(auto ii=0; ii< numLocalDof(); ii++)
//     {
//         B(ii) +=  g_l * Element_l.derivative(ii)(Element_l.mapToReference(x_l)) 
//                     + penalty/mesh_.dx() * g_l * Element_l.evaluate(ii,x_l);

//         B(getGlobalDof(mesh_.n_cells() - 1, ii)) += - g_r * Element_r.derivative(ii)(Element_l.mapToReference(x_r)) 
//                                                     + penalty/mesh_.dx() * g_r * Element_r.evaluate(ii,x_r) ;
//     }    
// }