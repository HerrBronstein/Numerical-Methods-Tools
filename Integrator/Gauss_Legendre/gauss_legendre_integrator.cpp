#include "gauss_legendre_integrator.hpp"

gauss_legendre_integrator::gauss_legendre_integrator(double a, double b,size_t order, integrand_type f):abstract_integrator(a,b,f),order_(order)
{
    gauss_legendre_nodes<double> quadrature(order);
    nodes_ = quadrature.nodes();
    weights_ = quadrature.weights();
}

double gauss_legendre_integrator::compute_integral(int Nint) const
{
    double integral{0.};


    for(auto ii=0; ii<order_; ii++)
    {
        integral += weight(ii) * integrand_((upper_ - lower_)/2.0 * node(ii) + (upper_ + lower_)/2.0);
    }

    return 0.5 * (upper_ - lower_) * integral;
}
