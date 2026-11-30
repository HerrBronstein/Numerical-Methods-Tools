#pragma once
#include "abstract_integrator.hpp"
#include "gauss_legendre_nodes.hpp"

class gauss_legendre_integrator : public abstract_integrator
{
    public:

    gauss_legendre_integrator(double a, double b,size_t order, integrand_type f);
    gauss_legendre_integrator(gauss_legendre_integrator const& integ):abstract_integrator(integ),nodes_(integ.nodes()),weights_(integ.weights()){};
    ~gauss_legendre_integrator(){};

    double const& node(size_t ii) const {return nodes_[ii];};
    double& node(size_t ii) {return nodes_[ii];};
    std::vector<double> const& nodes() const {return nodes_;};
    std::vector<double>& nodes() {return nodes_;};

    double const& weight(size_t ii) const {return weights_[ii];};
    double& weight(size_t ii) {return weights_[ii];};
    std::vector<double> const& weights() const {return weights_;};
    std::vector<double>& weights() {return weights_;};

    size_t const order() const {return order_;};

    double compute_integral(int Nint) const;

    protected:

    size_t order_;
    std::vector<double> nodes_;
    std::vector<double> weights_;
};

