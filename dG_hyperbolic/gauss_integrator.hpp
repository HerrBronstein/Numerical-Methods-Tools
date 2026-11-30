#pragma once
#include "abstract_integrator.hpp"
#include <cmath>

class gauss_integrator : public abstract_integrator
{
    public:

    gauss_integrator(double a, double b, integrand_type f):abstract_integrator(a,b,f){};
    gauss_integrator(gauss_integrator const& integ):abstract_integrator(integ){};
    ~gauss_integrator(){};

    double compute_integral(int Nint) const;

};