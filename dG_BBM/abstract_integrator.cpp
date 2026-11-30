#include "abstract_integrator.hpp"

abstract_integrator::abstract_integrator(double a, double b, integrand_type f)
{
    lower_ = a;
    upper_ = b;
    integrand_ = f;
}

abstract_integrator::abstract_integrator(abstract_integrator const& integ)
{
    integrand_ = integ.integrand_;
    lower_ = integ.lower_;
    upper_ = integ.upper_;
}

void abstract_integrator::change_bounds(double a, double b)
{
    lower_ = a;
    upper_ = b;
}