#pragma once
#include <functional>

typedef double (*pfn) (double);
typedef std::function<double(double)> integrand_type;

class abstract_integrator
{
    public:

    abstract_integrator(double a, double b, integrand_type f);
    abstract_integrator(abstract_integrator const&);

    double lwbd() const {return lower_;};
    double upbd() const {return upper_;};
    void change_bounds(double a, double b);
    void change_integrand(integrand_type f){integrand_ = f;};
    virtual double compute_integral(int Nint) const = 0;

    virtual ~abstract_integrator(){};


    protected:

    double lower_;
    double upper_;
    integrand_type integrand_;
};
