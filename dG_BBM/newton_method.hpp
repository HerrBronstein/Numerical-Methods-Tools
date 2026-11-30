#pragma once
#include "legendre_polynomial.hpp"
#include <cmath>

template<typename T>
T newton_method(LegendrePolynomial& p, T x0, T tol)
{
    T res = x0;
    T prev_res = 0;

    size_t max_iter = 1000;
    size_t iter = 0;

    while(std::abs(res - prev_res) > tol && iter <= max_iter)   
    {
        if(std::abs(p.derivative()(res)) < 1e-12)
            throw std::invalid_argument("Newton method : Derivative of polynomial is too small");
        
        prev_res = res;
        res += - p(res)/p.derivative()(res);

        iter +=1;
    } 

    if(std::abs(res - prev_res) > tol)
    {
        throw std::runtime_error("Newton method failed");
    }

    return res;
};