#pragma once
#include "newton_method.hpp"
#include <vector>

template<typename T>
class gauss_legendre_nodes
{
    public:

    gauss_legendre_nodes(size_t degree);
    ~gauss_legendre_nodes(){};

    T const& node(size_t ii) const {return nodes_[ii];};
    T& node(size_t ii) {return nodes_[ii];};
    std::vector<T> const& nodes() const {return nodes_;};
    std::vector<T>& nodes() {return nodes_;};

    T const& weight(size_t ii) const {return weights_[ii];};
    T& weight(size_t ii) {return weights_[ii];};
    std::vector<T> const& weights() const {return weights_;};
    std::vector<T>& weights() {return weights_;};

    private:

    std::vector<T> nodes_;
    std::vector<T> weights_;
    LegendrePolynomial polynomial_;
};

template<typename T>
gauss_legendre_nodes<T>::gauss_legendre_nodes(size_t degree):polynomial_(degree)
{
    if(degree == 0)
        throw std::invalid_argument("Quadrature degree must be positive different of zero");

    nodes_.resize(degree);
    weights_.resize(degree);
    
    T tol = 1e-10;

    for(auto ii=0; ii<degree; ii++)
    {
        T arg = (4*(ii+1) - 1) * M_PI / (T)(4 * degree + 2);
        T x0 = -std::cos(arg);

        T x_root = newton_method(polynomial_,x0,tol);

        nodes_[ii] = x_root;

        T denominator = (1 - x_root * x_root) * polynomial_.derivative()(x_root) * polynomial_.derivative()(x_root);
        weights_[ii] = 2 / denominator;
    }
}