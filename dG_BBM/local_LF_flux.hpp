#pragma once
#include "physical_flux.hpp"
#include "numerical_flux.hpp"
#include "field.hpp"

template<typename P, typename T>
class local_LF_flux : public numerical_flux<P,T>
{
public:
    T operator()(field<P,T> const& uh, size_t const& cell, physical_flux<T> const& flux) const;

    void update_vel(field<P,T> const& uh, physical_flux<T> const& flux){};

};

template<typename P, typename T>
T local_LF_flux<P,T>::operator()(field<P,T> const& uh, size_t const& cell, physical_flux<T> const& flux) const
{
    T ul, ur, gamma;

    // We use ghost cells with the neighboring data as boundary condition
    if(cell == 0)
    {
        ul = uh.cell_left_trace(0);
        ur = uh.cell_left_trace(0);
    }
    else if(cell == uh.n_cells()-1)
    {
        ul = uh.cell_right_trace(uh.n_cells()-1);
        ur = uh.cell_right_trace(uh.n_cells()-1);
    }
    else
    {
        ul = uh.cell_right_trace(cell-1);
        ur = uh.cell_left_trace(cell);
    }
    gamma = std::max(std::abs(flux.derivative(ul)),std::abs(flux.derivative(ur)));

    return 0.5 * ( flux(ul) + flux(ur) - gamma * (ur - ul) );
}