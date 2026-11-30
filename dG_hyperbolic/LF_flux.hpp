#pragma once
#include "physical_flux.hpp"
#include "numerical_flux.hpp"
#include "field.hpp"

template<typename P, typename T>
class LF_flux : public numerical_flux<P, T>
{
    public:
    
    T operator()(field<P,T> const& uh, size_t const& cell, physical_flux<T> const& flux) const;
    
    void update_vel(field<P,T> const& uh, physical_flux<T> const& flux);

    protected:

    T max_vel_{static_cast<T>(0)};

};

template<typename P,typename T>
void LF_flux<P,T>::update_vel(field<P,T> const& uh, physical_flux<T> const& flux)
{
    mesh<T> msh = uh.getMesh();
    max_vel_ = T(0);

    for(auto cell=0; cell<uh.n_cells(); cell++)
    {
        if(max_vel_ <= uh.max_in_cell(cell,flux) )
        {
            max_vel_ = uh.max_in_cell(cell,flux);
        }
    }
}

template<typename P, typename T>
T LF_flux<P,T>::operator()(field<P,T> const& uh, size_t const& cell, physical_flux<T> const& flux) const
{
    T ul, ur;

    //periodic boundary conditions
    if(cell == 0)
    {
        ul = uh.cell_right_trace(uh.n_cells()-1);
        ur = uh.cell_left_trace(0);
    }
    else if(cell == uh.n_cells())
    {
        ul = uh.cell_right_trace(uh.n_cells()-1);
        ur = uh.cell_left_trace(0);
    }
    else
    {
        ul = uh.cell_right_trace(cell-1);
        ur = uh.cell_left_trace(cell);
    }

    return 0.5 * ( flux(ul) + flux(ur) - max_vel_ * (ur - ul) );
}