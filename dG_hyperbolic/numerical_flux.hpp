#pragma once

template<typename P, typename T>
class field;

template<typename P, typename T>
class numerical_flux
{
public:
    virtual T operator()(field<P,T> const& uh, size_t const& cell, physical_flux<T> const& flux) const = 0;

    virtual void update_vel(field<P,T> const& uh, physical_flux<T> const& flux) = 0;

    virtual ~numerical_flux() = default;
};