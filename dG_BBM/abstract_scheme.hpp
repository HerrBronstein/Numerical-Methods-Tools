#pragma once
#include <functional>


template<typename T, typename V>
class AbstractScheme
{
    public:
    
    virtual ~AbstractScheme() = default;

    virtual V step(T t,T dt, V const& residual) const = 0;
};