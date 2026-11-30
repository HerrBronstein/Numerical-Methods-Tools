#include "abstract_polynomial.hpp"

polynomial::polynomial(size_t degree, double a):degree_(degree)
{
    coefficients_ = new double[degree + 1];
    for(auto ii=0; ii<= degree; ii++)
    {
        coefficients_[ii] = a;
    }
}

polynomial::polynomial(size_t degree, double tab[]):degree_(degree)
{
    if(tab == nullptr)
    {
        throw std::invalid_argument("Argument tab should not be empty");
    }
    
    coefficients_ = new double[degree + 1];
    for(auto ii = 0; ii <= degree; ii++)
    {
        coefficients_[ii] = tab[ii];
    }
}

polynomial::polynomial(polynomial const& p):degree_(p.degree_)
{
    coefficients_ = new double[degree_ + 1];
    for(auto ii=0; ii<= degree_; ii++)
    {
        coefficients_[ii] = p.coefficients_[ii];
    }
}

polynomial& polynomial::operator=(polynomial const& p)
{
    if(this != &p)
    {
        if(p.degree_ != degree_)
        {
            degree_ = p.degree_;
            delete[] coefficients_;
            coefficients_ = new double[degree_ + 1];
        }
        for(auto ii=0; ii<= degree_; ii++)
        {
            coefficients_[ii] = p[ii];
        }   
    }
    return *this;

}

double& polynomial::operator[](size_t ii)
{
    if(ii > degree_)
    {
        throw std::invalid_argument("Out of index");
    }
    else
    {
        return coefficients_[ii];
    }
}

double polynomial::operator[](size_t ii) const
{
    if(ii > degree_)
    {
        throw std::invalid_argument("Out of index");
    }
    else
    {
        return coefficients_[ii];
    }
}

double calculate_polynomial(polynomial const& p, double x)
{
    double sum{0.};

    for(auto ii=0; ii<= p.degree_; ii++)
    {
        sum = sum*x + p[p.degree_ - ii];
    }
    return sum;
}

double polynomial::operator()(double x) const
{
    return calculate_polynomial(*this,x);
}

polynomial operator+(polynomial const& p, polynomial const& q)
{
    size_t newdeg = std::max(p.degree_,q.degree_);
    polynomial P(newdeg);
   
    double* q_new = new double[newdeg+1]();
    double* p_new = new double[newdeg+1]();
    for(auto ii=0; ii<=p.degree_; ii++)
    {
        p_new[ii] = p[ii];
    }
    for(auto ii=0; ii<=q.degree_; ii++)
    {
        q_new[ii] = q[ii];
    }
    for(auto ii=0; ii<= newdeg; ii++)
    {
        P[ii] = p_new[ii] + q_new[ii];
    }
    delete[] p_new;
    delete[] q_new;
    
    return P;
}

polynomial operator-(polynomial const& p, polynomial const& q)
{
    return p + (-1)*q;
}

polynomial operator-(polynomial const& p)
{
    return (-1)*p;
}

polynomial& operator+=(polynomial& p, polynomial const& q)
{
    p = p + q;
    return p;
}

polynomial operator*(double lambda, polynomial const& p)
{
    polynomial q(p.degree_);
    for(auto ii=0; ii<= p.degree_; ii++)
    {
        q[ii] = lambda*p[ii];
    }
    return q;
}

polynomial operator*(polynomial const& p, polynomial const& q)
{
    size_t degree = p.degree() + q.degree();
    polynomial prod(degree);

    for(auto ii=0; ii<= p.degree(); ii++)
    {
        for(auto jj=0; jj<=q.degree(); jj++)
        {
            prod[ii + jj] += p[ii] * q[jj];
        }
    }
    return prod;
}

std::ostream& operator<<(std::ostream& out, polynomial const& p)
{
    bool first = true;

    for (int i = 0; i <= (int)p.degree(); ++i)
    {
        double coeff = p[i];

        // On ignore les coefficients nuls (sauf si c'est le seul terme)
        if (coeff == 0 && p.degree() > 0)
            continue;

        // Gestion du signe
        if (!first && coeff > 0)
            out << " + ";
        if (coeff < 0)
            out << (first ? "-" : " - ");

        // Affichage de la valeur absolue (sauf si c'est 1 devant un x)
        double absCoeff = std::abs(coeff);
        if (absCoeff != 1 || i == 0)
        {
            out << absCoeff;
        }
        // Gestion des x^i
        if (i > 0)
        {
            out << "x";
            if (i > 1)
                out << "^" << i;
        }
        first = false;
    }

    if (first)
        out << "0"; // Cas où tous les coeffs sont nuls
    return out;
}

polynomial polynomial::multiply_by_x() const
{
    size_t newdeg = degree_ + 1;
    polynomial p(newdeg);
    p[0] = 0;
    for(auto ii=0; ii<= degree_; ii++)
    {
        p[ii+1] = coefficients_[ii];   
    }
    return p;
}

polynomial polynomial::derivative() const
{
    if(degree_ == 0)
    {
        return 0;
    }
    else
    {
        polynomial p(degree_ - 1);
        for(auto ii =0; ii<= p.degree_; ii++)
        {
            p[ii] = coefficients_[ii+1]*(ii+1);
        }
        return p;
    }
}