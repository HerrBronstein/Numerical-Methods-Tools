#pragma once
#include <fstream>
#include "mesh_1d.hpp"
#include "dGSpace.hpp"

template<typename P,typename T>
class output_writer
{
    public:

    output_writer(mesh<T> const& msh, std::string filename):mesh_(msh),radical_name_(filename){};

    void write_solution(field<P,T> const& solution, std::string loop_counter);
    void write(std::vector<T> const& f, std::vector<T> const& g, std::string name);
    inline const mesh<T>& getMesh() const {return mesh_;};

    protected:

    mesh<T> const& mesh_;
    std::string radical_name_;
};


template<typename P,typename T>
void output_writer<P,T>::write_solution(field<P,T> const& solution, std::string loop_counter)
{
    std::string filename = radical_name_ + "_" + loop_counter + ".txt";

    std::ofstream file(filename);

    size_t precision = 20;

    double physical_solution{0.};

    if (file.is_open())
    {
        for(auto cell=0; cell < mesh_.n_cells(); cell++)
        {
            for(auto ii=0; ii<precision; ii++)
            {
                T x_i = mesh_.vertice_coord(cell) + (double)ii/(double)precision * mesh_.dx();
                physical_solution = solution.cell_reconstruction(cell,x_i);
                file << x_i << " " << physical_solution << "\n";
            }
        }
        file.close();
        std::cout << "Fichier " << filename << " enregistre avec succes." << std::endl;
    }
    else
    {
        std::cerr << "Erreur : Impossible d'ouvrir le fichier " << filename << std::endl;
    }
}

template<typename P, typename T>
void output_writer<P,T>::write(std::vector<T> const& f, std::vector<T> const& g, std::string name)
{
    std::string filename = radical_name_ + "_" + name + ".txt";

    std::ofstream file(filename);

    if (file.is_open())
    {
        for(auto ii=0; ii < f.size(); ii++)
        {
            file << f[ii] << " " << g[ii] << "\n";
        }
        file.close();
        std::cout << "Fichier " << filename << " enregistre avec succes." << std::endl;
    }
    else
    {
        std::cerr << "Erreur : Impossible d'ouvrir le fichier " << filename << std::endl;
    }
}