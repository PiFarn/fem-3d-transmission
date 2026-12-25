#ifndef FEMATRIX_HPP
#define FEMATRIX_HPP

#include <iostream>
#include <string>
#include <vector>

#include "coomatrix.hpp"
#include "mapmatrix.hpp"
#include "mesh.hpp"

// P1-Lagrange Finite Element Matrix Assembly

[[nodiscard]] inline MapMatrix Mass(const Mesh3D& mesh) {
    std::cout << "Mass(Mesh3D)\n";
    int nb_node = mesh.NbNode();
    int nb_elt = mesh.NbElt();
    MapMatrix M(nb_node, nb_node);

    for (int m = 0; m < nb_elt; ++m) {
        double dx = Vol(mesh[m]) / 20.0;
        const auto& I = mesh[m].Indices();
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) {
                M(I[p], I[q]) += dx;
            }
            M(I[p], I[p]) += dx;
        }
    }
    return M;
}

[[nodiscard]] inline CooMatrix CooMass(const Mesh3D& mesh) {
    std::cout << "CooMass(Mesh3D)\n";
    int nb_node = mesh.NbNode();
    int nb_elt = mesh.NbElt();
    CooMatrix M(nb_node, nb_node);
    M.reserve(16 * static_cast<std::size_t>(nb_elt));

    for (int m = 0; m < nb_elt; ++m) {
        double dx = Vol(mesh[m]) / 20.0;
        const auto& I = mesh[m].Indices();
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) {
                M.push_back(I[p], I[q], dx);
            }
            M.push_back(I[p], I[p], dx);
        }
    }
    M.Sort();
    return M;
}

[[nodiscard]] inline CooMatrix CooMass(const Mesh2D& mesh) {
    std::cout << "CooMass(Mesh2D)\n";
    int nb_node = mesh.NbNode();
    int nb_elt = mesh.NbElt();
    CooMatrix M(nb_node, nb_node);
    M.reserve(9 * static_cast<std::size_t>(nb_elt));

    for (int m = 0; m < nb_elt; ++m) {
        double dx = Vol(mesh[m]) / 12.0;
        const auto& I = mesh[m].Indices();
        for (int p = 0; p < 3; ++p) {
            for (int q = 0; q < 3; ++q) {
                M.push_back(I[p], I[q], dx);
            }
            M.push_back(I[p], I[p], dx);
        }
    }
    M.Sort();
    return M;
}

[[nodiscard]] inline CooMatrix CooStiffness(const Mesh3D& mesh) {
    std::cout << "CooStiffness(Mesh3D)\n";
    int nb_node = mesh.NbNode();
    int nb_elt = mesh.NbElt();
    CooMatrix K(nb_node, nb_node);
    K.reserve(16 * static_cast<std::size_t>(nb_elt));

    for (int m = 0; m < nb_elt; ++m) {
        const Elt3D& e = mesh[m];
        double dx = Vol(e);
        const auto& I = e.Indices();
        R3 Nr[4];
        for (int p = 0; p < 4; ++p) {
            Nr[p] = Vprod(e[p + 1] - e[p + 2], e[p + 2] - e[p + 3]);
        }
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) {
                double Kjk = Dot(Nr[p], Nr[q]) * dx;
                Kjk /= Dot(e[p + 1] - e[p], Nr[p]);
                Kjk /= Dot(e[q + 1] - e[q], Nr[q]);
                K.push_back(I[p], I[q], Kjk);
            }
        }
    }
    K.Sort();
    return K;
}

[[nodiscard]] inline CooMatrix CooStiffness(const Mesh2D& mesh) {
    std::cout << "CooStiffness(Mesh2D)\n";
    int nb_node = mesh.NbNode();
    int nb_elt = mesh.NbElt();
    CooMatrix K(nb_node, nb_node);
    K.reserve(9 * static_cast<std::size_t>(nb_elt));

    for (int m = 0; m < nb_elt; ++m) {
        const Elt2D& e = mesh[m];
        double dx = 4.0 * Vol(e);
        const auto& I = e.Indices();
        for (int p = 0; p < 3; ++p) {
            for (int q = 0; q < 3; ++q) {
                double Kjk = Dot(e[p + 2] - e[p + 1], e[q + 2] - e[q + 1]) / dx;
                K.push_back(I[p], I[q], Kjk);
            }
        }
    }
    K.Sort();
    return K;
}

// Assemble global stiffness matrix with homogeneous Dirichlet BC on outer boundary Sigma
[[nodiscard]] inline CooMatrix PbMatrix(const std::string& filename) {
    std::cout << "\nPbMatrix(" << filename << ")\n";
    Mesh3D mesh;
    mesh.Load(filename);

    Mesh2D meshb = mesh.Boundary();
    std::vector<int> I;
    I.reserve(3 * static_cast<std::size_t>(meshb.NbElt()));

    for (int t = 0; t < meshb.NbElt(); ++t) {
        for (int k : meshb[t].Indices()) {
            I.push_back(k);
        }
    }

    auto K = CooStiffness(mesh);
    K.PseudoEliminate(I);
    return K;
}

#endif // FEMATRIX_HPP
