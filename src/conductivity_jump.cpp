#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Assemble piecewise-constant conductivity stiffness matrix: sigma_- in Omega_- (tag 1), sigma_+ in Omega_+ (tag 2)
void AddScaledStiffness(CooMatrix& K, const Mesh3D& submesh, double sigma) {
    for (int m = 0; m < submesh.NbElt(); ++m) {
        const Elt3D& e = submesh[m];
        double dx = sigma * Vol(e);
        const auto& I = e.Indices();
        R3 Nr[4];
        for (int p = 0; p < 4; ++p) Nr[p] = Vprod(e[p + 1] - e[p + 2], e[p + 2] - e[p + 3]);
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) {
                double Kjk = (Dot(Nr[p], Nr[q]) * dx) / (Dot(e[p + 1] - e[p], Nr[p]) * Dot(e[q + 1] - e[q], Nr[q]));
                K.push_back(I[p], I[q], Kjk);
            }
        }
    }
}

CooMatrix PiecewiseConductivityMatrix(const std::string& filename, double sigma_minus, double sigma_plus) {
    Mesh3D mesh_full, mesh_minus, mesh_plus;
    mesh_full.Load(filename);
    mesh_minus.Load(filename, {1});
    mesh_plus.Load(filename, {2});

    CooMatrix K(mesh_full.NbNode(), mesh_full.NbNode());
    K.reserve(16 * static_cast<std::size_t>(mesh_full.NbElt()));
    AddScaledStiffness(K, mesh_minus, sigma_minus);
    AddScaledStiffness(K, mesh_plus, sigma_plus);
    K.Sort();

    Mesh2D meshb = mesh_full.Boundary();
    std::vector<int> dirichlet_nodes;
    dirichlet_nodes.reserve(3 * static_cast<std::size_t>(meshb.NbElt()));
    for (int t = 0; t < meshb.NbElt(); ++t) {
        for (int k : meshb[t].Indices()) dirichlet_nodes.push_back(k);
    }
    K.PseudoEliminate(dirichlet_nodes);
    return K;
}

// Assemble dipolar interface flux jump f(x) = x_3 / r_0 on Gamma
std::vector<double> DipolarInterfaceRHS(const std::string& filename, double r0 = 0.5) {
    Mesh3D mesh;
    mesh.Load(filename, {1});
    auto meshb = mesh.Boundary();
    const auto& x = meshb.GetNode();
    std::vector<double> f(meshb.NbNode(), 0.0);
    for (std::size_t j = 0; j < f.size(); ++j) {
        f[j] = -(x[j][2] / r0);
    }
    return Csr(CooMass(meshb)) * f;
}

// Analytical solution for dipolar jump f = cos(theta) with conductivity contrast (sigma_-, sigma_+)
double u_ex_dipole_contrast(const R3& x, double sigma_m, double sigma_p) {
    double r = Norm(x);
    if (r > 1.0 || r < 1e-14) return 0.0;
    double cos_theta = x[2] / r;
    // Continuity of u at r=0.5 & jump sigma_+ du/dr(+) - sigma_- du/dr(-) = 1
    double A_minus = -1.0 / (sigma_m + (10.0 / 7.0) * sigma_p);
    double C_plus = (0.5 * A_minus) / (0.5 - 1.0 / 0.25);
    if (r <= 0.5) return A_minus * r * cos_theta;
    return C_plus * (r - 1.0 / (r * r)) * cos_theta;
}

int main(int argc, char* argv[]) {
    std::string geo = "3", size = "005", meshPath = "mesh/";
    double sigma_m = 50.0, sigma_p = 1.0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g" && i + 1 < argc) geo = argv[++i];
        else if (arg == "-s" && i + 1 < argc) size = argv[++i];
        else if (arg == "-sm" && i + 1 < argc) sigma_m = std::stod(argv[++i]);
        else if (arg == "-sp" && i + 1 < argc) sigma_p = std::stod(argv[++i]);
        else if (arg == "-d" && i + 1 < argc) {
            meshPath = argv[++i];
            if (meshPath.back() != '/') meshPath += '/';
        }
    }

    std::string stem = "geometrie" + geo + "_" + size;
    std::string filename = meshPath + "geometrie" + geo + "/" + stem + ".mesh";

    Csr A(PiecewiseConductivityMatrix(filename, sigma_m, sigma_p));
    auto b = DipolarInterfaceRHS(filename, 0.5);

    std::vector<double> uh;
    CG(A, b, uh);

    Mesh3D mesh;
    mesh.Load(filename);
    std::string outStem = meshPath + "uh_cond_" + stem;
    mesh.Plot(outStem + ".bb", uh);
    Copy(filename, outStem + ".mesh");

    if (geo == "1") {
        const auto& nodes = mesh.GetNode();
        std::vector<double> uex(nodes.size());
        for (std::size_t j = 0; j < nodes.size(); ++j) uex[j] = u_ex_dipole_contrast(nodes[j], sigma_m, sigma_p);
        auto err = uh - uex;
        Csr M(CooMass(mesh));
        double errL2 = std::sqrt(Dot(err, M * err) / Dot(uex, M * uex));
        std::cout << "[Conductivity Jump sigma_-=" << sigma_m << ", sigma_+=" << sigma_p
                  << "] Geo 1 (h=" << size << ") Relative L2 error: " << errL2 << "\n";
    } else {
        std::cout << "[Conductivity Jump sigma_-=" << sigma_m << ", sigma_+=" << sigma_p
                  << "] Geo " << geo << " (h=" << size << ") solved (" << mesh.NbNode() << " nodes).\n";
    }
    return 0;
}
