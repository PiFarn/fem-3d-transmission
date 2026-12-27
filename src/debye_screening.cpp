#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Assemble RHS for uniform membrane charge density f = 1 on interface Gamma
std::vector<double> AssembleMembraneRHS(const std::string& filename) {
    Mesh3D mesh;
    mesh.Load(filename, {1});
    auto meshb = mesh.Boundary();
    std::vector<double> f(meshb.NbNode(), -1.0);
    return Csr(CooMass(meshb)) * f;
}

// Exact analytical Debye-Huckel / Yukawa solution on concentric balls B(0, 0.5) inside B(0, 1.0)
double u_ex_debye(const R3& x, double kappa) {
    double r = Norm(x);
    constexpr double r0 = 0.5, R = 1.0;
    if (r >= R) return 0.0;
    if (kappa < 1e-8) {
        return (r > r0) ? 0.25 * (1.0 - 1.0 / r) : -0.25;
    }
    double sh_in = std::sinh(kappa * r0);
    double sh_out = std::sinh(kappa * (R - r0));
    double ch_in = std::cosh(kappa * r0);
    double ch_out = std::cosh(kappa * (R - r0));
    double B_plus = -r0 / (kappa * (ch_out + sh_out * (ch_in / sh_in)));
    double A_minus = B_plus * (sh_out / sh_in);

    if (r < 1e-12) return A_minus * kappa;
    if (r <= r0) return A_minus * std::sinh(kappa * r) / r;
    return B_plus * std::sinh(kappa * (R - r)) / r;
}

int main(int argc, char* argv[]) {
    std::string geo = "2", size = "005", meshPath = "mesh/";
    double kappa = 8.0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g" && i + 1 < argc) geo = argv[++i];
        else if (arg == "-s" && i + 1 < argc) size = argv[++i];
        else if (arg == "-k" && i + 1 < argc) kappa = std::stod(argv[++i]);
        else if (arg == "-d" && i + 1 < argc) {
            meshPath = argv[++i];
            if (meshPath.back() != '/') meshPath += '/';
        }
    }

    std::string stem = "geometrie" + geo + "_" + size;
    std::string filename = meshPath + "geometrie" + geo + "/" + stem + ".mesh";

    Mesh3D mesh;
    mesh.Load(filename);

    // Assemble (-Delta + kappa^2 I) with homogeneous Dirichlet BC on Sigma
    Mesh2D meshb = mesh.Boundary();
    std::vector<int> dirichlet_nodes;
    dirichlet_nodes.reserve(3 * static_cast<std::size_t>(meshb.NbElt()));
    for (int t = 0; t < meshb.NbElt(); ++t) {
        for (int idx : meshb[t].Indices()) dirichlet_nodes.push_back(idx);
    }

    auto A_coo = CooStiffness(mesh);
    const double k2 = kappa * kappa;
    for (int m = 0; m < mesh.NbElt(); ++m) {
        double dx = k2 * Vol(mesh[m]) / 20.0;
        const auto& I = mesh[m].Indices();
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) A_coo.push_back(I[p], I[q], dx);
            A_coo.push_back(I[p], I[p], dx);
        }
    }
    A_coo.Sort();
    A_coo.PseudoEliminate(dirichlet_nodes);

    Csr A(A_coo);
    auto b = AssembleMembraneRHS(filename);

    std::vector<double> uh;
    CG(A, b, uh);

    std::string outStem = meshPath + "uh_debye_" + stem;
    mesh.Plot(outStem + ".bb", uh);
    Copy(filename, outStem + ".mesh");

    if (geo == "1") {
        const auto& nodes = mesh.GetNode();
        std::vector<double> uex(nodes.size());
        for (std::size_t j = 0; j < nodes.size(); ++j) uex[j] = u_ex_debye(nodes[j], kappa);
        auto err = uh - uex;
        Csr M(CooMass(mesh));
        double errL2 = std::sqrt(Dot(err, M * err) / Dot(uex, M * uex));
        std::cout << "[Debye-Huckel Screening kappa=" << kappa << "] Geo 1 (h=" << size
                  << ") Relative L2 error: " << errL2 << "\n";
    } else {
        std::cout << "[Debye-Huckel Screening kappa=" << kappa << "] Geo " << geo
                  << " (h=" << size << ") solved (" << mesh.NbNode() << " nodes).\n";
    }
    return 0;
}
