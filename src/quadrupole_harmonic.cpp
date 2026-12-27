#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Quadrupolar flux jump f(x) = (3 z^2 - r^2) / r^2 = 3 cos^2(theta) - 1 on Gamma
std::vector<double> AssembleQuadrupoleRHS(const std::string& filename) {
    Mesh3D mesh;
    mesh.Load(filename, {1});
    auto meshb = mesh.Boundary();
    const auto& x = meshb.GetNode();

    std::vector<double> f(meshb.NbNode(), 0.0);
    for (std::size_t j = 0; j < f.size(); ++j) {
        double r2 = Dot(x[j], x[j]);
        double p2 = (r2 > 1e-14) ? (3.0 * x[j][2] * x[j][2] - r2) / r2 : 0.0;
        f[j] = -p2;
    }
    return Csr(CooMass(meshb)) * f;
}

// Exact analytical solution for l=2 spherical harmonic on concentric balls B(0, 0.5) inside B(0, 1.0)
double u_ex_quadrupole(const R3& x) {
    double r2 = Dot(x, x);
    double r = std::sqrt(r2);
    if (r > 1.0 || r < 1e-14) return 0.0;
    double p2 = (3.0 * x[2] * x[2] - r2) / r2;
    constexpr double A_minus = -31.0 / 80.0;
    constexpr double C_plus = 1.0 / 80.0;
    if (r <= 0.5) return A_minus * r2 * p2;
    return C_plus * (r2 - 1.0 / (r2 * r)) * p2;
}

int main(int argc, char* argv[]) {
    std::string geo = "1", size = "005", meshPath = "mesh/";
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g" && i + 1 < argc) geo = argv[++i];
        else if (arg == "-s" && i + 1 < argc) size = argv[++i];
        else if (arg == "-d" && i + 1 < argc) {
            meshPath = argv[++i];
            if (meshPath.back() != '/') meshPath += '/';
        }
    }

    std::string stem = "geometrie" + geo + "_" + size;
    std::string filename = meshPath + "geometrie" + geo + "/" + stem + ".mesh";

    auto A_coo = PbMatrix(filename);
    Csr A(A_coo);
    auto b = AssembleQuadrupoleRHS(filename);

    std::vector<double> uh;
    CG(A, b, uh);

    Mesh3D mesh;
    mesh.Load(filename);
    std::string outStem = meshPath + "uh_quad_" + stem;
    mesh.Plot(outStem + ".bb", uh);
    Copy(filename, outStem + ".mesh");

    if (geo == "1") {
        const auto& nodes = mesh.GetNode();
        std::vector<double> uex(nodes.size());
        for (std::size_t j = 0; j < nodes.size(); ++j) uex[j] = u_ex_quadrupole(nodes[j]);
        auto err = uh - uex;
        Csr M(CooMass(mesh));
        Csr N(A_coo + CooMass(mesh));
        double errL2 = std::sqrt(Dot(err, M * err) / Dot(uex, M * uex));
        double errH1 = std::sqrt(Dot(err, N * err) / Dot(uex, N * uex));
        std::cout << "[Quadrupole Harmonic l=2] Geo 1 (h=" << size << ") L2 error: " << errL2
                  << ", H1 error: " << errH1 << "\n";
    } else {
        std::cout << "[Quadrupole Harmonic l=2] Geo " << geo << " (h=" << size << ") solved ("
                  << mesh.NbNode() << " nodes).\n";
    }
    return 0;
}
