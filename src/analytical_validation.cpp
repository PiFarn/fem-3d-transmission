#include <cmath>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Assemble RHS vector for a scalar flux jump source f on interface Gamma
std::vector<double> RHS(const std::string& filename,
                        const std::function<double(const R3&)>& fct) {
    std::cout << "\nRHS(" << filename << ", scalar fct)\n";
    Mesh3D mesh;
    mesh.Load(filename, {1});
    auto meshb = mesh.Boundary();

    const auto& x = meshb.GetNode();
    std::vector<double> f(meshb.NbNode(), 0.0);
    for (std::size_t j = 0; j < f.size(); ++j) {
        f[j] = -fct(x[j]);
    }
    return Csr(CooMass(meshb)) * f;
}

// Analytical solution for concentric balls: Omega_- = B(0, 1/2), Omega = B(0, 1), f = 1
double u_ex(const R3& x) {
    double r = Norm(x);
    if (r > 1.0) return 0.0;
    if (r > 0.5) return 0.25 * (1.0 - 1.0 / r);
    return -0.25;
}

std::vector<double> u_ex(const std::vector<R3>& x) {
    std::vector<double> r(x.size());
    for (std::size_t j = 0; j < x.size(); ++j) {
        r[j] = u_ex(x[j]);
    }
    return r;
}

int main(int argc, char* argv[]) {
    auto start = Now();

    std::string num_geo = "1";
    std::string elt_size = "01";
    std::string meshPath = "mesh/";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-s" && i + 1 < argc) {
            elt_size = argv[++i];
            if (elt_size != "01" && elt_size != "005" && elt_size != "0025") {
                std::cerr << "Error: invalid mesh size (expected 01, 005, or 0025)\n";
                return 1;
            }
        } else if (arg == "-d" && i + 1 < argc) {
            meshPath = argv[++i];
            if (meshPath.back() != '/') meshPath += '/';
        } else {
            std::cerr << "Usage: " << argv[0] << " [-s 01|005|0025] [-d mesh_dir/]\n";
            return 1;
        }
    }

    std::string inRep = "geometrie" + num_geo + "/";
    std::string meshFile = "geometrie" + num_geo + "_" + elt_size;
    std::string filename = meshPath + inRep + meshFile;

    Mesh3D mesh;
    mesh.Load(filename + ".mesh");

    // Assemble system and solve using CSR format
    auto A_coo = PbMatrix(filename + ".mesh");
    Csr A(A_coo);
    auto b = RHS(filename + ".mesh", [](const R3&) { return 1.0; });

    std::vector<double> uh;
    CG(A, b, uh);

    const auto& x = mesh.GetNode();
    auto uex = u_ex(x);
    auto err = uh - uex;

    mesh.Plot(meshPath + "ue_" + meshFile + ".bb", err);
    Copy(filename + ".mesh", meshPath + "ue_" + meshFile + ".mesh");

    // Compute relative L2 and H1 errors
    Csr M(CooMass(mesh));
    double errL2 = std::sqrt(Dot(err, M * err) / Dot(uex, M * uex));
    std::cout << "Relative L2 error:\t" << errL2 << "\n";

    Csr N(A_coo + CooMass(mesh));
    double errH1 = std::sqrt(Dot(err, N * err) / Dot(uex, N * uex));
    std::cout << "Relative H1 error:\t" << errH1 << "\n";

    auto stop = Now();
    std::cout << "\nTOTAL ELAPSED TIME (geometry #" << num_geo
              << ", mesh size " << elt_size << "):\t"
              << ToSeconds(stop - start) << " s\n";

    return 0;
}
