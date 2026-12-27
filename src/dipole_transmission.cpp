#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Assemble RHS for radial flux jump f(x) = x . n(x) on interface Gamma
std::vector<double> AssembleRadialFluxRHS(const std::string& filename) {
    Mesh3D mesh;
    mesh.Load(filename, {1});
    const auto meshb = mesh.signedBoundary();

    std::vector<R3> nrml(meshb.NbElt());
    for (int j = 0; j < meshb.NbElt(); ++j) {
        const auto& t = meshb[j];
        nrml[j] = Vprod(t[1] - t[0], t[2] - t[0]);
        double nrm = Norm(nrml[j]);
        if (nrm > 0.0) nrml[j] /= nrm;
    }

    std::vector<double> f(meshb.NbNode(), 0.0);
    std::vector<int> count(meshb.NbNode(), 0);
    for (int m = 0; m < meshb.NbElt(); ++m) {
        const Elt2D& e = meshb[m];
        const auto& idx = e.Indices();
        for (int p = 0; p < 3; ++p) {
            f[idx[p]] += -Dot(nrml[m], e[p]);
            count[idx[p]] += 1;
        }
    }
    for (std::size_t j = 0; j < f.size(); ++j) {
        if (count[j] > 0) f[j] /= count[j];
    }
    return Csr(CooMass(meshb)) * f;
}

// Exact solution on concentric balls B(0, 0.5) inside B(0, 1.0) for f(x) = x.n = 0.5
double u_exact_radial(const R3& x) {
    double r = Norm(x);
    if (r > 1.0) return 0.0;
    if (r > 0.5) return 0.125 * (1.0 - 1.0 / r);
    return -0.125;
}

int main(int argc, char* argv[]) {
    std::string geo = "1", size = "01", meshPath = "mesh/";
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
    std::string filename = meshPath + "geometrie" + geo + "/" + stem;

    Mesh3D mesh;
    mesh.Load(filename + ".mesh");

    auto A_coo = PbMatrix(filename + ".mesh");
    Csr A(A_coo);
    auto b = AssembleRadialFluxRHS(filename + ".mesh");

    std::vector<double> uh;
    CG(A, b, uh);

    mesh.Plot(meshPath + "uh_radial_" + stem + ".bb", uh);
    Copy(filename + ".mesh", meshPath + "uh_radial_" + stem + ".mesh");

    if (geo == "1") {
        const auto& nodes = mesh.GetNode();
        std::vector<double> uex(nodes.size());
        for (std::size_t j = 0; j < nodes.size(); ++j) uex[j] = u_exact_radial(nodes[j]);
        auto err = uh - uex;
        Csr M(CooMass(mesh));
        double errL2 = std::sqrt(Dot(err, M * err) / Dot(uex, M * uex));
        std::cout << "[Radial Flux f = x.n] Geometry 1 (h=" << size << ") Relative L2 error: " << errL2 << "\n";
    } else {
        std::cout << "[Radial Flux f = x.n] Geometry " << geo << " (h=" << size << ") solved (" << mesh.NbNode() << " nodes).\n";
    }
    return 0;
}
