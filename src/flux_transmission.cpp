#include <cassert>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Compute outward unit normals for each triangle of a surface mesh
std::vector<R3> NormalTo(const Mesh2D& mesh) {
    std::cout << "NormalTo(Mesh2D)\n";
    std::vector<R3> Nrml(mesh.NbElt());

    for (int j = 0; j < mesh.NbElt(); ++j) {
        const auto& t = mesh[j];
        Nrml[j] = Vprod(t[1] - t[0], t[2] - t[0]);
        double jNrm = Norm(Nrml[j]);
        if (jNrm > 0.0) {
            Nrml[j] /= jNrm;
        }
    }
    return Nrml;
}

// Export element-wise vector field in Medit (.bb) format
void Plot(const Mesh2D& mesh, const std::string& filename, const std::vector<R3>& vf) {
    std::cout << "Plot(Mesh2D, string, vector<R3>)\n";
    assert(vf.size() == static_cast<std::size_t>(mesh.NbElt()));
    std::ofstream output(filename);
    output << "3\t3\t" << mesh.NbElt() << "\t1\n";
    for (const auto& p : vf) {
        output << p << "\n";
    }
}

// Vector field g(x) = (x2*x3, x1*x3, x1*x2)
R3 g(const R3& x) {
    return R3({x[1] * x[2], x[0] * x[2], x[0] * x[1]});
}

std::vector<R3> gvec(const std::vector<R3>& x) {
    std::vector<R3> r(x.size());
    for (std::size_t j = 0; j < x.size(); ++j) {
        r[j] = g(x[j]);
    }
    return r;
}

// Assemble RHS vector for flux source term f(x) = n(x) . g(x) on Gamma
std::vector<double> RHS(const std::string& filename,
                        const std::function<R3(const R3&)>& vfct) {
    std::cout << "\nRHS(" << filename << ", vector fct)\n";
    Mesh3D mesh;
    mesh.Load(filename, {1});

    const auto meshb = mesh.signedBoundary();
    const auto Nrml = NormalTo(meshb);

    std::vector<double> f(meshb.NbNode(), 0.0);
    std::vector<int> nf(meshb.NbNode(), 0);

    for (int m = 0; m < meshb.NbElt(); ++m) {
        const Elt2D& e = meshb[m];
        const auto& I = e.Indices();
        for (int p = 0; p < 3; ++p) {
            f[I[p]] += -Dot(Nrml[m], vfct(e[p]));
            nf[I[p]] += 1;
        }
    }

    for (std::size_t j = 0; j < f.size(); ++j) {
        if (nf[j] > 0) f[j] /= nf[j];
    }

    return Csr(CooMass(meshb)) * f;
}

int main(int argc, char* argv[]) {
    auto start = Now();

    std::string num_geo = "1";
    std::string elt_size = "01";
    std::string meshPath = "mesh/";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g" && i + 1 < argc) {
            num_geo = argv[++i];
            if (num_geo != "1" && num_geo != "2" && num_geo != "3") {
                std::cerr << "Error: invalid geometry ID (expected 1, 2, or 3)\n";
                return 1;
            }
        } else if (arg == "-s" && i + 1 < argc) {
            elt_size = argv[++i];
            if (elt_size != "01" && elt_size != "005" && elt_size != "0025") {
                std::cerr << "Error: invalid mesh size (expected 01, 005, or 0025)\n";
                return 1;
            }
        } else if (arg == "-d" && i + 1 < argc) {
            meshPath = argv[++i];
            if (meshPath.back() != '/') meshPath += '/';
        } else {
            std::cerr << "Usage: " << argv[0] << " [-g 1|2|3] [-s 01|005|0025] [-d mesh_dir/]\n";
            return 1;
        }
    }

    std::string inRep = "geometrie" + num_geo + "/";
    std::string meshFile = "geometrie" + num_geo + "_" + elt_size;
    std::string filename = meshPath + inRep + meshFile;

    // Export outward unit normals and vector field g on interface Gamma
    Mesh3D mesh;
    mesh.Load(filename + ".mesh", {1});
    Mesh2D meshb = mesh.signedBoundary();
    auto Nrml = NormalTo(meshb);

    std::string outfile = meshPath + "ng_" + meshFile + "_Om1";
    meshb.EditNrml(filename + ".mesh", outfile + ".mesh", Nrml, "Tetrahedra", "Normal");

    std::vector<R3> x(meshb.NbElt());
    for (int m = 0; m < meshb.NbElt(); ++m) {
        const Elt2D& e = meshb[m];
        x[m] = (e[0] + e[1] + e[2]) / 3.0;
    }
    Plot(meshb, outfile + ".bb", gvec(x));
    meshb.PrintGmshNrm(meshPath + "n_" + meshFile + "_Om1.msh", Nrml);

    // Solve transmission problem with f = n . g
    Csr A(PbMatrix(filename + ".mesh"));
    auto b = RHS(filename + ".mesh", g);
    std::vector<double> u;
    CG(A, b, u);

    mesh.Load(filename + ".mesh");
    std::string solFile = meshPath + "uh_g_" + meshFile;
    mesh.Plot(solFile + ".bb", u);
    Copy(filename + ".mesh", solFile + ".mesh");

    auto stop = Now();
    std::cout << "\nTOTAL ELAPSED TIME (geometry #" << num_geo
              << ", mesh size " << elt_size << "):\t"
              << ToSeconds(stop - start) << " s\n";

    return 0;
}
