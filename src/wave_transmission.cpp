#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "csr.hpp"
#include "fematrix.hpp"

// Implicit Newmark scheme (beta = 0.25, gamma = 0.5) for 3D acoustic wave across interface Gamma:
//   d_tt u - c^2 Delta u = f(t) delta_Gamma  in Omega,   u = 0 on Sigma
int main(int argc, char* argv[]) {
    std::string geo = "3", size = "005", meshPath = "mesh/", outDir = "mesh/wave_frames/";
    int n_steps = 80;
    double dt = 0.015, c_wave = 1.2;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-g" && i + 1 < argc) geo = argv[++i];
        else if (arg == "-s" && i + 1 < argc) size = argv[++i];
        else if (arg == "-n" && i + 1 < argc) n_steps = std::stoi(argv[++i]);
        else if (arg == "-dt" && i + 1 < argc) dt = std::stod(argv[++i]);
        else if (arg == "-d" && i + 1 < argc) { meshPath = argv[++i]; if (meshPath.back() != '/') meshPath += '/'; }
        else if (arg == "-o" && i + 1 < argc) { outDir = argv[++i]; if (outDir.back() != '/') outDir += '/'; }
    }

    std::filesystem::create_directories(outDir);
    std::string stem = "geometrie" + geo + "_" + size;
    std::string filename = meshPath + "geometrie" + geo + "/" + stem + ".mesh";

    Mesh3D mesh, mesh_in;
    mesh.Load(filename);
    mesh_in.Load(filename, {1});
    auto gamma_mesh = mesh_in.Boundary();

    // Outer Dirichlet boundary nodes on Sigma
    Mesh2D sigma_mesh = mesh.Boundary();
    std::vector<int> dirichlet_nodes;
    dirichlet_nodes.reserve(3 * static_cast<std::size_t>(sigma_mesh.NbElt()));
    for (int t = 0; t < sigma_mesh.NbElt(); ++t) {
        for (int idx : sigma_mesh[t].Indices()) dirichlet_nodes.push_back(idx);
    }

    // Spatial interface source profile on Gamma: f_space = M_Gamma * 1
    std::vector<double> ones_gamma(gamma_mesh.NbNode(), 1.0);
    std::vector<double> f_space = Csr(CooMass(gamma_mesh)) * ones_gamma;
    for (int idx : dirichlet_nodes) f_space[idx] = 0.0;

    // Assemble Mass M, Stiffness K, and Newmark LHS matrix A = M + beta * dt^2 * c^2 * K
    constexpr double beta = 0.25, gamma_nm = 0.5;
    const double alpha_k = beta * dt * dt * c_wave * c_wave;

    auto M_coo = CooMass(mesh);
    auto K_coo = CooStiffness(mesh);
    CooMatrix A_coo(mesh.NbNode(), mesh.NbNode());
    A_coo.reserve(32 * static_cast<std::size_t>(mesh.NbElt()));
    for (int m = 0; m < mesh.NbElt(); ++m) {
        double dm = Vol(mesh[m]) / 20.0;
        const auto& I = mesh[m].Indices();
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) A_coo.push_back(I[p], I[q], dm);
            A_coo.push_back(I[p], I[p], dm);
        }
    }
    for (int m = 0; m < mesh.NbElt(); ++m) {
        const Elt3D& e = mesh[m];
        double dx = alpha_k * Vol(e);
        const auto& I = e.Indices();
        R3 Nr[4];
        for (int p = 0; p < 4; ++p) Nr[p] = Vprod(e[p + 1] - e[p + 2], e[p + 2] - e[p + 3]);
        for (int p = 0; p < 4; ++p) {
            for (int q = 0; q < 4; ++q) {
                double Kjk = (Dot(Nr[p], Nr[q]) * dx) / (Dot(e[p + 1] - e[p], Nr[p]) * Dot(e[q + 1] - e[q], Nr[q]));
                A_coo.push_back(I[p], I[q], Kjk);
            }
        }
    }
    A_coo.Sort();
    A_coo.PseudoEliminate(dirichlet_nodes);

    Csr A(A_coo);
    Csr M(M_coo);
    Csr K(K_coo);

    Copy(filename, outDir + "wave_mesh.mesh");

    const std::size_t N = static_cast<std::size_t>(mesh.NbNode());
    std::vector<double> u(N, 0.0), v(N, 0.0), a(N, 0.0), u_next(N, 0.0);

    // Ricker / Gaussian pulse excitation on toroidal interface Gamma
    auto pulse = [](double t) {
        double t0 = 0.14, sigma_t = 0.045;
        double tau = (t - t0) / sigma_t;
        return 12.0 * (1.0 - tau * tau) * std::exp(-0.5 * tau * tau);
    };

    // Initial acceleration M * a^0 = f(0) - c^2 K u^0
    CooMatrix M_bc = CooMass(mesh);
    M_bc.PseudoEliminate(dirichlet_nodes);
    Csr M_dir(M_bc);
    std::vector<double> rhs0 = pulse(0.0) * f_space;
    CG(M_dir, rhs0, a);

    std::cout << "Simulating 3D Acoustic Wave on Geometry " << geo << " (" << N << " nodes, " << n_steps << " steps)...\n";
    for (int step = 0; step <= n_steps; ++step) {
        std::ostringstream oss;
        oss << outDir << "u_" << std::setw(4) << std::setfill('0') << step << ".bb";
        mesh.Plot(oss.str(), u);

        if (step == n_steps) break;

        double t_next = (step + 1) * dt;
        std::vector<double> u_pred = u + dt * v + (0.5 - beta) * dt * dt * a;
        std::vector<double> rhs = (M * u_pred) + (beta * dt * dt * pulse(t_next)) * f_space;
        for (int idx : dirichlet_nodes) rhs[idx] = 0.0;

        u_next = u_pred;
        CG(A, rhs, u_next);

        std::vector<double> a_next = (1.0 / (beta * dt * dt)) * (u_next - u_pred);
        v = v + dt * ((1.0 - gamma_nm) * a + gamma_nm * a_next);
        u = u_next;
        a = a_next;
    }

    std::cout << "Saved " << (n_steps + 1) << " frames in " << outDir << "\n";
    return 0;
}
