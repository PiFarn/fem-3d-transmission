# 3D \(\mathbb{P}_1\)-Lagrange Finite Element Solver — Interface Transmission Problem

A modern **C++17** implementation of a 3D \(\mathbb{P}_1\)-Lagrange Finite Element Method (FEM) solver for an elliptic transmission problem with a normal flux jump across an interior interface.

## Mathematical Formulation

Let \(\Omega \subset \mathbb{R}^3\) be a bounded domain partitioned into two subdomains \(\overline{\Omega} = \overline{\Omega}_- \cup \overline{\Omega}_+\) with interface \(\Gamma = \partial\Omega_-\) and outer boundary \(\Sigma = \partial\Omega\). We solve:

$$
\begin{cases}
\Delta u = 0 & \text{in } \Omega_- \cup \Omega_+ \\
u\vert_{\Gamma}^+ - u\vert_{\Gamma}^- = 0 & \text{on } \Gamma \\
\partial_n u\vert_{\Gamma}^+ - \partial_n u\vert_{\Gamma}^- = f\vert_{\Gamma} & \text{on } \Gamma \\
u\vert_{\Sigma} = 0 & \text{on } \Sigma
\end{cases}
$$

### Key Features
- **Sparse Matrix Algebra**: Triplet assembly in **COO** format (`CooMatrix`) and conversion to **CSR** format (`Csr`) for fast matrix-vector products.
- **Iterative Solver**: Preconditioner-ready Conjugate Gradient (`CG`) solver and homogeneous Dirichlet boundary condition enforcement via pseudo-elimination.
- **3D/2D Mesh Processing**: Medit `.mesh` I/O with subdomain filtering (`tags`), outward-oriented boundary extraction (`signedBoundary`), and unit surface normal computation (`NormalTo`).
- **Analytical Validation**: Relative \(L^2(\Omega)\) and \(H^1(\Omega)\) error evaluation against exact spherical harmonic solutions on concentric balls.
- **Visualization Exports**: Scalar and vector field exports compatible with **Medit** (`.bb`) and **Gmsh** (`.msh`).

## Project Structure

```text
├── include/          # C++17 header-only library (mesh, elements, sparse matrices, CG solver)
├── src/              # Main executables (analytical_validation.cpp, flux_transmission.cpp)
├── scripts/          # Batch execution script (run_all.sh)
├── docs/             # Problem statement, analytical derivation (PDF), and result screenshots
└── CMakeLists.txt    # CMake build configuration

## Numerical Results & Visualizations

| Outward Normals & Vector Field $g(x)$ on Torus ($\Gamma$) | 3D Solution $u_h$ Iso-surfaces & Cut Plane (Geometry 3) |
| :---: | :---: |
| ![Torus Normals and Vector Field](captures/dual-tore.png) | ![Geometry 3 Iso-surfaces](captures/uh-g_geo3.png) |
