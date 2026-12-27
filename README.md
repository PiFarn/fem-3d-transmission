# 3D $\mathbb{P}_1$-Lagrange Finite Element Solver — Interface Transmission Problem

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

[![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)](https://isocpp.org/)

A Modern **C++17** implementation of a 3D $\mathbb{P}_1$-Lagrange Finite Element Method (FEM) solver for an elliptic transmission problem with a normal flux jump across an interior interface.

## Mathematical Formulation

Let $\Omega \subset \mathbb{R}^3$ be a bounded domain partitioned into two subdomains $\overline{\Omega} = \overline{\Omega}_- \cup \overline{\Omega}_+$ with interface $\Gamma = \partial\Omega_-$ and outer boundary $\Sigma = \partial\Omega$. We solve:

$$
\begin{cases}
\Delta u = 0 & \text{in } \Omega_{-} \cup \Omega_{+} \\
u\vert_{\Gamma}^+ - u\vert_{\Gamma}^- = 0 & \text{on } \Gamma \\
\partial_n u\vert_{\Gamma}^+ - \partial_n u\vert_{\Gamma}^- = f\vert_{\Gamma} & \text{on } \Gamma \\
u\vert_{\Sigma} = 0 & \text{on } \Sigma
\end{cases}
$$

### Key Features
- **Sparse Matrix Algebra**: Triplet assembly in **COO** format (`CooMatrix`) and conversion to **CSR** format (`Csr`) for fast matrix-vector products.
- **Iterative Solver**: Conjugate Gradient (`CG`) solver and homogeneous Dirichlet boundary condition enforcement via pseudo-elimination.
- **3D/2D Mesh Processing**: Medit `.mesh` I/O with subdomain filtering (`tags`), outward-oriented boundary extraction (`signedBoundary`), and unit surface normal computation (`NormalTo`).
- **Analytical Validation**: Relative $L^2(\Omega)$ and $H^1(\Omega)$ error evaluation against exact spherical harmonic solutions on concentric balls.
- **Visualization Exports**: Scalar and vector field exports compatible with **Medit** (`.bb`) and **Gmsh** (`.msh`).

## Project Structure

```text
├── include/          # C++17 header-only library (mesh, elements, sparse matrices, CG solver)
├── src/              # Main executables (analytical_validation.cpp, flux_transmission.cpp)
├── scripts/          # Batch execution script (run_all.sh)
├── captures/         # Visualization screenshots
├── mesh/             # Input mesh directory (geometrie1/, geometrie2/, geometrie3/)
├── CMakeLists.txt    # CMake build configuration
└── LICENSE           # MIT License
```

## Build & Run

```bash
mkdir build && cd build
cmake ..
make -j
cd ..
```

### Running Simulations
Input meshes for `geometrie1/`, `geometrie2/`, and `geometrie3/` are included in `mesh/` (`01`, `005`, and compressed `0025.mesh.gz`). Run:

```bash
# Analytical validation (f = 1) and L2/H1 convergence analysis
./build/analytical_validation -s 01 -d mesh/

# Outward unit normals on Gamma and solution for flux source f = n . g
./build/flux_transmission -g 1 -s 01 -d mesh/

# Run all geometries (1, 2, 3) and mesh refinements (01, 005, 0025)
./scripts/run_all.sh

# Radial flux transmission f(x) = x . n(x) on Gamma
./build/dipole_transmission -g 1 -s 005 -d mesh/

# Generate L2 / H1 log-log convergence plot
python3 scripts/plot_convergence_and_3d.py
```

### Python Environment (Post-Processing & 3D Animations)
The C++17 solver executables have zero external dependencies beyond the C++ standard library and OpenMP. To run the convergence plots and PyVista 3D rendering scripts:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Visualization (Medit / Gmsh / PyVista)

Generated fields can be inspected using **Gmsh** or **[Medit](https://github.com/ISCDtoolbox/Medit)**:
```bash
gmsh mesh/n_geometrie1_01_Om1.msh
medit mesh/uh_g_geometrie3_0025
medit mesh/uh_cond_geometrie3_005
medit mesh/uh_quad_geometrie1_005
medit mesh/uh_debye_geometrie2_005
```

### Useful Medit Keyboard Shortcuts
- **`m`**: Toggle color map and legend
- **`w`**: Display vector field arrows
- **`N`**: Display vertex/triangle normals
- **`o`**: Toggle iso-contour lines
- **`F1`**: Enable cutting plane (**`F2`**: rotate plane, **`F3`**: rotate object)
- **`c` + `f` + `l` + Right-click (`Data > Toggle iso-surfaces`)**: Render translucent 3D iso-surfaces

## Numerical Results & Visualizations

### Dynamic 3D Acoustic Wave Propagation Across Toroidal Interfaces ($\partial_{tt} u - c^2 \Delta u = f(t)\delta_\Gamma$)

| Centered Torus (Geometry 3) | Off-Center Torus (Geometry 2) |
| :---: | :---: |
| ![3D Wave Geometry 3](captures/anim_wave_3d_geo3.gif) | ![3D Wave Geometry 2](captures/anim_wave_3d_geo2.gif) |

| Outward Normals & Vector Field $g(x)$ on Torus ($\Gamma$) | 3D Solution $u_h$ Iso-surfaces & Cut Plane (Geometry 3) |
| :---: | :---: |
| ![Torus Normals and Vector Field](captures/dual-tore.png) | ![Geometry 3 Iso-surfaces](captures/uh-g_geo3.png) |

| $L^2(\Omega)$ & $H^1(\Omega)$ Convergence Rates (Geometry 1) | Radial Flux Transmission $f = \mathbf{x} \cdot \mathbf{n}$ (Geometry 1) |
| :---: | :---: |
| ![L2 and H1 Convergence](captures/fem3d_convergence.png) | ![Radial Flux 3D Solution](captures/uh_radial_geo1.png) |

| High-Contrast Conductivity ($\sigma_- = 50, \sigma_+ = 1$, Geo 3) | Quadrupolar Spherical Harmonic ($l = 2$, Geo 1) |
| :---: | :---: |
| ![Conductivity Jump Geo 3](captures/uh_cond_geo3.png) | ![Quadrupole Harmonic Geo 1](captures/uh_quad_geo1.png) |

| Debye-Hückel Screening ($-\Delta u + \kappa^2 u = 0, \kappa = 8$, Geo 2) | 3D PyVista Visualization CLI |
| :---: | :--- |
| ![Debye Screening Geo 2](captures/uh_debye_geo2.png) | Render any `.mesh` + `.bb` pair:<br>`python3 scripts/visualize_medit_3d.py mesh/uh_debye_geometrie2_005.mesh mesh/uh_debye_geometrie2_005.bb` |

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
