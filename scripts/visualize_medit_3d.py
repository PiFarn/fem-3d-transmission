import argparse
import os
import numpy as np
import pyvista as pv

def load_medit_and_bb(mesh_path: str, bb_path: str):
    with open(mesh_path, "r") as f:
        tokens = f.read().split()
    it = iter(tokens)
    verts, tets, tet_refs = None, None, None
    for tok in it:
        if tok == "Vertices":
            nv = int(next(it))
            raw = np.array([float(next(it)) for _ in range(4 * nv)]).reshape(nv, 4)
            verts = raw[:, :3]
        elif tok == "Tetrahedra":
            nt = int(next(it))
            raw = np.array([int(next(it)) for _ in range(5 * nt)]).reshape(nt, 5)
            tets = raw[:, :4] - 1
            tet_refs = raw[:, 4]

    with open(bb_path, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    vals = np.array([float(x) for x in ' '.join(lines[1:]).split()], dtype=np.float64)
    return verts, tets, tet_refs, vals

def main():
    parser = argparse.ArgumentParser(description="3D PyVista visualizer for Medit .mesh + .bb solutions.")
    parser.add_argument("mesh", help="Path to .mesh file (e.g. mesh/uh_radial_geometrie1_005.mesh)")
    parser.add_argument("bb", help="Path to .bb scalar solution file")
    parser.add_argument("-o", "--out", default="captures/uh_radial_geo1.png", help="Output PNG path")
    parser.add_argument("--no-show", action="store_true", help="Render off-screen only")
    args = parser.parse_args()

    if args.no_show:
        pv.OFF_SCREEN = True

    verts, tets, tet_refs, vals = load_medit_and_bb(args.mesh, args.bb)
    n_tets = len(tets)
    cells = np.hstack([np.full((n_tets, 1), 4, dtype=np.int64), tets]).ravel()
    grid = pv.UnstructuredGrid(cells, np.full(n_tets, pv.CellType.TETRA, dtype=np.uint8), verts)
    grid.point_data["u_h"] = vals
    grid.cell_data["Subdomain"] = tet_refs

    # Clip front octant (x > 0, y < 0, z > 0) to reveal interior transmission interface
    b = grid.bounds
    clipped = grid.clip_box(bounds=(0.0, b[1] + 0.1, b[2] - 0.1, 0.0, 0.0, b[5] + 0.1), invert=True)
    vmin, vmax = float(np.min(vals)), float(np.max(vals))
    iso_levels = np.linspace(vmin + 0.15 * (vmax - vmin), vmax - 0.15 * (vmax - vmin), 4).tolist()
    contours = clipped.contour(isosurfaces=iso_levels, scalars="u_h")

    pl = pv.Plotter(off_screen=args.no_show, window_size=(1200, 950))
    pl.set_background("white")
    pl.add_mesh(clipped.extract_surface(algorithm=None), scalars="u_h", cmap="coolwarm",
                smooth_shading=True, scalar_bar_args={"title": "Solution u_h", "color": "black"})
    if contours.n_points > 0:
        pl.add_mesh(contours, color="#1b263b", opacity=0.35, line_width=1.5)
    pl.show_bounds(color="black", font_size=11, xtitle="X", ytitle="Y", ztitle="Z")
    pl.camera_position = [(2.6, -2.6, 2.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    if args.no_show:
        pl.screenshot(args.out)
        pl.close()
    else:
        pl.show(screenshot=args.out)
    print(f"Saved 3D visualization to {args.out}")

if __name__ == "__main__":
    main()
