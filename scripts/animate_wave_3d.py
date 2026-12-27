import argparse
import glob
import os
import numpy as np
import pyvista as pv
from visualize_medit_3d import load_medit_and_bb

pv.OFF_SCREEN = True

def main():
    parser = argparse.ArgumentParser(description="Render 3D PyVista GIF animation of acoustic wave propagation.")
    parser.add_argument("-d", "--frame-dir", default="mesh/wave_frames/", help="Directory with wave_mesh.mesh and u_*.bb")
    parser.add_argument("-o", "--out", default="captures/anim_wave_3d_geo3.gif", help="Output GIF path")
    parser.add_argument("--fps", type=int, default=12, help="Frames per second (default: 12)")
    args = parser.parse_args()

    mesh_path = os.path.join(args.frame_dir, "wave_mesh.mesh")
    bb_files = sorted(glob.glob(os.path.join(args.frame_dir, "u_*.bb")))
    if not bb_files:
        raise FileNotFoundError(f"No u_*.bb files found in {args.frame_dir}")

    verts, tets, tet_refs, vals0 = load_medit_and_bb(mesh_path, bb_files[0])
    n_tets = len(tets)
    cells = np.hstack([np.full((n_tets, 1), 4, dtype=np.int64), tets]).ravel()
    grid = pv.UnstructuredGrid(cells, np.full(n_tets, pv.CellType.TETRA, dtype=np.uint8), verts)
    grid.cell_data["Subdomain"] = tet_refs

    # Compute symmetric color scale from middle frames
    sample_vals = [load_medit_and_bb(mesh_path, bb_files[k])[3] for k in np.linspace(5, len(bb_files) - 1, 10, dtype=int)]
    vmax = float(np.percentile(np.abs(np.concatenate(sample_vals)), 98.5))
    vmax = max(vmax, 1e-3)

    b = grid.bounds
    clip_box = (0.0, b[1] + 0.1, b[2] - 0.1, 0.0, 0.0, b[5] + 0.1)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    pl = pv.Plotter(off_screen=True, window_size=(1100, 900))
    pl.set_background("white")
    pl.open_gif(args.out, fps=args.fps)

    # Extract torus interface surface once for subtle context
    torus_sub = grid.extract_cells(tet_refs == 1).extract_surface(algorithm=None)

    print(f"Rendering {len(bb_files)} 3D frames to {args.out} (clim=[{-vmax:.3f}, {vmax:.3f}])...")
    for idx, bb in enumerate(bb_files):
        _, _, _, vals = load_medit_and_bb(mesh_path, bb)
        grid.point_data["u_h"] = vals
        clipped = grid.clip_box(bounds=clip_box, invert=True)

        pl.clear_actors()
        pl.add_mesh(clipped.extract_surface(algorithm=None), scalars="u_h", cmap="RdBu_r",
                    clim=[-vmax, vmax], smooth_shading=True,
                    scalar_bar_args={"title": "Wave u_h(x, t)", "color": "black"})
        pl.add_mesh(torus_sub, color="#222222", opacity=0.14, smooth_shading=True)

        # Positive & negative 3D wave shells
        pos_iso = clipped.contour(isosurfaces=[0.42 * vmax], scalars="u_h")
        neg_iso = clipped.contour(isosurfaces=[-0.42 * vmax], scalars="u_h")
        if pos_iso.n_points > 0:
            pl.add_mesh(pos_iso, color="#e63946", opacity=0.38, smooth_shading=True)
        if neg_iso.n_points > 0:
            pl.add_mesh(neg_iso, color="#1d3557", opacity=0.38, smooth_shading=True)

        pl.add_text(f"3D Acoustic Wave Across Toroidal Interface Γ — Step {idx:02d}/{len(bb_files)-1}",
                    position="upper_left", font_size=11, color="black")
        pl.show_bounds(color="black", font_size=10, xtitle="X", ytitle="Y", ztitle="Z")
        pl.camera_position = [(2.55, -2.55, 1.95), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
        pl.write_frame()

    pl.close()
    print(f"Saved 3D wave animation to {args.out}")

if __name__ == "__main__":
    main()
