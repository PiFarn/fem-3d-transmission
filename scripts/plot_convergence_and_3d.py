import os
import re
import subprocess
import numpy as np
import matplotlib.pyplot as plt

def run_convergence(build_dir="./build", mesh_dir="mesh/"):
    sizes = ["01", "005", "0025"]
    hs = [0.1, 0.05, 0.025]
    l2_errs, h1_errs = [], []

    for s in sizes:
        gz = os.path.join(mesh_dir, "geometrie1", f"geometrie1_{s}.mesh.gz")
        msh = os.path.join(mesh_dir, "geometrie1", f"geometrie1_{s}.mesh")
        if os.path.exists(gz) and not os.path.exists(msh):
            subprocess.run(["gunzip", "-kf", gz], check=True)

        res = subprocess.run([os.path.join(build_dir, "analytical_validation"), "-s", s, "-d", mesh_dir],
                             capture_output=True, text=True, check=True)
        m_l2 = re.search(r"Relative L2 error:\s*([0-9.eE+-]+)", res.stdout)
        m_h1 = re.search(r"Relative H1 error:\s*([0-9.eE+-]+)", res.stdout)
        l2_errs.append(float(m_l2.group(1)))
        h1_errs.append(float(m_h1.group(1)))
        print(f"h = {s:<4} -> L2 = {l2_errs[-1]:.4e}, H1 = {h1_errs[-1]:.4e}")

    p_l2 = np.polyfit(np.log(hs), np.log(l2_errs), 1)[0]
    p_h1 = np.polyfit(np.log(hs), np.log(h1_errs), 1)[0]
    print(f"Observed rates: L2 slope = {p_l2:.2f} (theory: 2.00), H1 slope = {p_h1:.2f} (theory: 1.00)")

    fig, ax = plt.subplots(figsize=(7, 5.5))
    ax.loglog(hs, l2_errs, "o-", lw=2, label=f"$L^2(\\Omega)$ error (rate = {p_l2:.2f})")
    ax.loglog(hs, h1_errs, "s-", lw=2, label=f"$H^1(\\Omega)$ error (rate = {p_h1:.2f})")
    ax.loglog(hs, [l2_errs[0] * (h / hs[0]) ** 2 for h in hs], "--", color="gray", label="$O(h^2)$ reference")
    ax.loglog(hs, [h1_errs[0] * (h / hs[0]) for h in hs], ":", color="black", label="$O(h)$ reference")
    ax.set_xlabel("Mesh size $h$")
    ax.set_ylabel("Relative Error")
    ax.set_title("3D $\\mathbb{P}_1$-Lagrange Transmission Convergence Analysis")
    ax.grid(True, which="both", alpha=0.35)
    ax.legend()
    plt.tight_layout()
    os.makedirs("captures", exist_ok=True)
    out = "captures/fem3d_convergence.png"
    plt.savefig(out, dpi=160)
    print(f"Saved convergence plot to {out}")

if __name__ == "__main__":
    run_convergence()
