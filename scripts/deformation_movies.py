import os, sys, shutil, subprocess, tempfile, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, cm
from scipy.ndimage import gaussian_filter
from spectral_output import SpectralOutput, cauchy, von_mises, default_output, FIGURES, RESULTS

out = SpectralOutput(sys.argv[1] if len(sys.argv) > 1 else default_output())
N = out.grid[0]
grain = out.grain(0)
ss = np.loadtxt(os.path.join(RESULTS, "stress_strain.csv"), delimiter=",")
plt.rcParams.update({"font.size": 16})
SHADE = {"top": 1.0, "front": 0.86, "side": 0.72}


def faces(a):
    return {"top": a[:, :, -1].T, "front": a[0, :, :], "side": a[:, -1, :]}


def boundaries(g):
    b = np.zeros(g.shape, bool)
    b[1:, :] |= g[1:, :] != g[:-1, :]
    b[:, 1:] |= g[:, 1:] != g[:, :-1]
    return b


def draw(ax, F, rgba, edges=None):
    Ly, Lz, Lx = N * F[1, 1], N * F[2, 2], N * F[0, 0]
    oy, oz = (N - Ly) / 2, (N - Lz) / 2
    p = np.linspace(oy, oy + Ly, N + 1); q = np.linspace(oz, oz + Lz, N + 1); h = np.linspace(0, Lx, N + 1)
    for key in ("top", "front", "side"):
        c = rgba[key].copy()
        c[..., :3] *= SHADE[key]
        if edges is not None:
            c[edges[key]] = (0.08, 0.08, 0.08, 1)
        if key == "top":
            P, Q = np.meshgrid(p, q, indexing="ij"); X, Y, Z = P, Q, np.full_like(P, Lx)
        elif key == "front":
            P, H = np.meshgrid(p, h, indexing="ij"); X, Y, Z = P, np.full_like(P, oz), H
        else:
            Q, H = np.meshgrid(q, h, indexing="ij"); X, Y, Z = np.full_like(Q, oy + Ly), Q, H
        ax.plot_surface(X, Y, Z, facecolors=c, shade=False, rstride=1, cstride=1, linewidth=0, antialiased=False)
    c = [(0, 0), (N, 0), (N, N), (0, N)]
    for z in (0, N):
        ax.plot([v[0] for v in c] + [0], [v[1] for v in c] + [0], [z] * 5, color="#1a1a1a", lw=2.2)
    for v in c:
        ax.plot([v[0], v[0]], [v[1], v[1]], [0, N], color="#1a1a1a", lw=2.2)
    ax.set_xlim(-14, N + 14); ax.set_ylim(-14, N + 14); ax.set_zlim(0, N + 2)
    ax.set_box_aspect((N + 28, N + 28, N + 2)); ax.view_init(elev=22, azim=-62); ax.set_axis_off()


def frame(k, kind, F, vm):
    fig = plt.figure(figsize=(13, 8))
    ax = fig.add_axes([-0.06, -0.02, 0.86, 1.02], projection="3d", computed_zorder=False)
    if kind == "stress":
        f = gaussian_filter(vm, 1.0, mode="wrap")
        lo, hi = np.percentile(f, [2, 98])
        norm = colors.Normalize(lo, hi); cmap = matplotlib.colormaps["RdYlBu_r"]
        draw(ax, F, {key: cmap(norm(v)) for key, v in faces(f).items()})
        label = "Stress [MPa]"
    else:
        norm = colors.Normalize(1, grain.max()); cmap = matplotlib.colormaps["jet"]
        gf = faces(grain)
        draw(ax, F, {key: cmap(norm(v)) for key, v in gf.items()}, {key: boundaries(v) for key, v in gf.items()})
        label = "grain index"
    cax = fig.add_axes([0.86, 0.12, 0.025, 0.7])
    cb = fig.colorbar(cm.ScalarMappable(norm, cmap), cax=cax)
    if kind == "grain":
        cb.set_ticks([1, 6, 11, 16, 20])
    cax.set_title(label, fontsize=17, fontweight="bold", pad=14)
    fig.text(0.05, 0.92, f"true strain {ss[k,1]:.2f}    stress {ss[k,2]:.0f} MPa", fontsize=18)
    fig.text(0.05, 0.87, "compression along the vertical axis; black frame = original cube", fontsize=13, color="0.35")
    return fig


tmp = tempfile.mkdtemp()
for kind in ("stress", "grain"):
    os.makedirs(os.path.join(tmp, kind))
for k in range(out.positions):
    F, P = out.tensors(k)
    vm = von_mises(cauchy(F, P)) / 1e6
    Fm = F.mean((0, 1, 2))
    for kind in ("stress", "grain"):
        fig = frame(k, kind, Fm, vm)
        name = os.path.join(tmp, kind, f"f{k:03d}.png")
        fig.savefig(name, dpi=100, facecolor="white"); plt.close(fig)
        if k == out.positions - 1:
            shutil.copy(name, os.path.join(FIGURES, f"{kind}_3d_final.png"))
    print(k, end=" ", flush=True)
for kind in ("stress", "grain"):
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-framerate", "5", "-i", os.path.join(tmp, kind, "f%03d.png"), "-vf",
                    "tpad=stop_mode=clone:stop_duration=2,scale=1000:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=256[p];[b][p]paletteuse=dither=sierra2_4a",
                    os.path.join(FIGURES, f"{kind}_3d.gif")], check=True)
shutil.rmtree(tmp)
print()
