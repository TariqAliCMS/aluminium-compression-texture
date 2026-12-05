import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from spectral_output import SpectralOutput, default_output, FIGURES, RESULTS
from texture_tools import COMPRESSION_FRAME, VMAX, CMAP, LEVELS, family, ipf_xy, fraction_near_axis

plt.rcParams.update({"font.size": 18, "font.family": "DejaVu Sans"})
out = SpectralOutput(sys.argv[1] if len(sys.argv) > 1 else default_output())
ss = np.loadtxt(os.path.join(RESULTS, "stress_strain.csv"), delimiter=",")
last = out.positions - 1
steps = [0, 10, 20, last]
R = {k: out.rotations(k) for k in steps}


def pole_figure(R, h, nb=301, sig=7.0):
    p = np.einsum("nij,kj->nki", R, family(h)).reshape(-1, 3) @ COMPRESSION_FRAME.T
    p[p[:, 2] < 0] *= -1
    f = np.sqrt(1 / (1 + p[:, 2])); X, Y = f * p[:, 0], f * p[:, 1]
    H, _, _ = np.histogram2d(X, Y, bins=nb, range=[[-1, 1], [-1, 1]])
    H = gaussian_filter(H / (len(X) * (2 / nb) ** 2 / np.pi), sig)
    g = np.linspace(-1 + 1 / nb, 1 - 1 / nb, nb)
    G1, G2 = np.meshgrid(g, g, indexing="ij"); H[G1**2 + G2**2 > 1] = np.nan
    return g, H.T


def ipf(R, nb=201, sig=4.0, lim=0.8):
    X, Y = ipf_xy(R[:, 0, :])
    H, xe, _ = np.histogram2d(X, Y, bins=nb, range=[[0, lim], [0, lim]])
    H = gaussian_filter(H / (len(X) * (lim / nb) ** 2 / (4 * np.pi / 48)), sig)
    g = (xe[:-1] + xe[1:]) / 2
    G1, G2 = np.meshgrid(g, g, indexing="ij")
    vz = 1 - (G1**2 + G2**2) / 2; s = np.sqrt(np.clip(1 - vz**2, 0, None)); r = np.hypot(G1, G2) + 1e-12
    vx, vy = G1 / r * s, G2 / r * s
    H[(vy > vx + 1e-9) | (vx > vz + 1e-9)] = np.nan
    return g, H.T


def fill(ax, g, H):
    Hc = np.clip(H, 0, VMAX - 1e-6)
    cs = ax.contourf(g, g, Hc, levels=LEVELS, cmap=CMAP, vmin=0, vmax=VMAX)
    ax.contour(g, g, Hc, levels=[1, 2, 3, 4, 5], colors="k", linewidths=0.5, alpha=0.35)
    return cs


def pf_frame(ax, title):
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color="#222222", lw=2.2)
    ax.annotate("", xy=(1.22, 0), xytext=(1.02, 0), arrowprops=dict(arrowstyle="-|>", color="#444444", lw=1.6))
    ax.annotate("", xy=(0, 1.22), xytext=(0, 1.02), arrowprops=dict(arrowstyle="-|>", color="#444444", lw=1.6))
    ax.text(1.27, 0, "Y", va="center", fontsize=17, color="#444444")
    ax.text(0, 1.27, "Z", ha="center", fontsize=17, color="#444444")
    ax.plot(0, 0, marker="o", ms=9, mfc="white", mec="#222222", mew=2)
    ax.plot(0, 0, marker=".", ms=4, color="#222222")
    ax.set_xlim(-1.08, 1.38); ax.set_ylim(-1.08, 1.38); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=22, pad=4)


def tri_frame(ax, title):
    t = np.linspace(0, 1, 200)
    for v in (np.stack([t, 0 * t, 1 + 0 * t], 1), np.stack([t, t, 1 + 0 * t], 1), np.stack([1 + 0 * t, t, 1 + 0 * t], 1)):
        v = v / np.linalg.norm(v, axis=1)[:, None]; X, Y = ipf_xy(v); ax.plot(X, Y, color="#222222", lw=2.2)
    for lab, v, dx, dy in (("001", (0, 0, 1), -0.02, -0.06), ("101", (1, 0, 1), 0.02, -0.06), ("111", (1, 1, 1), 0.0, 0.03)):
        X, Y = ipf_xy(np.array(v, float) / np.linalg.norm(v)); ax.text(X + dx, Y + dy, lab, ha="center", fontsize=17)
    ax.set_xlim(-0.06, 0.84); ax.set_ylim(-0.2, 0.7); ax.set_aspect("equal"); ax.axis("off")
    ax.text(0.39, -0.17, title, ha="center", fontsize=20, fontweight="bold", color="#333333")


rows = []
for k in steps:
    rows.append([ss[k, 1]] + [fraction_near_axis(R[k], h) for h in ((1, 1, 0), (1, 1, 1), (1, 0, 0))])
    print(f"strain {ss[k,1]:.2f}: <110> {rows[-1][1]:.3f}  <111> {rows[-1][2]:.3f}  <100> {rows[-1][3]:.3f}")
np.savetxt(os.path.join(RESULTS, "compression_axis_fractions.csv"), rows, delimiter=",", fmt="%.4f",
           header="true_strain,within_15deg_of_110,within_15deg_of_111,within_15deg_of_100")

fig = plt.figure(figsize=(20, 13.6))
gs = fig.add_gridspec(2, 12, height_ratios=[1.15, 1], hspace=0.32, wspace=0.3, left=0.02, right=0.9, top=0.88, bottom=0.03)
for i, (h, lab) in enumerate((((1, 1, 1), "{111}"), ((1, 0, 0), "{100}"), ((1, 1, 0), "{110}"))):
    ax = fig.add_subplot(gs[0, 4 * i:4 * i + 4])
    g, H = pole_figure(R[last], h); cs = fill(ax, g, H); pf_frame(ax, f"{lab} pole figure")
for i, k in enumerate(steps):
    ax = fig.add_subplot(gs[1, 3 * i:3 * i + 3])
    g, H = ipf(R[k]); fill(ax, g, H); tri_frame(ax, f"true strain {ss[k,1]:.2f}")
fig.text(0.46, 0.955, "Texture of pure aluminium after 37 % compression", ha="center", fontsize=26, fontweight="bold")
fig.text(0.46, 0.915, "pole figures at the final strain (compression axis = centre ○)", ha="center", fontsize=17, color="#555555")
fig.text(0.46, 0.44, "inverse pole figure of the compression axis: rotation towards <110>", ha="center", fontsize=17, color="#555555")
cax = fig.add_axes([0.925, 0.2, 0.016, 0.55])
cb = fig.colorbar(cs, cax=cax, ticks=range(0, 7)); cb.set_label("multiples of random distribution", fontsize=18)
fig.savefig(os.path.join(FIGURES, "texture_distribution.png"), dpi=130, facecolor="white")
