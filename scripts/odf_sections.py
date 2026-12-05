import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from spectral_output import SpectralOutput, default_output, FIGURES, RESULTS
from texture_tools import VMAX, CMAP, LEVELS, CUBIC, orientation_matrices

plt.rcParams.update({"font.size": 18, "font.family": "DejaVu Sans"})
out = SpectralOutput(sys.argv[1] if len(sys.argv) > 1 else default_output())
B = 2.5


def euler(g):
    Phi = np.degrees(np.arccos(np.clip(g[:, 2, 2], -1, 1)))
    return np.degrees(np.arctan2(g[:, 2, 0], -g[:, 2, 1])) % 360, Phi, np.degrees(np.arctan2(g[:, 0, 2], g[:, 1, 2])) % 360


def odf(R):
    g = orientation_matrices(R)
    E = []
    for S in CUBIC:
        p1, P, p2 = euler(S @ g)
        m = (P <= 90) & (p2 <= 90)
        E.append(np.stack([p1[m], P[m], p2[m]], 1))
    H, _ = np.histogramdd(np.concatenate(E), bins=(int(360 / B), int(90 / B), int(90 / B) + 1),
                          range=((0, 360), (0, 90), (-B / 2, 90 + B / 2)))
    Pc = np.radians(np.arange(0, 90, B))
    dV = np.radians(B) ** 2 * (np.cos(Pc) - np.cos(Pc + np.radians(B)))
    H = H / (H.sum() * dV[None, :, None] / np.pi**2)
    return gaussian_filter(H, 2.0, mode=("wrap", "nearest", "nearest"))


H = odf(out.rotations(out.positions - 1))
fibre = lambda k, phi: H[:, int(phi / B), k].mean()
print(f"<110> fibre: phi2=0 Phi=45 {fibre(0, 45):.2f}, phi2=45 Phi=88.75 {fibre(18, 88.75):.2f}; off-fibre phi2=45 Phi=55 {fibre(18, 55):.2f}")
np.savez_compressed(os.path.join(RESULTS, "odf_final.npz"), odf=H.astype(np.float32), bin_degrees=B)

secs = [0, 15, 30, 45, 60, 75, 90]
p1c = np.arange(0, 360, B) + B / 2; Pc = np.arange(0, 90, B) + B / 2
fig, axs = plt.subplots(2, 4, figsize=(22, 9.5))
for ax, s in zip(axs.ravel(), secs):
    S2 = np.clip(H[:, :, int(round(s / B))].T, 0, VMAX - 1e-6)
    cs = ax.contourf(p1c, Pc, S2, levels=LEVELS, cmap=CMAP, vmin=0, vmax=VMAX)
    ax.contour(p1c, Pc, S2, levels=[1, 2, 3, 4, 5], colors="k", linewidths=0.5, alpha=0.35)
    if s in (0, 90):
        ax.axhline(45, color="k", ls="--", lw=2)
    if s == 45:
        ax.axhline(88.5, color="k", ls="--", lw=3)
    ax.set_xlim(0, 360); ax.set_ylim(90, 0)
    ax.set_xticks([0, 90, 180, 270, 360]); ax.set_yticks([0, 30, 60, 90])
    ax.set_title(f"φ₂ = {s}°", fontsize=20); ax.set_xlabel("φ₁ (°)"); ax.set_ylabel("Φ (°)")
axs[1, 3].axis("off")
fig.suptitle("Orientation distribution function after 37 % compression, φ₂ sections", fontsize=23, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.95))
axs[1, 3].text(0.02, 0.95, "Bunge Euler angles\ncompression axis = sample Z\n\n- - -  ideal <110> fibre", transform=axs[1, 3].transAxes, fontsize=18, va="top")
cax = fig.add_axes([0.775, 0.17, 0.19, 0.035])
cb = fig.colorbar(cs, cax=cax, ticks=range(0, 7), orientation="horizontal"); cb.set_label("multiples of random distribution")
fig.savefig(os.path.join(FIGURES, "odf_sections.png"), dpi=110, facecolor="white")
