import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from spectral_output import SpectralOutput, cauchy, default_output, FIGURES, RESULTS

out = SpectralOutput(sys.argv[1] if len(sys.argv) > 1 else default_output())
rows = []
for k in range(out.positions):
    F, P = out.tensors(k)
    Fm, Pm = F.mean((0, 1, 2)), P.mean((0, 1, 2))
    s = cauchy(Fm, Pm)
    rows.append((10 * k, 0.0 - np.log(Fm[0, 0]), -s[0, 0] / 1e6, s[1, 1] / 1e6, s[2, 2] / 1e6, Fm[0, 0], Fm[1, 1], Fm[2, 2]))
rows = np.array(rows)
np.savetxt(os.path.join(RESULTS, "stress_strain.csv"), rows, delimiter=",", fmt="%.6g",
           header="increment,true_strain,true_stress_xx_MPa,stress_yy_MPa,stress_zz_MPa,F_xx,F_yy,F_zz")
print(f"final: strain {rows[-1,1]:.3f}, stress {rows[-1,2]:.1f} MPa, F = {rows[-1,5]:.3f} {rows[-1,6]:.3f} {rows[-1,7]:.3f}")
print(f"largest lateral stress {np.abs(rows[:, 3:5]).max():.2f} MPa")

plt.rcParams.update({"font.size": 19, "axes.linewidth": 1.5})
fig, ax = plt.subplots(figsize=(8.5, 6.2))
ax.plot(rows[:, 1], rows[:, 2], color="#c0392b", lw=3.5)
ax.fill_between(rows[:, 1], 0, rows[:, 2], color="#c0392b", alpha=0.07)
ax.set_xlabel("true compressive strain"); ax.set_ylabel("true compressive stress (MPa)")
ax.set_xlim(0, 0.5); ax.set_ylim(0, 130); ax.grid(alpha=0.3)
ax.annotate("yield ≈ 36 MPa", xy=(0.01, 36), xytext=(0.08, 18), fontsize=17, arrowprops=dict(arrowstyle="->", lw=1.5))
ax.annotate(f"{rows[-1,2]:.0f} MPa at {rows[-1,1]:.2f}", xy=(rows[-1, 1], rows[-1, 2]), xytext=(0.22, 120), fontsize=17,
            arrowprops=dict(arrowstyle="->", lw=1.5))
fig.tight_layout(); fig.savefig(os.path.join(FIGURES, "stress_strain.png"), dpi=150)
