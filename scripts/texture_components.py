import os, sys, numpy as np
from spectral_output import SpectralOutput, default_output, RESULTS
from texture_tools import CUBIC

out = SpectralOutput(sys.argv[1] if len(sys.argv) > 1 else default_output())
SAMPLE = np.array([np.eye(3), np.diag([1, -1, -1]), np.diag([-1, 1, -1]), np.diag([-1, -1, 1])])
FRAMES = {"y": np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float), "z": np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]], float)}


def ideal(n, u):
    n = np.array(n, float) / np.linalg.norm(n); u = np.array(u, float) / np.linalg.norm(u)
    return np.column_stack([u, np.cross(n, u), n])


COMPONENTS = {
    "Cube {001}<100>": ideal((0, 0, 1), (1, 0, 0)),
    "Rotated cube {001}<110>": ideal((0, 0, 1), (1, 1, 0)),
    "Goss {110}<001>": ideal((1, 1, 0), (0, 0, 1)),
    "Rotated Goss {110}<110>": ideal((1, 1, 0), (1, -1, 0)),
    "Brass {110}<112>": ideal((1, 1, 0), (1, -1, 2)),
    "Copper {112}<111>": ideal((1, 1, 2), (1, 1, -1)),
    "S {123}<634>": ideal((1, 2, 3), (6, 3, -4)),
    "{111}<110>": ideal((1, 1, 1), (1, -1, 0)),
}


def frame(R, rd):
    return np.transpose(R, (0, 2, 1)) @ FRAMES[rd].T


def fraction(g, gi, tol=15.0):
    best = np.full(len(g), 180.0)
    for M in SAMPLE:
        tr = np.einsum("sij,nji->ns", CUBIC, g @ (gi @ M).T)
        best = np.minimum(best, np.degrees(np.arccos(np.clip((tr.max(1) - 1) / 2, -1, 1))))
    return (best <= tol).mean()


rng = np.random.default_rng(1)
q = rng.normal(size=(200000, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
w, x, y, z = q.T
random = np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)], 1),
                   np.stack([2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)], 1),
                   np.stack([2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)], 1)], 1)
R0 = out.rotations(0)[::4]; R1 = out.rotations(out.positions - 1)[::4]
lines = ["component,random_pct,initial_pct,final_RD_y_pct,final_RD_z_pct"]
print(f"{'component (ND = compression axis)':28s} {'random':>7s} {'initial':>8s} {'RD=y':>7s} {'RD=z':>7s}")
for name, gi in COMPONENTS.items():
    v = [fraction(frame(random, "y"), gi), fraction(frame(R0, "y"), gi), fraction(frame(R1, "y"), gi), fraction(frame(R1, "z"), gi)]
    lines.append(f"\"{name}\"," + ",".join(f"{100*a:.2f}" for a in v))
    print(f"{name:28s} " + " ".join(f"{100*a:6.1f}%" for a in v))
open(os.path.join(RESULTS, "texture_components.csv"), "w").write("\n".join(lines) + "\n")
