import itertools, numpy as np
from matplotlib import colors

COMPRESSION_FRAME = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], float)
VMAX = 6.0
CMAP = colors.LinearSegmentedColormap.from_list("texture", [
    (0.0, "#ffffff"), (0.5 / VMAX, "#ffffff"), (1.0 / VMAX, "#c6dbef"), (2.0 / VMAX, "#4292c6"),
    (3.0 / VMAX, "#41ab5d"), (4.0 / VMAX, "#fed976"), (5.0 / VMAX, "#f46d43"), (1.0, "#99000d")])
LEVELS = np.linspace(0, VMAX, 25)
CUBIC = [np.array(P) * s for P in itertools.permutations(np.eye(3)) for s in itertools.product((1, -1), repeat=3)]
CUBIC = np.array([S for S in CUBIC if np.linalg.det(S) > 0])


def family(h):
    v = set()
    for p in itertools.permutations(h):
        for s in itertools.product((1, -1), repeat=3):
            u = np.array(p) * s
            if tuple(-u) not in v:
                v.add(tuple(u))
    v = np.array(sorted(v), float)
    return v / np.linalg.norm(v, axis=1)[:, None]


def orientation_matrices(R):
    return np.transpose(R, (0, 2, 1)) @ COMPRESSION_FRAME.T


def ipf_xy(v):
    v = np.sort(np.abs(v), axis=-1)
    f = np.sqrt(2 / (1 + v[..., 2]))
    return f * v[..., 1], f * v[..., 0]


def fraction_near_axis(R, h, degrees=15):
    d = np.abs(R[:, 0, :])
    return (np.abs(d @ family(h).T).max(1) >= np.cos(np.radians(degrees))).mean()
