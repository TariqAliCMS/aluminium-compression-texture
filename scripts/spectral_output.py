import os, struct, numpy as np

COL_GRAIN = 4
COL_QUATERNION = slice(6, 10)
COL_F = slice(14, 23)
COL_P = slice(41, 50)


class SpectralOutput:
    def __init__(self, path):
        self.path = path
        raw = open(path, "rb").read(4096)
        self.offset = raw.index(b"eoh") + 7
        self.grid = self._header("grid:", 3, "i")
        self.scalars = self._header("materialpoint_sizeResults:", 1, "i")[0]
        self.cells = int(np.prod(self.grid))
        size = self.cells * self.scalars
        self.data = np.memmap(path, dtype="<f8", mode="r", offset=self.offset)
        self.positions = self.data.size // size
        self.size = size

    def _header(self, key, count, kind):
        pos = 0
        with open(self.path, "rb") as f:
            while pos < self.offset:
                f.seek(pos)
                length = struct.unpack("i", f.read(4))[0]
                name = f.read(len(key)).decode(errors="ignore")
                if name == key:
                    return list(struct.unpack(kind * count, f.read({"i": 4, "d": 8}[kind] * count)))
                pos += 8 + length
        raise KeyError(key)

    def position(self, k):
        n = self.grid
        return np.asarray(self.data[k * self.size:(k + 1) * self.size]).reshape(n[2], n[1], n[0], self.scalars)

    def grain(self, k=0):
        return self.position(k)[..., COL_GRAIN].astype(int)

    def tensors(self, k):
        a = self.position(k)
        F = a[..., COL_F].reshape(a.shape[:3] + (3, 3)).swapaxes(-1, -2)
        P = a[..., COL_P].reshape(a.shape[:3] + (3, 3)).swapaxes(-1, -2)
        return F, P

    def rotations(self, k):
        w, x, y, z = np.moveaxis(self.position(k)[..., COL_QUATERNION].reshape(-1, 4), 1, 0)
        return np.stack([np.stack([1 - 2 * (y*y + z*z), 2 * (x*y - w*z), 2 * (x*z + w*y)], 1),
                         np.stack([2 * (x*y + w*z), 1 - 2 * (x*x + z*z), 2 * (y*z - w*x)], 1),
                         np.stack([2 * (x*z - w*y), 2 * (y*z + w*x), 1 - 2 * (x*x + y*y)], 1)], 1)


def cauchy(F, P):
    return np.einsum("...ij,...kj->...ik", P, F) / np.linalg.det(F)[..., None, None]


def von_mises(s):
    d = s - np.trace(s, axis1=-2, axis2=-1)[..., None, None] / 3 * np.eye(3)
    return np.sqrt(1.5 * (d * d).sum((-2, -1)))


def default_output():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    return os.path.join(root, "simulation", "20_grains_compressionX.spectralOut")


ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
FIGURES = os.path.join(ROOT, "figures")
RESULTS = os.path.join(ROOT, "results")
