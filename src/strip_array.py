"""Solver especializado para arreglos de tiras paralelas (Yagi-Uda) y campo lejano."""

import numpy as np

from .constants import CELL_DEFAULT, ETA0, W_DEFAULT
from .green_functions import psi_dyn

_TRAPEZOID = getattr(np, "trapezoid", None) or np.trapz


class StripArray:
    """Arreglo de tiras metálicas paralelas al eje x en z=0.

    Todas las longitudes están normalizadas en longitudes de onda (λ = 1, k0 = 2π).
    """

    def __init__(self, strips, w, tresh=3.5, galerkin=True, Zs=0.0):
        self.strips = strips
        self.w = w
        self.tresh = tresh
        self.galerkin = galerkin
        self.Zs = Zs
        self.k0 = 2 * np.pi
        self.rt = []  # rooftops: (strip_id, x_centro, y, d)
        for s_id, s in enumerate(strips):
            d = s["L"] / s["N"]
            for m in range(1, s["N"]):
                self.rt.append((s_id, -s["L"] / 2 + d * m, s["y"], d))
        self.n = len(self.rt)
        self.Z = None

    def matrix(self):
        """Llena la matriz de impedancias MoM (escalar - vector + Leontovich)."""
        k0, G, T = self.k0, self.galerkin, self.tresh
        t = k0 * self.w
        Z = np.zeros((self.n, self.n), complex)
        for i, (_, xi, yi, di) in enumerate(self.rt):
            Xi, Yi, Di = k0 * xi, k0 * yi, k0 * di
            for j, (_, xj, yj, dj) in enumerate(self.rt):
                Xj, Yj, Dj = k0 * xj, k0 * yj, k0 * dj
                pp = psi_dyn(Xi + Di / 2, Yi, Di, t, Xj + Dj / 2, Yj, Dj, t, T, G)
                mm = psi_dyn(Xi - Di / 2, Yi, Di, t, Xj - Dj / 2, Yj, Dj, t, T, G)
                pm = psi_dyn(Xi + Di / 2, Yi, Di, t, Xj - Dj / 2, Yj, Dj, t, T, G)
                mp = psi_dyn(Xi - Di / 2, Yi, Di, t, Xj + Dj / 2, Yj, Dj, t, T, G)
                zA = psi_dyn(Xi, Yi, Di, t, Xj, Yj, Dj, t, T, G)
                Z[i, j] = (pp + mm - pm - mp) - zA * Di * Dj
            if self.Zs:
                Z[i, i] += 1j * (self.Zs / 30.0) * di / self.w
        self.Z = Z
        return Z

    def feed_index(self, strip_id):
        """Índice del rooftop central de la tira strip_id."""
        idx = [i for i, r in enumerate(self.rt) if r[0] == strip_id]
        return idx[len(idx) // 2]

    def solve_gap(self, strip_id, V=1.0):
        """Resuelve un generador concentrado de V voltios en el centro de strip_id."""
        if self.Z is None:
            self.matrix()
        e = np.zeros(self.n, complex)
        I = self.feed_index(strip_id)
        e[I] = (4j * np.pi / ETA0) * V
        a = np.linalg.solve(self.Z, e)
        return a, V / a[I]

    def far_field(self, a, theta, phi):
        """Magnitud del campo lejano |r * E| en la dirección (theta, phi)."""
        k0 = self.k0
        th, ph = np.broadcast_arrays(theta, phi)
        ux, uy = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph)
        M = np.zeros(th.shape, complex)
        for (_, x, y, d), ai in zip(self.rt, a):
            M += ai * d * np.exp(1j * k0 * (ux * x + uy * y))
        return ETA0 * k0 / (4 * np.pi) * np.abs(M) * np.sqrt(np.clip(1 - ux**2, 0, None))

    def radiated_power(self, a, nth=181, nph=360):
        """Potencia total radiada integrando la densidad de potencia sobre la esfera."""
        th = np.linspace(0, np.pi, nth)
        ph = np.linspace(0, 2 * np.pi, nph, endpoint=False)
        TH, PH = np.meshgrid(th, ph, indexing="ij")
        U = self.far_field(a, TH, PH) ** 2 / (2 * ETA0)
        return _TRAPEZOID((U * np.sin(TH)).sum(axis=1) * (2 * np.pi / nph), th)

    def directivity_dBi(self, a, theta, phi):
        """Directividad en dBi en la dirección (theta, phi)."""
        U = self.far_field(a, np.asarray(theta), np.asarray(phi)) ** 2 / (2 * ETA0)
        return 10 * np.log10(np.maximum(4 * np.pi * U / self.radiated_power(a), 1e-12))


def make(strips, cell=CELL_DEFAULT):
    """Discretiza cada tira con un número par de celdas (rooftop central exacto)."""
    return [
        dict(L=s["L"], y=s["y"], N=max(2, int(round(s["L"] / cell / 2)) * 2))
        for s in strips
    ]


def yagi(sr=0.25, sd=0.20, Lr=0.50, Ld=0.47, Ldir=0.43, ndir=1, scale=1.0):
    """Genera la geometría de una antena Yagi-Uda con reflector, activo y ndir directores."""
    s = [dict(L=Lr, y=-sr), dict(L=Ld, y=0.0)] + [
        dict(L=Ldir, y=sd * (k + 1)) for k in range(ndir)
    ]
    return [dict(L=e["L"] * scale, y=e["y"] * scale) for e in s]


def mom(strips, Zs=0.0, galerkin=True, w=W_DEFAULT):
    """Crea un StripArray y resuelve la excitación en el elemento activo."""
    arr = StripArray(make(strips), w=w, galerkin=galerkin, Zs=Zs)
    a, Z = arr.solve_gap(1 if len(strips) > 1 else 0)
    return arr, a, Z


def gain_fb(arr, a):
    """Retorna directividad hacia +y (dBi) y relación frente/espalda (dB)."""
    D = arr.directivity_dBi(
        a, np.array([np.pi / 2, np.pi / 2]), np.deg2rad([90.0, 270.0])
    )
    return D[0], D[0] - D[1]
