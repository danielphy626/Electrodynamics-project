"""Solver MoM generalizado (rooftops en x e y) basado en Mosig (2024)."""

import numpy as np

from .constants import C0, ETA0
from .green_functions import dyn_mom


class MoM:
    """Rooftops en x e y sobre rectángulos planos en z=0.

    Unidades físicas en metros; k0 = 2*pi*freq/C0.
    """

    def __init__(self, rooftops, freq=C0, galerkin=True, tresh=3.5, Zs=0.0):
        r = np.array(rooftops, float)  # columnas: eje(0=x,1=y), xc, yc, d, t
        self.axis = r[:, 0].astype(int)
        self.x, self.y, self.d, self.t = r[:, 1], r[:, 2], r[:, 3], r[:, 4]
        self.k0 = 2 * np.pi * freq / C0
        self.galerkin = galerkin
        self.tresh = tresh
        self.Zs = Zs
        self._Z = None

    @property
    def Z(self):
        """Matriz de impedancias MoM (calculada bajo demanda y cacheada)."""
        if self._Z is None:
            self._Z = self._fill()
        return self._Z

    def _fill(self):
        k, ax = self.k0, self.axis
        X, Y, D, T = k * self.x, k * self.y, k * self.d, k * self.t
        isx = ax == 0
        w = np.where(isx, D, T)
        h = np.where(isx, T, D)
        du = np.where(isx, D / 2, 0.0)
        dv = np.where(isx, 0.0, D / 2)

        def psi(xi, yi, xj, yj):
            return dyn_mom(
                xi[:, None] - xj[None, :],
                yi[:, None] - yj[None, :],
                w[:, None],
                h[:, None],
                w[None, :],
                h[None, :],
                self.galerkin,
                self.tresh,
            )

        Xp, Yp, Xm, Ym = X + du, Y + dv, X - du, Y - dv
        Z = (
            psi(Xp, Yp, Xp, Yp)
            + psi(Xm, Ym, Xm, Ym)
            - psi(Xp, Yp, Xm, Ym)
            - psi(Xm, Ym, Xp, Yp)
        )
        par = ax[:, None] == ax[None, :]  # potencial vector solo si son paralelos
        Z -= np.where(par, psi(X, Y, X, Y) * D[:, None] * D[None, :], 0.0)
        Z[np.diag_indices_from(Z)] += 4j * np.pi * self.Zs / ETA0 * self.d / self.t
        return Z

    def onda_plana(self, theta=0.0, phi=0.0, alpha=0.0, E0=1.0):
        """Vector de excitación de onda plana (ec. 14 / DynamicPlate.m)."""
        pol = np.where(self.axis == 0, np.cos(alpha), np.sin(alpha)) * np.cos(theta)
        fase = self.k0 * (self.x * np.cos(phi) + self.y * np.sin(phi)) * np.sin(theta)
        return 4j * np.pi / ETA0 * self.d * E0 * pol * np.exp(-1j * fase)

    def generador(self, i, V=1.0):
        """Vector de excitación para un generador delta-gap en el rooftop i."""
        e = np.zeros(len(self.x), complex)
        e[i] = 4j * np.pi / ETA0 * V
        return e

    def resolver(self, e):
        """Resuelve el sistema lineal Z * alpha = e."""
        return np.linalg.solve(self.Z, e)


def tira(L, w, N, freq=C0, **kw):
    """Construye un modelo MoM de una tira metálica de longitud L y ancho w."""
    d = L / N
    return MoM([(0, d * m, 0.0, d, w) for m in range(1, N)], freq, **kw)


def placa(A, B, mx, my, freq=C0, **kw):
    """Construye un modelo MoM de una placa rectangular A x B con malla mx x my."""
    a, b = A / mx, B / my
    rx = [(0, a * i, b * (j - 0.5), a, b) for j in range(1, my + 1) for i in range(1, mx)]
    ry = [(1, a * (i - 0.5), b * j, b, a) for j in range(1, my) for i in range(1, mx + 1)]
    m = MoM(rx + ry, freq, **kw)
    m.mx, m.my, m.a, m.b = mx, my, a, b
    return m


def J_placa(m, cur):
    """Densidad de corriente normalizada J/H0 (E0 = 1 V/m): jx[my, mx-1], jy[my-1, mx]."""
    nx = (m.mx - 1) * m.my
    jx = ETA0 * cur[:nx].reshape(m.my, m.mx - 1) / m.b
    jy = ETA0 * cur[nx:].reshape(m.my - 1, m.mx) / m.a
    return jx, jy
