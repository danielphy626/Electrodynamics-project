"""Funciones de Green discretas (estáticas y dinámicas) para celdas rectangulares.

Incluye:
- Primitivas analíticas dobles de la Parte 1 de Harrington/Mosig (Tabla 1, ecs. 11-18).
- Aproximación dinámica DynMoM de la Parte 2 (Mosig 2024, ecs. 19-20).
- Implementación por cuadratura de Gauss-Legendre 4x4 usada originalmente en StripArray.
"""

import numpy as np

# Nodos y pesos de Gauss-Legendre 4x4 para la integración numérica en psi_stat
_GX4, _GW4 = np.polynomial.legendre.leggauss(4)


def _asinh_term(coef, num, den):
    """Evalúa coef * arcsinh(num / sqrt(den)) de forma segura cuando den <= 0."""
    safe = np.where(den > 0, den, 1.0)
    return np.where(den > 0, coef * np.arcsinh(num / np.sqrt(safe)), 0.0)


def primitivas(u, v, h):
    """Tabla 1 (Parte 1): primitivas dobles de 1/R, u/R, v/R y u*v/R."""
    R = np.sqrt(u * u + v * v + h * h)
    F1 = _asinh_term(u, v, u * u + h * h) + _asinh_term(v, u, v * v + h * h)
    if h != 0:
        F1 = F1 - h * np.arctan(u * v / (h * R))
    Fu = 0.5 * (v * R + _asinh_term(u * u + h * h, v, u * u + h * h))
    Fv = 0.5 * (u * R + _asinh_term(v * v + h * h, u, v * v + h * h))
    Fuv = R**3 / 3.0
    return F1, Fu, Fv, Fuv


def discr_gf(X, Y, a, b, h=0.0):
    """Gamma (point matching), ec. (17) Parte 1: 1/R promediado sobre la celda base a x b."""
    tot = 0.0
    for su, u in ((1, X + a / 2), (-1, X - a / 2)):
        for sv, v in ((1, Y + b / 2), (-1, Y - b / 2)):
            tot = tot + su * sv * primitivas(u, v, h)[0]
    return tot / (a * b)


def tramos_correlacion(X, at, ab):
    """Correlación de dos pulsos (anchos at, ab) con centros separados X.

    Retorna tramos (u0, u1, c0, c1) donde el peso es c0 + c1*u.
    Cuando at == ab corresponde a la función Lambda de la ec. (13).
    """
    s, d = (at + ab) / 2, np.abs(at - ab) / 2
    return [
        (X - s, X - d, s - X, 1.0),
        (X - d, X + d, np.minimum(at, ab), 0.0),
        (X + d, X + s, s + X, -1.0),
    ]


def av_discr_gf(X, Y, at, bt, ab, bb, h=0.0):
    """Psi (Galerkin) analítico, ecs. (11)-(13) Parte 1, generalizado a distinto tamaño."""
    tot = 0.0
    for u0, u1, cu0, cu1 in tramos_correlacion(X, at, ab):
        for v0, v1, cv0, cv1 in tramos_correlacion(Y, bt, bb):
            for su, u in ((1, u1), (-1, u0)):
                for sv, v in ((1, v1), (-1, v0)):
                    F1, Fu, Fv, Fuv = primitivas(u, v, h)
                    tot = tot + su * sv * (
                        cu0 * cv0 * F1
                        + cu1 * cv0 * Fu
                        + cu0 * cv1 * Fv
                        + cu1 * cv1 * Fuv
                    )
    return tot / (at * bt * ab * bb)


def dyn_mom(X, Y, at, bt, ab, bb, galerkin=True, tresh=3.5):
    """DynMoM vectorizado: ec. (20) en campo lejano y ec. (19) en campo cercano.

    Todas las coordenadas y tamaños deben estar normalizados por k0.
    """
    X, Y, at, bt, ab, bb = np.broadcast_arrays(
        *[np.asarray(q, float) for q in (X, Y, at, bt, ab, bb)]
    )
    r = np.hypot(X, Y)
    size = np.maximum.reduce([at, bt, ab, bb])
    far = r > tresh * size
    out = np.empty(r.shape, complex)
    out[far] = np.exp(-1j * r[far]) / r[far]

    near = ~far
    if near.any():
        if galerkin:
            st = av_discr_gf(
                X[near], Y[near], at[near], bt[near], ab[near], bb[near]
            )
        else:
            st = discr_gf(X[near], Y[near], ab[near], bb[near])
        rn = r[near]
        same = rn < 1e-9
        corr = np.where(
            same, -1j, (np.exp(-1j * rn) - 1) / np.where(same, 1.0, rn)
        )
        out[near] = st + corr
    return out


def rect_int_inv_r(x0, y0, z0, xc, yc, dx, dy):
    """Integral analítica de 1/R sobre el rectángulo (xc, yc, dx, dy) en z=0."""
    z = abs(z0) + 1e-12
    tot = 0.0
    for su, u in ((1, xc + dx / 2 - x0), (-1, xc - dx / 2 - x0)):
        for sv, v in ((1, yc + dy / 2 - y0), (-1, yc - dy / 2 - y0)):
            R = np.sqrt(u * u + v * v + z * z)
            F = (
                u * np.arcsinh(v / np.sqrt(u * u + z * z))
                + v * np.arcsinh(u / np.sqrt(v * v + z * z))
                - z * np.arctan2(u * v, z * R)
            )
            tot += su * sv * F
    return tot


def psi_stat(xt, yt, dxt, dyt, xb, yb, dxb, dyb, galerkin):
    """Promedio de 1/R entre celda de prueba (t) y base (b) con cuadratura 4x4."""
    area_b = dxb * dyb
    if not galerkin:
        return rect_int_inv_r(xt, yt, 0, xb, yb, dxb, dyb) / area_b
    s = 0.0
    for gi, wi in zip(_GX4, _GW4):
        for gj, wj in zip(_GX4, _GW4):
            s += wi * wj * rect_int_inv_r(
                xt + gi * dxt / 2, yt + gj * dyt / 2, 0, xb, yb, dxb, dyb
            )
    return s / 4 / area_b


def psi_dyn(xt, yt, dxt, dyt, xb, yb, dxb, dyb, tresh, galerkin):
    """DynMoM escalar usado en StripArray: ec. (20) lejos, ec. (19) cerca."""
    r = np.hypot(xt - xb, yt - yb)
    if r > tresh * max(dxt, dyt, dxb, dyb):
        return np.exp(-1j * r) / r
    corr = -1j if r < 1e-12 else (np.exp(-1j * r) - 1) / r
    return psi_stat(xt, yt, dxt, dyt, xb, yb, dxb, dyb, galerkin) + corr
