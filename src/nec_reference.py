"""Interfaz opcional con NEC-2 (PyNEC) como referencia independiente."""

import numpy as np

from .constants import A_EQ_DEFAULT, F_MHZ

try:
    from PyNEC import nec_context

    HAY_NEC = True
except ImportError:
    nec_context = None
    HAY_NEC = False


def nec_run(strips, a=A_EQ_DEFAULT, feed=1, seg_per_lambda=51, pattern=None, sigma=None):
    """Simula hilos paralelos a x en z=0 mediante NEC-2 (PyNEC).

    Parameters
    ----------
    strips : list of dict
        Lista de elementos con claves 'L' y 'y' en longitudes de onda.
    a : float
        Radio del hilo equivalente (por defecto w/4).
    feed : int
        Índice del elemento alimentado con 1 V en su segmento central.
    seg_per_lambda : int
        Segmentación por longitud de onda.
    pattern : {'xy', 'yz', None}
        Plano del diagrama de radiación a calcular.
    sigma : float or None
        Conductividad de los hilos en S/m (None = conductor perfecto).
    """
    if not HAY_NEC:
        raise RuntimeError(
            "PyNEC no está instalado en este entorno; no es posible ejecutar nec_run."
        )

    ctx = nec_context()
    geo = ctx.get_geometry()
    fs = 1
    for k, s in enumerate(strips):
        nseg = int(round(s["L"] * seg_per_lambda)) | 1  # impar: segmento central exacto
        geo.wire(k + 1, nseg, -s["L"] / 2, s["y"], 0, s["L"] / 2, s["y"], 0, a, 1.0, 1.0)
        if k == feed:
            fs = nseg // 2 + 1
    ctx.geometry_complete(0)
    ctx.gn_card(-1, 0, 0, 0, 0, 0, 0, 0)  # espacio libre
    if sigma:
        ctx.ld_card(5, 0, 0, 0, sigma, 0, 0)  # pérdidas óhmicas
    ctx.fr_card(0, 1, F_MHZ, 0)
    ctx.ex_card(0, feed + 1, fs, 0, 1.0, 0, 0, 0, 0, 0)
    if pattern == "xy":
        ctx.rp_card(0, 1, 361, 0, 5, 0, 0, 90, 0, 0, 1, 0, 0)
    elif pattern == "yz":
        ctx.rp_card(0, 361, 1, 0, 5, 0, 0, -180, 90, 1, 0, 0, 0)
    else:
        ctx.xq_card(0)
    out = {"Zin": ctx.get_input_parameters(0).get_impedance()[0]}
    if pattern:
        out["gain"] = np.array(ctx.get_radiation_pattern(0).get_gain()).ravel()
    return out
