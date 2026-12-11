"""Estudios paramétricos de diseño de la antena Yagi-Uda."""

import numpy as np
import matplotlib.pyplot as plt

from ..constants import A_EQ_DEFAULT, COLOR_MOM, COLOR_NEC, W_DEFAULT
from ..nec_reference import HAY_NEC, nec_run
from ..plotting import save_or_show
from ..strip_array import gain_fb, mom, yagi


def _barrido(valores, constructor, escala=lambda v: 1.0):
    filas = []
    for v in valores:
        g, s = constructor(v), escala(v)
        arr, a, Z = mom(g, w=W_DEFAULT * s)
        Gm, Fm = gain_fb(arr, a)
        fila = [v, Z.real, Z.imag, Gm, Fm]
        if HAY_NEC:
            n = nec_run(g, A_EQ_DEFAULT * s, pattern="xy")
            fila += [n["Zin"].real, n["Zin"].imag, n["gain"][90], n["gain"][90] - n["gain"][270]]
        filas.append(fila)
    return np.array(filas)


def _graficar_barrido(R, xlabel, titulo, output_dir, filename, show=False, x=None):
    x = R[:, 0] if x is None else x
    fig, axs = plt.subplots(1, 3, figsize=(14, 3.8))
    axs[0].plot(x, R[:, 3], "o-", ms=3, color=COLOR_MOM, label="MoM tiras")
    axs[1].plot(x, R[:, 4], "o-", ms=3, color=COLOR_MOM)
    axs[2].plot(x, R[:, 1], "-", color=COLOR_MOM, label="R MoM")
    axs[2].plot(x, R[:, 2], ":", color=COLOR_MOM, label="X MoM")
    if R.shape[1] > 5:
        axs[0].plot(x, R[:, 7], "s--", ms=3, color=COLOR_NEC, label="NEC-2 hilos")
        axs[1].plot(x, R[:, 8], "s--", ms=3, color=COLOR_NEC)
        axs[2].plot(x, R[:, 5], "--", color=COLOR_NEC, label="R NEC")
        axs[2].plot(x, R[:, 6], "-.", color=COLOR_NEC, label="X NEC")
    axs[0].set_ylabel("Ganancia hacia +y (dBi)")
    axs[1].set_ylabel("Frente/espalda (dB)")
    axs[2].set_ylabel("Zin (Ω)")
    axs[2].axhline(0, color="0.6", lw=0.6)
    axs[0].legend(fontsize=8)
    axs[2].legend(fontsize=7, ncol=2)
    for ax in axs:
        ax.set_xlabel(xlabel)
    fig.suptitle(titulo)
    fig.tight_layout()
    save_or_show(fig, output_dir, filename, show=show)


def run_yagi_parametric(output_dir, show=False):
    """Ejecuta los barridos de separación del reflector, frecuencia y número de elementos."""
    print("\n=== ESTUDIOS DE DISEÑO YAGI-UDA ===")

    # 7.1 Separación del reflector (director fijo a 0.20λ)
    R_ref = _barrido(np.arange(0.10, 0.401, 0.025), lambda v: yagi(sr=v))
    _graficar_barrido(
        R_ref,
        "Separación reflector-activo $s_r$/λ",
        "7.1  Efecto de la separación del reflector",
        output_dir,
        "yagi_03_barrido_reflector.png",
        show=show,
    )

    # 7.2 Respuesta en frecuencia
    R_f = _barrido(np.arange(0.90, 1.101, 0.01), lambda f: yagi(scale=f), escala=lambda f: f)
    _graficar_barrido(
        R_f,
        "Frecuencia normalizada f/f0",
        "7.2  Respuesta en frecuencia de la Yagi de 3 elementos",
        output_dir,
        "yagi_04_respuesta_frecuencia.png",
        show=show,
    )

    # 7.3 Número de elementos: directores de 0.43λ separados 0.25λ
    R_n = _barrido(np.arange(0, 7), lambda n: yagi(ndir=int(n), sd=0.25))
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(R_n[:, 0] + 2, R_n[:, 3], "o-", color=COLOR_MOM, label="MoM tiras")
    if R_n.shape[1] > 5:
        ax.plot(R_n[:, 0] + 2, R_n[:, 7], "s--", color=COLOR_NEC, label="NEC-2 hilos")
    ax.set_xlabel("Número total de elementos")
    ax.set_ylabel("Ganancia hacia +y (dBi)")
    ax.legend()
    ax.set_title("7.3  Ganancia frente al número de elementos")
    save_or_show(fig, output_dir, "yagi_05_numero_elementos.png", show=show)

    i = np.argmax(R_ref[:, 3])
    j = np.argmax(R_ref[:, 4])
    k = np.argmax(R_f[:, 4])
    banda = R_f[R_f[:, 4] >= 10, 0]
    print(
        f"7.1  Ganancia máx. {R_ref[i, 3]:.2f} dBi con s_r = {R_ref[i, 0]:.3f}λ;  "
        f"F/B máx. {R_ref[j, 4]:.1f} dB con s_r = {R_ref[j, 0]:.3f}λ"
    )
    print(
        f"7.2  F/B máx. {R_f[k, 4]:.1f} dB en f/f0 = {R_f[k, 0]:.2f};  "
        f"F/B ≥ 10 dB entre f/f0 = {banda.min():.2f} y {banda.max():.2f}"
    )
    print("7.3  Elementos:", "  ".join(f"{int(n) + 2}: {g:.2f} dBi" for n, g in R_n[:, [0, 3]]))
