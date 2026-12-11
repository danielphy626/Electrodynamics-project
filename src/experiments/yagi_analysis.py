"""Validación frente a NEC-2 y análisis de la antena Yagi-Uda de 3 elementos."""

import numpy as np
import matplotlib.pyplot as plt

from ..constants import A_EQ_DEFAULT, COLOR_MOM, COLOR_NEC
from ..nec_reference import HAY_NEC, nec_run
from ..plotting import save_or_show
from ..strip_array import gain_fb, mom, yagi


def _resonancia(l, Z):
    i = np.where(np.diff(np.sign(Z.imag)))[0][0]
    return l[i] - Z.imag[i] * (l[i + 1] - l[i]) / (Z.imag[i + 1] - Z.imag[i])


def run_yagi_analysis(output_dir, show=False):
    """Ejecuta la validación de dipolo y el análisis completo de la Yagi-Uda de 3 elementos."""
    print(f"\n=== PARTE 2: VALIDACIÓN Y YAGI-UDA DE 3 ELEMENTOS (NEC-2 disponible: {HAY_NEC}) ===")

    # Validación 2: dipolo de tira cerca de resonancia vs NEC-2
    ls5 = np.arange(0.44, 0.521, 0.02)
    Zm = np.array([mom([dict(L=l, y=0)])[2] for l in ls5])
    Zn = np.array([nec_run([dict(L=l, y=0)], feed=0)["Zin"] for l in ls5]) if HAY_NEC else None

    print(" l/λ     MoM tiras (Ω)       NEC-2 hilos (Ω)")
    for k, l in enumerate(ls5):
        nec = f"{Zn[k].real:6.1f} {Zn[k].imag:+6.1f}j" if HAY_NEC else "   --"
        print(f"{l:.2f}   {Zm[k].real:6.1f} {Zm[k].imag:+6.1f}j     {nec}")

    print(
        f"\nResonancia: MoM {_resonancia(ls5, Zm):.3f} λ"
        + (f",  NEC-2 {_resonancia(ls5, Zn):.3f} λ" if HAY_NEC else "")
    )

    if HAY_NEC:
        print("\nConvergencia de NEC-2 con la segmentación (Yagi de 3 elementos):")
        for spl in (31, 51, 81):
            z = nec_run(yagi(), seg_per_lambda=spl)["Zin"]
            print(f"  {spl} segmentos/λ   Δ/a = {1 / spl / A_EQ_DEFAULT:4.1f}   Zin = {z.real:5.1f} {z.imag:+5.1f}j Ω")

    # Yagi-Uda de 3 elementos
    y3 = yagi()
    arr3, a3, Z3 = mom(y3)
    G3, FB3 = gain_fb(arr3, a3)
    Pin3 = 0.5 * np.real(np.conj(a3[arr3.feed_index(1)]))
    print(
        f"\nMoM : Zin = {Z3.real:.1f} {Z3.imag:+.1f}j Ω   ganancia = {G3:.2f} dBi   "
        f"F/B = {FB3:.1f} dB   Prad/Pin = {arr3.radiated_power(a3) / Pin3:.5f}"
    )

    n_xy = n_yz = None
    if HAY_NEC:
        n_xy = nec_run(y3, A_EQ_DEFAULT, pattern="xy")
        n_yz = nec_run(y3, A_EQ_DEFAULT, pattern="yz")
        print(
            f"NEC : Zin = {n_xy['Zin'].real:.1f} {n_xy['Zin'].imag:+.1f}j Ω   "
            f"ganancia = {n_xy['gain'][90]:.2f} dBi   F/B = {n_xy['gain'][90] - n_xy['gain'][270]:.1f} dB"
        )

    # 6.1 Corrientes en los elementos
    fig, ax = plt.subplots(figsize=(8, 4))
    for k, nombre in enumerate(["Reflector", "Activo", "Director"]):
        idx = [i for i, r in enumerate(arr3.rt) if r[0] == k]
        ax.plot([arr3.rt[i][1] for i in idx], 1e3 * np.abs(a3[idx]), "o-", ms=3, label=f"{nombre} (L = {y3[k]['L']:.2f}λ)")
    ax.set_xlabel("Posición a lo largo del elemento x/λ")
    ax.set_ylabel("|I| (mA) con V = 1 V")
    ax.legend()
    ax.set_title("Corriente en los elementos de la Yagi")
    save_or_show(fig, output_dir, "yagi_01_corrientes_3el.png", show=show)

    for k, nombre in enumerate(["Reflector", "Activo", "Director"]):
        i = arr3.feed_index(k)
        print(f"{nombre:9s}: I centro = {1e3 * abs(a3[i]):5.1f} mA, fase = {np.degrees(np.angle(a3[i])):7.1f}°")

    # 6.2 Diagramas de radiación
    phi = np.deg2rad(np.arange(361))
    D_xy = arr3.directivity_dBi(a3, np.full(361, np.pi / 2), phi)
    th = np.deg2rad(np.arange(-180, 181))
    D_yz = arr3.directivity_dBi(a3, np.abs(th), np.where(th >= 0, np.pi / 2, 3 * np.pi / 2))

    fig, axs = plt.subplots(1, 2, subplot_kw=dict(projection="polar"), figsize=(11, 5))
    paneles = (
        (axs[0], D_xy, phi, "xy", ["+x", "+y", "−x", "−y"], "Plano E (xy)"),
        (axs[1], D_yz, np.pi / 2 - th, "yz", ["+y", "+z", "−y", "−z"], "Plano H (yz)"),
    )
    for ax, Dm, ang, plano, etiquetas, titulo in paneles:
        ax.plot(ang, np.clip(Dm, -30, None), color=COLOR_MOM, label="MoM tiras")
        if HAY_NEC:
            gn = n_xy["gain"] if plano == "xy" else n_yz["gain"]
            ax.plot(ang, np.clip(gn, -30, None), "--", color=COLOR_NEC, label="NEC-2 hilos")
        ax.set_rlim(-30, 12)
        ax.set_title(titulo)
        ax.set_xticks(np.deg2rad([0, 90, 180, 270]))
        ax.set_xticklabels(etiquetas)
    axs[0].legend(loc="lower left", bbox_to_anchor=(-0.2, -0.15))
    fig.suptitle("Diagrama de radiación (dBi); directores hacia +y")
    fig.tight_layout()
    save_or_show(fig, output_dir, "yagi_02_diagrama_radiacion.png", show=show)
