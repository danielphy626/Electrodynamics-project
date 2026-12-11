"""Extensión: pérdidas óhmicas mediante la condición de impedancia superficial de Leontovich."""

import numpy as np
import matplotlib.pyplot as plt

from ..constants import COLOR_MOM, COLOR_NEC, F_MHZ, MU0
from ..nec_reference import HAY_NEC, nec_run
from ..plotting import save_or_show
from ..strip_array import mom, yagi


def rs_cobre(freq_hz):
    """Resistencia superficial del cobre (Ω/cuadrado) a la frecuencia freq_hz."""
    return np.sqrt(np.pi * freq_hz * MU0 / 5.8e7)


def eficiencia_radiacion(strips, Rs):
    """Eficiencia de radiación η = Prad / Pin con Zs = Rs(1 + j)."""
    arr, a, _ = mom(strips, Zs=Rs * (1 + 1j))
    Pin = 0.5 * np.real(np.conj(a[arr.feed_index(1 if len(strips) > 1 else 0)]))
    return arr.radiated_power(a) / Pin


def run_leontovich_losses(output_dir, show=False):
    """Evalúa y grafica la eficiencia de radiación frente a Rs (Leontovich)."""
    print("\n=== EXTENSIÓN: PÉRDIDAS CON CONDICIÓN DE LEONTOVICH ===")
    f0 = F_MHZ * 1e6
    print(
        f"Rs del cobre: {1e3 * rs_cobre(f0):.2f} mΩ a {f0 / 1e6:.0f} MHz,  "
        f"{1e3 * rs_cobre(1e9):.2f} mΩ a 1 GHz,  {1e3 * rs_cobre(10e9):.1f} mΩ a 10 GHz"
    )

    y3 = yagi()
    Rs = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0])
    casos = {"Yagi 3 elementos": y3, "Dipolo 0,47λ": [dict(L=0.47, y=0)]}
    eff = {nombre: np.array([eficiencia_radiacion(g, r) for r in Rs]) for nombre, g in casos.items()}

    eff_nec = None
    if HAY_NEC:
        G0 = nec_run(y3, pattern="xy")["gain"][90]
        eff_nec = np.array([
            10 ** ((nec_run(y3, pattern="xy", sigma=np.pi * f0 * MU0 / r**2)["gain"][90] - G0) / 10)
            if r <= 1
            else np.nan
            for r in Rs
        ])

    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    for (nombre, e), c in zip(eff.items(), (COLOR_MOM, "#2a9d8f")):
        ax.semilogx(Rs, 100 * e, "o-", color=c, label=f"{nombre} (MoM, Leontovich)")
    if HAY_NEC:
        ax.semilogx(Rs, 100 * eff_nec, "s--", color=COLOR_NEC, label="Yagi 3 elementos (NEC-2, hilo con σ)")
    for f, txt in ((f0, "Cu 300 MHz"), (10e9, "Cu 10 GHz")):
        ax.axvline(rs_cobre(f), color="gray", ls=":", lw=0.8)
        ax.text(rs_cobre(f) * 1.08, 48, txt, rotation=90, fontsize=8, color="gray", va="bottom")
    ax.set_xlabel("Rs (Ω por cuadrado)")
    ax.set_ylabel("Eficiencia de radiación (%)")
    ax.set_ylim(20, 101)
    ax.legend(fontsize=8, loc="lower left")
    ax.set_title("Pérdidas con la condición de Leontovich")
    save_or_show(fig, output_dir, "yagi_06_perdidas_leontovich.png", show=show)

    print("  Rs (Ω)    η Yagi MoM   η dipolo MoM" + ("   η Yagi NEC" if HAY_NEC else ""))
    for k, r in enumerate(Rs):
        print(
            f"  {r:6.3f}    {100 * eff['Yagi 3 elementos'][k]:7.2f} %   {100 * eff['Dipolo 0,47λ'][k]:7.2f} %"
            + (f"     {100 * eff_nec[k]:7.2f} %" if HAY_NEC and r <= 1 else "")
        )
