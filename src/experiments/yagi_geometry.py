"""Diagrama esquemático de la antena Yagi-Uda de 3 tiras y detalle rooftop."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch, Polygon, Rectangle

from ..plotting import save_or_show


def dibujar_yagi(
    output_dir,
    Lr=0.50,
    Ld=0.47,
    Ldir=0.43,
    sr=0.25,
    sd=0.20,
    w=0.01,
    cell=0.0125,
    show=False,
):
    """Genera (a) planta a escala de la Yagi de 3 tiras y (b) detalle de celdas/rooftops."""
    els = [
        ("Reflector", Lr, -sr, "#2a9d8f"),
        ("Activo", Ld, 0.0, "#e76f51"),
        ("Director", Ldir, sd, "#264653"),
    ]
    fig, (ax, az) = plt.subplots(
        1, 2, figsize=(12.5, 5.4), gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.08)
    )
    for a_ in (ax, az):
        a_.set_aspect("equal")
        a_.grid(False)
        for lado in ("top", "right"):
            a_.spines[lado].set_visible(False)

    # (a) vista en planta
    ax.plot([0, 0], [-sr - 0.06, sd + 0.05], color="0.7", lw=0.8, ls=(0, (4, 3)), zorder=0)
    for nombre, L, y, c in els:
        ax.add_patch(Rectangle((-L / 2, y - w / 2), L, w, color=c, zorder=3))
        yc = y + 0.04
        ax.annotate(
            "",
            (-L / 2, yc),
            (L / 2, yc),
            arrowprops=dict(arrowstyle="<|-|>", color=c, lw=0.9, mutation_scale=7, shrinkA=0, shrinkB=0),
        )
        for xe in (-L / 2, L / 2):
            ax.plot([xe, xe], [y + w / 2 + 0.004, yc + 0.008], color=c, lw=0.6)
        ax.text(
            0,
            yc + 0.009,
            f"{nombre}   $L$ = {L:.2f}λ",
            color=c,
            ha="center",
            va="bottom",
            fontsize=10,
            bbox=dict(fc="white", ec="none", pad=1),
        )
    xs = -max(Lr, Ld, Ldir) / 2 - 0.06
    for y0, y1, txt in ((-sr, 0.0, f"$s_r$ = {sr:.2f}λ"), (0.0, sd, f"$s_d$ = {sd:.2f}λ")):
        ax.annotate(
            "",
            (xs, y0),
            (xs, y1),
            arrowprops=dict(arrowstyle="<|-|>", color="0.35", lw=0.9, mutation_scale=7, shrinkA=0, shrinkB=0),
        )
        ax.text(xs - 0.012, (y0 + y1) / 2, txt, rotation=90, ha="right", va="center", fontsize=10, color="0.25")
    for _, L, y, _ in els:
        ax.plot([xs - 0.006, -L / 2 - 0.006], [y, y], color="0.6", lw=0.5, ls=":")
    gap = 0.008
    ax.add_patch(Rectangle((-gap / 2, -w), gap, 2 * w, color="white", zorder=4))
    ax.plot(0, 0, marker="o", ms=7, mfc="#ffd166", mec="k", mew=0.8, zorder=5)
    ax.annotate(
        "generador $V$",
        (0.004, -0.006),
        (0.01, -0.085),
        fontsize=10,
        ha="left",
        arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7, shrinkB=4),
    )
    ax.annotate(
        "",
        (0, sd + 0.20),
        (0, sd + 0.075),
        arrowprops=dict(arrowstyle="-|>", color="#264653", lw=2.2, mutation_scale=16),
    )
    ax.text(0.015, sd + 0.15, "haz principal (+y)", fontsize=10, color="#264653", va="center")
    zx, zy = 0.055, 0.03
    ax.add_patch(Rectangle((-zx, -zy), 2 * zx, 2 * zy, fill=False, ec="0.3", lw=0.8, ls="--", zorder=6))
    ax.set_xlim(xs - 0.07, 0.36)
    ax.set_ylim(-sr - 0.08, sd + 0.23)
    ax.set_xlabel("x / λ")
    ax.set_ylabel("y / λ")
    ax.set_title("(a) Yagi-Uda de 3 tiras metálicas, plano z = 0 (a escala)", loc="left", fontsize=11)

    # (b) detalle de la discretización
    N = max(2, int(round(Ld / cell / 2)) * 2)
    d = Ld / N
    k = 4
    bordes = d * np.arange(-k, k + 1)
    az.add_patch(Rectangle((bordes[0], -w / 2), bordes[-1] - bordes[0], w, color="#e76f51", alpha=0.25, lw=0))
    for xb in bordes:
        az.plot([xb, xb], [-w / 2, w / 2], color="#e76f51", lw=0.8)
    az.plot([bordes[0], bordes[-1]], [w / 2, w / 2], color="#e76f51", lw=0.8)
    az.plot([bordes[0], bordes[-1]], [-w / 2, -w / 2], color="#e76f51", lw=0.8)
    h = 0.9 * d
    for xc in bordes[1:-1]:
        central = abs(xc) < 1e-12
        az.add_patch(
            Polygon(
                [(xc - d, w / 2), (xc, w / 2 + h), (xc + d, w / 2)],
                closed=True,
                fc="#e76f51" if central else "none",
                alpha=0.35 if central else 1,
                ec="#e76f51" if central else "0.55",
                lw=1.4 if central else 0.8,
                zorder=3,
            )
        )
    az.text(0, w / 2 + h + 0.0015, "rooftop $f_I$", ha="center", va="bottom", fontsize=10, color="#b8472e")
    az.plot([0, 0], [-w / 2 - 0.003, w / 2 + 0.003], color="k", lw=2.0, zorder=5)
    az.annotate(
        "generador $V$ en la arista común\n($e_I = 4\\pi jV/\\eta_0$)",
        (0, -w / 2 - 0.003),
        (-0.5 * d - 0.02, -w / 2 - 0.01),
        ha="center",
        va="top",
        fontsize=9.5,
        arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7),
    )
    yd = -w / 2 - 0.007
    az.annotate(
        "",
        (d, yd),
        (2 * d, yd),
        arrowprops=dict(arrowstyle="<|-|>", color="0.3", lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0),
    )
    az.text(1.5 * d, yd - 0.002, f"          $d = L/N$≈ λ/{1 / d:.0f}", ha="center", va="top", fontsize=9.5)
    xw = bordes[-1] + 0.004
    az.annotate(
        "",
        (xw, -w / 2),
        (xw, w / 2),
        arrowprops=dict(arrowstyle="<|-|>", color="0.3", lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0),
    )
    az.text(xw - 0.002, 0, f"$w$ = {w:.2f}λ", ha="left", va="center", fontsize=9.5)
    az.set_xlim(bordes[0] - 0.004, bordes[-1] - 0.002)
    az.set_ylim(-w / 2 - 0.03, w / 2 + h + 0.012)
    az.set_yticks([])
    az.spines["left"].set_visible(False)
    az.set_xlabel("x / λ")
    az.set_title(f"(b) Detalle: celdas y rooftops del activo (N = {N})", loc="left", fontsize=11)

    for (xa, ya), (xb_, yb_) in (
        ((zx, zy), (bordes[0] - 0.004, w / 2 + h + 0.012)),
        ((zx, -zy), (bordes[0] - 0.004, -w / 2 - 0.04)),
    ):
        fig.add_artist(
            ConnectionPatch((xa, ya), (xb_, yb_), "data", "data", axesA=ax, axesB=az, color="0.6", lw=0.7, ls="--")
        )
    return save_or_show(fig, output_dir, "yagi_00_esquema_geometria.png", show=show)
