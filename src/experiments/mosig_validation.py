"""Réplica de los resultados de Mosig (2024) y su material suplementario.

Incluye:
- Verificación de la celda unitaria (Parte 1, ecs. 16 y 18b)
- Fig. 3: admitancia de entrada del dipolo de tira
- Fig. 4: sección recta de retrodispersión (RCS)
- Fig. 5: corriente en tira de 2λ bajo incidencia oblicua
- Figs. 6 y 7: placa λ×λ bajo incidencia normal
- S1: error de las aproximaciones dinámicas (ecs. 19 y 20)
- S3: convergencia de malla en tira de 2λ
- S4: corriente y RMS en tira bajo onda plana normal
- S5: corrientes vectoriales en placas 20×20
- Sec. 10: impedancia de entrada Yagi-Uda con el solver MoM analítico
"""

import numpy as np
import matplotlib.pyplot as plt

from ..constants import C0
from ..green_functions import av_discr_gf, discr_gf, tramos_correlacion
from ..mom_solver import J_placa, MoM, placa, tira
from ..plotting import save_or_show

# Datos vectoriales extraídos del PDF de Mosig (2024) y círculos de Harrington
REF_FIG3 = {
    "re": np.array([
        [0.0099, 0.001], [0.0499, 0.001], [0.0899, 0.002], [0.1299, 0.005],
        [0.1699, 0.013], [0.2099, 0.034], [0.25, 0.085], [0.29, 0.207],
        [0.33, 0.523], [0.37, 1.449], [0.41, 4.708], [0.45, 13.262],
        [0.49, 10.546], [0.53, 5.462], [0.57, 3.36], [0.61, 2.395],
        [0.65, 1.877], [0.69, 1.565], [0.73, 1.362], [0.77, 1.223],
        [0.81, 1.123], [0.85, 1.049], [0.89, 0.996], [0.93, 0.957],
        [0.97, 0.931], [1.01, 0.918], [1.05, 0.919], [1.0901, 0.938],
        [1.1301, 0.982], [1.1701, 1.067], [1.2101, 1.223], [1.2501, 1.511],
        [1.2901, 2.064], [1.3301, 3.183], [1.3701, 5.434], [1.4101, 8.815],
        [1.4501, 9.923], [1.4901, 7.674], [1.5301, 5.44], [1.5701, 4.047],
        [1.6101, 3.212], [1.6501, 2.689], [1.6901, 2.344], [1.7301, 2.106],
        [1.7701, 1.936], [1.8101, 1.813], [1.8501, 1.722], [1.8901, 1.656],
        [1.9301, 1.612], [1.9702, 1.587], [2.0002, 1.582],
    ]),
    "im": np.array([
        [0.0099, 0.083], [0.0499, 0.416], [0.0899, 0.762], [0.1299, 1.136],
        [0.1699, 1.556], [0.2099, 2.05], [0.25, 2.662], [0.29, 3.474],
        [0.33, 4.64], [0.37, 6.457], [0.41, 9.04], [0.45, 6.179],
        [0.49, -3.595], [0.53, -4.086], [0.57, -3.031], [0.61, -2.136],
        [0.65, -1.451], [0.69, -0.911], [0.73, -0.464], [0.77, -0.079],
        [0.81, 0.266], [0.85, 0.585], [0.89, 0.89], [0.93, 1.189],
        [0.97, 1.49], [1.01, 1.801], [1.05, 2.13], [1.0901, 2.49],
        [1.1301, 2.893], [1.1701, 3.36], [1.2101, 3.918], [1.2501, 4.606],
        [1.2901, 5.465], [1.3301, 6.471], [1.3701, 7.187], [1.4101, 5.856],
        [1.4501, 1.625], [1.4901, -1.13], [1.5301, -1.574], [1.5701, -1.227],
        [1.6101, -0.733], [1.6501, -0.257], [1.6901, 0.173], [1.7301, 0.56],
        [1.7701, 0.913], [1.8101, 1.243], [1.8501, 1.558], [1.8901, 1.866],
        [1.9301, 2.174], [1.9702, 2.49], [2.0002, 2.736],
    ]),
    "harr_re": np.array([
        [0.3, 0.3], [0.35, 0.96], [0.4, 2.74], [0.43, 9.78], [0.45, 13.36],
        [0.463, 13.6], [0.5, 10.02], [0.52, 7.04], [0.55, 4.19], [0.6, 2.68],
        [0.65, 1.96], [0.7, 1.58], [0.75, 1.32], [0.8, 1.17], [0.85, 1.07],
        [0.9, 0.99], [0.95, 0.94], [1.0, 0.91], [1.05, 0.93], [1.1, 0.95],
        [1.15, 1.05], [1.2, 1.23], [1.25, 1.6], [1.3, 2.43], [1.35, 4.39],
        [1.4, 8.22], [1.45, 10.04], [1.5, 7.3], [1.55, 4.52], [1.6, 3.46],
        [1.65, 2.8], [1.7, 2.36], [1.75, 2.08], [1.8, 1.89], [1.85, 1.81],
        [1.9, 1.71],
    ]),
    "harr_im": np.array([
        [0.2, 1.92], [0.3, 3.82], [0.35, 5.67], [0.4, 8.7], [0.45, 5.8],
        [0.5, -4.32], [0.55, -3.35], [0.6, -2.16], [0.65, -1.35], [0.7, -0.74],
        [0.75, -0.21], [0.8, 0.26], [0.85, 0.68], [0.9, 1.09], [0.95, 1.45],
        [1.0, 1.86], [1.05, 2.3], [1.1, 2.77], [1.15, 3.35], [1.2, 4.05],
        [1.25, 4.93], [1.3, 6.09], [1.35, 7.29], [1.4, 6.23], [1.45, 0.92],
        [1.5, -1.39], [1.55, -1.21], [1.6, -0.56], [1.65, 0.02], [1.7, 0.52],
        [1.75, 0.99], [1.8, 1.43], [1.85, 1.85], [1.9, 2.26],
    ]),
}

_G60, _W60 = np.polynomial.legendre.leggauss(60)


def _admitancia(l, galerkin, N=40):
    m = tira(l, 2 * l / 74.2, N, C0, galerkin=galerkin)
    return 1e3 * m.resolver(m.generador(N // 2 - 1))[N // 2 - 1]


def _rcs(l, galerkin, N=40):
    m = tira(l, 2 * l / 74.2, N, C0, galerkin=galerkin)
    e = m.onda_plana()
    return (m.k0 * l / N) ** 4 / np.pi * abs(np.sum(m.resolver(e) / e[0])) ** 2


def _tira_onda(theta, galerkin=False, N=80, L=2.0, phi=180, sin_cos=True):
    m = tira(L, 2 * L / 74.2, N, C0, galerkin=galerkin)
    e = m.onda_plana(np.radians(theta), np.radians(phi))
    if sin_cos:
        e = e / np.cos(np.radians(theta))
    return m, m.resolver(e)


def _resolver_placa(lado, n, galerkin=True):
    m = placa(lado, lado, n, n, C0, galerkin=galerkin)
    jx, jy = J_placa(m, m.resolver(m.onda_plana()))
    return m, jx, jy


def _delta_psi(X, Y_, a):
    tot = 0.0
    for u0, u1, c0, c1 in tramos_correlacion(X, a, a):
        for v0, v1, e0, e1 in tramos_correlacion(Y_, a, a):
            if u1 - u0 <= 1e-12 or v1 - v0 <= 1e-12:
                continue
            U, V = np.meshgrid(
                (u0 + u1) / 2 + (u1 - u0) / 2 * _G60,
                (v0 + v1) / 2 + (v1 - v0) / 2 * _G60,
                indexing="ij",
            )
            R = np.hypot(U, V)
            tot += (
                np.sum(
                    np.outer(_W60, _W60)
                    * (c0 + c1 * U)
                    * (e0 + e1 * V)
                    * (np.exp(-1j * R) - 1)
                    / R
                )
                * (u1 - u0)
                * (v1 - v0)
                / 4
            )
    return tot / a**4


def _en_centros(jx, jy):
    px = np.pad(jx, ((0, 0), (1, 1)))
    py = np.pad(jy, ((1, 1), (0, 0)))
    return (px[:, 1:] + px[:, :-1]) / 2, (py[1:] + py[:-1]) / 2


def yagi_zin_analitico(galerkin=True):
    """Impedancia de entrada de la Yagi de 3 elementos usando el solver MoM analítico."""
    elementos = [(0.50, -0.25), (0.47, 0.0), (0.43, 0.20)]
    rt, alim = [], None
    for k, (L, y) in enumerate(elementos):
        N = max(2, int(round(L / 0.0125 / 2)) * 2)
        d = L / N
        if k == 1:
            alim = len(rt) + N // 2 - 1
        rt += [(0, -L / 2 + d * i, y, d, 0.01) for i in range(1, N)]
    m = MoM(rt, C0, galerkin=galerkin)
    return 1.0 / m.resolver(m.generador(alim))[alim]


def run_mosig_validation(output_dir, show=False):
    """Ejecuta todas las validaciones y figuras de Mosig (2024)."""
    print("\n=== PARTE 1: RÉPLICA DE MOSIG (2024) ===")
    print(
        f"Galerkin, celda unitaria consigo misma: "
        f"{float(av_discr_gf(0.0, 0.0, 1, 1, 1, 1)):.4f}   (Parte 1, ec. 16: 2.9732)"
    )
    print(
        f"Point matching, celda unitaria        : "
        f"{float(discr_gf(0.0, 0.0, 1, 1)):.4f}   (Parte 1, ec. 18b: 3.5255)"
    )

    # --- Fig. 3: Admitancia de entrada ---
    ls = np.arange(0.01, 2.001, 0.01)
    Y = {G: np.array([_admitancia(l, G) for l in ls]) for G in (True, False)}
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, f, c in (("re", np.real, "tab:blue"), ("im", np.imag, "tab:red")):
        ax.plot(ls, f(Y[True]), color=c, label=f"{k} Galerkin")
        ax.plot(ls, f(Y[False]), "--", color=c, label=f"{k} PM")
        ax.plot(*REF_FIG3["harr_" + k].T, "o", mfc="none", color=c, label=f"{k} Harrington")
        ax.plot(
            *REF_FIG3[k][::2].T,
            "k.",
            ms=3,
            label="curva del artículo" if k == "re" else None,
        )
    ax.set_xlabel("l/λ")
    ax.set_ylabel("Y_in (mS)")
    ax.set_ylim(-5, 15)
    ax.legend(fontsize=7, ncol=2)
    ax.set_title("Fig. 3: Admitancia de entrada del dipolo de tira")
    save_or_show(fig, output_dir, "mosig_fig3_admitancia.png", show=show)

    for k, f in (("re", np.real), ("im", np.imag)):
        err = np.array([f(_admitancia(x, True)) for x in REF_FIG3[k][:, 0]]) - REF_FIG3[k][:, 1]
        print(f"{k}: error RMS frente a la curva Galerkin del artículo = {np.sqrt(np.mean(err**2)):.4f} mS")

    # --- Fig. 4: Retrodispersión RCS ---
    lf = np.arange(0.26, 2.001, 0.01)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for G, nom in ((True, "Galerkin"), (False, "PM")):
        ax.semilogy(lf, [_rcs(l, G) for l in lf], label=nom)
    ax.set_ylim(1e-3, 2)
    ax.set_xlabel("l/λ")
    ax.set_ylabel("σ/λ²")
    ax.set_title("Fig. 4: Sección recta de retrodispersión a incidencia normal")
    ax.legend()
    save_or_show(fig, output_dir, "mosig_fig4_rcs.png", show=show)

    # --- Fig. 5: Tira de 2λ con incidencia oblicua ---
    fig, axs = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    for ax, quitar, titulo in (
        (axs[0], True, "Sin cos θ (coincide con la Fig. 5)"),
        (axs[1], False, "Ecs. (23) tal como están escritas"),
    ):
        for th, c in ((0, "k"), (30, "tab:red"), (60, "tab:blue")):
            m, a = _tira_onda(th, sin_cos=quitar)
            ax.plot(m.x, 1e3 * abs(a), color=c, label=f"θ = {th}°")
        ax.set_title(titulo)
        ax.set_xlabel("x/λ")
        ax.legend()
    axs[0].set_ylabel("|I| (mA), E0 = 1 V/m, λ = 1 m")
    save_or_show(fig, output_dir, "mosig_fig5_incidencia_oblicua.png", show=show)

    # --- Fig. 6: Placa λ×λ (10×10) ---
    m10, jx10, _ = _resolver_placa(1.0, 10)
    x = m10.a * np.arange(1, 10)
    y = m10.b * (np.arange(10) + 0.5)
    corte_x = abs((jx10[4] + jx10[5]) / 2)
    corte_y = abs(jx10[:, 4])
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(y, corte_y, "o-", color="tab:blue", label="a lo largo de y (x = λ/2)")
    ax.plot(x, corte_x, "o-", color="tab:red", label="a lo largo de x (y = λ/2)")
    ax.set_ylim(0, 6)
    ax.set_xlabel("x/λ ; y/λ")
    ax.set_ylabel("|Jx|/H0")
    ax.set_title("Fig. 6: Placa λ×λ (10×10)")
    ax.legend()
    save_or_show(fig, output_dir, "mosig_fig6_placa_10x10_cortes.png", show=show)

    # --- Fig. 7: Placa λ×λ (20×20) 3D ---
    _, jx20, jy20 = _resolver_placa(1.0, 20)

    def _barras(ax, J, titulo):
        ny, nx = J.shape
        X, Y_ = np.meshgrid(np.arange(nx) + (20 - nx) / 2, np.arange(ny) + (20 - ny) / 2)
        h = abs(J).ravel()
        ax.bar3d(X.ravel(), Y_.ravel(), 0 * h, 1, 1, h, color=plt.cm.viridis_r(h / h.max()), shade=True)
        ax.set_title(titulo)
        ax.view_init(30, -130)

    def _superficie(ax, J, titulo):
        X, Y_ = np.meshgrid(np.arange(J.shape[1]), np.arange(J.shape[0]))
        ax.plot_surface(X, Y_, abs(J), cmap="viridis_r", edgecolor="k", linewidth=0.2)
        ax.set_title(titulo)
        ax.view_init(30, -130)

    fig = plt.figure(figsize=(11, 9))
    for k, (f, J, t) in enumerate((
        (_barras, jx20, "(a) |Jx|/H0"),
        (_barras, jy20, "(b) |Jy|/H0"),
        (_superficie, jx20, "(c) |Jx|/H0"),
        (_superficie, jy20, "(d) |Jy|/H0"),
    )):
        f(fig.add_subplot(2, 2, k + 1, projection="3d"), J, t)
    fig.suptitle("Fig. 7 (20×20)")
    fig.tight_layout()
    save_or_show(fig, output_dir, "mosig_fig7_placa_20x20_3d.png", show=show)

    rms = lambda q: np.sqrt(np.mean(abs(q) ** 2))
    print(f"RMS Jx = {rms(jx20):.3f} (artículo ≈ 2.5)    RMS Jy = {rms(jy20):.3f} (artículo ≈ 0.15)")
    print(f"máx Jx = {abs(jx20).max():.2f} (Fig. 7a: 7–8)    máx Jy = {abs(jy20).max():.2f} (Fig. 7b: 0.5–0.6)")

    # --- S1: Error de las aproximaciones (19) y (20) ---
    pares = [(0, 0), (1, 0), (1, 1), (5, 0), (5, 5), (10, 0), (10, 10), (20, 0), (20, 20)]
    papel = {
        10: ([3.47, 1.65, 1.75, 2.86, 3.26, 3.38, 3.27, 3.35, 3.33], [None, 9.34, 5.31, 3.18, 3.26, 3.29, 3.31, 3.33, 3.33]),
        20: ([0.86, 0.39, 0.40, 0.52, 0.60, 0.70, 0.80, 0.83, 0.80], [None, 9.81, 5.31, 0.71, 0.75, 0.78, 0.80, 0.81, 0.81]),
    }
    for frac in (10, 20):
        a = 2 * np.pi / frac
        print(f"\nS1 Celdas λ/{frac}:  (i,j)    cerca: aquí / artículo     lejos: aquí / artículo")
        for k, (i, j) in enumerate(pares):
            X, Y_ = np.float64(i * a), np.float64(j * a)
            r = np.hypot(X, Y_)
            st = av_discr_gf(X, Y_, a, a, a, a)
            ex = st + _delta_psi(X, Y_, a)
            near = st + (-1j if r == 0 else (np.exp(-1j * r) - 1) / r)
            en = 100 * abs(near - ex) / abs(ex)
            lejos = "      --" if r == 0 else f"{100 * abs(np.exp(-1j * r) / r - ex) / abs(ex):5.2f} / {papel[frac][1][k]:5.2f}"
            print(f"            {str((i, j)):8s}  {en:5.2f} / {papel[frac][0][k]:5.2f}             {lejos}")

    # --- S3: Convergencia (tira de 2λ) ---
    rmsmA = lambda a: 1e3 * np.sqrt(np.mean(abs(a) ** 2))
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.5))
    Ns = np.arange(10, 41)
    for th, c in ((0, "k"), (30, "b"), (60, "r")):
        for G, est in ((True, "-"), (False, "--")):
            axs[0].plot(
                Ns,
                [rmsmA(_tira_onda(th, G, N)[1]) for N in Ns],
                est,
                color=c,
                label=f"θ={th}°" if G else None,
            )

    def _con_generador(k, N, galerkin=True):
        m = tira(2.0, 4 / 74.2, N, C0, galerkin=galerkin)
        return m, m.resolver(m.generador(k * N // 8 - 1))

    Ng = np.arange(8, 41, 8)
    colores = {1: "k", 2: "b", 3: "r", 4: "m"}
    for k, c in colores.items():
        for G, est in ((True, "-"), (False, "--")):
            axs[1].plot(
                Ng,
                [rmsmA(_con_generador(k, N, G)[1]) for N in Ng],
                est,
                color=c,
                label=f"x = {k}l/8" if G else None,
            )
    for ax, t in zip(axs, ("Onda plana", "Generador concentrado")):
        ax.set_xlabel("N")
        ax.set_ylabel("I_RMS (mA)")
        ax.set_title(t)
        ax.legend()
    fig.suptitle("S3: Convergencia en tira de 2λ (continua=Galerkin, discontinua=PM)")
    save_or_show(fig, output_dir, "mosig_s3_convergencia.png", show=show)

    fig, ax = plt.subplots(figsize=(12, 4.5))
    for k, c in colores.items():
        for N, est in ((40, "-"), (80, "--")):
            m, a = _con_generador(k, N)
            ax.plot(
                np.r_[0, m.x, 2],
                np.r_[0, 1e3 * abs(a), 0],
                est,
                color=c,
                label=f"generador en {k / 4:.2f} λ" if N == 40 else None,
            )
    ax.set_xlabel("x/λ")
    ax.set_ylabel("|I| (mA)")
    ax.set_title("S3: Corrientes N=40 (continua) y N=80 (discontinua)")
    ax.legend()
    save_or_show(fig, output_dir, "mosig_s3_corrientes_n40_n80.png", show=show)

    # --- S4: Tira bajo onda plana normal ---
    casos = ((0.25, "r"), (0.5, "g"), (1.0, "b"), (1.5, "m"), (2.0, "k"))
    publicado = {0.25: 0.31, 0.5: 3.5, 1.0: 1.33, 1.5: 2.94, 2.0: 1.55}
    fig, axs = plt.subplots(2, 1, figsize=(10, 8))
    print("\nS4:  L/λ   máx (λ=1 m)   máx (30 cm, texto)   figura")
    for L, c in casos:
        m = tira(L, L / 37.1, 74, C0, galerkin=False)
        a = m.resolver(m.onda_plana())
        axs[0].plot(m.x / L, 1e3 * abs(a), c, label=f"L={L}λ")
        axs[1].plot(m.x / L, np.unwrap(np.angle(a)), c)
        m30 = tira(0.30, 0.30 / 37.1, 74, L * 1e9, galerkin=False)
        a30 = m30.resolver(m30.onda_plana())
        print(f"    {L:5.2f}   {1e3 * abs(a).max():8.3f}      {1e3 * abs(a30).max():12.3f}            {publicado[L]:8.2f}")
    axs[0].set_ylabel("|I| (mA)")
    axs[0].set_title("S4: Corriente y fase en tira bajo onda plana normal (PM, N=74)")
    axs[0].legend()
    axs[1].set_ylabel("fase (rad)")
    axs[1].set_xlabel("x/L")
    save_or_show(fig, output_dir, "mosig_s4_tira_corriente_fase.png", show=show)

    lr = np.arange(0.26, 2.0001, 0.005)
    tot, re_, im_ = [], [], []
    for L in lr:
        m = tira(L, L / 37.1, 40, C0, galerkin=False)
        a = 1e3 * m.resolver(m.onda_plana())
        tot.append(np.sqrt(np.mean(abs(a) ** 2)))
        re_.append(np.sqrt(np.mean(a.real**2)))
        im_.append(np.sqrt(np.mean(a.imag**2)))
    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.plot(lr, tot, "k", label="total")
    ax.plot(lr, re_, "b", label="parte real")
    ax.plot(lr, im_, "r", label="parte imaginaria")
    ax.set_xlabel("L/λ")
    ax.set_ylabel("RMS (mA)")
    ax.set_title("S4: RMS frente a longitud eléctrica (PM)")
    ax.legend()
    save_or_show(fig, output_dir, "mosig_s4_tira_rms_longitud.png", show=show)
    i = np.argmax(np.where(lr < 1, tot, 0))
    j = np.argmax(np.where(lr > 1, tot, 0))
    print(f"Resonancias: {lr[i]:.3f} λ ({tot[i]:.2f}) y {lr[j]:.3f} λ ({tot[j]:.2f}); artículo ≈ 0.47 (3.3) y 1.45 (2.4)")

    # --- S5: Corrientes vectoriales en placas ---
    resumen = []
    for lado, nombre, pub, fname in (
        (0.5, "λ/2 × λ/2", (12.43, 1.46, 10), "mosig_s5_placa_05lam_vectores.png"),
        (1.0, "λ × λ", (5.07, 1.17, 9), "mosig_s5_placa_1lam_vectores.png"),
    ):
        _, jx, jy = _resolver_placa(lado, 20)
        cx, cy = _en_centros(jx, jy)
        X, Y_ = np.meshgrid(np.arange(20) + 0.5, np.arange(20) + 0.5)
        fig, axs = plt.subplots(2, 2, figsize=(10, 10))
        for col, (f, t) in enumerate(((np.real, "Re J"), (np.imag, "Im J"))):
            u, v = f(cx), f(cy)
            mag = np.hypot(u, v)
            axs[0, col].quiver(X, Y_, u, v)
            axs[0, col].set_title(f"{t}, lineal (máx {mag.max():.2f})")
            lg = np.log10(mag + 1e-12)
            lg = np.clip(lg - lg.max() + 3, 0.3, None)
            axs[1, col].quiver(X, Y_, lg * u / (mag + 1e-12), lg * v / (mag + 1e-12))
            axs[1, col].set_title(f"{t}, logarítmico")
        for ax in axs.ravel():
            ax.set_aspect("equal")
        fig.suptitle(f"S5: Corrientes vectoriales en placa {nombre}")
        fig.tight_layout()
        save_or_show(fig, output_dir, fname, show=show)
        resumen.append((
            nombre,
            np.hypot(cx.real, cy.real).max(),
            np.hypot(cx.imag, cy.imag).max(),
            rms(jx) / rms(jy),
            rms(jx.imag) / rms(jy.imag),
            pub,
        ))
    print()
    for n, mr, mi, razon, razon_im, p in resumen:
        print(
            f"S5 {n}: máx Re {mr:.2f} (pub. {p[0]}) | máx Im {mi:.2f} (pub. {p[1]}) | "
            f"RMS x/y {razon:.1f}, solo Im {razon_im:.1f} (pub. ≈{p[2]})"
        )

    # --- Sec. 10: Yagi-Uda con solver MoM analítico ---
    z = yagi_zin_analitico()
    print(f"\nSec. 10 Zin Yagi (MoM analítico) = {z.real:.2f} {z.imag:+.2f}j Ω   (StripArray 4x4 Gauss: ~38.77 +13.39j)")
