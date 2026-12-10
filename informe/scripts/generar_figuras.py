# -*- coding: utf-8 -*-
"""Figuras del informe a partir de informe/datos/ (ver generar_resultados.py)."""
import json, os, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

RAIZ = pathlib.Path(__file__).resolve().parents[2]
FIG, DAT = RAIZ/'informe'/'figuras', RAIZ/'informe'/'datos'
R = json.loads((DAT/'resultados.json').read_text(encoding='utf-8'))
C = dict(np.load(DAT/'curvas.npz'))
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 6.5,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'lines.linewidth': 1.0,
                     'axes.grid': True, 'grid.alpha': 0.3, 'legend.frameon': False,
                     'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02, 'mathtext.fontset': 'dejavusans'})
C_MOM, C_NEC = '#1f6fb4', '#d1495b'
NOM = ['Reflector', 'Activo', 'Director']
COL = ['#2a9d8f', '#e76f51', '#264653']
LAM = r'\lambda'


def coma(v, pos=None):
    return f'{v:.6g}'.replace('.', ',').replace('-', '\u2212')


def guardar(fig, nombre):
    for a_ in fig.axes:
        if a_.name == 'polar':
            continue
        for eje, esc in ((a_.xaxis, a_.get_xscale()), (a_.yaxis, a_.get_yscale())):
            if esc == 'linear':
                eje.set_major_formatter(FuncFormatter(coma))
    fig.savefig(FIG/f'{nombre}.pdf')
    if PREVIEW:                               # copia PNG opcional para revisar las figuras
        fig.savefig(pathlib.Path(PREVIEW)/f'{nombre}.png', dpi=110)
    plt.close(fig)
    print('figura', nombre)


def titulo(ax, txt):
    ax.set_title(txt, loc='left', fontsize=8)


PREVIEW = os.environ.get('FIG_PREVIEW')

# F1. Dipolo de tira: Y_in (Fig. 3 de Mosig) y retrodispersión (Fig. 4)
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.35))
for parte, f, c in (('Re', np.real, 'tab:blue'), ('Im', np.imag, 'tab:red')):
    ax[0].plot(C['ls'], f(C['Y_G']), color=c, label=f'{parte} $Y_{{in}}$, Galerkin')
    ax[0].plot(C['ls'], f(C['Y_PM']), '--', color=c, lw=0.8, label=f'{parte} $Y_{{in}}$, PM')
    h = C['ref_harr_' + parte.lower()]
    ax[0].plot(h[:, 0], h[:, 1], 'o', mfc='none', ms=3, mew=0.7, color=c, label=f'{parte}, Harrington')
ref = C['ref_re'][::2]
ax[0].plot(ref[:, 0], ref[:, 1], 'k.', ms=2)
ax[0].plot(C['ref_im'][::2, 0], C['ref_im'][::2, 1], 'k.', ms=2)
ax[0].set(xlabel=f'$l/{LAM}$', ylabel='$Y_{in}$ (mS)', ylim=(-5, 15))
mano = [plt.Line2D([], [], color='k', label='Galerkin'), plt.Line2D([], [], color='k', ls='--', lw=0.8, label='PM'),
        plt.Line2D([], [], color='k', marker='o', mfc='none', ms=3, ls='', label='Harrington [1]'),
        plt.Line2D([], [], color='k', marker='.', ms=3, ls='', label='curva de Mosig [2]')]
ax[0].legend(handles=mano, loc='upper center', bbox_to_anchor=(0.47, 1.0), fontsize=6)
ax[0].text(0.75, 2.2, 'Re $Y_{in}$', color='tab:blue', fontsize=7)
ax[0].text(0.95, -2.6, 'Im $Y_{in}$', color='tab:red', fontsize=7)
titulo(ax[0], '(a) Admitancia de entrada')
ax[1].semilogy(C['lf'], C['rcs_G'], 'k', label='Galerkin')
ax[1].semilogy(C['lf'], C['rcs_PM'], '--', color='0.5', label='PM')
ax[1].set(xlabel=f'$l/{LAM}$', ylabel=f'$\\sigma/{LAM}^2$', ylim=(1e-3, 2))
ax[1].legend(loc='lower right')
titulo(ax[1], '(b) Retrodispersión, incidencia normal')
fig.tight_layout(w_pad=1.5)
guardar(fig, 'fig_dipolo')

# F2. Tira bajo onda plana: Fig. 5 (con y sin cos θ) y S4
fig, ax = plt.subplots(2, 2, figsize=(6.4, 4.2))
for a_, q, txt in ((ax[0, 0], 1, r'(a) Tira de $2\lambda$, sin $\cos\theta$'),
                   (ax[0, 1], 0, r'(b) Ec. (23) de [2], con $\cos\theta$')):
    for th, c in ((0, 'k'), (30, 'tab:red'), (60, 'tab:blue')):
        x, I = C[f'fig5_{q}_{th}']
        a_.plot(x, 1e3*I, color=c, label=f'$\\theta$ = {th}°')
    a_.set(xlabel=f'$x/{LAM}$', ylabel='$|I|$ (mA)', ylim=(0, 9.5))
    a_.legend(loc='upper center', ncol=3)
    titulo(a_, txt)
for L, c in ((0.25, 'tab:red'), (0.5, 'tab:green'), (1.0, 'tab:blue'), (1.5, 'tab:purple'), (2.0, 'k')):
    xL, I, _ = C[f's4_{L}']
    ax[1, 0].plot(xL, 1e3*I, color=c, label=f'$L$ = {coma(L)}$\\lambda$')
ax[1, 0].set(xlabel='$x/L$', ylabel='$|I|$ (mA)')
ax[1, 0].legend(ncol=2, loc='upper right')
titulo(ax[1, 0], r'(c) S4: amplitud, PM, $N$ = 74')
ax[1, 1].plot(C['s4_lr'], C['s4_tot'], 'k', label='$I_{RMS}$')
ax[1, 1].plot(C['s4_lr'], C['s4_re'], 'tab:blue', label=r'$I_{RMS}(\mathrm{Re})$')
ax[1, 1].plot(C['s4_lr'], C['s4_im'], 'tab:red', label=r'$I_{RMS}(\mathrm{Im})$')
ax[1, 1].set(xlabel=f'$L/{LAM}$', ylabel='RMS (mA)')
ax[1, 1].legend(loc='upper right')
titulo(ax[1, 1], r'(d) S4: valores RMS, PM, $N$ = 40')
fig.tight_layout(h_pad=0.8, w_pad=1.5)
guardar(fig, 'fig_onda_plana')

# F3. Placa λ×λ, incidencia normal, E según x (Figs. 6 y 7 de Mosig)
a10, b10 = R['placa']['a10'], R['placa']['b10']
jx10, jx20, jy20 = C['jx10'], C['jx20'], C['jy20']
fig, ax = plt.subplots(1, 3, figsize=(6.4, 2.05), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
ax[0].plot(b10*(np.arange(10) + 0.5), abs(jx10[:, 4]), 'o-', ms=2.5, color='tab:blue',
           label=f'corte en $y$ ($x = {LAM}/2$)')
ax[0].plot(a10*np.arange(1, 10), abs((jx10[4] + jx10[5])/2), 's-', ms=2.5, color='tab:red',
           label=f'corte en $x$ ($y = {LAM}/2$)')
ax[0].set(xlabel=f'$x/{LAM}$ ; $y/{LAM}$', ylabel='$|J_x|/H_0$', ylim=(0, 7.2))
ax[0].legend(loc='upper center', fontsize=6)
titulo(ax[0], r'(a) Cortes, malla $10\times10$')
for a_, J, ext, txt in ((ax[1], jx20, (0.025, 0.975, 0, 1), r'(b) $|J_x|/H_0$, $20\times20$'),
                        (ax[2], jy20, (0, 1, 0.025, 0.975), r'(c) $|J_y|/H_0$, $20\times20$')):
    im = a_.imshow(abs(J), origin='lower', extent=ext, cmap='viridis', aspect='equal')
    cb = fig.colorbar(im, ax=a_, shrink=0.9, pad=0.03)
    cb.ax.tick_params(labelsize=6)
    a_.set(xlabel=f'$x/{LAM}$', ylabel=f'$y/{LAM}$', xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    a_.grid(False)
    titulo(a_, txt)
fig.tight_layout(w_pad=0.8)
guardar(fig, 'fig_placa')

# F4. S5: flechas de Re J e Im J (longitud logarítmica, como en el suplementario)
fig, ax = plt.subplots(1, 4, figsize=(6.4, 1.9))
X, Y_ = np.meshgrid(np.arange(20) + 0.5, np.arange(20) + 0.5)
k = 0
for lado, nom in ((0.5, r'\lambda/2'), (1.0, r'\lambda')):
    cx, cy = C[f's5_cx_{lado}'], C[f's5_cy_{lado}']
    for f, parte in ((np.real, 'Re'), (np.imag, 'Im')):
        u, v = f(cx), f(cy)
        mag = np.hypot(u, v)
        lg = np.clip(np.log10(mag + 1e-12) - np.log10(mag.max()) + 3, 0.3, None)
        ax[k].quiver(X, Y_, lg*u/(mag + 1e-12), lg*v/(mag + 1e-12), width=0.007, headwidth=3.5)
        ax[k].set(xlim=(0, 20), ylim=(0, 20), xticks=[], yticks=[], aspect='equal')
        ax[k].grid(False)
        ax[k].set_title(f'({"abcd"[k]}) {parte} $\\mathbf{{J}}$, ${nom}\\times{nom}$\nmáx {coma(round(mag.max(), 2))}',
                        fontsize=7)
        k += 1
fig.tight_layout(w_pad=0.4)
guardar(fig, 'fig_s5')

# F5. S3: convergencia de I_RMS en la tira de 2λ y forma de la corriente con generador
fig, ax = plt.subplots(1, 3, figsize=(6.4, 2.15))
for th, c in ((0, 'k'), (30, 'tab:blue'), (60, 'tab:red')):
    for G, est in ((1, '-'), (0, '--')):
        ax[0].plot(C['s3_Ns'], C[f's3_onda_{G}_{th}'], est, color=c, lw=0.9,
                   label=f'$\\theta$ = {th}°' if G else None)
for k, c in ((1, 'k'), (2, 'tab:blue'), (3, 'tab:red'), (4, 'm')):
    for G, est in ((1, '-'), (0, '--')):
        ax[1].plot(C['s3_Ng'], C[f's3_gen_{G}_{k}'], est + 'o', ms=2, color=c, lw=0.9,
                   label=f'$x$ = {k}$l$/8' if G else None)
    for N, est in ((40, '-'), (80, '--')):
        x, I = C[f's3_I_{k}_{N}']
        ax[2].plot(x, 1e3*I, est, color=c, lw=0.9)
ax[0].set(xlabel='$N$', ylabel='$I_{RMS}$ (mA)')
ax[0].legend(loc='center right')
titulo(ax[0], '(a) Onda plana (— Gal., -- PM)')
ax[1].set(xlabel='$N$', ylabel='$I_{RMS}$ (mA)')
ax[1].legend(loc='lower right', bbox_to_anchor=(1.0, 0.12), ncol=2, fontsize=6, columnspacing=0.8)
titulo(ax[1], '(b) Generador concentrado')
ax[2].set(xlabel=f'$x/{LAM}$', ylabel='$|I|$ (mA)')
titulo(ax[2], '(c) $|I|$ con $N$ = 40 (—) y 80 (--)')
fig.tight_layout(w_pad=1.0)
guardar(fig, 'fig_s3')

# F6. Corrientes de la Yagi: |I|, fase, Re[I] e Im[I] por elemento (V = 1 V)
fig, ax = plt.subplots(2, 2, figsize=(6.4, 3.9), sharex=True)
for s in range(3):
    ix = C['yagi_id'] == s
    x, I = C['yagi_x'][ix], 1e3*C['yagi_a'][ix]
    Ls = (0.50, 0.47, 0.43)[s]
    ax[0, 0].plot(x, abs(I), 'o-', ms=1.8, color=COL[s], label=f'{NOM[s]} ($L$ = {coma(Ls)}$\\lambda$)')
    fase = np.degrees(np.unwrap(np.angle(I)))
    ax[0, 1].plot(x, fase, 'o-', ms=1.8, color=COL[s])
    ax[1, 0].plot(x, I.real, 'o-', ms=1.8, color=COL[s])
    ax[1, 1].plot(x, I.imag, 'o-', ms=1.8, color=COL[s])
ax[0, 0].set(ylabel='$|I|$ (mA)')
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.035),
           fontsize=7)
ax[0, 1].set(ylabel='fase de $I$ (°)', yticks=[-180, -120, -60, 0, 60, 120])
ax[1, 0].set(xlabel=f'$x/{LAM}$', ylabel=r'$\mathrm{Re}[I]$ (mA)')
ax[1, 1].set(xlabel=f'$x/{LAM}$', ylabel=r'$\mathrm{Im}[I]$ (mA)')
for a_, t in zip(ax.ravel(), ('(a) Amplitud', '(b) Fase', '(c) Componente en fase con $V$',
                               '(d) Componente en cuadratura con $V$')):
    titulo(a_, t)
    a_.axhline(0, color='0.6', lw=0.5)
fig.tight_layout(h_pad=0.6, w_pad=1.2)
guardar(fig, 'fig_yagi_corrientes')

# F7. Diagramas de directividad en los planos E (xy) y H (yz): MoM frente a NEC-2
fig, ax = plt.subplots(1, 2, subplot_kw=dict(projection='polar'), figsize=(6.4, 2.9))
paneles = ((ax[0], C['D_xy'], C['phi'], C['G_xy'], ['+x', '+y', '−x', '−y'], '(a) Plano E ($xy$)'),
           (ax[1], C['D_yz'], np.pi/2 - C['th'], C['G_yz'], ['+y', '+z', '−y', '−z'], '(b) Plano H ($yz$)'))
for a_, Dm, ang, Gn, etq, txt in paneles:
    a_.plot(ang, np.clip(Dm, -30, None), color=C_MOM, label='MoM, tiras')
    a_.plot(ang, np.clip(Gn, -30, None), '--', color=C_NEC, label='NEC-2, hilos ($a = w/4$)')
    a_.set_rlim(-30, 12)
    a_.set_rticks([-20, -10, 0, 10])
    a_.set_yticklabels(['−20', '−10', '0 dBi', '10'], fontsize=6)
    a_.set_xticks(np.deg2rad([0, 90, 180, 270]))
    a_.set_xticklabels(etq)
    a_.set_title(txt, fontsize=8, pad=10)
ax[0].set_rlabel_position(187)          # junto al nulo del plano E (dirección −x)
ax[1].set_rlabel_position(78)           # junto al mínimo del plano H (dirección +z)
fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.04),
           fontsize=7)
fig.tight_layout(w_pad=2.5, rect=(0, 0.05, 1, 1))
guardar(fig, 'fig_yagi_patrones')

# F8. Convergencia de la Yagi: Z_in, I_RMS por elemento y celda del generador
cpl = [20, 30, 40, 60, 80, 120, 160]
fig, ax = plt.subplots(1, 3, figsize=(6.4, 2.25))
for G, est, mk, nom in ((1, '-', 'o', 'Gal.'), (0, '--', 's', 'PM')):
    Z = np.array([R['conv'][f'{G}_{c}']['Z'] for c in cpl])
    ax[0].plot(cpl, Z[:, 0], est + mk, ms=2.5, color='tab:blue', label=f'$R_{{in}}$ {nom}')
    ax[0].plot(cpl, Z[:, 1], est + mk, ms=2.5, color='tab:red', label=f'$X_{{in}}$ {nom}')
    Irms = np.array([R['conv'][f'{G}_{c}']['irms'] for c in cpl])
    for s in range(3):
        ax[1].plot(cpl, Irms[:, s], est + mk, ms=2.5, color=COL[s], label=NOM[s] if G else None)
Nu = np.array([2*round(0.47*c/2) for c in cpl])
Xu = [R['conv'][f'1_{c}']['Z'][1] for c in cpl]
Na = np.array([10, 16, 24, 32, 38, 48, 64, 96, 128])
Xl = [R['gap'][f'1_{n}']['yagi'][1] for n in Na]
Xd = [R['gap'][f'1_{n}']['dipolo'][1] for n in Na]
ax[2].plot(Nu/0.47, Xu, 'o-', ms=2.5, color='k', label='Yagi, malla uniforme')
ax[2].plot(Na/0.47, Xl, 's-', ms=2.5, color='#e76f51', label='Yagi, solo el activo')
ax[2].plot(Na/0.47, Xd, '^-', ms=2.5, color='0.5', label=f'dipolo aislado de 0,47$\\lambda$')
for a_ in ax:
    a_.set_xscale('log')
    a_.set_xticks([20, 40, 80, 160])
    a_.set_xticklabels(['20', '40', '80', '160'])
    a_.minorticks_off()
ax[0].set(xlabel=f'celdas por ${LAM}$', ylabel='$Z_{in}$ (Ω)', ylim=(-2, 46))
ax[0].legend(ncol=2, loc='center right', fontsize=6)
ax[1].set(xlabel=f'celdas por ${LAM}$', ylabel='$I_{RMS}$ (mA)')
ax[1].legend(loc='center right', bbox_to_anchor=(1.0, 0.64), fontsize=6)
ax[2].set(xlabel=f'celdas por ${LAM}$ en el activo', ylabel='$X_{in}$ (Ω), Galerkin')
ax[2].legend(loc='center right', fontsize=6)
titulo(ax[0], '(a) Impedancia de entrada')
titulo(ax[1], '(b) $I_{RMS}$ por elemento')
titulo(ax[2], '(c) Celda del generador')
fig.tight_layout(w_pad=0.9)
guardar(fig, 'fig_yagi_convergencia')


def fila_parametrica(axs, Rp, x, xlabel, letras, leyenda=True):
    """Columnas de barrido(): v, R, X, D, F/B (MoM) | R, X, G, F/B (NEC)."""
    axs[0].plot(x, Rp[:, 3], 'o-', ms=2.2, color=C_MOM, label='MoM, tiras')
    axs[0].plot(x, Rp[:, 7], 's--', ms=2.2, color=C_NEC, label='NEC-2, hilos')
    axs[1].plot(x, Rp[:, 4], 'o-', ms=2.2, color=C_MOM)
    axs[1].plot(x, Rp[:, 8], 's--', ms=2.2, color=C_NEC)
    axs[2].plot(x, Rp[:, 1], '-', color=C_MOM, label='$R_{in}$ MoM')
    axs[2].plot(x, Rp[:, 2], ':', color=C_MOM, lw=1.3, label='$X_{in}$ MoM')
    axs[2].plot(x, Rp[:, 5], '--', color=C_NEC, label='$R_{in}$ NEC')
    axs[2].plot(x, Rp[:, 6], '-.', color=C_NEC, label='$X_{in}$ NEC')
    axs[2].axhline(0, color='0.6', lw=0.5)
    axs[0].set(ylabel='$D$ hacia $+y$ (dBi)')
    axs[1].set(ylabel='F/B (dB)')
    axs[2].set(ylabel='$Z_{in}$ (Ω)')
    for a_, l, t in zip(axs, letras, ('Directividad', 'Relación frente/espalda', 'Impedancia de entrada')):
        a_.set_xlabel(xlabel)
        titulo(a_, f'({l}) {t}')
    if leyenda:
        axs[0].legend(loc='lower center')
        axs[2].legend(ncol=1, loc='upper left', fontsize=5.8)


# F9. Reflector: separación s_r (7.1) y longitud L_r (complemento)
fig, ax = plt.subplots(2, 3, figsize=(6.4, 3.9))
fila_parametrica(ax[0], C['R_sr'], C['R_sr'][:, 0], f'$s_r/{LAM}$', 'abc')
fila_parametrica(ax[1], C['R_Lr'], C['R_Lr'][:, 0], f'$L_r/{LAM}$', 'def', leyenda=False)
fig.tight_layout(h_pad=0.7, w_pad=0.9)
guardar(fig, 'fig_reflector')


def roe(Rr, X, Z0=50.0):
    gam = np.abs((Rr + 1j*X - Z0)/(Rr + 1j*X + Z0))
    return (1 + gam)/(1 - gam)


# F10. Respuesta en frecuencia (7.2) con ROE respecto a 50 Ω
Rf = C['R_f']
fig, ax = plt.subplots(1, 4, figsize=(6.4, 1.95))
fila_parametrica(ax[:3], Rf, Rf[:, 0], '$f/f_0$', 'abc')
ax[3].plot(Rf[:, 0], roe(Rf[:, 1], Rf[:, 2]), 'o-', ms=2.2, color=C_MOM)
ax[3].plot(Rf[:, 0], roe(Rf[:, 5], Rf[:, 6]), 's--', ms=2.2, color=C_NEC)
ax[3].axhline(2, color='0.4', lw=0.7, ls=':')
ax[3].set(xlabel='$f/f_0$', ylabel='ROE (50 Ω)', ylim=(1, 6))
titulo(ax[3], '(d) ROE')
ax[2].legend(ncol=1, loc='upper left', fontsize=5.5)
fig.tight_layout(w_pad=0.5)
guardar(fig, 'fig_frecuencia')

# F11. Número de elementos (7.3): directores de 0,43λ cada 0,25λ
Rn = C['R_n']
fig, ax = plt.subplots(1, 3, figsize=(6.4, 2.0))
fila_parametrica(ax, Rn, Rn[:, 0] + 2, 'número total de elementos', 'abc')
ax[2].set_ylim(-5, 128)
ax[2].legend(ncol=2, loc='upper center', fontsize=5.8, columnspacing=0.8)
for a_ in ax:
    a_.set_xticks(range(2, 9))
fig.tight_layout(w_pad=0.9)
guardar(fig, 'fig_elementos')

# F12. Pérdidas con Leontovich: eficiencia, Z_in y ganancia frente a R_s
P = R['perdidas']
Rs = np.array([p['Rs'] for p in P])
nec = np.array(['Z_nec' in p for p in P])
Rcu = lambda f: np.sqrt(np.pi*f*4e-7*np.pi/5.8e7)
fig, ax = plt.subplots(1, 3, figsize=(6.4, 2.15))
ax[0].semilogx(Rs, [100*p['eta'] for p in P], 'o-', ms=2.5, color=C_MOM, label='Yagi, MoM')
ax[0].semilogx(Rs, [100*p['eta_dip'] for p in P], '^-', ms=2.5, color='#2a9d8f', label='dipolo 0,47λ, MoM')
ax[0].semilogx(Rs[nec], [100*p['eta_nec'] for p in P if 'Z_nec' in p], 's--', ms=2.5, color=C_NEC,
               label='Yagi, NEC-2 (σ)')
for f, t in ((299.792458e6, 'Cu, 300 MHz'), (10e9, 'Cu, 10 GHz')):
    ax[0].axvline(Rcu(f), color='0.5', ls=':', lw=0.7)
    ax[0].text(Rcu(f)*1.1, 62, t, rotation=90, fontsize=5.5, color='0.4', va='bottom')
ax[0].set(xlabel='$R_s$ (Ω/□)', ylabel='$\\eta = P_{rad}/P_{in}$ (%)', ylim=(25, 101))
ax[0].legend(loc='lower left', fontsize=6, frameon=True, framealpha=0.95, edgecolor='none')
ax[1].semilogx(Rs, [p['Z'][0] for p in P], 'o-', ms=2.5, color=C_MOM, label='$R_{in}$ MoM')
ax[1].semilogx(Rs, [p['Z'][1] for p in P], 'o:', ms=2.5, color=C_MOM, label='$X_{in}$ MoM')
ax[1].semilogx(Rs[nec], [p['Z_nec'][0] for p in P if 'Z_nec' in p], 's--', ms=2.5, color=C_NEC, label='$R_{in}$ NEC')
ax[1].semilogx(Rs[nec], [p['Z_nec'][1] for p in P if 'Z_nec' in p], 's-.', ms=2.5, color=C_NEC, label='$X_{in}$ NEC')
ax[1].set(xlabel='$R_s$ (Ω/□)', ylabel='$Z_{in}$ (Ω)')
ax[1].legend(loc='upper left', fontsize=6)
ax[2].semilogx(Rs, [p['D'] for p in P], 'o:', ms=2.5, color=C_MOM, label='$D$ MoM')
ax[2].semilogx(Rs, [p['G'] for p in P], 'o-', ms=2.5, color=C_MOM, label=r'$G = \eta D$ MoM')
ax[2].semilogx(Rs[nec], [p['G_nec'] for p in P if 'Z_nec' in p], 's--', ms=2.5, color=C_NEC, label='$G$ NEC')
ax[2].set(xlabel='$R_s$ (Ω/□)', ylabel='hacia $+y$ (dBi)')
ax[2].legend(loc='lower left', fontsize=6)
for a_, t in zip(ax, ('(a) Eficiencia de radiación', '(b) Impedancia de entrada', '(c) Directividad y ganancia')):
    titulo(a_, t)
fig.tight_layout(w_pad=0.9)
guardar(fig, 'fig_perdidas')
