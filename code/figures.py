"""
figures.py -- renders the five figures of the paper.

What is plotted comes from figdata.py (computed with csir.py) and is checked
against the published NPZ files before anything is drawn; this file only
decides how the data look.

Time-scale conventions
----------------------
* Discrete (Z, hZ) and quantum (q^N0) data are drawn only at the nodes of the
  time scale -- as bars or markers -- never joined by lines, since nothing
  exists between two nodes.
* On the hybrid scale U_k [7k, 7k+5] the dense blocks carry the exact
  continuous flow; gap interiors are left empty and shaded.
* Parameter diagrams (order beta, graininess mu) use continuous curves,
  because the parameter itself is continuous.
* Every time panel carries a "time-scale strip" underneath that draws T
  itself: dots for isolated points, solid bars for dense blocks.

Palette (validated for colour-vision deficiency)
------------------------------------------------
    S  #1d4ed8   I  #dc2626   R  #059669   N  #1f2937 (total, neutral)
Compartments carry the three hues and the aggregate stays neutral.  Simulating
dichromacy (Machado et al. 2009, severity 100) and measuring in CAM02-UCS, the
closest pair of series colours is 17.3 units apart, and every one of them has
contrast values reported by palette_check.py against the panel.
Series also differ in marker shape, and every panel carries direct labels,
so identity is never carried by colour alone.

Outputs: ../figures/<name>.{pdf,png,svg,npz}   (PNG at 600 dpi)
"""
from pathlib import Path
import io
import os

import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle, FancyBboxPatch
from mpl_toolkits.axes_grid1 import make_axes_locatable
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

import figdata as D

OUT = Path(__file__).resolve().parent.parent / 'figures'
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------- palette
S_C, I_C, R_C, N_C = '#1d4ed8', '#dc2626', '#059669', '#1f2937'
S_L, I_L, R_L, N_L = '#93b4f5', '#f3a3a3', '#86d9b9', '#9ca3af'   # light tints
GAP = '#f59e0b'
INK, INK2, GRID = '#0f172a', '#475569', '#cbd5e1'
PANEL, PANEL_TINT = '#ffffff', '#f4f8ff'

# region fills for the positivity map: pale, and separated by lightness as
# well as hue, so the four regions stay distinct under dichromacy (closest
# pair 8.2 units in CAM02-UCS).  Region names are printed inside the regions.
REG_BOTH, REG_P1, REG_P2, REG_NONE = '#daefb9', '#c3ebfc', '#fbab73', '#fadae1'

# sequential ramp for the ordered parameter beta (monotone lightness,
# perceptually uniform and colour-vision safe)
SEQ = mpl.colormaps['viridis']

# All text is sized for the printed article: figures are 10.2 in wide and
# are scaled to the 6.3 in text width, so FS = 1.22 prints at 6.3-7.9 pt.
FS = 1.22

mpl.rcParams.update({
    'font.family': 'DejaVu Sans',
    'mathtext.fontset': 'dejavusans',
    'font.size': 10.5 * FS,
    'axes.labelsize': 11 * FS,
    'axes.titlesize': 11 * FS,
    'legend.fontsize': 9.6 * FS,
    'xtick.labelsize': 9.6 * FS,
    'ytick.labelsize': 9.6 * FS,
    'axes.edgecolor': '#334155',
    'axes.linewidth': 0.9,
    'axes.labelcolor': INK,
    'xtick.color': INK2,
    'ytick.color': INK2,
    'text.color': INK,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'figure.facecolor': 'white',
    'savefig.facecolor': 'white',
    'savefig.transparent': False,
    'savefig.dpi': 600,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'path',
    'svg.hashsalt': 'conformable-sir-timescales',   # stable SVG element ids
    'axes.formatter.use_mathtext': True,
})

# No timestamps in the exports, so re-running reproduces identical files.
STAMP = {'pdf': {'CreationDate': None}, 'svg': {'Date': None}, 'png': None}

HALO = [pe.withStroke(linewidth=2.4, foreground='white')]


def tint(c, f=0.45):
    """Blend a palette colour towards white; f is the share of colour."""
    r, g, b = mpl.colors.to_rgb(c)
    return (1 - f + f * r, 1 - f + f * g, 1 - f + f * b)


# ================================================================ helpers
def backdrop(ax):
    """Plain printing panel: near-white ground and a light dotted grid."""
    ax.set_facecolor(PANEL_TINT)
    ax.grid(True, color=GRID, lw=0.5, ls=(0, (2, 3)), alpha=0.85)
    ax.set_axisbelow(True)


def badge(ax, tag, text, color=None):
    """Panel label: '(a)' in bold followed by a plain title."""
    ax.annotate(tag, xy=(0, 1), xycoords='axes fraction', xytext=(0, 7),
                textcoords='offset points', ha='left', va='bottom',
                fontsize=10.5 * FS, fontweight='bold', color=color if color is not None else '#174a78')
    ax.annotate(text, xy=(0, 1), xycoords='axes fraction', xytext=(25, 7),
                textcoords='offset points', ha='left', va='bottom',
                fontsize=10.5 * FS, color='#174a78')


def callout(ax, xy, xytext, text, color, coords='data', ha='left',
            rad=0.18, fs=9.2 * FS):
    ax.annotate(text, xy=xy, xytext=xytext, textcoords=coords, ha=ha,
                va='center', fontsize=fs, color=INK, zorder=20,
                bbox=dict(boxstyle='round,pad=0.34', fc='white',
                          ec='#b6c0cc', lw=0.7, alpha=0.96),
                arrowprops=dict(arrowstyle='-|>', color=color, lw=0.9,
                                shrinkA=3, shrinkB=4, mutation_scale=9,
                                connectionstyle=f'arc3,rad={rad}'))


def strip(ax, label, size='13%', pad=0.07):
    """Append a slim axis under `ax` that shares x and draws the time scale."""
    div = make_axes_locatable(ax)
    sx = div.append_axes('bottom', size=size, pad=pad, sharex=ax)
    ax.tick_params(labelbottom=False)
    sx.set_yticks([])
    sx.set_ylim(-1, 1)
    for s in ('left', 'right', 'top'):
        sx.spines[s].set_visible(False)
    sx.set_facecolor('#f8fafc')
    sx.annotate(label, xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0),
                textcoords='offset points', ha='right', va='center',
                fontsize=10 * FS, color=INK2)
    return sx


def nodes(sx, t, color='#334155', size=13, y=0.0, marker='o'):
    sx.scatter(t, np.full_like(np.asarray(t, float), y), s=size, c=color,
               marker=marker, lw=0, zorder=5, clip_on=False)


def blocks(sx, spans, color='#334155', lw=7):
    for a, b in spans:
        sx.plot([a, b], [0, 0], color=color, lw=lw, solid_capstyle='round',
                zorder=5)


def below_legend(ax, handles, ncol, y=-0.36, fs=9.6 * FS):
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, y),
              ncol=ncol, frameon=True, fancybox=True, framealpha=1.0,
              edgecolor='#dbe1e8', facecolor='white', fontsize=fs,
              handlelength=1.8, handleheight=1.0, columnspacing=1.4,
              borderpad=0.55)


def note(fig, x, y, text, fs=9.6 * FS):
    fig.text(x, y, text, fontsize=fs, color=INK2, ha='left', va='bottom')


def save(fig, name, data):
    for fmt in ('pdf', 'png', 'svg'):
        buf = io.BytesIO()
        fig.savefig(buf, format=fmt, bbox_inches='tight', pad_inches=0.12,
                    metadata=STAMP[fmt])
        target = OUT / f'{name}.{fmt}'
        with target.open('wb') as fh:
            fh.write(buf.getvalue())
            fh.flush()
            os.fsync(fh.fileno())
    buf = io.BytesIO()
    np.savez(buf, **data)
    with (OUT / f'{name}.npz').open('wb') as fh:
        fh.write(buf.getvalue())
        fh.flush()
        os.fsync(fh.fileno())
    plt.close(fig)
    print('  wrote', name)


def patch(color, label, edge=None, hatch=None, alpha=1.0):
    """Legend swatch matching the tinted fills: pale body, coloured edge."""
    return Patch(facecolor=tint(color) if edge is None else color,
                 edgecolor=color if edge is None else edge,
                 hatch=hatch, alpha=alpha, label=label, lw=0.8)


def mark(color, marker, label, ms=8, ls='none', mfc=None, mec=None,
         mew=None):
    hollow = mfc is not None and mfc == 'white'
    return Line2D([], [], color=color, marker=marker, ls=ls, ms=ms,
                  mfc=mfc if mfc is not None else color,
                  mec=mec if mec is not None else (color if hollow else 'white'),
                  mew=mew if mew is not None else (1.6 if hollow else 0.9),
                  label=label)


# ================================================================ figure 1
def fig_discrete():
    """T = Z: stacked bars at the nodes, infected class at the base."""
    d = D.data_discrete()
    t, (S, I, R), (s, i, r), N = d['t'], d['populations'], d['fractions'], d['total']

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.75))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.86, bottom=0.30,
                        wspace=0.30)
    w, ew = 0.74, 0.8
    for axx, (a0, a1, a2) in [(ax, (I, S, R)), (bx, (i, s, r))]:
        backdrop(axx)
        axx.bar(t, a0, w, facecolor=tint(I_C), edgecolor=I_C, lw=ew,
                zorder=3)
        axx.bar(t, a1, w, bottom=a0, facecolor=tint(S_C), edgecolor=S_C,
                lw=ew, zorder=3)
        axx.bar(t, a2, w, bottom=a0 + a1, facecolor=tint(R_C), edgecolor=R_C,
                lw=ew, zorder=3)
        axx.set_xlim(-0.7, 16.7)

    # (a) absolute: the bar tops trace N(t) = (3/4)^t
    ax.scatter(t, N, marker='D', s=36, c=N_C, edgecolors='white',
               linewidths=0.8, zorder=6)
    ax.set_ylim(0, 1.13)
    ax.set_ylabel('Population')
    callout(ax, (2, N[2]), (4.6, 0.86), r'$N(t)=(3/4)^{t}$: bar tops', N_C,
            rad=-0.2)
    k = int(np.argmax(R))
    callout(ax, (t[k], I[k] + S[k] + R[k] / 2), (16.3, 0.52),
            rf'$R({t[k]:.0f})={R[k]:.6f}$ is maximal', R_C, ha='right',
            rad=0.12)
    callout(ax, (1, I[1] / 2), (16.3, 0.19),
            r'$I$ decreases strictly', I_C, ha='right', rad=0.10)
    badge(ax, '(a)', 'Absolute populations', S_C)

    # (b) fractions: every bar has height one
    bx.axhline(1.0, color=N_C, lw=1.2, ls=(0, (5, 2)), zorder=4)
    bx.text(16.6, 1.025, r'$s+i+r\equiv1$', color=N_C, fontsize=9.6 * FS,
            ha='right', va='bottom', path_effects=HALO)
    k = int(np.argmax(i))
    bx.bar(t[k], i[k], w, facecolor=tint(I_C), edgecolor=INK, lw=1.3,
           zorder=5)
    callout(bx, (t[k], i[k]), (-0.4, 1.19),
            rf'prevalence peak $i({t[k]:.0f})={i[k]:.6f}$', I_C, rad=0.30)
    bx.set_ylim(0, 1.30)
    bx.set_yticks(np.arange(0, 1.01, 0.2))
    bx.set_ylabel('Fraction')
    badge(bx, '(b)', 'Population fractions', I_C)

    for axx in (ax, bx):
        sx = strip(axx, r'$\mathbb{Z}$')
        nodes(sx, t)
        sx.set_xlabel(r'Time $t\in\mathbb{Z}$')
        sx.set_xticks(range(0, 17, 2))

    below_legend(ax, [patch(I_C, r'$I(t)$'), patch(S_C, r'$S(t)$'),
                      patch(R_C, r'$R(t)$'),
                      mark(N_C, 'D', r'$N(t)$', ms=7)], ncol=4)
    below_legend(bx, [patch(I_C, r'$i(t)$'), patch(S_C, r'$s(t)$'),
                      patch(R_C, r'$r(t)$')], ncol=3)
    save(fig, 'fig1_discrete', d)


# ================================================================ figure 2
def fig_week():
    """Weekday/weekend scale: exact flow on dense blocks, empty gaps."""
    d, segs = D.data_week()
    t, Y, F, N = d['t'], d['populations'], d['fractions'], d['total']
    tp, ip = D.week_peak()
    f5, f7 = D.week_jump()

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.75))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.86, bottom=0.30,
                        wspace=0.30)
    gaps = [(5, 7), (12, 14), (19, 21)]

    for axx, A in [(ax, Y), (bx, F)]:
        backdrop(axx)
        for g0, g1 in gaps:
            axx.axvspan(g0, g1, facecolor=GAP, alpha=0.08, lw=0, zorder=1)
            axx.axvspan(g0, g1, facecolor='none', edgecolor=GAP, hatch='//',
                        lw=0, alpha=0.30, zorder=1)
        for sl in segs:
            tt = t[sl]
            i0 = A[1, sl]
            s0 = i0 + A[0, sl]
            r0 = s0 + A[2, sl]
            axx.fill_between(tt, 0, i0, color=tint(I_C), lw=0, zorder=3)
            axx.fill_between(tt, i0, s0, color=tint(S_C), lw=0, zorder=3)
            axx.fill_between(tt, s0, r0, color=tint(R_C), lw=0, zorder=3)
            axx.plot(tt, i0, color=I_C, lw=1.1, zorder=4)
            axx.plot(tt, s0, color=S_C, lw=1.1, zorder=4)
            axx.plot(tt, r0, color=R_C, lw=1.1, zorder=4)
        axx.set_xlim(-0.4, 26.4)

    # (a) absolute: the envelope is N(t)
    for k, sl in enumerate(segs):
        ax.plot(t[sl], N[sl], color=N_C, lw=1.8, zorder=6)
        if k < len(segs) - 1:
            e, s_ = sl.stop - 1, segs[k + 1].start
            ax.plot(t[e], N[e], 'o', ms=7, mfc='white', mec=N_C, mew=1.8,
                    zorder=7)
            ax.plot(t[s_], N[s_], 'o', ms=7, mfc=N_C, mec='white', mew=1.2,
                    zorder=7)
    ax.set_ylim(0, 1.13)
    ax.set_ylabel('Population')
    callout(ax, (2.6, N[np.searchsorted(t, 2.6)]), (25.9, 0.80),
            r'$N^\Delta=-N/4$', N_C, ha='right',
            rad=-0.12)
    ax.text(6.0, 1.06, r'$\mu=2$', ha='center', fontsize=9.6 * FS,
            color='#a16207', path_effects=HALO)
    badge(ax, '(a)', 'Absolute populations', S_C)

    # (b) fractions: stacked to one, with the weekend jump and the peak
    bx.axhline(1.0, color=N_C, lw=1.2, ls=(0, (5, 2)), zorder=5)
    for k, sl in enumerate(segs):
        if k < len(segs) - 1:
            e, s_ = sl.stop - 1, segs[k + 1].start
            bx.plot(t[e], F[1, e], 'o', ms=7, mfc='white', mec=I_C, mew=1.8,
                    zorder=7)
            bx.plot(t[s_], F[1, s_], 'o', ms=7, mfc=I_C, mec='white', mew=1.2,
                    zorder=7)
    bx.plot(tp, ip, marker='*', ms=14, mfc=I_C, mec='white', mew=1.0,
            zorder=8)
    callout(bx, (tp, ip), (26.2, 1.18),
            rf'peak $i={ip:.6f}$ at $t={tp:.4f}$', I_C, ha='right',
            rad=0.25, fs=8.8 * FS)
    callout(bx, (6.0, 0.62), (-0.2, 1.46),
            'weekend jump\n'
            rf'$i:\ {f5[1]:.4f}\to{f7[1]:.4f}$,  $s:\ {f5[0]:.4f}\to{f7[0]:.4f}$',
            '#b45309', rad=0.3, fs=8.8 * FS)
    bx.text(0.3, 1.020, r'$s+i+r\equiv1$', color=N_C, fontsize=9.6 * FS,
            ha='left', va='bottom', zorder=9, path_effects=HALO)
    bx.set_ylim(0, 1.60)
    bx.set_yticks(np.arange(0, 1.01, 0.2))
    bx.set_ylabel('Fraction')
    badge(bx, '(b)', 'Population fractions', I_C)

    spans = [(0, 5), (7, 12), (14, 19), (21, 26)]
    for axx in (ax, bx):
        sx = strip(axx, r'$\mathbb{T}_{\mathrm{w}}$')
        blocks(sx, spans, color='#475569')
        for g0, g1 in gaps:
            sx.axvspan(g0, g1, facecolor=GAP, alpha=0.14, lw=0)
        sx.set_xlabel('Time (days)')
        sx.set_xticks([0, 5, 7, 12, 14, 19, 21, 26])

    below_legend(ax, [patch(I_C, r'$I$'), patch(S_C, r'$S$'),
                      patch(R_C, r'$R$'),
                      Line2D([], [], color=N_C, lw=1.8, label=r'$N(t)$'),
                      patch(GAP, r'gap, $\mu=2$', edge=GAP, hatch='//',
                            alpha=0.28)], ncol=5, fs=9.2 * FS)
    below_legend(bx, [patch(I_C, r'$i$'), patch(S_C, r'$s$'),
                      patch(R_C, r'$r$'),
                      mark(I_C, 'o', r'$t=7k+5$', ms=7, mfc='white'),
                      mark(I_C, 'o', r'$\sigma(t)=t+2$', ms=7)], ncol=5,
                 fs=9.2 * FS)
    save(fig, 'fig2_weekscale', d)


# ================================================================ figure 3
def fig_quantum():
    """Quantum scale: markers at the nodes only."""
    d = D.data_quantum()
    t, (S, I, R) = d['t'], d['populations']
    a, b, eff = d['transmission'], d['removal'], d['effective']
    k = int(np.argmax(I))

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.75))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.86, bottom=0.30,
                        wspace=0.30)
    for axx in (ax, bx):
        axx.set_xscale('log')
        backdrop(axx)
        axx.set_xlim(0.85, 2600)

    # (a) populations
    ax.vlines(t, 0, I, color=I_C, lw=1.1, alpha=0.35, zorder=3)
    ax.axhline(1.0, color=N_C, lw=1.2, ls=(0, (5, 2)), zorder=2)
    ax.axhline(S[-1], color=S_C, lw=1.2, ls=':', zorder=2)
    ax.axhline(R[-1], color=R_C, lw=1.2, ls=':', zorder=2)
    ax.scatter(t, S, s=52, marker='o', c=S_C, edgecolors='white', lw=0.7,
               zorder=5)
    ax.scatter(t, R, s=58, marker='^', c=R_C, edgecolors='white', lw=0.7,
               zorder=5)
    ax.scatter(t, I, s=48, marker='s', c=I_C, edgecolors='white', lw=0.7,
               zorder=6)
    ax.scatter([t[k]], [I[k]], s=215, facecolors='none', edgecolors=INK2,
               lw=1.4, zorder=7)
    ax.text(2500, 1.035, r'$S+I+R\equiv N=1$', color=N_C, ha='right',
            va='bottom', fontsize=9.6 * FS, path_effects=HALO)
    ax.text(2500, S[-1] - 0.035, rf'$S_\infty\approx{S[-1]:.6f}$', color=S_C,
            ha='right', va='top', fontsize=9.6 * FS, path_effects=HALO)
    ax.text(2500, R[-1] + 0.03, rf'$R_\infty\approx{R[-1]:.6f}$', color=R_C,
            ha='right', va='bottom', fontsize=9.6 * FS, path_effects=HALO)
    callout(ax, (t[k], I[k]), (6.5, 0.86),
            rf'$I(q^3)=I({t[k]:.3f})={I[k]:.6f}$ is maximal', I_C, rad=-0.2)
    ax.set_ylim(0, 1.13)
    ax.set_ylabel('Population')
    badge(ax, '(a)', 'Populations', S_C)

    # (b) effective transmission vs removal at each node
    up = eff > b
    bx.scatter(t, b, s=56, marker='^', c=R_C, edgecolors='white', lw=0.7,
               zorder=5)
    bx.scatter(t[up], eff[up], s=64, marker='o', c=I_C, edgecolors='white',
               lw=0.7, zorder=6)
    bx.scatter(t[~up], eff[~up], s=52, marker='o', facecolors='white',
               edgecolors=I_C, lw=1.5, zorder=6)
    bx.axvline(t[k], color=INK2, lw=1.0, ls=(0, (4, 3)), zorder=4)
    callout(bx, (t[k], b[k]), (11, 0.13),
            rf'first negative increment' '\n' rf'at $t=q^3={t[k]:.3f}$',
            INK2, rad=0.2)
    bx.text(2500, b[-1] + 0.012, rf'$b\to\gamma_\infty={b[-1]:.3f}$',
            color=R_C, ha='right', va='bottom', fontsize=9.6 * FS,
            path_effects=HALO)
    bx.set_ylim(0, 0.43)
    bx.set_ylabel('Rate')
    badge(bx, '(b)', 'Effective transmission and removal', I_C)

    for axx in (ax, bx):
        sx = strip(axx, r'$1.2^{\mathbb{N}_0}$')
        nodes(sx, t, size=11)
        sx.set_xlabel(r'Time $t\in1.2^{\mathbb{N}_0}$ (log scale)')

    below_legend(ax, [mark(S_C, 'o', r'$S$'), mark(I_C, 's', r'$I$'),
                      mark(R_C, '^', r'$R$'),
                      Line2D([], [], color=N_C, lw=1.6, ls=(0, (5, 2)),
                             label=r'$N=1$')], ncol=4)
    below_legend(bx, [mark(I_C, 'o', r'$aS/(S+I)>b$'),
                      mark(I_C, 'o', r'$aS/(S+I)\leq b$', mfc='white'),
                      mark(R_C, '^', r'$b(t)$')], ncol=3)
    save(fig, 'fig3_quantum', d)


# ================================================================ figure 4
def fig_beta():
    d = D.data_beta()
    t = d['t']
    betas = d['beta']
    cols = [SEQ(0.04 + 0.70 * j / (len(betas) - 1)) for j in range(len(betas))]
    mk = ['o', 's', '^', 'D', 'v', 'P']

    fig = plt.figure(figsize=(10.2, 8.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.95], hspace=0.80,
                          wspace=0.28, left=0.075, right=0.985, top=0.94,
                          bottom=0.10)
    ax, bx = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    cx = fig.add_subplot(gs[1, :])

    backdrop(ax)
    backdrop(bx)
    for j, (beta, p, sv) in enumerate(zip(betas, d['prevalence'],
                                          d['survival'])):
        ax.scatter(t, p, s=34, marker=mk[j], color=cols[j], edgecolors='white',
                   lw=0.6, zorder=4 + j)
        kk = int(np.argmax(p))
        ax.scatter([t[kk]], [p[kk]], s=110, marker=mk[j], color=cols[j],
                   edgecolors=INK, lw=1.1, zorder=12)
        bx.scatter(t, sv, s=34, marker=mk[j], color=cols[j],
                   edgecolors='white', lw=0.6, zorder=4 + j)
    ax.set_ylim(0, 0.68)
    ax.set_ylabel(r'Prevalence $i(t)$')
    ax.set_xlim(-0.8, 30.8)
    callout(ax, (6, 0.5808), (30.3, 0.63), 'outlined markers: peaks',
            INK2, ha='right', rad=0.10, fs=8.8 * FS)
    badge(ax, '(a)', 'Normalised prevalence', SEQ(0.2))

    bx.set_yscale('log')
    bx.set_ylim(1e-24, 6)
    bx.set_xlim(-0.8, 30.8)
    bx.set_ylabel(r'$N(t)/N$')
    callout(bx, (30, 6.15e-23), (14, 1e-19),
            r'$\beta=0.55$: $N(30)/N=6.15\times10^{-23}$', SEQ(0.06),
            rad=0.2)
    badge(bx, '(b)', 'Population survival', SEQ(0.5))

    for axx in (ax, bx):
        sx = strip(axx, r'$\mathbb{Z}$')
        nodes(sx, t, size=9)
        sx.set_xlabel(r'Time $t\in\mathbb{Z}$')

    fig.legend(handles=[mark(cols[j], mk[j], rf'$\beta={b_:.2f}$', ms=8)
                        for j, b_ in enumerate(betas)],
               loc='center', bbox_to_anchor=(0.53, 0.492), ncol=6,
               frameon=True, fancybox=True, edgecolor='#dbe1e8',
               fontsize=10 * FS)

    # (c) growth thresholds against the order
    backdrop(cx)
    a_, b_ = 0.55, 0.12
    bb = np.linspace(0.02, 1.0, 700)
    Rabs = a_ / (b_ + 1 - bb)
    cx.axvspan(0.02, 0.5, facecolor='#fef2f2', lw=0, zorder=1)
    cx.axvspan(0.02, 0.5, facecolor='none', edgecolor='#fbc9c9', hatch='//',
               lw=0, zorder=1)
    cx.fill_between(bb, 1, Rabs, where=Rabs >= 1, color=R_C, alpha=0.10,
                    lw=0, zorder=2)
    cx.fill_between(bb, Rabs, 1, where=Rabs < 1, color=I_C, alpha=0.10,
                    lw=0, zorder=2)
    for x0, x1, c0 in zip(bb[:-1], bb[1:], bb[:-1]):
        cx.plot([x0, x1], [a_ / (b_ + 1 - x0), a_ / (b_ + 1 - x1)],
                color=SEQ(0.04 + 0.70 * (c0 - 0.55) / 0.45)
                if c0 >= 0.55 else '#94a3b8', lw=2.4, solid_capstyle='round',
                zorder=4)
    cx.axhline(a_ / b_, color=I_C, lw=1.8, ls=(0, (6, 3)), zorder=4)
    cx.axhline(1, color=INK2, lw=1.2, ls=':', zorder=3)
    for j, beta in enumerate(betas):
        cx.plot(beta, a_ / (b_ + 1 - beta), marker=mk[j], ms=9,
                color=cols[j], mec='white', mew=0.9, zorder=8)
    bstar = 1 + b_ - a_
    cx.plot(bstar, 1, 'o', ms=10, mfc='white', mec=INK, mew=1.4, zorder=9)
    callout(cx, (bstar, 1), (0.66, 2.35),
            rf'$\beta^*=1+b-a={bstar:.2f}$: $\mathscr{{R}}_0^{{\rm abs}}=1$',
            INK2, rad=-0.2)
    cx.text(0.26, 3.1, '(P1) fails on $\\mathbb{Z}$\n$\\beta\\leq 1/2$',
            ha='center', fontsize=9.8 * FS, color='#b91c1c',
            path_effects=HALO)
    cx.text(0.985, a_ / b_ + 0.14, rf'$\mathscr{{R}}_0=a/b={a_ / b_:.2f}$',
            color=I_C, ha='right', va='bottom', fontsize=10.2 * FS,
            path_effects=HALO)
    cx.text(0.745, 3.25, r'$\mathscr{R}_0^{\rm abs}=a/(b+\pi_1)$',
            color=SEQ(0.45), ha='right', fontsize=10.6 * FS,
            path_effects=HALO)
    cx.text(0.78, 1.25, 'supercritical', color='#047857', fontsize=9.5 * FS,
            style='italic', path_effects=HALO)
    cx.text(0.515, 0.40, 'subcritical', color='#b91c1c', fontsize=9.5 * FS,
            style='italic', path_effects=HALO)
    cx.set_xlim(0.02, 1.0)
    cx.set_ylim(0, 5.25)
    cx.set_xlabel(r'Conformable order $\beta$  ($\pi_0=\beta$, $\pi_1=1-\beta$)')
    cx.set_ylabel('Threshold value')
    badge(cx, '(c)', 'Growth thresholds', I_C)
    below_legend(cx, [Line2D([], [], color=SEQ(0.55), lw=2.4,
                             label=r'$\mathscr{R}_0^{\rm abs}(\beta)$'),
                      Line2D([], [], color=I_C, lw=1.8, ls=(0, (6, 3)),
                             label=r'$\mathscr{R}_0=a/b$'),
                      patch('#fef2f2', r'(P1) violated', edge='#fbc9c9',
                            hatch='//')], ncol=3, y=-0.24)
    save(fig, 'fig4_beta', d)


# ================================================================ figure 5
def fig_positivity():
    d = D.data_positivity()
    hcols = [R_C, S_C, '#ea580c', I_C]
    hmk = ['o', 's', '^', 'D']
    mu_star = 0.8 / 0.7

    fig = plt.figure(figsize=(10.2, 9.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05],
                          width_ratios=[1.55, 1.0], hspace=0.42, wspace=0.30,
                          left=0.075, right=0.985, top=0.94, bottom=0.135)
    ax = fig.add_subplot(gs[0, :])
    bx = fig.add_subplot(gs[1, 0])
    cx = fig.add_subplot(gs[1, 1])

    # ---------------------------------------------------- (a) regions
    m = np.linspace(0, 3, 900)
    B = np.linspace(0, 1, 700)
    M, BB = np.meshgrid(m, B)
    P1 = BB > M / (1 + M)
    P2 = BB > 0.7 * M
    code = np.where(P1 & P2, 3, np.where(P1, 2, np.where(P2, 1, 0)))
    cmap = mpl.colors.ListedColormap([REG_NONE, REG_P2, REG_P1, REG_BOTH])
    ax.set_facecolor('white')
    ax.contourf(M, BB, code, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], cmap=cmap,
                zorder=1)
    ax.plot(m, m / (1 + m), color=S_C, lw=2.0, zorder=4)
    ax.plot(m, 0.7 * m, color=I_C, lw=2.0, ls=(0, (6, 3)), zorder=4)
    ax.axhline(0.8, color=INK2, lw=1.0, ls=':', zorder=3)
    for j, h in enumerate(D.HS):
        ax.plot(h, 0.8, marker=hmk[j], ms=10, color=hcols[j], mec='white',
                mew=1.0, zorder=8)
    ax.plot(mu_star, 0.8, 'o', ms=12, mfc='none', mec=INK, mew=1.4, zorder=9)
    callout(ax, (mu_star, 0.8), (1.55, 0.95),
            r'$\mu^*=\pi_0/(a-b)=8/7\approx1.143$', INK2, rad=-0.15)
    for x, y, txt, c in [(0.62, 0.86, 'both (P1) and (P2)', '#3f6212'),
                         (2.15, 0.84, 'only (P1)', '#075985'),
                         (1.35, 0.20, 'neither', '#9f1239')]:
        ax.text(x, y, txt, ha='center', fontsize=10.4 * FS, color=c,
                path_effects=HALO, zorder=10)
    ax.annotate('only (P2)', xy=(0.25, 0.19), xytext=(0.70, 0.40),
                fontsize=10.2 * FS, color='#9a3412',
                path_effects=HALO, zorder=10,
                arrowprops=dict(arrowstyle='-|>', color='#9a3412', lw=0.9,
                                mutation_scale=9))
    ax.text(2.98, 0.815, r'$\beta=0.8$', ha='right', va='bottom',
            fontsize=9.6 * FS, color=INK2, path_effects=HALO)
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 1)
    ax.set_xlabel(r'Graininess $\mu$')
    ax.text(.02,-.21,r'Solid: (P1), $\beta=\mu/(1+\mu)$; dashed: (P2), $\beta=0.7\mu$', transform=ax.transAxes, fontsize=9.2*FS, color=INK2)
    ax.set_ylabel(r'Order $\beta$')
    ax.grid(True, color='white', lw=0.7, alpha=0.6)
    badge(ax, '(a)', r'Positivity regions,  $\pi_0=\beta$, $\pi_1=1-\beta$, '
          r'$a-b=0.7$')

    # zoom on the thin (P2)-only sliver, which exists only for mu < 3/7
    ins = inset_axes(ax, width='24%', height='52%', loc='lower right',
                     bbox_to_anchor=(0, 0.08, 0.985, 1),
                     bbox_transform=ax.transAxes, borderpad=0)
    mz = np.linspace(0, 0.5, 400)
    Bz = np.linspace(0, 0.4, 400)
    Mz, BZ = np.meshgrid(mz, Bz)
    cz = np.where((BZ > Mz / (1 + Mz)) & (BZ > 0.7 * Mz), 3,
                  np.where(BZ > Mz / (1 + Mz), 2,
                           np.where(BZ > 0.7 * Mz, 1, 0)))
    ins.contourf(Mz, BZ, cz, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], cmap=cmap)
    ins.plot(mz, mz / (1 + mz), color=S_C, lw=1.6)
    ins.plot(mz, 0.7 * mz, color=I_C, lw=1.6, ls=(0, (5, 2.5)))
    ins.axvline(3 / 7, color=INK2, lw=0.9, ls=':')
    ins.text(3 / 7 - 0.012, 0.37, r'$\mu=3/7$', ha='right', fontsize=8.4 * FS,
             color=INK2, path_effects=HALO)
    ins.text(0.30, 0.235, 'only\n(P2)', ha='center', fontsize=8.6 * FS,
             color='#9a3412', path_effects=HALO)
    ins.set_xlim(0, 0.5)
    ins.set_ylim(0, 0.4)
    ins.tick_params(labelsize=8)
    for s_ in ins.spines.values():
        s_.set_edgecolor('#334155')
        s_.set_linewidth(1.0)
    ins.set_title(r'zoom: $0\leq\mu\leq0.5$', fontsize=9 * FS, color=INK2, pad=3)
    ax.add_patch(Rectangle((0, 0), 0.5, 0.4, fc='none', ec='#475569',
                           lw=1.1, ls='--', zorder=6))
    ax.text(0.51, 0.41, 'zoom', fontsize=8.6 * FS, color=INK2, va='bottom',
            path_effects=HALO, zorder=10)

    # ---------------------------------------------------- (b) trajectories
    backdrop(bx)
    bx.axhspan(-0.3, 0, facecolor='#fecdd3', alpha=0.34, lw=0, zorder=1)
    bx.axhspan(1, 1.4, facecolor='#fecdd3', alpha=0.34, lw=0, zorder=1)
    bx.axhline(0, color='#9f1239', lw=0.9, zorder=2)
    bx.axhline(1, color='#9f1239', lw=0.9, zorder=2)
    bx.text(13.9, -0.16, r'$i<0$: inadmissible', ha='right', fontsize=9.4 * FS,
            color='#9f1239', style='italic', path_effects=HALO)
    bx.text(13.9, 1.2, r'$i>1$: inadmissible', ha='right', fontsize=9.4 * FS,
            color='#9f1239', style='italic', path_effects=HALO)
    for j, h in enumerate(D.HS):
        tt, iv = d[f't_{j}'], d[f'prevalence_{j}']
        bad = h > mu_star
        bx.scatter(tt, iv, s=42 if not bad else 50, marker=hmk[j],
                   c=hcols[j], edgecolors='white', lw=0.7, zorder=5 + j)
        neg = iv < 0
        if neg.any():
            bx.scatter(tt[neg], iv[neg], s=130, facecolors='none',
                       edgecolors='#9f1239', lw=1.3, zorder=12)
        over = iv > 1
        if over.any():
            bx.scatter(tt[over], iv[over], s=130, facecolors='none',
                       edgecolors='#9f1239', lw=1.3, zorder=12)
    bx.set_xlim(-0.5, 14.5)
    bx.set_ylim(-0.3, 1.38)
    bx.set_ylabel(r'$i(t)$')
    badge(bx, '(b)', 'Infected fractions on $h\\mathbb{Z}$', S_C)

    sx = strip(bx, r'$h\mathbb{Z}$', size='24%')
    sx.set_ylim(-0.5, 3.5)
    for j, h in enumerate(D.HS):
        nodes(sx, d[f't_{j}'], color=hcols[j], size=13, y=3 - j,
              marker=hmk[j])
        sx.text(14.7, 3 - j, rf'$h={h:.1f}$', va='center',
                fontsize=8.4 * FS, color=hcols[j])
    sx.set_xlabel(r'Time $t\in h\mathbb{Z}$')

    # ---------------------------------------------------- (c) first updates
    backdrop(cx)
    cx.axhspan(-0.03, 0, facecolor='#fecdd3', alpha=0.34, lw=0, zorder=1)
    cx.axhline(0, color='#9f1239', lw=0.9, zorder=2)
    for j, h in enumerate(D.HS):
        if h <= mu_star:
            continue
        tt, iv = d[f't_{j}'], d[f'prevalence_{j}']
        cx.vlines(tt[1], 0, iv[1], color=hcols[j], lw=2.2, zorder=4)
        cx.scatter(tt[:2], iv[:2], s=130, marker=hmk[j], c=hcols[j],
                   edgecolors='white', lw=1.0, zorder=6)
        cx.text(0.08, iv[1] - 0.002, rf'$i({h:.1f})={iv[1]:.6f}$',
                ha='left', va='center', fontsize=9.4 * FS,
                color=hcols[j], path_effects=HALO)
    cx.text(0.04, 0.0024, r'$i(0)=0.001$', fontsize=9.4 * FS, color=INK2,
            path_effects=HALO)
    cx.set_xlim(-0.1, 2.25)
    cx.set_ylim(-0.0245, 0.0046)
    cx.yaxis.set_major_formatter(
        mpl.ticker.FuncFormatter(lambda v, _: f'{v * 100:.1f}'))
    cx.set_ylabel(r'$i(t)\ \ (\times10^{-2})$')
    badge(cx, '(c)', 'First updates, $h>\\mu^*$', I_C)
    sx2 = strip(cx, r'$h\mathbb{Z}$', size='24%')
    sx2.set_ylim(-0.5, 1.5)
    for j, h in enumerate(D.HS):
        if h <= mu_star:
            continue
        tt = d[f't_{j}']
        nodes(sx2, tt[tt <= 2.25], color=hcols[j], size=16, y=3 - j,
              marker=hmk[j])
    sx2.set_xlabel(r'Time $t\in h\mathbb{Z}$')

    fig.legend(handles=[mark(hcols[j], hmk[j],
                             rf'$h={h:.1f}$' + (r' $<\mu^*$' if h < mu_star
                                                 else r' $>\mu^*$'), ms=9)
                        for j, h in enumerate(D.HS)]
               + [Line2D([], [], ls='none', marker='o', ms=11, mfc='none',
                         mec='#9f1239', mew=1.3, label='inadmissible node')],
               loc='lower center', bbox_to_anchor=(0.53, 0.028), ncol=5,
               frameon=True, fancybox=True, edgecolor='#dbe1e8',
               fontsize=10 * FS)
    fig.text(0.53, 0.004,
             r'$a=0.9$,  $b=0.2$,  $\beta=0.8$,  $(S_0,I_0,R_0)=(0.999,0.001,0)$',
             ha='center', va='bottom', fontsize=9.6 * FS, color=INK2)
    save(fig, 'fig5_positivity', d)


if __name__ == '__main__':
    import sys
    ref = Path(__file__).resolve().parent.parent / 'figures'
    if not D.compare(ref):
        sys.exit('figure data differ from the published NPZ files; aborting')
    for f in (fig_discrete, fig_week, fig_quantum, fig_beta, fig_positivity):
        f()
