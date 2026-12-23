"""Publication versions of Figs 8, 11, 12 and 17-20 of ITUJ-2026-0081 (revision 1).

The data are the CSVs exported by the notebook (results/*.csv); nothing is recomputed.
Changes from the notebook plots are layout only: larger text, labels moved clear of the
data, legend entries renamed to the manuscript terms, panel labels, and closed axes boxes.
Fig. 12 (antenna comparison) is not a simulator output: its values are those stated in
Section 7.1 of the manuscript (steerable-array values are TIMES D2.3 targets).
Usage: python scripts/replot_publication_figures.py [output_dir]
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RES, 'publication_figures')
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    'font.size': 12, 'axes.grid': True, 'grid.alpha': 0.3, 'grid.linestyle': '--',
    'savefig.dpi': 600, 'savefig.bbox': 'tight', 'lines.linewidth': 1.8, 'legend.framealpha': 0.95,
})
COL = ['#2E75B6', '#5B9BD5', '#70AD47', '#ED7D31', '#C00000']
MK = ['o', 's', '^', 'D', 'v']
MKW = dict(markerfacecolor='none', markeredgewidth=1.3, ms=6)
C0 = 299_792_458.0


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.png')); plt.close(fig); print('saved', name)


def fig8():
    df = pd.read_csv(os.path.join(RES, 'fig8_capacity_curves.csv'))
    d = df.d_m.values
    # Fraunhofer distance of an ideal circular 45 dBi aperture at 300 GHz (unit efficiency)
    lam = C0/300e9; D = lam/np.pi*np.sqrt(10**4.5); dff = 2*D*D/lam
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    for i, f in enumerate([24, 52, 140, 220, 300]):
        ax.loglog(d, df[f'C_Gbps_{f}GHz_2.16GHz_flat'], color=COL[i], marker=MK[i], markevery=30,
                  label=f'{f} GHz, 2.16 GHz BW', **MKW)
    ax.loglog(d, df['C_Gbps_20GHz_integrated'], color='black', ls='--', marker='P', markevery=30,
              label='20 GHz (290–310 GHz), integrated', **MKW)
    ax.loglog(d, df['C_Gbps_69.12GHz_integrated'], color='#7030A0', ls='-.', marker='X', markevery=30,
              label='69.12 GHz (IEEE ch. 69), integrated', **MKW)
    ax.axvspan(1, dff, color='grey', alpha=0.15, lw=0)
    ax.axhline(1000, color='grey', ls=':', lw=1.2, label='1 Tb/s')
    h, l = ax.get_legend_handles_labels()
    h.append(Patch(facecolor='grey', alpha=0.15)); l.append(f'Near field (d < {dff:.1f} m)')
    ax.set_xlabel('Distance (m)'); ax.set_ylabel('Shannon capacity (Gb/s)')
    ax.set_ylim(0.1, 3000)
    ax.legend(h, l, fontsize=9.5, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True)
    fig.tight_layout(); save(fig, 'fig8_capacity')


def fig12():
    cats = ['Directivity\n(dBi)', 'Beamwidth\n(degrees)', 'Steering\n(degrees)', 'Insertion loss\n(dB)']
    horn, steer = [45.0, 2.0, 0.0, 1.5], [14.0, 20.0, 50.0, 2.0]
    x = np.arange(len(cats)); w = 0.36
    fig, ax = plt.subplots(figsize=(7, 4.4))
    b1 = ax.bar(x - w/2, horn, w, color='#4472C4', edgecolor='k', label='Horn + hyperbolic lens')
    b2 = ax.bar(x + w/2, steer, w, color='#ED7D31', edgecolor='k', label='Steerable waveguide array')
    for bars in (b1, b2):
        for r in bars:
            ax.text(r.get_x() + r.get_width()/2, r.get_height() + 0.8, f'{r.get_height():.1f}',
                    ha='center', va='bottom', fontsize=10.5)
    ax.set_xticks(x); ax.set_xticklabels(cats); ax.set_ylabel('Value'); ax.set_ylim(0, 60)
    ax.grid(axis='x', visible=False); ax.legend(fontsize=10.5, loc='upper left')
    for s in ax.spines.values():
        s.set_visible(True)
    fig.tight_layout(); save(fig, 'fig12_antenna_comparison')


# Figs 11 and 17-19 are drawn at the printed column width (3.35 in), so font sizes are true sizes.
COLW = 3.35
SMALL = {'font.size': 7, 'axes.labelsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
         'legend.fontsize': 7, 'lines.linewidth': 1.2, 'axes.linewidth': 0.6, 'grid.linewidth': 0.4,
         'xtick.major.width': 0.6, 'savefig.bbox': 'standard', 'ytick.major.width': 0.6, 'legend.framealpha': 1.0}
MODS = ['QPSK', '8-PSK', '8-APSK', '16-QAM', '64-QAM']
MODC = dict(zip(MODS, ['#1F5FA8', '#8E44AD', '#3E8E41', '#ED7D31', '#C00000']))
MODM = dict(zip(MODS, MK))
GREY = '#555555'


def key(color='none', marker=None, ls='none', lw=1.2, filled=False, ms=4.5, mec=None):
    return Line2D([], [], color=color, marker=marker, ls=ls, lw=lw, ms=ms,
                  markerfacecolor=(color if filled else 'white'), markeredgecolor=mec or color, markeredgewidth=0.9)


def _ranges(v):
    """[1,2,3,7] -> '1-3, 7' with en dashes"""
    v = sorted(int(x) for x in v); out = []; i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[j + 1] == v[j] + 1:
            j += 1
        out.append(f'{v[i]}\u2013{v[j]}' if j > i else f'{v[i]}'); i = j + 1
    return ', '.join(out)


def fig11():
    """BER versus symbol rate. Points where no error was observed have no BER value to plot;
    they are listed in words inside each panel."""
    df = pd.read_csv(os.path.join(RES, 'fig11_ber.csv'))
    panels = [('BER_raw', 'raw_bit_errors', 9.85e-4,
               r'(a) Uncoded; target $9.9\times10^{-4}$ (gives $10^{-6}$ after RS)'),
              ('BER_RS_decoded', 'RS_info_bit_errors', 1e-6, r'(b) RS(255,239); target $10^{-6}$'),
              ('BER_LDPC_decoded', 'LDPC_info_bit_errors', 1e-6, r'(c) QC-LDPC (1440,1056); target $10^{-6}$')]
    with plt.rc_context(SMALL):
        fig, axs = plt.subplots(3, 1, figsize=(COLW, 6.1), sharex=True)
        fig.subplots_adjust(left=0.165, right=0.985, top=0.97, bottom=0.145, hspace=0.16)
        for p, (ax, (col, nerr, target, title)) in enumerate(zip(axs, panels)):
            zero = {}
            for k, m in enumerate(MODS):
                s = df[df.modulation == m].sort_values('symrate_GBd')
                r = s.symrate_GBd.values; z = s[nerr].values == 0
                ax.semilogy(r, np.where(z, np.nan, s[col].values), color=MODC[m], marker=MODM[m], ms=3.8)
                if p == 1:
                    ax.semilogy(r, np.maximum(s.BER_RS_model.values, 1e-12), color=MODC[m], ls=':', lw=1.0)
                if z.any():
                    zero[m] = _ranges(r[z])
            ax.axhline(target, color=GREY, ls='--', lw=0.9)
            if len(set(zero.values())) == 1 and len(zero) > 1:
                ms = list(zero); lines = [', '.join(ms[:-1]) + ' and ' + ms[-1] + ':', f'{zero[ms[0]]} GBd']
            else:
                lines = [f'{m}: {v} GBd' for m, v in zero.items()]
            ax.text((0.17, 0.03, 0.03)[p], (0.05, 0.42, 0.53)[p], '\n'.join(['No errors observed'] + lines), transform=ax.transAxes,
                    ha='left', va='top' if p else 'bottom', fontsize=6.8, linespacing=1.3,
                    bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#BBBBBB', lw=0.5))
            ax.set_ylim(1e-7, 1); ax.set_yticks([1e-6, 1e-4, 1e-2, 1]); ax.yaxis.set_minor_locator(plt.NullLocator())
            ax.set_ylabel('Bit error rate'); ax.set_title(title, loc='left', fontsize=7.5, pad=3)
        axs[-1].set_xlim(0.4, 12.6); axs[-1].set_xticks(range(1, 13)); axs[-1].set_xlabel('Symbol rate (GBd)', labelpad=2)
        h = [key(MODC[m], MODM[m], '-', filled=True) for m in MODS]
        h += [key(GREY, ls=':', lw=1.0), key(GREY, ls='--', lw=0.9)]
        fig.legend(h, MODS + ['predicted (b)', 'target'], loc='lower center', ncol=4, bbox_to_anchor=(0.52, 0.004),
                   columnspacing=1.0, handletextpad=0.4, handlelength=1.9)
        save(fig, 'fig11_ber')


def fig17():
    t10 = pd.read_csv(os.path.join(RES, 'table10_operating_point.csv'))
    ac = pd.read_csv(os.path.join(RES, 'fig17_all_candidates.csv'))
    dists = list(t10.distance_m)
    with plt.rc_context(SMALL):
        fig, ax = plt.subplots(figsize=(COLW, 3.1))
        fig.subplots_adjust(left=0.12, right=0.985, top=0.985, bottom=0.375)
        used = []
        for m in MODS:
            y = np.array([ac[(ac.distance_m == d) & (ac['mod'] == m) & ac.feasible].rate_nominal_Gbps.max()
                          for d in dists], float)
            if np.isfinite(y).any():
                used.append(m)
                ax.plot(dists, y, color=MODC[m], ls=':', lw=1.0, marker=MODM[m], ms=4, markerfacecolor='white',
                        markeredgewidth=0.9, zorder=2)
        ax.plot(t10.distance_m, t10.delivered_Gbps, '-', color='#222222', lw=1.2, zorder=1)
        same = {100: '100 and 125 m: '}                 # one label for the two identical modes
        for _, r in t10.iterrows():
            d = int(r.distance_m); on = r.delivered_Gbps > 0
            ax.plot(d, r.delivered_Gbps, ls='none', marker=MODM[r.modulation] if on else 'X', ms=7 if on else 6,
                    color=MODC[r.modulation] if on else '#999999', markeredgecolor='k', markeredgewidth=0.7, zorder=3)
            if on and d != 125:
                ax.annotate(f'{same.get(d, "")}{r.modulation}, {r.symrate_GBd:.0f} GBd, {r.PA_IBO_dB:.0f} dB',
                            (d, r.delivered_Gbps), textcoords='offset points', xytext=(3, 5) if d == 100 else (7, 2),
                            ha='left', va='bottom', fontsize=6.5, zorder=4)
        ax.set_xticks([10, 25, 50, 75, 100, 125, 150, 175, 200])
        ax.set_xlim(0, 208); ax.set_ylim(-1.8, 34)
        ax.set_xlabel('Link distance (m)', labelpad=2); ax.set_ylabel('Delivered throughput (Gb/s)')
        sel = [m for m in MODS if (t10.modulation == m).any()]
        h, lab = [], []
        for m in sel[::-1]:                                  # keys drawn exactly as in the plot
            k = key('#222222', MODM[m], '-', ms=6, mec='k'); k.set_markerfacecolor(MODC[m]); k.set_markeredgewidth(0.7)
            h.append(k); lab.append(f'selected mode: {m}')
        h.append(key('#999999', 'X', ms=5.5, filled=True, mec='k')); lab.append('no admitted mode')
        h.append(key()); lab.append('')
        h += [key(MODC[m], MODM[m], ':', lw=1.0) for m in used]; lab += [f'best admitted {m}' for m in used]
        fig.legend(h, lab, loc='lower center', ncol=2, bbox_to_anchor=(0.54, 0.004), columnspacing=1.2,
                   handletextpad=0.5, handlelength=2.4)
        save(fig, 'fig17_operating_point')


def _avail(ax, s, color, marker, ls='-'):
    s = s.sort_values('distance_m'); a = s.availability.values*100
    ax.errorbar(s.distance_m, a, yerr=[a - s.ci95_lo.values*100, s.ci95_hi.values*100 - a], color=color, ls=ls,
                marker=marker, ms=4, markerfacecolor='white', markeredgewidth=0.9, capsize=1.5, elinewidth=0.8)


def fig18():
    df = pd.read_csv(os.path.join(RES, 'fig18_availability.csv'))
    cases = [('a', '(a) Climate scenarios, 0.10° sway',
              [('Dubai, sway 0.10 deg', 'Dubai', '#ED7D31', 'o'), ('London, sway 0.10 deg', 'London', '#1F5FA8', 's'),
               ('Singapore, sway 0.10 deg', 'Singapore', '#C00000', '^')]),
             ('b', '(b) Dubai, three sway levels',
              [('Dubai, sway 0.10 deg', '0.10° sway', '#ED7D31', 'o'), ('Dubai, sway 0.25 deg', '0.25° sway', '#8E44AD', 'D'),
               ('Dubai, sway 0.50 deg', '0.50° sway', '#3E8E41', 'v')])]
    with plt.rc_context(SMALL):
        fig, axs = plt.subplots(2, 1, figsize=(COLW, 4.15), sharex=True)
        fig.subplots_adjust(left=0.135, right=0.985, top=0.957, bottom=0.085, hspace=0.17)
        for ax, (pn, title, cs) in zip(axs, cases):
            for case, lab, c, mk in cs:
                _avail(ax, df[(df.panel == pn) & (df.case == case)], c, mk)
            ax.axhline(99, color=GREY, ls=':', lw=1.0)
            ax.set_ylim(-4, 105); ax.set_ylabel('Link availability (%)'); ax.set_title(title, loc='left', fontsize=7.5, pad=3)
            ax.legend([key(c, mk, '-') for _, _, c, mk in cs] + [key(GREY, ls=':', lw=1.0)],
                      [l for _, l, _, _ in cs] + ['99% target'], loc='upper right', bbox_to_anchor=(0.995, 0.88))
        axs[1].set_xlabel('Link distance (m)', labelpad=2)
        save(fig, 'fig18_availability')


def fig19():
    df = pd.read_csv(os.path.join(RES, 'fig19_blockage.csv'))
    cs = [('No blocker (beam-tracking error only)', 'no blocker (pointing error only)', '#1F5FA8', 'o', '-'),
          ('Indoor pedestrian', 'indoor pedestrian', '#3E8E41', 's', '--'),
          ('Indoor dense crowd', 'indoor dense crowd', '#ED7D31', '^', '-.'),
          ('Industrial vehicle', 'industrial vehicle', '#C00000', 'D', ':')]
    with plt.rc_context(SMALL):
        fig, ax = plt.subplots(figsize=(COLW, 3.0))
        fig.subplots_adjust(left=0.125, right=0.985, top=0.985, bottom=0.345)
        for case, lab, c, mk, ls in cs:
            s = df[df.case == case]; assert len(s) == 8
            _avail(ax, s, c, mk, ls)
            if case in ('Indoor pedestrian', 'Indoor dense crowd', 'Industrial vehicle'):
                ax.axhline(100*s.one_minus_p_block.iloc[0], color='k', lw=0.6, zorder=1)
        ax.axhline(99, color='k', ls=(0, (1, 1.5)), lw=1.0, zorder=1)
        ax.set_xlim(0, 155); ax.set_ylim(70, 102)
        ax.set_xlabel('Link distance (m)', labelpad=2); ax.set_ylabel('Link availability (%)')
        h = [key(c, mk, ls) for _, _, c, mk, ls in cs]
        h += [key('k', ls='-', lw=0.6), key('k', ls=(0, (1, 1.5)), lw=1.0)]
        fig.legend(h, [l for _, l, _, _, _ in cs] + ['complete-blockage reference', '99% target'], loc='lower center',
                   ncol=2, bbox_to_anchor=(0.5, 0.004), columnspacing=0.8, handletextpad=0.4, handlelength=2.1, fontsize=6.6)
        save(fig, 'fig19_blockage')


def fig20():
    pw = pd.read_csv(os.path.join(RES, 'fig20_per_element_power.csv'))
    eb = pd.read_csv(os.path.join(RES, 'fig20_energy_per_bit.csv'))
    mm, st = pw.iloc[0], pw.iloc[1]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5.2))
    a1.bar(['28 GHz\nmmWave', '300 GHz\nsub-THz'], [mm.nominal, st.nominal], color=['#2E75B6', '#C00000'],
           edgecolor='k', width=0.55, capsize=5,
           yerr=[[mm.nominal - mm.lo, st.nominal - st.lo], [mm.hi - mm.nominal, st.hi - st.nominal]])
    for i, v in enumerate([mm.nominal, st.nominal]):
        a1.text(i + 0.08, v, f'{v:.1f}', ha='left', va='bottom', fontsize=11)
    a1.set_ylabel('PA + LO-chain DC power per element (mW)')
    ok = eb.R_delivered_Gbps > 0
    a2.semilogy(eb.distance_m[ok], eb.Eb_subTHz_nJ[ok], color='#C00000', marker='o', **MKW,
                label='300 GHz, 64 elements (selected mode)')
    a2.fill_between(eb.distance_m[ok], eb.Eb_subTHz_lo_nJ[ok], eb.Eb_subTHz_hi_nJ[ok], color='#C00000', alpha=0.12)
    emm = eb.Eb_mmWave_nJ.iloc[0]
    a2.axhline(emm, color='#2E75B6', ls='--', lw=2,
               label='28 GHz, 64 elements, 256-QAM/800 MHz\n(3.98 Gb/s, assumed)')
    a2.set_ylim(0.3, 20)
    a2.set_xlabel('Link distance (m)'); a2.set_ylabel('Energy per delivered bit (nJ/bit)')
    a2.legend(fontsize=10, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=1)
    for ax, lab in ((a1, '(a)'), (a2, '(b)')):
        ax.text(0.03, 0.96, lab, transform=ax.transAxes, ha='left', va='top', fontsize=13)
    fig.tight_layout(); save(fig, 'fig20_cost')


if __name__ == '__main__':
    fig8(); fig11(); fig12(); fig17(); fig18(); fig19(); fig20()
