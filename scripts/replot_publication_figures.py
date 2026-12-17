"""Publication versions of Figs 8, 12, 17 and 20 of ITUJ-2026-0081 (revision 1).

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


def fig17():
    t10 = pd.read_csv(os.path.join(RES, 'table10_operating_point.csv'))
    ac = pd.read_csv(os.path.join(RES, 'fig17_all_candidates.csv'))
    dists = list(t10.distance_m)
    colors = {'QPSK': '#2E75B6', '8-PSK': '#5B9BD5', '8-APSK': '#70AD47', '16-QAM': '#ED7D31',
              '64-QAM': '#C00000', 'OUTAGE': '#999999'}
    fig, ax = plt.subplots(figsize=(8, 5))
    for k, m in enumerate(['QPSK', '8-PSK', '8-APSK', '16-QAM', '64-QAM']):
        y = np.array([ac[(ac.distance_m == d) & (ac['mod'] == m) & ac.feasible].rate_nominal_Gbps.max()
                      for d in dists], float)
        if np.isfinite(y).any():
            ax.plot(dists, y, color=colors[m], ls=':', lw=1.2, marker=MK[k], ms=5, markerfacecolor='none',
                    label=f'best admitted {m}')
    ax.plot(t10.distance_m, t10.delivered_Gbps, '-', color='#333333', lw=1.6, zorder=1)
    # label offsets (points) chosen to keep each label clear of markers and lines
    off = {10: (14, 6, 'left'), 25: (14, 8, 'left'), 50: (14, 8, 'left'), 75: (12, 18, 'left'),
           100: (0, 14, 'center'), 125: (0, 14, 'center')}
    twoline = {100, 125}
    for _, r in t10.iterrows():
        ax.scatter(r.distance_m, r.delivered_Gbps, s=120, color=colors[r.modulation], edgecolor='k', zorder=3)
        if r.delivered_Gbps > 0:
            dx, dy, ha = off.get(int(r.distance_m), (0, 14, 'center'))
            sep = '\n' if int(r.distance_m) in twoline else ', '
            ax.annotate(f'{r.modulation}{sep}{r.symrate_GBd:.0f} GBd, {r.PA_IBO_dB:.0f} dB',
                        (r.distance_m, r.delivered_Gbps), textcoords='offset points', xytext=(dx, dy),
                        ha=ha, va='bottom', fontsize=10,
                        bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85), zorder=4)
    ax.set_xticks([10, 25, 50, 75, 100, 125, 150, 175, 200])
    ax.set_xlim(0, 210); ax.set_ylim(-1.5, 1.2*t10.delivered_Gbps.max())
    ax.set_xlabel('Link distance (m)'); ax.set_ylabel('Delivered throughput (Gb/s)')
    ax.legend(fontsize=10, loc='upper right', title='Selected mode: filled markers', title_fontsize=10)
    fig.tight_layout(); save(fig, 'fig17_operating_point')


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
    fig8(); fig12(); fig17(); fig20()
