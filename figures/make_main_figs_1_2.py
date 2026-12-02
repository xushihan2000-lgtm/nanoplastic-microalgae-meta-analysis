"""Main Figs 1-2. Reads only outputs/tables (S10, S6, S11) and data/effect_data.csv.

Imported at the end of make_figures.py; can also be run alone: python figures/make_main_figs_1_2.py
"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, 'outputs', 'tables')
OUT = os.path.join(ROOT, 'outputs', 'figures')
os.makedirs(OUT, exist_ok=True)
T = lambda n: pd.read_csv(os.path.join(TAB, n + '.csv'))
MM = 1 / 25.4
W = 180 * MM
plt.rcParams.update({'font.family': ['Liberation Sans', 'DejaVu Sans'], 'font.size': 7.5, 'axes.titlesize': 8,
                     'axes.labelsize': 7.5, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'legend.fontsize': 7.5, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'xtick.major.size': 2, 'ytick.major.size': 2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
                     'hatch.linewidth': 0.6})
FW, MA = '#4C78A8', '#E45756'
EP = ['Growth', 'Photosynthesis', 'ROS', 'Antioxidant defence', 'Energy metabolism', 'Nutrient-related responses']
EPN = {'Growth': 'Growth', 'Photosynthesis': 'Photosynthesis', 'ROS': 'ROS',
       'Antioxidant defence': 'Antioxidant Defence', 'Energy metabolism': 'Energy Metabolism',
       'Nutrient-related responses': 'Nutrient-Related Responses'}
EPW = {**EPN, 'Antioxidant defence': 'Antioxidant\nDefence', 'Energy metabolism': 'Energy\nMetabolism',
       'Nutrient-related responses': 'Nutrient-Related\nResponses'}
HAB = [('freshwater', 'Freshwater', FW), ('marine', 'Marine', MA)]
SPARSE_MAX = 3   # cells with 1-3 independent studies are exploratory


def lab(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9.5, fontweight='bold', va='bottom', ha='right')


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.pdf'))
    png = os.path.join(OUT, name + '.png')
    fig.savefig(png, dpi=300)
    Image.open(png).convert('RGB').save(os.path.join(OUT, name + '.tif'), dpi=(300, 300), compression='tiff_lzw')
    plt.close(fig)


s21 = T('S6_cell_support_prediction_intervals').set_index(['Habitat', 'Endpoint'])
eff = pd.read_csv(os.path.join(ROOT, 'data', 'effect_data.csv'))
assert len(eff) == s21.n_effects.sum(), 'S6 and dataset disagree on k'

# ======================= Figure 1 =======================
fig = plt.figure(figsize=(W, 165 * MM))

# ---- a: analytical framework (no data) ----
A = fig.add_axes([0.0, 0.70, 1.0, 0.28]); A.set_xlim(0, 100); A.set_ylim(0, 30); A.axis('off')
boxes = [
    ('Physiological pattern', 'Do major endpoints share an\naverage direction of response?',
     'Three-level meta-analysis\n(Fig. 2a,b)'),
    ('Robustness', 'Are freshwater–marine contrasts stable\nwhen inference is anchored to\nindependent studies?',
     'Study-clustered CR2 inference;\nweighting, aggregation, metric and\ncomposition sensitivity (Figs 2c, 3)'),
    ('Transferability', 'Do fitted relationships predict\nstudies excluded from model fitting?',
     'Study-grouped cross-validation\n(Fig. 4)')]
x0, bw, gap = 3.5, 27.5, 4.5
shades = ['#E3F0F1', '#BCDCE0', '#8DC2C9']
for i, (t, q, m) in enumerate(boxes):
    x = x0 + i * (bw + gap)
    A.add_patch(FancyBboxPatch((x, 6), bw, 21, boxstyle='round,pad=0.3,rounding_size=1.2',
                               fc=shades[i], ec='#1B474D', lw=0.6))
    A.text(x + bw / 2, 24.3, t, ha='center', va='center', fontsize=8.6, fontweight='bold', color='#1B474D')
    A.text(x + bw / 2, 17.6, q, ha='center', va='center', fontsize=7.2, color='#28251D', linespacing=1.25)
    A.plot([x + 2, x + bw - 2], [12.4, 12.4], color='#1B474D', lw=0.4, alpha=0.6)
    A.text(x + bw / 2, 9.0, m, ha='center', va='center', fontsize=7.8, color='#3D3B36', linespacing=1.2)
    if i < 2:
        A.annotate('', (x + bw + gap - 0.6, 16.5), (x + bw + 0.6, 16.5),
                   arrowprops=dict(arrowstyle='-|>', lw=0.9, color='#1B474D', mutation_scale=8))
A.annotate('', (x0 + 3 * bw + 2 * gap, 2.2), (x0, 2.2),
           arrowprops=dict(arrowstyle='-|>', lw=0.6, color='#7A7974', mutation_scale=7))
A.text(50, 3.3, 'Increasingly demanding levels of generalization', ha='center', va='bottom', fontsize=8,
       color='#7A7974')
A.text(0.5, 29.5, 'a', fontsize=9.5, fontweight='bold', va='top')

# ---- b: effect sizes versus independent studies (S6) ----
yb = []; lbl = []
for i, e in enumerate(EP):
    for j, (h, hn, c) in enumerate(HAB):
        yb.append(i * 2.6 + j * 1.0); lbl.append((e, h, hn, c))
B1 = fig.add_axes([0.15, 0.15, 0.215, 0.48]); B2 = fig.add_axes([0.385, 0.15, 0.125, 0.48], sharey=B1)
for y, (e, h, hn, c) in zip(yb, lbl):
    r = s21.loc[(h, e)]; sparse = r.n_studies <= SPARSE_MAX
    kw = dict(height=0.82, color='white' if sparse else c, ec=c, lw=0.7, hatch='/////' if sparse else None)
    B1.barh(y, r.n_effects, **kw); B2.barh(y, r.n_studies, **kw)
    B1.text(r.n_effects + 5, y, f'{int(r.n_effects)}', va='center', fontsize=7.6)
    B2.text(r.n_studies + 0.3, y, f'{int(r.n_studies)}', va='center', fontsize=7.6,
            fontweight='bold' if sparse else 'normal')
B1.set_yticks([i * 2.6 + 0.5 for i in range(len(EP))]); B1.set_yticklabels([EPW[e] for e in EP])
B1.tick_params(axis='y', length=0); B1.invert_yaxis()
B1.set_xlim(0, 345); B2.set_xlim(0, 16.5); B2.tick_params(axis='y', left=False, labelleft=False)
B1.set_xlabel('Effect sizes, k'); B2.set_xlabel('Independent studies, n')
B2.axvline(SPARSE_MAX + 0.5, color='#7A7974', lw=0.5, ls=':')
B1.set_title('Effect-size abundance', loc='left', fontsize=7.6); B2.set_title('Study support', loc='left', fontsize=7.6)
B1.legend(handles=[Patch(fc=FW, ec=FW, label='Freshwater'), Patch(fc=MA, ec=MA, label='Marine'),
                   Patch(fc='white', ec='#555', hatch='/////', label='Exploratory cell (1–3 studies; dotted line at 3.5)')],
          frameon=False, loc='upper left', bbox_to_anchor=(-0.55, -0.13), ncol=2, fontsize=7.8)
lab(B1, 'b', -0.55, 1.03)

# ---- c: composition, number of studies by phylum and polymer ----
POLY = {'PS-NPs': 'PS', 'PS-NH2': 'PS-NH₂', 'PS-COOH': 'PS-COOH', 'Aged Ps-NPs': 'Aged PS',
        'Fluo\u00adrescent PS-NPs': 'Fluorescent PS', 'PE-NPs': 'PE', 'PMMA': 'PMMA', 'PMMA-COOH': 'PMMA-COOH',
        'PVC': 'PVC'}
eff['Polymer_lab'] = eff.Polymer.map(lambda p: POLY.get(p, POLY.get(p.replace('\u00ad', '\u00ad'), p)))
assert eff.Polymer_lab.isin(POLY.values()).all(), set(eff.Polymer_lab) - set(POLY.values())


def comp(var):
    t = eff.groupby([var, 'Habitat']).StudyID.nunique().unstack('Habitat').fillna(0).astype(int)
    for h, _, _ in HAB:
        if h not in t: t[h] = 0
    t['shared'] = (t.freshwater > 0) & (t.marine > 0)
    return t.assign(tot=t.freshwater + t.marine).sort_values(['shared', 'tot'], ascending=[False, False])


def mirrored(ax, t, title):
    y = np.arange(len(t))
    ax.barh(y, -t.freshwater, color=FW, height=0.7); ax.barh(y, t.marine, color=MA, height=0.7)
    for i, (nm, r) in enumerate(t.iterrows()):
        if r.freshwater: ax.text(-r.freshwater - 0.4, i, str(r.freshwater), ha='right', va='center', fontsize=7.4)
        if r.marine: ax.text(r.marine + 0.4, i, str(r.marine), ha='left', va='center', fontsize=7.4)
    ax.set_yticks(y); ax.set_yticklabels(t.index); ax.invert_yaxis(); ax.tick_params(axis='y', length=0)
    for tl, sh in zip(ax.get_yticklabels(), t.shared):
        if sh: tl.set_fontweight('bold')
    ax.axvline(0, color='#28251D', lw=0.5); m = max(t.freshwater.max(), t.marine.max()) + 4
    ax.set_xlim(-m, m); tk = [v for v in range(-20, 21, 5) if abs(v) < m]
    ax.set_xticks(tk); ax.set_xticklabels([str(abs(v)) for v in tk])
    ax.set_title(title, loc='left', fontsize=7.6)
    ns = int(t.shared.sum()); ax.text(0.99, 0.02, f'{ns} of {len(t)} shared', transform=ax.transAxes,
                                       ha='right', va='bottom', fontsize=7.6, color='#3D3B36')


ph = comp('Phylum'); po = comp('Polymer_lab')
C1 = fig.add_axes([0.70, 0.435, 0.285, 0.195]); C2 = fig.add_axes([0.70, 0.15, 0.285, 0.22])
mirrored(C1, ph, 'Algal phylum'); mirrored(C2, po, 'Nanoplastic polymer')
C2.set_xlabel('Independent studies (freshwater ← | → marine)')
C2.text(0.5, -0.30, 'Bold: category represented in both habitats.\nA study can contribute to more than one category.',
        transform=C2.transAxes, fontsize=7.3, color='#7A7974', ha='center', va='top')
lab(C1, 'c', -0.42, 1.03)
save(fig, 'Fig1')

# ======================= Figure 2 =======================
s22a = T('S11a_contrasts_conventional').set_index('Endpoint')
s22b = T('S11b_contrasts_CR2').set_index('Endpoint')
fig = plt.figure(figsize=(W, 123 * MM))

# ---- a: fitted means, CI and PI ----
A = fig.add_axes([0.135, 0.25, 0.37, 0.69])
ya = []
for i, e in enumerate(EP):
    for j, (h, hn, c) in enumerate(HAB):
        y = i * 2.7 + j * 1.1; r = s21.loc[(h, e)]; sparse = r.n_studies <= SPARSE_MAX
        A.plot([r.pi_lower, r.pi_upper], [y, y], color=c, lw=0.7, alpha=0.75, solid_capstyle='butt')
        A.plot([r.ci_lower, r.ci_upper], [y, y], color=c, lw=2.6, solid_capstyle='butt')
        A.plot(r.estimate, y, 'o', ms=5.2 if sparse else 4.6, mfc='white' if sparse else c, mec=c,
               mew=1.3 if sparse else 0.5, zorder=4)
        A.text(14.6, y, f'{int(r.n_studies)} / {int(r.n_effects)}', va='center', ha='right', fontsize=7.6,
               color={'freshwater': '#2F5A8A', 'marine': '#B03A3A'}[h], fontweight='bold' if sparse else 'normal')
    ya.append(i * 2.7 + 0.55)
A.axvline(0, color='#28251D', lw=0.5, ls='--')
A.set_yticks(ya); A.set_yticklabels([EPW[e] for e in EP]); A.tick_params(axis='y', length=0)
A.set_ylim(0.55 + 5 * 2.7 + 1.35, 0.55 - 1.35); A.set_xlim(-13.5, 15)
A.set_xticks(range(-12, 13, 4)); A.set_xlabel("Fitted Hedges' g (Habitat × Endpoint model)")
A.text(14.6, -0.95, 'Studies / effects', ha='right', va='bottom', fontsize=7.6, color='#3D3B36')
A.legend(handles=[Line2D([], [], color='#555', lw=2.6, label='95% CI'),
                  Line2D([], [], color='#555', lw=0.7, label='95% prediction interval'),
                  Line2D([], [], marker='o', lw=0, mfc='#555', mec='#555', ms=4.5, label='≥4 studies'),
                  Line2D([], [], marker='o', lw=0, mfc='white', mec='#555', mew=1.3, ms=5,
                         label='1–3 studies (exploratory)'),
                  Patch(fc=FW, label='Freshwater'), Patch(fc=MA, label='Marine')],
         frameon=False, loc='upper left', bbox_to_anchor=(-0.36, -0.11), ncol=2, fontsize=7.8)
lab(A, 'a', -0.3, 1.0)

# ---- b: heatmap of the same fitted values ----
Bh = fig.add_axes([0.555, 0.25, 0.165, 0.69])
M = np.array([[s21.loc[(h, e), 'estimate'] for h, _, _ in HAB] for e in EP])
cmap = LinearSegmentedColormap.from_list('div', ['#A84B2F', '#F2E2DA', '#F7F6F2', '#D2EBEE', '#1B6E78'])
lim = np.ceil(np.abs(M).max())
Bh.imshow(M, cmap=cmap, norm=TwoSlopeNorm(0, -lim, lim), aspect='auto')
for i, e in enumerate(EP):
    for j, (h, _, _) in enumerate(HAB):
        sparse = s21.loc[(h, e), 'n_studies'] <= SPARSE_MAX
        Bh.text(j, i, f'{M[i, j]:.2f}' + ('*' if sparse else ''), ha='center', va='center', fontsize=8,
                color='white' if abs(M[i, j]) > 0.85 * lim else '#28251D')
Bh.set_xticks([0, 1]); Bh.set_xticklabels(['Freshwater', 'Marine'], fontsize=7.8); Bh.set_yticks(range(len(EP)))
Bh.set_yticklabels([]); Bh.tick_params(length=0)
for s in Bh.spines.values(): s.set_visible(False)
Bh.text(0.5, -0.11, '*exploratory (1–3 studies)', transform=Bh.transAxes, ha='center', va='top', fontsize=7.8,
        color='#3D3B36')
lab(Bh, 'b', -0.08, 1.0)

# ---- c: Marine − Freshwater contrasts, conventional versus CR2 ----
Cc = fig.add_axes([0.765, 0.25, 0.225, 0.69])
for i, e in enumerate(EP):
    for off, z, col, mfc, nm in [(-0.17, s22a, '#3D3B36', '#3D3B36', 'Conventional'),
                                 (0.17, s22b, '#20808D', 'white', 'CR2')]:
        r = z.loc[e]
        Cc.plot([r.ci_lower, r.ci_upper], [i + off] * 2, color=col, lw=1.1)
        Cc.plot(r.contrast, i + off, 'o', ms=4.2, mfc=mfc, mec=col, mew=1.1, zorder=4)
Cc.axvline(0, color='#28251D', lw=0.5, ls='--')
Cc.set_yticks(range(len(EP))); Cc.set_yticklabels([]); Cc.tick_params(axis='y', length=0)
Cc.set_ylim(len(EP) - 0.5, -0.5); Cc.set_xlabel('Marine − Freshwater contrast (g)')
Cc.legend(handles=[Line2D([], [], color='#3D3B36', marker='o', ms=4, lw=1.1, label='Conventional 95% CI'),
                   Line2D([], [], color='#20808D', marker='o', mfc='white', ms=4, lw=1.1,
                          label='CR2 finite-sample 95% CI')],
          frameon=False, loc='upper left', bbox_to_anchor=(-0.05, -0.12), fontsize=7.8)
lab(Cc, 'c', -0.03, 1.0)
save(fig, 'Fig2')
print('Main Figs 1-2 written to', OUT)
