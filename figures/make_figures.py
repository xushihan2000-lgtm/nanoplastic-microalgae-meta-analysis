"""Main Figs 1-4 and Extended Data Figs 1-7 (Figs 1-2 in make_main_figs_1_2.py).

Reads only files produced by code/run_all.R (outputs/tables, outputs/diagnostics) and data/.
Writes PDF (vector), PNG and TIFF (300 dpi) files to outputs/figures/.
Usage (from the project root): python figures/make_figures.py
"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.legend_handler
import matplotlib.ticker
import matplotlib.transforms
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, 'outputs', 'tables')
DIAG = os.path.join(ROOT, 'outputs', 'diagnostics')
OUT = os.path.join(ROOT, 'outputs', 'figures')
os.makedirs(OUT, exist_ok=True)
T = lambda n: pd.read_csv(os.path.join(TAB, n + '.csv'))
D = lambda n: pd.read_csv(os.path.join(DIAG, n + '.csv'))

MM = 1 / 25.4
W = 180 * MM
plt.rcParams.update({'font.family': ['Liberation Sans', 'DejaVu Sans'], 'font.size': 8, 'axes.titlesize': 8.5,
                     'axes.labelsize': 8, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5,
                     'legend.fontsize': 7.5, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'xtick.major.size': 2, 'ytick.major.size': 2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
FW, MA = '#4C78A8', '#E45756'
POS, NEG = '#1B6E78', '#A84B2F'
EP = ['Growth', 'Photosynthesis', 'ROS', 'Antioxidant defence', 'Energy metabolism', 'Nutrient-related responses']
EPN = {'Growth': 'Growth', 'Photosynthesis': 'Photosynthesis', 'ROS': 'ROS',
       'Antioxidant defence': 'Antioxidant Defence', 'Energy metabolism': 'Energy Metabolism',
       'Nutrient-related responses': 'Nutrient-Related Responses'}
EPW = {**EPN, 'Antioxidant defence': 'Antioxidant\nDefence', 'Energy metabolism': 'Energy\nMetabolism',
       'Nutrient-related responses': 'Nutrient-Related\nResponses'}
ALG = {'MeanBaseline': ('Mean baseline', '#9A9893', 's'), 'ElasticNet': ('Elastic Net', '#A84B2F', 'o'),
       'RandomForest': ('Random Forest', '#20808D', 'D'), 'XGBoost': ('XGBoost', '#1B474D', '^')}


def lab(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9.5, fontweight='bold', va='bottom', ha='right')


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + '.pdf'))
    png = os.path.join(OUT, name + '.png')
    fig.savefig(png, dpi=300)
    Image.open(png).convert('RGB').save(os.path.join(OUT, name + '.tif'), dpi=(300, 300), compression='tiff_lzw')
    plt.close(fig)


def rows(df, label_col, label, est='contrast', lo='ci_lower', hi='ci_upper'):
    z = df[df[label_col] == label].set_index('Endpoint')
    return [None if (e not in z.index or pd.isna(z.loc[e, est])) else
            (z.loc[e, est], z.loc[e, lo], z.loc[e, hi]) for e in EP]


# ======================= Figure 3: specification plot =======================
s22a, s22b, s23, s24 = T('S11a_contrasts_conventional'), T('S11b_contrasts_CR2'), \
    T('S12b_weighting_sensitivity_contrasts'), T('S13a_aggregated_contrasts')
s27, s30 = T('S14b_contrasts_g_lnRR'), T('S16b_contrasts_M1_M4_full')
s30 = s30.rename(columns={'contrast_marine_minus_freshwater': 'contrast'})
s30.loc[~s30.estimable.astype(bool), 'contrast'] = np.nan
S = {
    'Conventional (primary)': rows(s22a, 'Analysis', 'Conventional'),
    'Study-clustered CR2': rows(s22b, 'Analysis', s22b.Analysis.iloc[0]),
    'Weights independent of g': rows(s23, 'Analysis', 'g-independent v, rho = 0'),
    'Aggregated series (IV)': rows(s24, 'Analysis', [a for a in s24.Analysis if 'rho = 0.5' in a][0]),
    '|g| < 5 only': rows(s27, 'Analysis', "Hedges' g (|g| >= 5 excluded)"),
    '+ design covariates': rows(s30, 'Model', 'M1 + continuous design covariates'),
    '+ temperature': rows(s30, 'Model', [m for m in s30.Model.unique() if m.startswith('M2')][0]),
    'Chlorophyta only': rows(s30, 'Model', 'M3 Chlorophyta only'),
    'Shared polymers only': rows(s30, 'Model', 'M4 shared polymers'),
}
L = {'lnRR, all effects': rows(s27, 'Analysis', 'lnRR (all effects)'),
     'lnRR, |g| < 5 only': rows(s27, 'Analysis', 'lnRR (|g| >= 5 excluded)')}
groups = [('Inference', ['Conventional (primary)', 'Study-clustered CR2']),
          ('Weighting', ['Weights independent of g', 'Aggregated series (IV)']),
          ('Extremes', ['|g| < 5 only']),
          ('Composition', ['+ design covariates', '+ temperature', 'Chlorophyta only', 'Shared polymers only'])]
order = [s for g in groups for s in g[1]]
fig = plt.figure(figsize=(W, 138 * MM))
gs = fig.add_gridspec(2, 6, height_ratios=[len(order) + 5, 3.2], hspace=0.38, wspace=0.22,
                      left=0.2, right=0.99, top=0.86, bottom=0.09)
for j, e in enumerate(EP):
    ax = fig.add_subplot(gs[0, j]); y = 0; yt = []; yl = []
    for gi, (gname, specs) in enumerate(groups):
        yt.append(y); yl.append(gname); y += 0.95
        for s in specs:
            v = S[s][j]
            if v:
                est, lo, hi = v; c = POS if est > 0 else NEG
                ax.plot([lo, hi], [y, y], color=c, lw=1.0, alpha=0.9)
                cr2 = s == 'Study-clustered CR2'
                ax.plot(est, y, 'o', ms=3.8, color=c, mec=c if cr2 else 'white', mew=0.5 if cr2 else 0.3,
                        mfc='white' if cr2 else c)
            else:
                ax.text(0, y, 'n.e.', ha='center', va='center', fontsize=7.5, color='#7A7974')
            yt.append(y); yl.append(s); y += 1
        y += 0.35
        if gi < len(groups) - 1: ax.axhline(y - 0.45, color='#D4D1CA', lw=0.5)
    ax.axvline(0, color='#28251D', lw=0.5, ls='--')
    title = 'Nutrient-\nRelated\nResponses' if e == 'Nutrient-related responses' else EPN[e].replace(' ', '\n', 1) if len(EPN[e]) > 14 else EPN[e]
    ax.set_ylim(y - 0.5, -0.8); ax.set_title(title,
                                             fontsize=8.3, fontweight='bold')
    ax.tick_params(axis='x', labelsize=6.5)
    ax.set_yticks(yt); ax.set_yticklabels(yl if j == 0 else []); ax.tick_params(axis='y', length=0)
    if j == 0:
        for tl in ax.get_yticklabels():
            if tl.get_text() in [g[0] for g in groups]:
                tl.set_fontweight('bold'); tl.set_color('#1B474D'); tl.set_fontsize(8)
    if j == 3: ax.set_xlabel("Marine − freshwater contrast (Hedges' g, 95% CI)", x=0)
    ax2 = fig.add_subplot(gs[1, j])
    for k, (s, vals) in enumerate(L.items()):
        if vals[j] is None: continue
        est, lo, hi = vals[j]; c = POS if est > 0 else NEG
        ax2.plot([lo, hi], [k, k], color=c, lw=0.9); ax2.plot(est, k, 's', ms=3, color=c, mec='white', mew=0.3)
    ax2.axvline(0, color='#28251D', lw=0.5, ls='--'); ax2.set_ylim(1.7, -0.7)
    ax2.tick_params(axis='x', labelsize=6.5)
    ax2.set_yticks([0, 1]); ax2.set_yticklabels(list(L) if j == 0 else []); ax2.tick_params(axis='y', length=0)
    if j == 3: ax2.set_xlabel('Marine − freshwater contrast (lnRR, 95% CI)', x=0)
fig.text(0.005, 0.9, 'a', fontsize=9.5, fontweight='bold'); fig.text(0.005, 0.25, 'b', fontsize=9.5, fontweight='bold')
h = [Line2D([], [], marker='o', color=POS, lw=0.9, ms=3, mec='white', label='Marine > freshwater'),
     Line2D([], [], marker='o', color=NEG, lw=0.9, ms=3, mec='white', label='Marine < freshwater'),
     Line2D([], [], marker='o', color=POS, mfc='white', lw=0.9, ms=3, label='CR2 (study-clustered) interval'),
     Line2D([], [], lw=0, label='n.e., not estimable')]
fig.legend(handles=h, loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.58, 0.995), handletextpad=0.4, fontsize=7.2)
save(fig, 'Fig3')

# ======================= Figure 4: out-of-study prediction =======================
s15a, s15b = T('S23a_prediction_performance'), T('S23b_prediction_fold_performance')
fig, ax = plt.subplots(1, 2, figsize=(W, 86 * MM), gridspec_kw={'width_ratios': [1, 1.25], 'wspace': 0.08})
y = np.arange(len(EP))[::-1]
off = dict(zip(ALG, [0.27, 0.09, -0.09, -0.27]))
XMIN0, XMIN1 = -2.0, -12
for a, (nm, c, mk) in ALG.items():
    for i, e in enumerate(EP):
        r = s15a[(s15a.Endpoint == e) & (s15a.Algorithm == a)]
        v = r.R2_pooled.iloc[0] if len(r) else np.nan
        if pd.isna(v):
            ax[0].text(-0.05, y[i] + off[a], 'n.e.', fontsize=8, va='center', ha='right', color='#7A7974'); continue
        ax[0].barh(y[i] + off[a], max(v, XMIN0), height=0.17, color=c)
        if v < XMIN0: ax[0].text(XMIN0 + 0.03, y[i] + off[a], f'{v:.1f}', fontsize=7.8, va='center', color='white')
        f = s15b[(s15b.Endpoint == e) & (s15b.Algorithm == a)].R2.dropna().values
        if len(f) == 0: continue
        fc = np.clip(f, XMIN1, None)
        ax[1].scatter(fc, [y[i] + off[a]] * len(f), s=9, marker=mk, facecolor=c, edgecolor='none', alpha=0.85)
        for fv in f[f < XMIN1]:
            ax[1].text(XMIN1 * 0.93, y[i] + off[a], f'◂{fv:.0f}', fontsize=7.6, va='center', ha='left', color=c)
        ax[1].plot([max(np.mean(f), XMIN1)] * 2, [y[i] + off[a] - 0.07, y[i] + off[a] + 0.07], color=c, lw=1.2)
for A in ax:
    A.axvline(0, color='k', lw=0.6, ls='--'); A.set_yticks(y); A.set_ylim(-0.6, len(EP) - 0.4)
ax[0].set_yticklabels([EPW[e] + ('*' if e == 'Energy metabolism' else '') for e in EP]); ax[1].set_yticklabels([])
ax[0].set_xlabel('Pooled held-out R²'); ax[1].set_xlabel('Fold-level held-out R² (points; bar = fold mean)')
ax[0].set_xlim(XMIN0, 0.2); ax[1].set_xlim(XMIN1, 1.2); ax[1].set_xscale('symlog', linthresh=1)
ax[1].set_xticks([-10, -3, -1, -0.5, 0, 0.5, 1]); ax[1].set_xticklabels(['−10', '−3', '−1', '−0.5', '0', '0.5', '1'])
from matplotlib.patches import Patch
h = [Patch(fc=c, ec=c, label=nm) for nm, c, mk in ALG.values()]
h2 = [Line2D([], [], marker=mk, color=c, lw=0, markersize=4.5) for nm, c, mk in ALG.values()]
fig.legend([tuple(x) for x in zip(h, h2)], [v[0] for v in ALG.values()], frameon=False, loc='upper center', ncol=4,
           bbox_to_anchor=(0.56, 1.0), handler_map={tuple: matplotlib.legend_handler.HandlerTuple(ndivide=None, pad=0.6)})
lab(ax[0], 'a', -0.25, 1.03); lab(ax[1], 'b', -0.02, 1.03)
nf = int(s15a[(s15a.Endpoint == 'Energy metabolism') & (s15a.Algorithm == 'MeanBaseline')].n_folds.iloc[0])
fig.text(0.01, 0.012, f'*Energy Metabolism: {nf} study-grouped folds; Elastic Net not tuned (fewer than three training '
         'studies per fold).\nn.e., not estimable. Values from Supplementary Table S23.', fontsize=7.5, color='#555')
fig.subplots_adjust(left=0.155, right=0.98, top=0.88, bottom=0.24)
save(fig, 'Fig4')

# ======================= Extended Data Fig. 1: PRISMA + studies by year =======================
S2 = T('S2_study_characteristics')
stud = S2.groupby('StudyID').agg(Year=('Year', 'first'), Hab=('Habitat', 'first'), Author=('Author', 'first'))
stud['Surname'] = stud.Author.str.split().str[-1]
stud.loc[stud.Author.eq('Mišić Radić'), 'Surname'] = 'Mišić Radić'
n_fw, n_ma = (stud.Hab == 'freshwater').sum(), (stud.Hab == 'marine').sum()
k_fw, k_ma = S2.groupby('Habitat').Number_of_effect_sizes.sum().reindex(['freshwater', 'marine'])
fig = plt.figure(figsize=(W, 94 * MM))
axA = fig.add_axes([0.0, 0.0, 0.6, 0.95]); axA.axis('off'); axA.set_xlim(0, 100); axA.set_ylim(0, 100)
def box(x, y, w, h, t, fc):
    axA.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4,rounding_size=1.2', fc=fc, ec='#555', lw=0.5))
    axA.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=7.4, linespacing=1.25)
def arr(x1, y1, x2, y2):
    axA.annotate('', (x2, y2), (x1, y1), arrowprops=dict(arrowstyle='-|>', lw=0.6, color='#333', mutation_scale=6))
for s, yy in [('Identification', 86), ('Screening', 63), ('Eligibility', 40), ('Included', 12)]:
    axA.text(3, yy, s, rotation=90, ha='center', va='center', fontsize=8, fontweight='bold', color='#444')
# Search and screening counts (Methods, Literature search); not derivable from the effect-size data.
box(9, 79, 50, 14, 'Records identified in the Web of Science\nCore Collection (January 2014 – July 2025)\nn = 404', '#F1F1F1')
box(9, 57, 50, 12, 'Records screened by title and abstract\nn = 404', '#F1F1F1')
box(66, 57, 33, 12, 'Records excluded\nn = 332', '#FFFFFF')
box(9, 34, 50, 12, 'Full-text articles assessed\nfor eligibility\nn = 72', '#F1F1F1')
box(66, 29, 33, 22, 'Full-text articles excluded\nn = 32\n(ineligible outcomes,\nmissing controls or\nunavailable\nquantitative data)', '#FFFFFF')
box(9, 2, 50, 19, f'Studies included in the quantitative synthesis\nn = {n_fw + n_ma} ({n_fw} freshwater, {n_ma} marine)\n'
    f'{k_fw + k_ma:,} effect sizes\n({k_fw} freshwater, {k_ma} marine)', '#E8F1F2')
arr(34, 78.4, 34, 69.6); arr(34, 56.4, 34, 46.6); arr(34, 33.4, 34, 21.6); arr(59.6, 63, 65.4, 63); arr(59.6, 40, 65.4, 40)
axA.text(0, 99, 'a', fontsize=9.5, fontweight='bold', va='top')
axB = fig.add_axes([0.715, 0.13, 0.27, 0.78])
yc = stud.groupby(['Year', 'Hab']).size().unstack(fill_value=0)
yc = yc.reindex(range(int(yc.index.min()), int(yc.index.max()) + 1), fill_value=0)
yrs = yc.index.values
axB.bar(yrs, yc['freshwater'], color=FW, width=0.7, label='Freshwater')
axB.bar(yrs, yc['marine'], bottom=yc['freshwater'], color=MA, width=0.7, label='Marine')
for x, t, c in zip(yrs, yc.sum(axis=1), yc.sum(axis=1).cumsum()):
    axB.text(x, t + 0.3, f'{c}', ha='center', va='bottom', fontsize=7.5, color='#333')
axB.set_ylabel('Newly included independent studies'); axB.set_xlabel('Publication year')
axB.set_xticks(yrs); axB.set_ylim(0, yc.sum(axis=1).max() * 1.35); axB.yaxis.set_major_locator(MaxNLocator(integer=True))
axB.text(0.02, 0.98, 'Numbers above bars:\ncumulative studies', transform=axB.transAxes, fontsize=7.5, va='top', color='#555')
axB.legend(frameon=False, loc='upper left', bbox_to_anchor=(0, 0.86)); lab(axB, 'b', -0.12)
save(fig, 'ED1')

# ======================= Extended Data Fig. 2: study-level summaries =======================
eff = pd.read_csv(os.path.join(ROOT, 'data', 'effect_data.csv'))
def summ(y, v, rho=0.5):
    w = (1 / v) / (1 / v).sum(); s = np.sqrt(v); V = rho * np.outer(s, s); np.fill_diagonal(V, v)
    return float(w @ y), float(np.sqrt(w @ V @ w))
S7 = T('S7_overall_meta_analysis').set_index('Physiological_endpoint')
R = pd.DataFrame([dict(e=e, sid=sid, m=m, se=se, n=len(x), hab=x.Habitat.iloc[0])
                  for (e, sid), x in eff.groupby(['Endpoint', 'StudyID'])
                  for m, se in [summ(x.yi.values, x.vi.values)]])
R.to_csv(os.path.join(OUT, 'ED2_study_summaries.csv'), index=False)
nst = {e: (R.e == e).sum() for e in EP}
fig = plt.figure(figsize=(W, 237 * MM)); letters = iter('abcdef')
for ci, col in enumerate([EP[:3], EP[3:]]):
    tot = sum(nst[e] + 3.2 for e in col); top = 0.985
    for e in col:
        h = (nst[e] + 3.2) / tot * 0.93; x0 = 0.27 + ci * 0.495
        ax = fig.add_axes([x0, top - h + 0.035, 0.22, h - 0.045]); axtop = top - 0.01; top -= h
        d = R[R.e == e].sort_values('m').reset_index(drop=True); yy = np.arange(len(d)) + 2
        for i, r in d.iterrows():
            c = MA if r.hab == 'marine' else FW
            ax.plot([r.m - 1.96 * r.se, r.m + 1.96 * r.se], [yy[i]] * 2, color=c, lw=0.7)
            ax.plot(r.m, yy[i], 's', ms=2.6, color=c, mfc=c if r.hab == 'marine' else 'white', mew=0.7)
        p, lo, hi = S7.loc[e, ['estimate', 'ci_lower', 'ci_upper']]
        ax.fill([lo, p, hi, p], [0.6, 1.05, 0.6, 0.15], color='#333'); ax.axvline(0, color='#888', lw=0.5, ls='--')
        lbl = [f"{r.sid} {stud.loc[r.sid, 'Surname']} {stud.loc[r.sid, 'Year']} (n = {r.n})" for _, r in d.iterrows()]
        ax.set_yticks(list(yy) + [0.6]); ax.set_yticklabels(lbl + ['Pooled (three-level model)'], fontsize=7.2)
        ax.get_yticklabels()[-1].set_fontweight('bold'); ax.set_ylim(-0.3, len(d) + 2.6); ax.tick_params(axis='y', length=0)
        fig.text(x0 - 0.235, axtop + 0.004, f'{EPN[e]}  (k = {d.n.sum()}, {len(d)} studies)', ha='left', va='bottom', fontsize=7.8, fontweight='bold')
        fig.text(x0 - 0.265, top + h - 0.012, next(letters), fontsize=9.5, fontweight='bold', va='top')
        if e in (EP[2], EP[5]): ax.set_xlabel("Hedges' g")
h = [Line2D([], [], marker='s', color=FW, mfc='white', lw=0.7, ms=3, label='Freshwater study'),
     Line2D([], [], marker='s', color=MA, mfc=MA, lw=0.7, ms=3, label='Marine study'),
     Line2D([], [], marker='D', color='#333', lw=0, ms=3, label='Pooled estimate (95% CI)')]
fig.legend(handles=h, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
save(fig, 'ED2')

# ======================= Extended Data Fig. 3: exposure-gradient robustness =======================
s26b, s25 = T('S21b_threeway_omnibus_tests'), T('S20_moderator_overlap')
MODS = ['Concentration', 'Duration', 'Particle size']
conv = [s26b[(s26b.Moderator == m) & s26b.Inference.str.startswith('Conventional')].p.iloc[0] for m in MODS]
cr2 = [s26b[(s26b.Moderator == m) & s26b.Inference.str.startswith('CR2')].p.iloc[0] for m in MODS]
fig = plt.figure(figsize=(W, 77 * MM))
ax = fig.add_axes([0.07, 0.2, 0.25, 0.68]); x = np.arange(3)
ax.bar(x - 0.18, -np.log10(conv), 0.34, color='#7A7974', label='Conventional')
ax.bar(x + 0.18, -np.log10(cr2), 0.34, color='#20808D', label='CR2 (study-clustered)')
ax.axhline(-np.log10(0.05), color='k', lw=0.5, ls='--'); ax.text(2.45, -np.log10(0.05) + 0.25, r'$P$ = 0.05', fontsize=8, ha='right')
ax.set_xticks(x); ax.set_xticklabels(['Concentration', 'Exposure\nduration', 'Nominal\nparticle size'])
ax.set_ylabel('−log$_{10}$ P (Habitat × moderator × Endpoint)'); ax.legend(frameon=False, loc='upper right'); lab(ax, 'a', -0.18)
TITLES = {'Concentration': 'Concentration\n(mg L$^{-1}$)', 'Duration': 'Exposure duration\n(d)',
          'Particle size': 'Nominal primary\nparticle size (nm)'}
for i, m in enumerate(s25.Moderator):
    r = s25.iloc[i]
    a = fig.add_axes([0.42 + i * 0.195, 0.2, 0.16, 0.68])
    a.axvspan(r.overlap_lower, r.overlap_upper, color='#E5E5E5', lw=0)
    for j, (hb, c, p) in enumerate([('freshwater', FW, r.pct_freshwater_in_overlap), ('marine', MA, r.pct_marine_in_overlap)]):
        lo, md, hi = r[f'raw_min_{hb}'], r[f'raw_median_{hb}'], r[f'raw_max_{hb}']
        a.plot([lo, hi], [j, j], color=c, lw=1.4, solid_capstyle='butt')
        a.plot(md, j, 'o', color='white', mec=c, ms=3.5, mew=0.9)
        a.text(hi * 1.15, j, f'{p:g}%', va='center', fontsize=8, color=c)
    a.set_xscale('log'); a.set_ylim(-0.7, 1.7); a.set_title(TITLES.get(m, m), fontsize=8)
    a.xaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=5 if m == 'Concentration' else 12))
    a.set_yticks([0, 1]); a.set_yticklabels(['Freshwater', 'Marine'] if i == 0 else ['', ''])
    a.spines['left'].set_visible(False); a.tick_params(axis='y', length=0)
    a.set_xlim(min(r.raw_min_freshwater, r.raw_min_marine) / 2, max(r.raw_max_freshwater, r.raw_max_marine) * 6)
    if i == 1: a.set_xlabel('Observed value (log$_{10}$ scale)\ngrey band = marginal overlap; circle = median; % = effects within overlap')
    if i == 0: lab(a, 'b', -0.32)
save(fig, 'ED3')

# ======================= Extended Data Fig. 4: nonlinearity =======================
s26 = T('S21_nonlinearity_tests')
fig = plt.figure(figsize=(W, 86 * MM))
ax = fig.add_axes([0.08, 0.22, 0.36, 0.68]); x = np.arange(len(s26))
ax.bar(x - 0.18, s26.LRT_linear_vs_quad_chisq, 0.34, color='#BCE2E7', ec='#1B474D', lw=0.4, label='Quadratic vs linear\n(1 d.f.)')
ax.bar(x + 0.18, s26.LRT_linear_vs_spline_chisq, 0.34, color='#1B474D', label='Natural spline vs\nlinear (2 d.f.)')
ax.axhline(3.84, color='#1B474D', lw=0.5, ls=':'); ax.axhline(5.99, color='#1B474D', lw=0.5, ls='--')
ax.text(len(s26) - 0.4, 3.84, 'χ²$_{0.95,1}$', fontsize=8, va='bottom', ha='right')
ax.text(len(s26) - 0.4, 6.1, 'χ²$_{0.95,2}$', fontsize=8, va='bottom', ha='right')
short = {'Concentration': 'Conc.', 'Duration': 'Duration', 'Particle size': 'Size'}
ax.set_xticks(x); ax.set_xticklabels([f"{short[m]}\n{'FW' if h == 'freshwater' else 'marine'}" for m, h in zip(s26.Moderator, s26.Habitat)], fontsize=7)
ax.set_ylabel('Likelihood-ratio χ² (ML refits)')
for i, r in s26.iterrows():
    if r.LRT_linear_vs_quad_p < 0.05 and r.LRT_linear_vs_spline_p < 0.05:
        ax.text(i + 0.18, r.LRT_linear_vs_spline_chisq + 0.4, '*', ha='center', fontsize=10.5)
ax.legend(frameon=False, loc='upper right'); lab(ax, 'a', -0.12)
cv, pts = D('ED4b_marine_concentration_curves'), D('ED4b_marine_growth_points')
b = fig.add_axes([0.55, 0.22, 0.43, 0.68])
b.scatter(pts.log10_concentration, pts.g, s=5, color=MA, alpha=0.6, lw=0)
for mdl, c in [('Linear', '#7A7974'), ('Natural spline (df = 3)', '#1B474D')]:
    z = cv[(cv.model == mdl) & cv.log10_concentration.between(pts.log10_concentration.min(), pts.log10_concentration.max())]
    b.fill_between(z.log10_concentration, z.ci_lower, z.ci_upper, color=c, alpha=0.15, lw=0)
    b.plot(z.log10_concentration, z.pred, color=c, lw=1.1, label=mdl)
b.axhline(0, color='#888', lw=0.5, ls='--')
b.set_xlabel('log$_{10}$ concentration (mg L$^{-1}$)'); b.set_ylabel("Hedges' g (marine, Growth reference endpoint)")
b.legend(frameon=False, loc='lower left'); lab(b, 'b', -0.1)
save(fig, 'ED4')

# ======================= Extended Data Fig. 5: additional moderators (S22) =======================
S22 = T('S22_additional_moderators'); S22['term'] = S22.term.str.replace('\u00ad', '', regex=False)
S22['term'] = S22.term.str.replace('<U+00AD>', '', regex=False)
POLYLAB = {'PS-NPs': 'PS', 'PS-NH2': 'PS-NH₂', 'PS-COOH': 'PS-COOH', 'Aged Ps-NPs': 'Aged PS',
           'Fluorescent PS-NPs': 'Fluorescent PS', 'PE-NPs': 'PE', 'PMMA': 'PMMA', 'PMMA-COOH': 'PMMA-COOH', 'PVC': 'PVC'}
def nice(tm):
    for pre in ('Endpoint', 'Phylum', 'Polymer'):
        if tm.startswith(pre): tm = tm[len(pre):]; break
    return {'Habitatmarine': 'Marine (vs freshwater)', 'Temperature': 'Temperature (per °C)',
            'Antioxidant defence': 'Antioxidant\nDefence', 'Energy metabolism': 'Energy\nMetabolism',
            'Nutrient-related responses': 'Nutrient-Related\nResponses', **POLYLAB}.get(tm, tm)
fig = plt.figure(figsize=(W, 110 * MM))
for i, (m, ttl) in enumerate([('Phylum', 'Phylum'), ('Polymer', 'Polymer type'), ('Temperature', 'Temperature')]):
    z = S22[(S22.Moderator == m) & (S22.term != 'intrcpt')].copy()
    z['grp'] = np.where(z.term.str.startswith('Endpoint'), 1, np.where(z.term == 'Habitatmarine', 0, 2))
    z = z.sort_values(['grp', 'estimate'], ascending=[False, True]).reset_index(drop=True)
    x0 = 0.175 + i * 0.33; a = fig.add_axes([x0, 0.17, 0.15, 0.73])
    col = np.where(z.grp == 2, '#20808D', np.where(z.grp == 0, '#A84B2F', '#7A7974'))
    for j, r in z.iterrows():
        a.plot([r.ci_lower, r.ci_upper], [j, j], color=col[j], lw=0.8); a.plot(r.estimate, j, 'o', color=col[j], ms=2.8)
    a.axvline(0, color='#888', lw=0.5, ls='--')
    a.set_yticks(np.arange(len(z))); a.set_yticklabels([nice(s) for s in z.term], fontsize=7.6); a.tick_params(axis='y', length=0)
    a.set_title(f'{ttl}\n(k = {int(z.Number_of_effect_sizes.iloc[0]):,}; {int(z.Number_of_studies.iloc[0])} studies)', fontsize=8, fontweight='bold')
    a.set_xlabel('Coefficient (g) ± 95% CI'); fig.text(x0 - 0.175, 0.97, 'abc'[i], fontsize=9.5, fontweight='bold', va='top')
h = [Line2D([], [], marker='o', color='#20808D', ms=3, lw=0.8, label='Moderator level (vs reference level)'),
     Line2D([], [], marker='o', color='#A84B2F', ms=3, lw=0.8, label='Habitat'),
     Line2D([], [], marker='o', color='#7A7974', ms=3, lw=0.8, label='Endpoint (vs Growth)')]
fig.legend(handles=h, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
save(fig, 'ED5')

# ======================= Extended Data Fig. 6: held-out predictions =======================
S24 = T('S24_heldout_predictions'); d = S24[(S24.Algorithm != 'MeanBaseline') & S24.Predicted.notna()]
ALG3 = {k: v for k, v in ALG.items() if k != 'MeanBaseline'}
fig = plt.figure(figsize=(W, 226 * MM))
gs = fig.add_gridspec(4, 3, left=0.08, right=0.99, top=0.93, bottom=0.07, hspace=0.62, wspace=0.3)
for k, e in enumerate(EP):
    x = d[d.Endpoint == e]
    a = fig.add_subplot(gs[k // 3, k % 3]); b = fig.add_subplot(gs[2 + k // 3, k % 3])
    lo = min(x.Observed.min(), x.Predicted.min()); hi = max(x.Observed.max(), x.Predicted.max())
    for alg, (nm, c, mk) in ALG3.items():
        z = x[x.Algorithm == alg]
        a.scatter(z.Observed, z.Predicted, s=2.5, color=c, alpha=0.55, lw=0)
        b.scatter(z.Predicted, z.Observed - z.Predicted, s=2.5, color=c, alpha=0.55, lw=0)
    a.plot([lo, hi], [lo, hi], color='k', lw=0.5, ls='--'); b.axhline(0, color='k', lw=0.5, ls='--')
    t = EPN[e] + ('*' if e == 'Energy metabolism' else '')
    a.set_title(f'{t}\n(n = {x.EffectID.nunique()}; {x.StudyID.nunique()} studies)', fontsize=7.8, loc='left')
    b.set_title(t, fontsize=7.8, loc='left')
    a.set_xlabel("Observed Hedges' g", labelpad=1); a.set_ylabel('Predicted g', labelpad=1)
    b.set_xlabel('Predicted g', labelpad=1); b.set_ylabel('Residual (obs. − pred.)', labelpad=1)
    if k == 0: lab(a, 'a', -0.22, 1.08); lab(b, 'b', -0.22, 1.08)
h = [Line2D([], [], marker='o', lw=0, color=c, ms=3, label=nm) for nm, c, mk in ALG3.values()]
fig.legend(handles=h, loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.text(0.08, 0.008, '*Elastic Net not tuned for Energy Metabolism (fewer than three training studies per fold).\n'
         'Predictions from Supplementary Table S24; pooled metrics in Supplementary Table S23.', fontsize=7.5, color='#555')
save(fig, 'ED6')

# ======================= Extended Data Fig. 7: SE is a function of g =======================
pts, cur, sim = D('ED7_points'), D('ED7_curve'), T('S30c_null_simulation_summary').iloc[0]
fig = plt.figure(figsize=(W, 82 * MM))
a = fig.add_axes([0.08, 0.17, 0.52, 0.75])
for hb, c in [('freshwater', FW), ('marine', MA)]:
    z = pts[pts.Habitat == hb]
    a.scatter(z.g, z.SE, s=4, color=c, alpha=0.5, lw=0, label=f'{hb.capitalize()} (k = {len(z)})')
gmax = np.abs(pts.g).max() * 1.03
gg = np.linspace(-gmax, gmax, 600)
z = pd.DataFrame({'g': gg, 'SE': np.sqrt(2 / 3 + gg ** 2 / 12)})
a.plot(z.g, z.SE, color='#28251D', lw=0.8, label=r'$\sqrt{2/3 + g^2/12}$ (n = 3 per group)')
a.set_xlabel("Hedges' g"); a.set_ylabel('Standard error of g'); a.set_xlim(-gmax, gmax)
a.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.62, 1.0)); lab(a, 'a', -0.07)
ins = a.inset_axes([0.07, 0.5, 0.27, 0.42])
zi = pts[np.abs(pts.g) <= 10]
for hb, c in [('freshwater', FW), ('marine', MA)]:
    ins.scatter(zi[zi.Habitat == hb].g, zi[zi.Habitat == hb].SE, s=3, color=c, alpha=0.5, lw=0)
gi = np.linspace(-10, 10, 200); ins.plot(gi, np.sqrt(2 / 3 + gi ** 2 / 12), color='#28251D', lw=0.6)
ins.set_xlim(-10, 10); ins.set_title('|g| ≤ 10', fontsize=7.2, pad=2); ins.tick_params(labelsize=6.8)
b = fig.add_axes([0.72, 0.17, 0.2, 0.75])
vals = [sim.false_positive_rate_conventional, sim.false_positive_rate_cr2]
b.bar([0, 1], vals, 0.55, color=['#7A7974', '#20808D'])
for i, v in enumerate(vals): b.text(i, v + 0.015, f'{100 * v:.1f}%', ha='center', fontsize=7.5)
b.axhline(sim.nominal_rate, color='k', lw=0.6, ls='--'); b.text(1.02, sim.nominal_rate, 'nominal\n5%', fontsize=7.5, ha='left', va='center', transform=matplotlib.transforms.blended_transform_factory(b.transAxes, b.transData))
b.set_xticks([0, 1]); b.set_xticklabels(['Conventional', 'CR2']); b.set_ylim(0, 1)
b.set_ylabel(f'Rejection rate of the Egger-type slope test\n({int(sim.replicates)} null simulations, α = 0.05)')
lab(b, 'b', -0.25)
save(fig, 'ED7')
print('figures written to', OUT)

# ======================= Main Figs 1-2 (separate module, same inputs) =======================
import runpy
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'make_main_figs_1_2.py'), run_name='__main__')
