# -*- coding: utf-8 -*-
"""R1c：按修补脚本重制图 4（现主文 Fig. 4）/ 图 9（现主文 Figure 7）（随包 w7_figs.py 修复版：x₁ 标签、9(b) 符号、9(c) 轴标签），
内容对齐已发表图注（图4(a) x₁ vs μ/(α+μ) + ±2% 带；现主文 Figure 7(b) 取 P=661 代表级联）。"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.4,
    "mathtext.fontset": "cm",
})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
_cands = [os.environ.get('SYMER_F49DATA'),
          os.path.join(HERE, 'data'),
          os.path.join(HERE, os.pardir, 'data'),
          os.path.join(ROOT, 'results')]
R = next(p for p in _cands if p and os.path.exists(os.path.join(p, 'w3_law2_data.json')))
OUTDIR = os.environ.get('SYMER_FIGOUT') or f'{ROOT}/results/figs_main'
os.makedirs(OUTDIR, exist_ok=True)
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "black": "#000000"}

def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)

# ---------------- 图 4（内容对齐图注：x₁ vs μ/(α+μ)，±2% 带） ----------------
d = json.load(open(f'{R}/w3_law2_data.json'))
pts = d['points']
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
eps_mk = {60: ('o', OI['blue']), 600: ('s', OI['blue']), 6000: ('^', OI['blue'])}
xx = np.linspace(0, 1, 50)

ax = axes[0]
for eps, (mk, col) in eps_mk.items():
    sel = [c for c in pts if c['eps'] == eps]
    ax.plot([c['x1_law'] for c in sel], [c['x1_mean'] for c in sel],
            mk, ms=4.5, mfc='none', color=col, label=fr'$\epsilon N={eps}$')
ax.fill_between(xx, xx * 0.98, xx * 1.02, color='0.85', alpha=0.5, lw=0,
                label='±2% band')
ax.plot(xx, xx, '--', lw=0.8, color='0.6')
ax.set_xlabel(r'law $\mu/(\alpha+\mu)$')
ax.set_ylabel(r'$x_1$ (SSA)')
ax.set_xlim(0.1, 0.9); ax.set_ylim(0.1, 0.9)
ax.legend(frameon=False, fontsize=6.5, loc='upper left')
ax.grid(False)
tag(ax, '(a)')

ax = axes[1]
eps_mk2 = {60: ('o', OI['verm']), 600: ('s', OI['verm']), 6000: ('^', OI['verm'])}
for eps, (mk, col) in eps_mk2.items():
    sel = [c for c in pts if c['eps'] == eps]
    ax.plot([c['share2_law'] for c in sel], [c['share2'] for c in sel],
            mk, ms=4.5, mfc='none', color=col, label=fr'$\epsilon N={eps}$')
ax.fill_between(xx, xx * 0.98, xx * 1.02, color='0.85', alpha=0.5, lw=0,
                label='±2% band')
ax.plot(xx, xx, '--', lw=0.8, color='0.6')
ax.set_xlabel(r'law $\alpha/(\alpha+\mu)$')
ax.set_ylabel(r'$x_2/(x_1+x_2)$ (SSA)')
ax.set_xlim(0.1, 0.9); ax.set_ylim(0.1, 0.9)
ax.legend(frameon=False, fontsize=6.5, loc='upper left')
ax.grid(False)
tag(ax, '(b)')
fig.tight_layout()
fig.savefig(f'{OUTDIR}/fig4-law2-16bin.pdf', bbox_inches='tight')
fig.savefig(f'{OUTDIR}/fig4-law2-16bin.png', bbox_inches='tight')
plt.close(fig)
print('fig4 saved')

GRAD = {'blue': ('#8FBFF2', '#3E56A8'), 'orange': ('#FFB078', '#C14B4B')}
def grad_bar(ax, xc, lo, hi, color, width=0.5, edge_lw=0.9):
    import matplotlib.colors as mcolors
    from matplotlib.patches import Rectangle
    if color not in GRAD:
        import matplotlib.colors as mcolors
        _hex = mcolors.to_hex(mcolors.to_rgb(color)).lower()
        color = 'orange' if _hex == mcolors.to_hex(mcolors.to_rgb('#D55E00')).lower() else 'blue'
    c_top, c_bot = GRAD[color]
    cmap = mcolors.LinearSegmentedColormap.from_list('g', [c_bot, c_top])
    grad = np.linspace(0, 1, 512).reshape(-1, 1)
    im = ax.imshow(grad, extent=[xc - width / 2, xc + width / 2, lo, hi],
                   aspect='auto', origin='lower', cmap=cmap,
                   interpolation='bilinear', zorder=3)
    clip = Rectangle((xc - width / 2, lo), width, hi - lo, transform=ax.transData)
    im.set_clip_path(clip)
    ax.add_patch(Rectangle((xc - width / 2, lo), width, hi - lo, fill=False,
                 edgecolor=c_bot, lw=edge_lw, zorder=4))

# ---------------- 现主文 Figure 7（原编号图 9；两面板：(a) 截距柱状图；(b) α̂ 区间+中位数点） ----------------
m = json.load(open(f'{R}/w5_main_results.json'))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))

ax = axes[0]
ths = [b['theta_h'] for b in m['theta']]
meds = [b['ic_med'] for b in m['theta']]
lo = [b['ic_med'] - b['ic_ci'][0] for b in m['theta']]
hi = [b['ic_ci'][1] - b['ic_med'] for b in m['theta']]
for k in range(3):
    grad_bar(ax, k, 0.0, meds[k], OI['blue'], width=0.37)
ax.errorbar(range(3), meds, yerr=[lo, hi], fmt='none', capsize=3,
            ecolor='0.25', elinewidth=1.0, zorder=6)
ax.set_xticks(range(3))
ax.set_xticklabels(['2', '6', '24'])
ax.set_xlim(-0.5, 2.5)
ax.set_xlabel(r'$\theta$ (h)')
ax.axhline(1.0, ls='--', lw=0.9, color='0.35')
ax.text(0.03, 0.90, 'theory value 1 (parameter-free)', transform=ax.transAxes,
        fontsize=6.8, color='0.35', va='top')
ax.set_ylabel(r'$a$')
ax.set_ylim(0, 1.5)
ax.grid(False)
tag(ax, '(a)')

ax = axes[1]
from matplotlib.patches import Patch
for k, blk in enumerate(m['theta']):
    lo_, hi_ = blk['alpha_pooled_ci']
    if k == 1:
        grad_bar(ax, 1 - 0.225, lo_, hi_, OI['blue'], width=0.33)
        ax.plot([1 - 0.225], [blk['alpha_pooled']], 'o', ms=5, color='0.15', zorder=5)
    else:
        grad_bar(ax, k, lo_, hi_, OI['blue'], width=0.33)
        ax.plot([k], [blk['alpha_pooled']], 'o', ms=5, color='0.15', zorder=5)
re = m['re_view']
ci = re['alpha_pooled_ci']
if isinstance(ci, str):
    ci = json.loads(ci)
grad_bar(ax, 1 + 0.225, ci[0], ci[1], OI['verm'], width=0.33)
ax.plot([1 + 0.225], [re['alpha_pooled']], 'o', ms=5, color='0.15', zorder=5)
ax.set_yscale('log')
ax.set_ylim(8e-4, 4e-1)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(['2', '6', '24'])
ax.set_xlim(-0.5, 2.5)
ax.set_xlabel(r'$\theta$ (h)')
ax.set_ylabel(r'$\hat{\alpha}$')
ax.grid(False)
ax.legend(handles=[Patch(facecolor=GRAD['blue'][1], edgecolor='none', label='retweet view ($\\theta$ = 2, 6, 24 h)'),
                   Patch(facecolor=GRAD['orange'][1], edgecolor='none', label='RE view ($\\theta$ = 6 h)')],
          frameon=False, fontsize=6.4, loc='lower left')
tag(ax, '(b)')
fig.tight_layout()
fig.savefig(f'{OUTDIR}/fig7-realcascades-16bin.pdf', bbox_inches='tight')
fig.savefig(f'{OUTDIR}/fig7-realcascades-16bin.png', bbox_inches='tight')
print('fig7-realcascades-16bin saved (2 panels)')
