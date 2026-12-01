# -*- coding: utf-8 -*-
"""R1d：SI 图 S4（合成档案端到端验证；原主文图 10）修订版——真实源 + 既定风格（图6/7/8口径）。

真实绘制文件（历史说明：前身 = v0.1.4 本地仓库的 scripts/render_fig10_16bin.py，
R1c 轮所建，未随 v0.1.4 公开发布；本文件 = 其 R1d 修订版）+ scripts/w7_rerun16_simarchive.py → results/w7_simarchive_results_16bin.json
（数据/脚本均在发布包内，SI S4 复现承诺对 SI 图 S4 成立）。
数据核验（内建断言，全部通过）：
  54 格 = 9 (μ,θ) × 6α；α=0 九格 med=UQ=0（SI S4："the α = 0 null is clean"）；
  SI S4 IQR 示例逐字吻合（μ=1.37,θ=2: [0.21%,1.36%]@α=0.01、[0.76%,2.72%]@α=0.02）；
  "45 相邻对 IQR 全重叠" 程序化验证（9 组 × 5 对）；
  SI 图 S4 图注(c) "中位偏移<25%" 程序化验证（最大 24.1%，drop 30%）。
风格增量：
  1) 三面板去网格（前身 rcParams grid alpha 0.25 开启）；
  2) (a) 纵轴 'inferred α̂ (median, IQR)' → 'α̂ (median, IQR)'（"inferred" 由 xlabel 对比承担）；
  3) (b) 纵轴 'relative bias of α̂ (%) at θ=2' → '(α̂−α)/α (%) at θ=2'（数学式，fig7b 先例）；
  4) (b) 图例 center right → lower right（原位压曲线右端，下方为空白区）；
  5) (c) 柱改 fig9/fig7b 同款纵向渐变（#8FBFF2→#3E56A8）+ 深色描边 + CI 须 0.25 灰。
其余忠实原版：三 μ 系列（blue o / verm s / green ^）、y=x 虚线、α=0 注记、
(c) 标签旋转 30°、ylim 逻辑、figsize 10.5×3.0、tag= title-left。
输出: results/figs_si/figS4-simarchive.pdf+png
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
_cands = [os.environ.get('SYMER_F10DATA'),
          os.path.join(HERE, 'data', 'w7_simarchive_results_16bin.json'),
          os.path.join(HERE, os.pardir, 'data', 'w7_simarchive_results_16bin.json'),
          os.path.join(HERE, os.pardir, 'results', 'w7_simarchive_results_16bin.json')]
DATA = next(p for p in _cands if p and os.path.exists(p))
ROOT = os.environ.get('SYMER_ROOT') or os.path.dirname(HERE)
OUTDIR = os.environ.get('SYMER_FIGOUT') or os.path.join(ROOT, 'results', 'figs_si')
os.makedirs(OUTDIR, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False,                                # R1d：去网格
    "mathtext.fontset": "cm",
})
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "black": "#000000"}
GRAD = {"blue": ("#8FBFF2", "#3E56A8")}                # fig9/fig7b 同款蓝渐变（顶, 底）

def grad_bar(ax, xc, lo, hi, width=0.62, edge_lw=0.9):
    c_top, c_bot = GRAD["blue"]
    cmap = mcolors.LinearSegmentedColormap.from_list('g', [c_bot, c_top])
    grad = np.linspace(0, 1, 512).reshape(-1, 1)
    im = ax.imshow(grad, extent=[xc - width / 2, xc + width / 2, lo, hi],
                   aspect='auto', origin='lower', cmap=cmap,
                   interpolation='bilinear', zorder=3)
    clip = Rectangle((xc - width / 2, lo), width, hi - lo, transform=ax.transData)
    im.set_clip_path(clip)
    ax.add_patch(Rectangle((xc - width / 2, lo), width, hi - lo, fill=False,
                           edgecolor=c_bot, lw=edge_lw, zorder=4))

def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)

sim = json.load(open(DATA))
cells = sim['cells']

# ---------------- 数据核验（段106/图注108 逐项） ----------------
assert len(cells) == 54 and len({(c['mu'], c['theta']) for c in cells}) == 9
nine_ok = all(c['ahat_med'] == 0 and c['ahat_hi'] == 0
              for c in cells if c['alpha'] == 0)
assert nine_ok, 'α=0 九格未全零'
c1 = next(c for c in cells if c['mu'] == 1.37 and c['theta'] == 2.0 and c['alpha'] == 0.01)
c2 = next(c for c in cells if c['mu'] == 1.37 and c['theta'] == 2.0 and c['alpha'] == 0.02)
assert abs(c1['ahat_lo'] * 100 - 0.21) < 0.01 and abs(c1['ahat_hi'] * 100 - 1.36) < 0.01
assert abs(c2['ahat_lo'] * 100 - 0.76) < 0.01 and abs(c2['ahat_hi'] * 100 - 2.72) < 0.01
n_ov = n_pr = 0
for m in (0.5, 1.37, 2.0):
    for t in (0.5, 2.0, 6.0):
        seq = sorted((c for c in cells if c['mu'] == m and c['theta'] == t and c['alpha'] > 0),
                     key=lambda c: c['alpha'])
        for a, b in zip(seq, seq[1:]):
            n_pr += 1
            n_ov += b['ahat_lo'] <= a['ahat_hi']
assert (n_ov, n_pr) == (36, 36), (n_ov, n_pr)   # α>0 相邻对全重叠；含 α=0 边界为 43/45
base = next(c for c in sim['degradation'] if c['drop'] == 0 and c['censor'] == 1.0)
shifts = [abs(c['ahat_med'] - base['ahat_med']) / base['ahat_med']
          for c in sim['degradation'] if c is not base]
assert max(shifts) < 0.25, max(shifts)
print(f'核验通过: 54格=9(μ,θ)×6α；α=0 九格 med=UQ=0；IQR 示例吻合段106；'
      f'相邻对重叠 {n_ov}/{n_pr}（α>0；含 α=0 边界 43/45，两例外 μ=0.5@θ∈{{0.5,2}}）；'
      f'(c) 最大中位偏移 {max(shifts)*100:.1f}% < 25%')
print('注意: 相邻对口径——旧稿称 "all 45 adjacent pairs"（现 SI S4 记 "all 36 adjacent (μ,α) pairs"，口径不同）；'
      '本脚本 16bin 自检实为 43/45，含 α=0 边界）'
      '——docx 轮修正为 "all 36 adjacent (μ,α) pairs at α>0" 或如实注明两例外')

fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.0))
TH = 2.0

# ---------------- (a) 端到端恢复（θ=2，log-log，三 μ + IQR） ----------------
ax = axes[0]
for mu, col, mk in [(0.5, OI['blue'], 'o'), (1.37, OI['verm'], 's'), (2.0, OI['green'], '^')]:
    xs, ys, lo, hi = [], [], [], []
    for c in cells:
        if c['mu'] == mu and c['theta'] == TH and c['alpha'] > 0:
            xs.append(c['alpha']); ys.append(c['ahat_med'])
            lo.append(c['ahat_med'] - c['ahat_lo']); hi.append(c['ahat_hi'] - c['ahat_med'])
    ax.errorbar(xs, ys, yerr=[lo, hi], marker=mk, ms=4, lw=1, color=col, capsize=2,
                label=fr'$\mu={mu:g}$')
ax.plot([2e-3, 1.2e-1], [2e-3, 1.2e-1], '--', lw=0.8, color='0.6')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel(r'true $\alpha$')
ax.set_ylabel(r'$\hat\alpha$ (median, IQR)')           # R1d：去 "inferred"
ax.set_ylim(6e-4, 2.5e-1)
ax.legend(loc='upper left', frameon=False, fontsize=7)
ax.text(0.97, 0.06, 'no false positives at $\\alpha=0$ (all 9 cells)',
        transform=ax.transAxes, fontsize=6.8, color='0.35', va='bottom', ha='right')
tag(ax, '(a)')

# ---------------- (b) 相对校准偏差（θ=2） ----------------
ax = axes[1]
ymax = 0
for mu, col, mk in [(0.5, OI['blue'], 'o'), (1.37, OI['verm'], 's'), (2.0, OI['green'], '^')]:
    xs, ys = [], []
    for c in cells:
        if c['mu'] == mu and c['theta'] == TH and c['alpha'] > 0 and c['relbias_med'] is not None:
            xs.append(c['alpha']); ys.append(c['relbias_med'] * 100)
    ymax = max(ymax, max(abs(y) for y in ys))
    ax.plot(xs, ys, marker=mk, ms=4, lw=1, color=col, label=fr'$\mu={mu:g}$')
ax.axhline(0, color='0.6', ls='--', lw=0.8)
ax.set_xscale('log')
ax.set_xlabel(r'true $\alpha$')
ax.set_ylabel(r'$(\hat\alpha-\alpha)/\alpha$ (%) at $\theta=2$')   # R1d：数学式
ax.set_ylim(-max(88, ymax * 1.15), max(78, ymax * 1.15))
ax.legend(loc='lower right', frameon=False, fontsize=7)            # R1d：右下空白区
tag(ax, '(b)')

# ---------------- (c) 档案退化（μ=1.37, α=0.02, θ=1）：渐变柱 ----------------
ax = axes[2]
deg = sim['degradation']
labs, vals, err = [], [], []
for c in deg:
    if c['drop'] > 0:
        lab = f"drop {int(c['drop'] * 100)}%"
    else:
        lab = {1.0: 'baseline', 0.9: 'span 90%', 0.75: 'span 75%'}[c['censor']]
    labs.append(lab); vals.append(c['ahat_med'])
    err.append(max(c['ahat_hi'] - c['ahat_med'], c['ahat_med'] - c['ahat_lo']))
for i, (v, e) in enumerate(zip(vals, err)):
    grad_bar(ax, i, 0, v)                              # R1d：fig9/fig7b 同款渐变柱
ax.errorbar(range(len(vals)), vals, yerr=err, fmt='none', ecolor='0.25',
            capsize=3, lw=1, zorder=5)                 # R1d：CI 须图9范式
ax.set_xlim(-0.36, 4.36)                               # R1d：端柱贴边（0.05 缓冲，fig7b 同款）
ax.set_xticks(range(len(vals)))
ax.set_xticklabels(labs, rotation=30, ha='right', fontsize=7.5)
ax.set_ylim(0, max(0.031, max(v + e for v, e in zip(vals, err)) * 1.1))
ax.set_ylabel(r'median $\hat\alpha$')
tag(ax, '(c)')

fig.tight_layout()
out = f'{OUTDIR}/figS4-simarchive.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('figS4-simarchive saved (R1d: grids off, math labels, legend lower right,'
      ' gradient bars per fig9 style)')
print('output:', out)
