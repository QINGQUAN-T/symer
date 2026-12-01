# -*- coding: utf-8 -*-
"""R1d：图 7（network CI）修订版——三项用户指示：
  1) 去网格（(a)(b) 两面板，全局偏好同 fig3/5/6）；
  2) (a) Legend 从左下移到右上角（右上为衰减尾部的空白区，无碰撞）；
  3) 横纵轴去英文描述词、只留数学式/参数（如图6）：(a) x=⟨k⟩、y=|x₂/(x₁+x₂)−α/(α+μ)| (%)；
     (b) y=|x₂/(x₁+x₂)−α/(α+μ)| (%) at ⟨k⟩≃8（两行）；
  5) (b) 横轴贴边：xlim(-0.35, 5.35)，首末柱与轴间留白收紧至 0.05 数据单位（用户指示）；
  4) (b) 柱状图改用项目内最新图9（R1c 重制版）的渐变样式：
     grad_bar = 512 级 imshow 纵向渐变 + Rectangle 裁剪 + 深色描边（render_fig49_16bin.py 同款）；
     配色沿用图9：blue (#8FBFF2→#3E56A8)、orange (#FFB078→#C14B4B)，绿组新增同构对
     (#A2E3C9→#1D7A5F)；CI 须改用图9范式 errorbar(fmt='none', ecolor 0.25, capsize 3)。
其余保持包版：数据 w7_network_ci.json（10图×3种子 95% CI；scan: μ/α/N 三组六柱），
(a) 拟合线标签沿用包内 fit 指数与 CI，(b) 组分隔线、ylim、轴题不变（纵轴文字未获指示不改动）。
输出: results/figs_si/figS2-networkci.pdf+png
用法: python3 render_fig7.py；SYMER_DATA 指向包内 results 目录，SYMER_FIGOUT 覆盖输出目录。
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
_cands = [os.environ.get('SYMER_DATA'),
          os.path.join(HERE, 'data'),
          os.path.join(HERE, os.pardir, 'data'),
          os.path.join(HERE, os.pardir, 'results')]
DATA_DIR = next(p for p in _cands if p and os.path.exists(os.path.join(p, 'w7_network_ci.json')))
ROOT = os.environ.get('SYMER_ROOT') or os.path.dirname(HERE)
OUTDIR = os.environ.get('SYMER_FIGOUT') or os.path.join(ROOT, 'results', 'figs_si')
os.makedirs(OUTDIR, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "mathtext.fontset": "cm",
})
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73", "orange": "#E69E00"}

# 图9 同款渐变对（top 亮 / bottom 深）；绿组为同构新增
GRAD = {'blue': ('#8FBFF2', '#3E56A8'), 'orange': ('#FFB078', '#C14B4B'),
        'green': ('#A2E3C9', '#1D7A5F')}


def grad_bar(ax, xc, lo, hi, color, width=0.5, edge_lw=0.9):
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


def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)


net = json.load(open(f'{DATA_DIR}/w7_network_ci.json'))
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))

# ---------------- (a) 偏差 vs <k>：模拟点 + 幂律拟合 ----------------
ax = axes[0]
pts = net['exp']
zz = np.array([p['k'] for p in pts], float)
dv = np.array([p['dev_mean'] for p in pts], float)
er = np.array([p['dev_sd'] for p in pts], float) * 1.96
ax.errorbar(zz, dv, yerr=er, fmt='o-', ms=4, lw=1, color=OI['blue'],
            capsize=2, label='simulation (10 graphs $\\times$ 3 seeds)')
fit = net['fit']
sl, ic = np.polyfit(np.log(zz), np.log(dv), 1)
xs = np.geomspace(zz.min() * 0.85, zz.max() * 1.15, 50)
ax.plot(xs, np.exp(ic) * xs ** sl, '--', lw=0.9, color=OI['orange'],
        label=fr'fit $\langle k\rangle^{{-{fit["exponent"]:.2f}}}$ '
              fr'[{-fit["hi"]:.2f}, {-fit["lo"]:.2f}]')
ax.grid(False)                                    # R1d：去网格
ax.set_xlabel(r'$\langle k\rangle$')                                  # R1d：去描述词（如图6）
ax.set_ylabel(r'$|x_2/(x_1+x_2)-\alpha/(\alpha+\mu)|$ (%)')          # R1d：数学式（图注记号）
ax.set_ylim(0, 16)
ax.legend(loc='upper right', frameon=False, fontsize=7)  # R1d：左下→右上（用户指示）
tag(ax, '(a)')

# ---------------- (b) 参数扫描：三组六柱，图9渐变样式 ----------------
ax = axes[1]
groups = [
    [s for s in net['scan'] if s['label'] in ('mu0.5', 'mu1', 'mu2')],
    [s for s in net['scan'] if s['label'] in ('a0.5', 'a3')],
    [s for s in net['scan'] if s['label'] == 'N5e3'],
]
ticklabels, vals, errs, cols = [], [], [], []
for grp, col in zip(groups, ['blue', 'orange', 'green']):
    for s in grp:
        vals.append(s['dev_mean']); errs.append(1.96 * s['dev_sd']); cols.append(col)
        lab = {'mu0.5': r'$\mu=0.5$', 'mu1': r'$\mu=1$', 'mu2': r'$\mu=2$',
               'a0.5': r'$\alpha=0.5$', 'a3': r'$\alpha=3$',
               'N5e3': r'$N=5{\times}10^3$'}[s['label']]
        ticklabels.append(lab)
for x, (v, e, c) in enumerate(zip(vals, errs, cols)):
    grad_bar(ax, x, 0.0, v, c, width=0.6)         # R1d：图9渐变柱
ax.errorbar(range(len(vals)), vals, yerr=errs, fmt='none', capsize=3,
            ecolor='0.25', elinewidth=1.0, zorder=6)   # R1d：图9范式 CI 须
ax.axvline(2.5, color='0.8', lw=0.7)             # 组分隔（蓝|橙边界；5.5 线随贴边出轴移除）
ax.set_xlim(-0.35, 5.35)                          # R1d：端柱贴边，消除首柱与纵轴间留白（0.05 缓冲护描边/须帽）
ax.set_xticks(range(len(vals))); ax.set_xticklabels(ticklabels, fontsize=7.5)
ax.set_ylim(0, 19)
ax.set_ylabel('$|x_2/(x_1+x_2)-\\alpha/(\\alpha+\\mu)|$\n'
        '(%) at $\\langle k\\rangle\\simeq 8$')               # R1d：数学式+k条件（两行）
ax.grid(False)                                    # R1d：去网格
tag(ax, '(b)')

fig.tight_layout()
out = f'{OUTDIR}/figS2-networkci.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('figS2-networkci saved (R1d: grids off, (a) legend upper right,')
print('  (b) gradient bars per latest fig9 style + fig9-style CI whiskers)')
print('output:', out)
print('(a) 拟合指数:', fit['exponent'], 'CI [', -fit['hi'], ',', -fit['lo'], ']')
