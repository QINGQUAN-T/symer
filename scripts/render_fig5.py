# -*- coding: utf-8 -*-
"""R1d：重制图 5（网络账本：池化 vs 历史分辨）——
1) 去掉框内网格（(a)(b) 两面板）；
2) Legend 统一放左上角：(a) 图例右上→左上（ylim 顶留净空避峰）；(b) 图例左上；
3) (b) 由"两点散点+MF对角线"改为分组柱状图（用户指示：两点散点易被误读为两点拟合）：
   灰柱=MF law α/(α+μ)，蓝/橙柱=network SSA（与 (a) α 配色一致），柱顶标偏差 -12.6%/-3.5%；
4) 其余保持包版设计：CI 带、95% CI overlap 标注；
5) (b) 柱状图改渐变立体效果（fig9/fig7b/fig10c 同款 512 级纵向渐变+深描边；
   灰=MF law 参考柱（灰渐变），蓝/橙=network SSA，图例改深色端 Patch 代理）；
6) SSA 数据柱加误差棒：16 轨迹 95% 区间 [p2.5, p97.5]（与 (a) CI 带同口径）；
   MF law 为解析预测不设棒；柱顶偏差标注保留。
数据源: results/w6_network_ledger_data.json（v0.1.3，N=2e4，<k>=8，mu=0.5，alpha∈{0.5,3}，
        每点 4 图 x 4 种子 = 16 轨迹，ci_overlap_frac=1.0）。
输出: results/figs_main/fig5-networkledger.pdf+png
自包含：不 import 包内其他模块；SYMER_ROOT / SYMER_FIGOUT 可覆盖路径。
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('SYMER_ROOT') or os.path.dirname(HERE)
OUTDIR = os.environ.get('SYMER_FIGOUT') or f'{ROOT}/results/figs_main'
os.makedirs(OUTDIR, exist_ok=True)

OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "black": "#000000"}
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.4,
    "mathtext.fontset": "cm",
})

def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)

_cands = [os.environ.get('SYMER_F5DATA'),
          os.path.join(HERE, 'data', 'w6_network_ledger_data.json'),
          os.path.join(HERE, os.pardir, 'data', 'w6_network_ledger_data.json'),
          os.path.join(ROOT, 'results', 'w6_network_ledger_data.json')]
d = json.load(open(next(p for p in _cands if p and os.path.exists(p))))
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))

# ---------------- (a) 池化轨迹：无网格；Legend 左上 ----------------
ax = axes[0]
t = np.array(d['traj']['a0.5'][0]['t'])
band_top = None
for key, col, lab in [('a0.5', OI['blue'], r'$\alpha=0.5$'),
                      ('a3', OI['verm'], r'$\alpha=3$')]:
    arr = np.array([r['S'] for r in d['traj'][key]])
    mean = arr.mean(0)
    lo = np.percentile(arr, 2.5, axis=0)
    hi = np.percentile(arr, 97.5, axis=0)
    ax.plot(t, mean, lw=1, color=col, label=lab)
    ax.fill_between(t, lo, hi, color=col, alpha=0.2)
    band_top = hi if band_top is None else np.maximum(band_top, hi)
ax.grid(False)                                        # R1d：去网格
ax.set_xscale('log')
ax.set_xlabel('$t$'); ax.set_ylabel('$S(t)/N$')
ov = d['summary']['ci_overlap_frac']
ax.text(0.97, 0.06, 'empirical 2.5%-97.5% run intervals overlap',
        transform=ax.transAxes, ha='right', fontsize=7)
ax.set_ylim(top=0.52)    # 峰值 0.414@t≈1.3 在左侧，顶部留净空避免左上图例压峰
ax.legend(loc='upper left', frameon=False, fontsize=7)  # R1d：右上→左上
tag(ax, '(a)')
print(f'(a) 诊断: 97.5% 带顶 max={band_top.max():.4f} @ t={t[int(np.argmax(band_top))]:.3g}; '
      f'均值 max={max(np.array([r["S"] for r in d["traj"]["a0.5"]]).mean(0).max(), np.array([r["S"] for r in d["traj"]["a3"]]).mean(0).max()):.4f}')

# ---------------- (b) 终态组分 vs MF law：分组柱状图 ----------------
# 原对角线 y=x 是 MF 律在 law 坐标下的恒等线（理论参考，非两点拟合），但两点散点信息量弱
# 且易被误读为拟合（用户指示改柱状图）。逐 α 分组柱：灰柱=MF law α/(α+μ)（图注 "(MF law, gray)"），
# 彩柱=network SSA（颜色与 (a) 的 α 配色一致），柱顶标注对律的偏差（x2_share_dev_pct）。
ax = axes[1]
summ = d['summary']
bw = 0.34
GRAD = {'blue': ('#8FBFF2', '#3E56A8'), 'orange': ('#FFB078', '#C14B4B'),
        'gray': ('#D8D8D8', '#8C8C8C')}   # 渐变立体（fig9/fig7b/fig10c 同款：顶亮→底深）
def grad_bar(ax, xc, lo, hi, color, width=bw, edge_lw=0.9):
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
for i, (key, gcol) in enumerate([('a0.5', 'blue'), ('a3', 'orange')]):
    s = summ[key]
    law = s['law_share']; obs = s['x2_share_mean']; dev = s['x2_share_dev_pct']
    grad_bar(ax, i - bw/2 - 0.02, 0, law, 'gray')      # MF law 参考柱（灰渐变，解析值无误差棒）
    grad_bar(ax, i + bw/2 + 0.02, 0, obs, gcol)        # network SSA 数据柱
    # 误差棒：16 轨迹（4图×4种子）终态 x2/(x1+x2) 的 95% 区间 [p2.5, p97.5]
    # （与 (a) 的 CI 带同口径、同 16 条轨迹）；law 远在区间外 → 偏差显著
    arr = np.array([r['x2'] / (r['x1'] + r['x2']) for r in d['terminal'][key]])
    lo_, hi_ = np.percentile(arr, [2.5, 97.5])
    ax.errorbar(i + bw/2 + 0.02, obs, yerr=[[obs - lo_], [hi_ - obs]], fmt='none',
                ecolor='0.25', capsize=3, lw=1, zorder=6)
    ax.text(i, law + 0.025, f'{dev:+.1f}%'.replace('-', '\u2212'),
            ha='center', fontsize=7, color='0.25', zorder=7)
ax.grid(False)                                        # R1d：去网格
ax.set_xticks([0, 1]); ax.set_xticklabels(['0.5', '3'])
ax.set_xlim(-0.55, 1.55); ax.set_ylim(0, 1.0)
ax.set_xlabel(r'$\alpha$'); ax.set_ylabel(r'$x_2/(x_1+x_2)$')
handles = [Patch(facecolor=GRAD['gray'][1], edgecolor='none',
                 label=r'MF law $\alpha/(\alpha+\mu)$'),
           Patch(facecolor=GRAD['blue'][1], edgecolor='none',
                 label=r'network SSA ($\alpha=0.5$)'),
           Patch(facecolor=GRAD['orange'][1], edgecolor='none',
                 label=r'network SSA ($\alpha=3$)')]
ax.legend(handles=handles, loc='upper left', frameon=False, fontsize=7)  # R1d：左上（统一）
tag(ax, '(b)')

fig.tight_layout()
out = f'{OUTDIR}/fig5-networkledger.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('fig5-networkledger saved (R1d-2: grids off, legends upper left,')
print('  (b) grouped bars: MF law vs network SSA per alpha, dev% annotated)')
print('output:', out)
