# -*- coding: utf-8 -*-
"""R1d 第 6 轮：图 3（Law I）修订（定稿候选）。
(a) 尾部坍缩：
  - 统一口径：三条曲线都只画 t≥1 段（μ=1 的 ln(e·t) 因子在 t<1 无定义/为负，
    t<1 段是代码钳位桥接——假弯折；其余 μ 同口径截齐）；
  - 三曲线在 t=1 处因子恰都为 1，共同起点 (1, ≈0.997)，随后按三种终态扇形展开；
  - y 轴范围随截断收紧为 [0.85, 35]（数据纵程 [0.966, 26.7]），避免底部大段空白；
  - 横纵刻度均为 10 的幂方（默认 log formatter，mathtext cm）；
  - 无网格、无参考线；Legend 右上（t>100 后曲线贴底，右上全空）。
(b) 相平面渐近：
  - x 轴起点收到可见段（mu=1 线从 i=3.6e-7 起可见），刻度 10^-6/10^-4/10^-2/10^0；
  - 恢复沿蓝实线的幂律虚线 guide（S/i ∝ i^{-1/2} 理论参考）；
  - 横纵刻度均为 10 的幂方；新增 μ 图例右上。
inset（(a) 右下）：尾部特写窗（线性 y 0.8–1.2），x 同口径 t≥1，刻度 10^0/10^2/10^4。
数据源: results/w3_law1_data.json（不变）。输出: results/figs_main/fig3-law1.pdf+png
自包含：不 import 包内其他模块；SYMER_ROOT / SYMER_FIGOUT 可覆盖路径。
"""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter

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

TMIN = 1.0   # 统一：三条曲线都只画 t≥1 段

_cands = [os.environ.get('SYMER_F3DATA'),
          os.path.join(HERE, 'data', 'w3_law1_data.json'),
          os.path.join(HERE, os.pardir, 'data', 'w3_law1_data.json'),
          os.path.join(ROOT, 'results', 'w3_law1_data.json')]
d = json.load(open(next(p for p in _cands if p and os.path.exists(p))))
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))

# ============ (a) 尾部坍缩：t≥1 + 幂方刻度 ============
ax = axes[0]
cols = {0.5: OI['blue'], 1.0: OI['black'], 2.0: OI['verm']}
zo = {0.5: 2, 2.0: 2.1, 1.0: 2.2}   # 黑(μ=1)置顶
for c in d['panels']:
    mu = c['mu']
    lab = fr'$\mu={mu:g}$, plateau ${c["plateau_mean"]:.3f}$'
    tt = np.asarray(c['t']); ss = np.asarray(c['scaled'])
    m = tt >= TMIN
    ax.plot(tt[m], ss[m], lw=0.9, color=cols[mu], label=lab, zorder=zo[mu])
ax.grid(False)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_ylim(0.85, 35)                 # t≥1 后数据纵程 [0.966, 26.7]
ax.set_xlabel('$t$')
ax.set_ylabel(r'scaled $i(t)$')       # 横纵刻度默认 10^n 幂方
ax.legend(loc='upper right', frameon=False, fontsize=6.2,
          handlelength=1.1, handletextpad=0.4, labelspacing=0.28,
          borderaxespad=0.3)
tag(ax, '(a)')

# ---- 局部放大 inset：尾部特写窗（线性 y 0.8–1.2），x 同口径 t≥1，右下空白 ----
axin = ax.inset_axes([0.52, 0.28, 0.44, 0.40])   # 上移至中部空白带：下沿离开平台曲线区，标签不再贴曲线
for c in d['panels']:
    tt = np.asarray(c['t']); ss = np.asarray(c['scaled'])
    m = tt >= TMIN
    axin.plot(tt[m], ss[m], lw=0.8, color=cols[c['mu']], zorder=zo[c['mu']])
axin.set_xscale('log'); axin.set_xlim(TMIN, 2e5)
axin.set_ylim(0.8, 1.2)
axin.xaxis.set_major_locator(FixedLocator([1.0, 1e2, 1e4]))   # 10^0 / 10^2 / 10^4
axin.yaxis.set_major_locator(FixedLocator([0.8, 1.0, 1.2]))   # 线性窗用数值刻度
axin.xaxis.set_minor_formatter(NullFormatter())
axin.tick_params(labelsize=6, pad=1.5, length=2, gridOn=False)
for s_ in axin.spines.values():
    s_.set_visible(True); s_.set_linewidth(0.5)
axin.set_facecolor('white')
axin.grid(False)

# ============ (b) 相平面渐近：x 收到可见段 + 幂律 guide + 幂方刻度 ============
ax = axes[1]
for c in d['panels']:
    mu = c['mu']
    ax.plot(c['i'], c['S_over_i'], lw=0.9, color=cols[mu], label=fr'$\mu={mu:g}$')
ii = np.geomspace(2.5e-7, 1.3, 80)
ax.plot(ii, 1.9 * ii ** -0.5, ':', lw=0.8, color='0.5')   # 幂律 guide（沿线虚线）
ax.grid(False)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlim(2.5e-7, 1.5)
ax.set_ylim(0.5, 1e3)
ax.xaxis.set_major_locator(FixedLocator([1e-6, 1e-4, 1e-2, 1.0]))
ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel('$i$'); ax.set_ylabel('$S/i$')               # 横纵刻度默认 10^n 幂方
ax.legend(loc='upper right', frameon=False, fontsize=6.2,
          handlelength=1.1, handletextpad=0.4, labelspacing=0.28,
          borderaxespad=0.3)
tag(ax, '(b)')

fig.tight_layout()
out = f'{OUTDIR}/fig3-law1.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('fig3-law1 saved (R1d-6: all curves t>=1, log-log 10^n ticks both panels,')
print('  ylim tightened to data, inset x>=1, power-law guide kept)')
print('output:', out)
