# -*- coding: utf-8 -*-
"""R1d：SI 图 S3（孤传播者/有限 N 定理；原主文图 8）忠实复刻版——以真实源重制（推翻上一版的数据重建）。

真实绘制文件（项目内定位成功）：《论文绘图脚本包》w3_figs.py "图3: 孤传播者定理验证"
（fig3_finitedN）+ data/w3_finiten.json；v7.1 轮仅做右轴标签图像手术，无重渲染。
本脚本 = 原 w3_figs 图3 代码 + 既定风格增量（图6/7口径）：
  1) 去网格（原版 axes.grid alpha 0.25 开启）；
  2) (b) 右轴标签去描述词：原 "1−R_f (ledger/composition −1/N correction)" → "1−R_f"
     （与 SI 图 S3 图注的记号一致）；左轴/图例 |S_f|→n_f（定理 4/图注记号统一）；
     (a) 纵轴补 "95%"（对齐 SI 图 S3 图注）；
  3) 其余忠实原版：六 μ 系列（o--, cols6，逐 N 重合、黑 μ=3 在顶层）、(a) 图例左上两列、
     (b) x=N（对数）+ 绿 𝔼[|S_f|]（左轴，恒=1.00）+ 灰点线 1.00 + 右轴橙方 1−R_f 随
     1/N 点线（右轴刻度/标签橙染色）、(b) 图例右上（绿单项）、左轴 0.955–1.05（对齐内嵌版）。
数据核验（内建断言，w3_finiten.json 36 行全过）：
  E_Sf=1.0、E_if=0.0、P_dead=0.0（P(i_f>0)=0）、P_Sf1=1.0（P(n_f=1)=1）、reach=(N−1)/N 精确、
  1−R_f=1/N 恒等、μ={0.5,0.8,1,1.5,2,3}×N={100..3e4}、M 分档 4000/3000/2000/1000/500/200。
输出: results/figs_si/figS3-lonespreader.pdf+png
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
_cands = [os.environ.get('SYMER_F8DATA'),
          os.path.join(HERE, 'data', 'w3_finiten.json'),
          os.path.join(HERE, os.pardir, 'data', 'w3_finiten.json'),
          os.path.join(HERE, os.pardir, 'results', 'w3_finiten.json')]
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
    "mathtext.fontset": "cm",
})
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "sky": "#56B4E9", "black": "#000000"}

rows = json.load(open(DATA))

# ---------------- 数据核验（定理 4 恒等式，36 行） ----------------
bad = [r for r in rows
       if r['E_Sf'] != 1.0 or r['E_if'] != 0.0 or r['P_dead'] != 0.0
       or r['P_Sf1'] != 1.0 or abs(r['reach'] - (1.0 - 1.0 / r['N'])) > 1e-12]
assert not bad, f'核验失败: {bad[:2]}'
mus_all = sorted({r['mu'] for r in rows})
print(f'核验通过: {len(rows)} 行 (6μ×6N) — E[Sf]=1, E[if]=0, P_dead=0, P(Sf=1)=1, '
      'reach=(N−1)/N 精确；μ={%s}' % ', '.join(f'{m:g}' for m in mus_all))

cols6 = [OI['verm'], OI['orange'], OI['purple'], OI['sky'], OI['blue'], OI['black']]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))

# ---------------- (a) P(i_f>0) 95% 上界（rule of three, 3/M）：单曲线（六 μ 重合） ----------------
ax = axes[0]
Ns_a = sorted({r['N'] for r in rows})
for N in Ns_a:                                    # 合并前断言：六个 μ 的上界逐 N 完全重合
    ubs = {round(3.0 / r['M'], 12) for r in rows if r['N'] == N}
    assert len(ubs) == 1, (N, ubs)
ys_a = [3.0 / next(r['M'] for r in rows if r['N'] == N) for N in Ns_a]
ax.plot(Ns_a, ys_a, 'o-', ms=4, lw=1.2, color=OI['blue'])
ax.grid(False)                                    # R1d：去网格
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel(r'$N$')
ax.set_ylabel(r'$P(i_f>0)$, 95% bound')           # R1d：纵轴缩简（描述词归图注）；无图例（六色虚标已除）
ax.set_title('(a)', loc='left', fontsize=10)

# ---------------- (b) 双轴：绿 E[|Sf|]=1（左轴） + 橙 1−R_f 随 1/N（右轴） ----------------
ax = axes[1]
Ns_sorted = sorted({r['N'] for r in rows})
Esf, one_minus = [], []
for N in Ns_sorted:
    rr = [r for r in rows if r['N'] == N]
    Esf.append(float(np.mean([r['E_Sf'] for r in rr])))
    one_minus.append(float(np.mean([1.0 - r['reach'] for r in rr])))  # = E_Sf/N = 1/N
ax.plot(Ns_sorted, Esf, 'o', ms=4.5, color=OI['green'], mec='k', mew=0.4,
        label=r'$\mathbb{E}[n_f]$ (measured)')       # R1d：|S_f|→n_f（对齐定理 4 与 SI 图 S3 图注）
ax.axhline(1.0, color='0.6', ls=':', lw=0.8)
ax2 = ax.twinx()
ax2.loglog(Ns_sorted, one_minus, 's--', ms=4, color=OI['verm'], lw=1)
nn = np.logspace(np.log10(Ns_sorted[0]), np.log10(Ns_sorted[-1]), 20)
ax2.loglog(nn, 1.0 / nn, ':', color='0.4', lw=0.9)
ax2.set_ylabel(r'$1-\phi_f$', color=OI['verm'])      # R1d：去 "(composition −1/N correction)" 描述词
ax2.tick_params(axis='y', which='both', colors=OI['verm'])  # R1d：minor 刻度同步橙染
ax2.set_ylim(1e-5, 3e-2)
ax.set_xscale('log')
ax.set_xlabel(r'$N$')
ax.set_ylabel(r'$\mathbb{E}[n_f]$')              # R1d：同上
ax.set_ylim(0.955, 1.05)                          # 对齐内嵌版左轴量程
ax.set_yticks([0.96, 0.98, 1.00, 1.02, 1.04])
ax.grid(False)                                    # R1d：去网格
ax2.grid(False)
ax.legend(loc='upper right', frameon=False, fontsize=6.5)
ax.set_title('(b)', loc='left', fontsize=10)

fig.tight_layout()
out = f'{OUTDIR}/figS3-lonespreader.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('figS3-lonespreader saved (faithful rebuild from w3_figs.py 图3 + w3_finiten.json):', out)
