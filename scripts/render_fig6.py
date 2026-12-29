# -*- coding: utf-8 -*-
"""R1d：图 6 μ-sweep 重制（复原 Word 内嵌版三条 μ 设计，2026-11-28 用户裁定版本）。

(a) reach 失效边界: 三条 quenched 曲线（μ=0.5/1/2，圆点）+ 三条 HMF annealed 三角
    （修正 reach = 1 − (x1+x2)_f − i_f，近饱和）+ MF 参考线 R_f=1；
(b) 组分偏差 |x₂/(x₁+x₂)−α/γ| (%) log–log: 三条 Poisson μ 曲线各带幂律拟合虚线
    guide + SF τ=2.5 方块 / τ=3 菱形（matched ⟨k⟩≈7）+ ±2% 参考线。

数据: results/w6_failure_boundary_data.json（μ=0.5，正文数值出处）
    + data/w6_boundary_data_mu{1,2}.json（补臂，w6_boundary_mu_sweep.py 生成）
    SF 臂仅在 μ=0.5 存档（与 Word 内嵌版一致）。
风格: R1d 家族（serif+CM、去网格、OI 配色、tag 左上标题）。
自包含: 不 import 包内模块；SYMER_ROOT / SYMER_FIGOUT 可覆盖路径。
输出: results/figs_si/figS1-boundary.pdf+png
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('SYMER_ROOT') or os.path.dirname(HERE)
OUTDIR = os.environ.get('SYMER_FIGOUT') or f'{ROOT}/results/figs_si'
os.makedirs(OUTDIR, exist_ok=True)

OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "black": "#000000"}
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False,                                # R1d：去网格
    "mathtext.fontset": "cm",
})

def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)

def load(name):
    _c = [os.path.join(os.environ['SYMER_F6DATA'], name) if os.environ.get('SYMER_F6DATA') else None,
          os.path.join(HERE, 'data', name),
          os.path.join(HERE, os.pardir, 'data', name),
          os.path.join(ROOT, 'results', name)]
    return json.load(open(next(p for p in _c if p and os.path.exists(p))))

d05 = load('w6_failure_boundary_data.json')   # μ=0.5（正文数值出处）
d1 = load('w6_boundary_data_mu1.json')        # μ=1 补臂
d2 = load('w6_boundary_data_mu2.json')        # μ=2 补臂
ARMS = [(d05, OI['verm'], 0.5), (d1, OI['purple'], 1.0), (d2, OI['blue'], 2.0)]
KS = [r['k'] for r in d05['reach']]

fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))

# ---------------- (a) reach 失效边界：3 μ quenched + 3 μ HMF + MF 线 ----------------
ax = axes[0]
for d, col, mu in ARMS:
    rf = [r['reach_mean'] for r in d['reach']]
    er = [r['reach_sd'] for r in d['reach']]
    ax.errorbar(KS, rf, yerr=er, fmt='o-', ms=4, lw=1, color=col,
                capsize=2, label=fr'quenched $\mu={mu:g}$')
    hmf = [r['hmf_reach'] for r in d['reach']]   # v0.1.6: HMF reach = 1-i_f
    ax.plot(KS, hmf, '^', ms=4, lw=0.8, ls='--', color=col, alpha=0.85,
            label=fr'HMF annealed $\mu={mu:g}$')
ax.axhline(1.0, ls='--', lw=0.7, color='0.55')
ax.text(0.97, 0.965, 'MF: $R_f=1$', transform=ax.transAxes, ha='right',
        fontsize=7, color='0.4')
ax.set_xscale('log')
ax.set_xticks(KS); ax.set_xticklabels([str(k) for k in KS])
ax.minorticks_off()
rf_all = [v for r in d05['reach'] for v in
          [r['reach_mean'], r['hmf_reach']]] + \
         [v for dd in (d1, d2) for r in dd['reach'] for v in
          [r['reach_mean'], r['hmf_reach']]]
ax.set_ylim(min(rf_all) - 0.015, 1.012)   # v0.1.6b：按全部序列自适应，避免裁切
ax.set_xlabel(r'$\langle k\rangle$')          # R1d：去描述词（与图7一致）
ax.set_ylabel(r'$R_f/N$')                      # R1d：裸符号（reach 见图注）
# 图例左缘对齐 k=6 刻度（log 轴占比 0.176），右缘收进框内
ax.legend(loc='lower left', bbox_to_anchor=(0.176, 0.02), ncols=2,
          frameon=False, fontsize=6.3, columnspacing=0.9, handletextpad=0.4)
tag(ax, '(a)')

# ---------------- (b) 组分偏差 vs <k>（log-log，3 μ + SF + ±2%） ----------------
ax = axes[1]
for d, col, mu in ARMS:
    dev = [abs(r['dev_mean']) for r in d['ledger_dev_poisson']]
    desd = [r['dev_sd'] for r in d['ledger_dev_poisson']]
    ax.errorbar(KS, dev, yerr=desd, fmt='o-', ms=4, lw=1, color=col,
                capsize=2, label=fr'Poisson $\mu={mu:g}$')
    # 每 μ 幂律拟合虚线 guide（log-log OLS；xx 取 log k）
    lk, ld = np.log(KS), np.log(dev)
    sl, ic = np.polyfit(lk, ld, 1)
    xx = np.log([KS[0], KS[-1]])
    ax.plot([KS[0], KS[-1]], np.exp(ic + sl * xx), '--', lw=0.8, color=col,
            alpha=0.75)
for r in d05['ledger_dev_sf']:
    mk, mcol = ('s', OI['green']) if r['tau'] == 2.5 else ('D', OI['orange'])
    ax.errorbar([r['k_matched']], [abs(r['dev_mean'])], yerr=[r['dev_sd']],
                fmt=mk, ms=5, color=mcol, capsize=2,
                label=fr'SF $\tau={r["tau"]:g}$')
ax.axhline(2.0, ls=':', lw=0.8, color='0.5')
ax.text(25, 2.08, '2%', ha='center', va='bottom', fontsize=7, color='0.4')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xticks(KS); ax.set_xticklabels([str(k) for k in KS])
ax.minorticks_off()
ax.set_ylim(1.8, 22)
ax.set_xlabel(r'$\langle k\rangle$')          # R1d：去描述词（与图7一致）
ax.set_ylabel(r'relative composition deviation (%)')   # 100|share/law-1|
ax.legend(loc='lower left', frameon=False, fontsize=6.8, handletextpad=0.4)
tag(ax, '(b)')

fig.tight_layout()
out = f'{OUTDIR}/figS1-boundary.pdf'
fig.savefig(out, bbox_inches='tight')
fig.savefig(out.replace('.pdf', '.png'), bbox_inches='tight')
plt.close(fig)
print('figS1-boundary saved (v0.1.6: consistent reach for quenched & HMF; relative-dev axis)')
print('output:', out)
