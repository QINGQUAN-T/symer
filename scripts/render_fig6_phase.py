# -*- coding: utf-8 -*-
"""R2-CSF 新 Fig 6（重构蓝图路线 B，决策点 D2 已确认合并）：
(a) (μ, g) 平面 g† 有效性相图：两道门（x₁ 律门 / stifler share 门，2% 失效阈，
    数据 results/w7_gstar.json）、经典 MT 线 g=1（正文 §5.2：经典模型高于所有门
    两个数量级）、μ=1 共振竖线、三区着色（exact laws / perturbed / failed）；
(b) 网络失效边界：|x₂/(x₁+x₂)−α/γ| vs ⟨k⟩ 双对数，⟨k⟩^−0.71 参考线
    （w7_network_ci.json fit 块：指数 0.713，CI [0.544, 0.808]，锚在 μ=0.5 曲线
    k=4 处），Poisson 三 μ（μ=0.5 = exp 块 10 实现×3 运行，与正文幂律声明同源；
    μ=1/2 = w6_boundary_data_mu{1,2}.json 补臂 8 (graph,seed)）+ SF 两点
    （w6_failure_boundary_data.json ledger_dev_sf）。
风格：R1d 家族（OI 配色、无网格、serif+CM、符号轴题、tag 左上标题）。
自包含: 不 import 包内模块；SYMER_F6DATA 指向含五份数据的目录可覆盖路径。
输出: fig6-phase.pdf + fig6-phase.png (600 dpi)
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('SYMER_ROOT') or os.path.dirname(HERE)
OUTDIR = os.environ.get('SYMER_FIGOUT') or os.path.join(ROOT, 'results', 'figs_main')
os.makedirs(OUTDIR, exist_ok=True)

OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73",
      "purple": "#CC79A7", "orange": "#E69E00", "black": "#000000"}
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 600,
    "font.family": "serif", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False,
    "mathtext.fontset": "cm",
})

def tag(ax, s):
    ax.set_title(s, loc='left', fontsize=10)

def load(name):
    cands = [os.path.join(os.environ['SYMER_F6DATA'], name)
             if os.environ.get('SYMER_F6DATA') else None,
             os.path.join(HERE, 'data', name),
             os.path.join(HERE, os.pardir, 'data', name),
             os.path.join(ROOT, 'results', name)]
    return json.load(open(next(p for p in cands if p and os.path.exists(p))))

gates = load('w7_gstar.json')['gates']
nci = load('w7_network_ci.json')
d05 = load('w6_failure_boundary_data.json')
d1 = load('w6_boundary_data_mu1.json')
d2 = load('w6_boundary_data_mu2.json')

fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))

# ---------------- (a) g† 有效性相图 (μ, g) 平面 ----------------
ax = axes[0]
mu = np.array([g['mu'] for g in gates])
gx1 = np.array([g['g_x1'] for g in gates])
gsh = np.array([g['g_share'] for g in gates])
YLO, YHI = 0.0035, 2.2
# 三区着色铺满坐标宽度（门外延持值，仅着色；曲线仍在数据范围内）
mu_s = np.concatenate([[0.35], mu, [3.15]])
gmin_s = np.concatenate([[min(gx1[0], gsh[0])], np.minimum(gx1, gsh),
                         [min(gx1[-1], gsh[-1])]])
gmax_s = np.concatenate([[max(gx1[0], gsh[0])], np.maximum(gx1, gsh),
                         [max(gx1[-1], gsh[-1])]])
# exact = 两门之下；perturbed = 两门之间；failed = 两门之上
# 评审修正：exact = g<g_valid=min(两道门)；perturbed = g_valid<g<1；failed = g>1
gvalid_s = gmin_s
ax.fill_between(mu_s, YLO, gvalid_s, color=OI['green'], alpha=0.16, lw=0)
ax.fill_between(mu_s, gvalid_s, 1.0, color=OI['orange'], alpha=0.20, lw=0)
ax.fill_between(mu_s, 1.0, YHI, color=OI['verm'], alpha=0.13, lw=0)
# 三相标注：纵轴与 μ=1 虚竖线之间，文字颜色对应各区底色
ax.text(0.67, 1.50, 'failed', fontsize=7, color='black', ha='center')
ax.text(0.67, 0.12, 'perturbed', fontsize=7, color='black', ha='center')
ax.text(0.67, 0.0072, 'exact laws', fontsize=7, color='black', ha='center')
# 有效性边界（粗绿）：exact laws 的真实边界 = min(两道门)
ax.plot(mu, np.minimum(gx1, gsh), lw=1.8, color=OI['green'], zorder=3,
        label=r'$g_{\rm valid}=\min(g^\dagger)$')
# 两道门曲线（raw gates：细线+marker，仅作信息，不参与着色判据）
ax.plot(mu, gx1, 'o-', ms=4.5, lw=1.1, color=OI['blue'], zorder=4,
        label='$g^\\dagger$ ($x_1$)')
ax.plot(mu, gsh, 's-', ms=4.5, lw=1.1, color=OI['purple'],
        label='$g^\\dagger$ (share)')
# 参考：μ=1 共振竖线；经典 MT 线 g=1
ax.axvline(1.0, ls='--', lw=0.8, color='0.45')
ax.axhline(1.0, ls='--', lw=0.8, color='0.45')
# 三区标注
ax.set_yscale('log')
ax.set_ylim(YLO, YHI)
ax.set_xlim(0.35, 3.15)
ax.set_yticks([1e-2, 1e-1, 1])
ax.set_yticklabels(['$10^{-2}$', '$10^{-1}$', '$10^{0}$'])
ax.minorticks_off()
ax.set_xlabel(r'$\mu$')
ax.set_ylabel(r'$g$ (units of $k_1$)')
ax.legend(loc='lower right', bbox_to_anchor=(0.98, 0.15), frameon=False,
          fontsize=6.8, handletextpad=0.4)
tag(ax, '(a)')

# ---------------- (b) 网络失效边界（吸收原编号图 7(a) 信息） ----------------
ax = axes[1]
# μ=0.5: w7_network_ci exp 块（10 实现 × 3 运行，与正文幂律声明同源）
ks_e = [r['k'] for r in nci['exp']]
dev_e = [r['dev_mean'] for r in nci['exp']]
sd_e = [r['dev_sd'] for r in nci['exp']]
ax.errorbar(ks_e, dev_e, yerr=sd_e, fmt='o-', ms=4, lw=1, color=OI['verm'],
            capsize=2, label='Poisson $\\mu=0.5$')
# μ=1/2: w6 补臂（8 (graph, seed)/点）
for d, col, m in ((d1, OI['purple'], 1.0), (d2, OI['blue'], 2.0)):
    dev = [abs(r['dev_mean']) for r in d['ledger_dev_poisson']]
    desd = [r['dev_sd'] for r in d['ledger_dev_poisson']]
    ax.errorbar(ks_e, dev, yerr=desd, fmt='o-', ms=4, lw=1, color=col,
                capsize=2, label=fr'Poisson $\mu={m:g}$')
# ⟨k⟩^-0.71 参考线（fit 块指数 0.713，锚在 μ=0.5 曲线 k=4 处）
sl = nci['fit']['exponent']
anchor = dev_e[0]
xx = np.logspace(np.log10(ks_e[0]), np.log10(ks_e[-1]), 50)
ax.plot(xx, anchor * (xx / ks_e[0]) ** (-sl), '--', lw=0.9, color='0.45',
        label=r'$\mu{=}0.5$ fit: $\langle k\rangle^{-0.71}$')
# SF 两点（μ=0.5 存档，matched ⟨k⟩≈7）
for r in d05['ledger_dev_sf']:
    mk, mcol = ('s', OI['green']) if r['tau'] == 2.5 else ('D', OI['orange'])
    ax.errorbar([r['k_matched']], [abs(r['dev_mean'])], yerr=[r['dev_sd']],
                fmt=mk, ms=5, color=mcol, capsize=2,
                label=fr'SF $\tau={r["tau"]:g}$')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xticks(ks_e); ax.set_xticklabels([str(k) for k in ks_e])
ax.minorticks_off()
ax.axhline(2.0, ls=':', lw=0.9, color='0.5')
ax.text(34, 2.06, '2%', ha='right', va='bottom', fontsize=7, color='0.4')
ax.set_ylim(1.75, 20)
ax.set_yticks([2, 4, 10, 20])
ax.set_yticklabels(['2', '4', '10', '20'])
ax.set_xlabel(r'$\langle k\rangle$')
ax.set_ylabel('composition deviation (%)')
ax.legend(loc='lower left', bbox_to_anchor=(0.02, 0.085), frameon=False,
          fontsize=6.3, handletextpad=0.4, labelspacing=0.3)
tag(ax, '(b)')

fig.tight_layout()
out_pdf = f'{OUTDIR}/fig6-phase.pdf'
fig.savefig(out_pdf, bbox_inches='tight')
fig.savefig(f'{OUTDIR}/fig6-phase.png', bbox_inches='tight')
plt.close(fig)
print('fig6-phase saved (R2 D2: g-dagger phase diagram + failure boundary)')
print('output:', out_pdf)
