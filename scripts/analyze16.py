# -*- coding: utf-8 -*-
"""从 16-bin 重跑 JSON 计算论文 SI S4（档案验证与种子稳健性）所需的全部数字。"""
import json
import numpy as np

import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, 'results')
sim = json.load(open(f'{R}/w7_simarchive_results_16bin.json'))
seed = json.load(open(f'{R}/w7_seed_variation_16bin.json'))
MUS, ALPHAS, THETAS = [0.5, 1.37, 2.0], [0.005, 0.01, 0.02, 0.04, 0.08], [0.5, 2.0, 6.0]

def cell(mu, al, th):
    for c in sim['cells']:
        if c['mu'] == mu and c['alpha'] == al and c['theta'] == th:
            return c
    return None

print('===== θ 校准（x2_pooled 与 bins 无关，ahat/ic 变）=====')
for c in sim['theta_calibration']:
    print(f"  θ={c['theta']}: x2_pooled={c['x2_pooled']}, ahat_med={c['ahat_med']:.4f}, "
          f"ic={c['intercept_med']:.3f}, n_ok={c['n_ok']}")

print('\n===== α=0 主网格九格（假阳性检查）=====')
fp_zero = 0
for mu in MUS:
    for th in THETAS:
        c = cell(mu, 0.0, th)
        ok = (c['ahat_med'] == 0 and c['ahat_hi'] == 0)
        fp_zero += ok
        print(f"  μ={mu} θ={th}: med={c['ahat_med']} q3={c['ahat_hi']} n={c['n_ok']}/{c['n_try']} "
              f"{'✓med&q3=0' if ok else '<<< 非零'}")
print(f"  九格 med&q3 全零: {fp_zero}/9")

print('\n===== 单调性（每 (μ,θ) 内 α 升 → ahat_med 升？）=====')
for mu in MUS:
    for th in THETAS:
        meds = [cell(mu, a, th)['ahat_med'] for a in ALPHAS]
        mono = all(meds[i] < meds[i + 1] for i in range(len(meds) - 1))
        print(f"  μ={mu} θ={th}: {'monotone' if mono else 'INVERSION'} {['%.4f' % m for m in meds]}")

print('\n===== 相邻档 IQR 重叠（θ=2 与 θ=0.5，μ≥1.37，α≤0.02）=====')
for mu in [1.37, 2.0]:
    for th in [0.5, 2.0]:
        for i, a in enumerate(ALPHAS[:-1]):
            c1, c2 = cell(mu, a, th), cell(mu, ALPHAS[i + 1], th)
            ov = not (c1['ahat_hi'] < c2['ahat_lo'] or c2['ahat_hi'] < c1['ahat_lo'])
            if ov and a <= 0.02:
                print(f"  μ={mu} θ={th} α={a}→{ALPHAS[i+1]}: IQR [{c1['ahat_lo']*100:.2f},{c1['ahat_hi']*100:.2f}]%"
                      f" vs [{c2['ahat_lo']*100:.2f},{c2['ahat_hi']*100:.2f}]% 重叠")
print('  μ=0.5 各 θ 是否全程可分辨:')
for th in THETAS:
    ovs = []
    for i, a in enumerate(ALPHAS[:-1]):
        c1, c2 = cell(0.5, a, th), cell(0.5, ALPHAS[i + 1], th)
        if not (c1['ahat_hi'] < c2['ahat_lo'] or c2['ahat_hi'] < c1['ahat_lo']):
            ovs.append((a, ALPHAS[i + 1]))
    print(f"    θ={th}: 重叠对 {ovs if ovs else '无（全程可分辨）'}")

print('\n===== θ=2 校准（15 分支 relbias）=====')
rb = []
for mu in MUS:
    per = []
    for a in ALPHAS:
        c = cell(mu, a, 2.0)
        per.append(c['relbias_med']); rb.append((mu, a, c['relbias_med']))
    print(f"  μ={mu}: " + ' '.join(f"{r*100:+.0f}%" for r in per))
med_all = np.median([r for _, _, r in rb])
print(f"  15 分支 relbias 中位数: {med_all*100:+.1f}%   范围: [{min(r for _,_,r in rb)*100:+.0f}%, {max(r for _,_,r in rb)*100:+.0f}%]")
facs = [1 / (1 + r) for _, _, r in rb]
med_f = np.median(facs)
print(f"  修正因子中位数 ×{med_f:.2f}   全距 ×{min(facs):.2f}–×{max(facs):.2f}")
for mu in MUS:
    f_mu = [1 / (1 + r) for m, a, r in rb if m == mu]
    r_mu = [r for m, a, r in rb if m == mu]
    print(f"  μ={mu}: relbias [{min(r_mu)*100:+.0f}%,{max(r_mu)*100:+.0f}%]  因子 ×{min(f_mu):.2f}–×{max(f_mu):.2f}")

print('\n===== θ=6 的 μ=1.37 低估范围 =====')
r6 = [cell(1.37, a, 6.0)['relbias_med'] for a in ALPHAS]
print(f"  relbias: {['%.2f' % r for r in r6]}  低估范围 {min(r6)*100:.0f}%–{max(r6)*100:.0f}%")

print('\n===== 回归门通过率（θ=2，全 18 格）=====')
rates = [cell(mu, a, 2.0)['n_ok'] / cell(mu, a, 2.0)['n_try'] for mu in MUS for a in [0.0] + ALPHAS]
print(f"  min {min(rates)*100:.0f}%  max {max(rates)*100:.0f}%")

print('\n===== θ=2 相邻 IQR 重叠对数（3μ × 5 对）与中位数排序 =====')
nov = 0; inv = []
for mu in MUS:
    for i, a in enumerate(ALPHAS[:-1]):
        c1, c2 = cell(mu, a, 2.0), cell(mu, ALPHAS[i + 1], 2.0)
        if not (c1['ahat_hi'] < c2['ahat_lo'] or c2['ahat_hi'] < c1['ahat_lo']):
            nov += 1
    meds = [cell(mu, a, 2.0)['ahat_med'] for a in ALPHAS]
    if any(meds[i] >= meds[i + 1] for i in range(4)): inv.append(mu)
print(f"  重叠对: {nov}/12   中位数逆序的 μ: {inv if inv else '无（处处严格递增）'}")

print('\n===== 退化（μ=1.37, α=0.02, θ=1）=====')
deg = {('c', c['censor']): c for c in sim['degradation'] if c['drop'] == 0}
deg.update({('d', c['drop']): c for c in sim['degradation'] if c['drop'] > 0})
base = deg[('c', 1.0)]
print(f"  baseline: ahat={base['ahat_med']*100:.2f}% [{base['ahat_lo']*100:.2f},{base['ahat_hi']*100:.2f}] n={base['n_ok']}")
for k, c in deg.items():
    if k == ('c', 1.0): continue
    dpp = (c['ahat_med'] - base['ahat_med']) * 100
    drel = dpp / (base['ahat_med'] * 100) * 100
    print(f"  {k}: ahat={c['ahat_med']*100:.2f}%  Δ={dpp:+.2f}pp ({drel:+.1f}% 相对)  n={c['n_ok']}")

print('\n===== 种子扫描（10 seeds）=====')
for key, rows in seed['cells'].items():
    meds = [r['ahat_med'] for r in rows]
    mu = float(key.split('|')[0][3:]); al = float(key.split('|')[1][2:])
    if al == 0:
        nz = sum(1 for m in meds if m > 0)
        print(f"  {key}: 非零种子 {nz}/10  medians={['%.4f' % m for m in meds]}")
mono_flags = {}
for mu in MUS:
    for s_i in range(10):
        meds = [seed['cells'][f'mu={mu}|a={a}'][s_i]['ahat_med'] for a in ALPHAS]
        mono_flags.setdefault(mu, []).append(all(meds[i] <= meds[i + 1] for i in range(4)))
for mu in MUS:
    print(f"  μ={mu}: 每种子单调 {sum(mono_flags[mu])}/10")
# μ=2 相邻逆序的种子（逆序发生处 α 水平）
inv2 = []
for s_i in range(10):
    meds = [seed['cells'][f'mu=2.0|a={a}'][s_i]['ahat_med'] for a in ALPHAS]
    pairs = [(ALPHAS[i], ALPHAS[i + 1]) for i in range(4) if meds[i] > meds[i + 1]]
    if pairs: inv2.append(pairs)
print(f"  μ=2 有逆序的种子: {len(inv2)}/10；逆序对示例: {inv2[:3]}")
w = seed['cells']['mu=1.37|a=0.02']
print(f"  最弱支 μ=1.37, α=0.02: 跨种子中位数范围 [{min(r['ahat_med'] for r in w)*100:.2f}%, "
      f"{max(r['ahat_med'] for r in w)*100:.2f}%]  比值 ×{max(r['ahat_med'] for r in w)/max(min(r['ahat_med'] for r in w),1e-9):.2f}")
