# -*- coding: utf-8 -*-
"""W6 图级源数据存档: 论文 SI 图 S1（网络失效边界）。

(a) 终态触达失效边界: Poisson <k>∈{4,6,8,12,20,40}, N=2e4, 8 SSA 种子/点;
    quenched 与 HMF（w3_lib.hmf_final, 同度分布）均报告三个口径：
      reach   = 1 - i_f/N      （ever-informed 终态触达）
      retired = (x1+x2)/N      （退休 stifler 占比）
      share   = x2/(x1+x2)     （历史分辨组成；对照定律 alpha/(alpha+mu)）
    完全混合极限 reach -> 1-eps 处的水平线。
(b) 账本偏差 vs <k>（log-log）: Poisson 同扫描 + scale-free（tau=2.5, 3.0,
    匹配 <k>=8）。

v0.1.6 修正（评审 M1）：
  - 旧版 reach_run 返回 (x1+x2)/N 实为 retired，且 HMF 的 x1,x2 由
    事后梯形积分获得（早期通量漏积、t_max 截断未证明收敛）；
  - 现 x1,x2 为 HMF ODE 状态同步积分（w3_lib.hmf_final v0.1.6），
    输出逐度类终态定律核对（classlaw_maxdev）与末端残余通量（resid_flux）；
  - quenched SSA 与旧版逐位一致（同种子协议、事件流不变）；
  - 参数化 --mu/--alpha/--out 以补齐 mu=1/2 两臂的生成器。

种子协议: 本图 8 种子/点（SI 图 S2 为 10 图实现×3 种子，见 App. D 种子说明）。
输出: results/<out>.json
"""
import argparse
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from w3_lib import NetSim, build_graph, hmf_final, poisson_pmf

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = 20000
KS = (4, 6, 8, 12, 20, 40)
N_SEEDS = 8


def reach_run(adj, n, rng, alpha, mu):
    sim = NetSim(adj, alpha, mu, max(1, n // 1000), rng)
    r = sim.run()
    retired = (r['x1'] + r['x2']) / n
    return dict(reach=1.0 - r['i_f'] / n, retired=retired,
                share=r['x2'] / max(1, r['x1'] + r['x2']))


def run_arm(alpha, mu, out_name):
    rng = np.random.default_rng(20261018)
    out = {'meta': dict(N=N, alpha=alpha, mu=mu, ks=list(KS),
                        n_seeds=N_SEEDS, seed=20261018,
                        note=('v0.1.6b: HMF retirement flux integrated as ODE states; reach=1-i_f/N, '
                              'retired=(x1+x2)/N, share=x2/(x1+x2); HMF uses the '
                              'isolate-conditioned degree distribution, matching the '
                              'quenched graphs (isolates deleted, same seeding fraction)')),
           'reach': [], 'ledger_dev_poisson': [], 'ledger_dev_sf': [],
           'hmf': []}
    law_share = alpha / (alpha + mu)
    for zt in KS:
        rr, devs = [], []
        for s in range(N_SEEDS):
            adj, z, n = build_graph('poisson', N, mean_k=zt, rng=rng)
            q = reach_run(adj, n, rng, alpha, mu)
            rr.append(q)
            devs.append((q['share'] - law_share) / law_share * 100)
        pmf_full = poisson_pmf(zt)
        pmf_c = pmf_full.copy()
        pmf_c[0] = 0.0                      # v0.1.6b: 与 quenched 端一致——删除孤立类
        pmf_c /= pmf_c.sum()
        h = hmf_final(pmf_c, alpha, mu)
        out['reach'].append(dict(
            k=zt,
            reach_mean=float(np.mean([q['reach'] for q in rr])),
            reach_sd=float(np.std([q['reach'] for q in rr])),
            retired_mean=float(np.mean([q['retired'] for q in rr])),
            retired_sd=float(np.std([q['retired'] for q in rr])),
            share_mean=float(np.mean([q['share'] for q in rr])),
            hmf_reach=float(h['reach']), hmf_i_f=float(h['i_f']),
            hmf_retired=float(h['retired']), hmf_share=float(h['share']),
            hmf_share_dev_pct=float((h['share'] - law_share) / law_share * 100),
            hmf_classlaw_maxdev=float(h['classlaw_maxdev']),
            hmf_resid_flux=float(h['resid_flux'])))
        out['ledger_dev_poisson'].append(dict(
            k=zt, dev_mean=float(np.mean(devs)), dev_sd=float(np.std(devs)),
            dev_all=[float(x) for x in devs]))
        print(f"<k>={zt}: reach={np.mean([q['reach'] for q in rr]):.4f} "
              f"retired={np.mean([q['retired'] for q in rr]):.4f} "
              f"HMF_reach={h['reach']:.4f} dev={np.mean(devs):.2f}%")

    # scale-free, 匹配 <k>=8
    K_TARGET = 8.0
    for tau in (2.5, 3.0):
        kmin = max(2, int(round(K_TARGET * (tau - 2) / (tau - 1))))
        devs, zs, emp_pmf = [], [], None
        for s in range(N_SEEDS):
            adj, z, n = build_graph('sf', N, tau=tau, rng=rng, kmin=kmin)
            q = reach_run(adj, n, rng, alpha, mu)
            devs.append((q['share'] - law_share) / law_share * 100)
            zs.append(z)
            emp_pmf = np.bincount([len(a) for a in adj],
                                  minlength=max(len(a) for a in adj) + 1
                                  ).astype(float) / n
        h = hmf_final(emp_pmf, alpha, mu)
        out['ledger_dev_sf'].append(dict(
            tau=tau, k_matched=float(np.mean(zs)),
            dev_mean=float(np.mean(devs)), dev_sd=float(np.std(devs)),
            dev_all=[float(x) for x in devs],
            hmf_share=float(h['share']),
            hmf_dev_pct=float((h['share'] - law_share) / law_share * 100)))
        print(f"sf tau={tau}: <k>={np.mean(zs):.2f} dev={np.mean(devs):.2f}%")

    fp = os.path.join(ROOT, 'results', out_name)
    json.dump(out, open(fp, 'w'), indent=1)
    print(f'-> results/{out_name}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--mu', type=float, default=0.5)
    ap.add_argument('--alpha', type=float, default=1.0)
    ap.add_argument('--out', default='w6_failure_boundary_data.json')
    a = ap.parse_args()
    run_arm(a.alpha, a.mu, a.out)
