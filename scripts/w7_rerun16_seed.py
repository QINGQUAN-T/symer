# -*- coding: utf-8 -*-
"""种子扫描 16-bin 重跑：与归档版相同的 10 个生成器种子(20261..20270)与顺序，
仅分析 bins 10->16。输出 results/w7_seed_variation_16bin.json。"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w7_sim_archives as W
from w5_invert import analyze_cascade

BINS = 16
_ac = analyze_cascade
W.analyze_cascade = lambda ev, th, nb: _ac(ev, th, BINS)
ROOT = W.ROOT
OUT = ROOT + '/results/w7_seed_variation_16bin.json'
MUS, ALPHAS, THETA = [0.5, 1.37, 2.0], [0.0, 0.005, 0.01, 0.02, 0.04, 0.08], 2.0
SEEDS = list(range(20261, 20271)); N_REP = 60

def main(lo, hi):
    seeds = [x for x in SEEDS if lo <= x <= hi]
    OUT2 = OUT.replace('.json', f'_{lo}_{hi}.json')
    res = {'meta': {'bins': BINS, 'theta': THETA, 'n_rep': N_REP, 'seeds': seeds},
           'seeds_done': [], 'cells': {}}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        for mu in MUS:
            for al in ALPHAS:
                c = W.run_cell(mu, al, THETA, N_REP, rng)
                res['cells'].setdefault(f'mu={mu}|a={al}', []).append(
                    dict(seed=seed, ahat_med=c['ahat_med'], n_ok=c['n_ok'],
                         intercept_med=c['intercept_med']))
        res['seeds_done'].append(seed)
        json.dump(res, open(OUT2, 'w'), indent=1)
        print(f'[{time.strftime("%H:%M:%S")}] seed {seed} done ({len(res["seeds_done"])}/{len(seeds)})', flush=True)
    print('DONE ->', OUT2, flush=True)

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    main(lo, hi)
