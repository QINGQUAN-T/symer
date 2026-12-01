# -*- coding: utf-8 -*-
"""16-bin 全量重跑（R1 审稿 P0-3）：与归档 10-bin 版相同的主种子(2026)与调用顺序，
逐位重放档案生成，仅分析用 16 bins。输出 results/w7_simarchive_results_16bin.json。
"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w7_sim_archives as W
from w5_invert import analyze_cascade

BINS = 16
_ac = analyze_cascade
W.analyze_cascade = lambda ev, th, nb: _ac(ev, th, BINS)   # run_cell 内部调用走 16 bins

ROOT = W.ROOT
OUT = ROOT + '/results/w7_simarchive_results_16bin.json'

def main():
    rng_master = np.random.default_rng(2026)
    results = {'meta': {'bins': BINS, 'master_seed': 2026,
                        'protocol': 'same archive stream as archived 10-bin run; analysis bins 10->16'},
               'cells': [], 'null': None, 'degradation': []}
    N_REP_MAIN, N_REP_CAL, N_REP_NULL, N_REP_DEG = 200, 60, 400, 200
    print('== theta calibration ==', flush=True)
    cal = []
    for th in [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0]:
        c = W.run_cell(1.37, 0.02, th, N_REP_CAL, rng_master)
        cal.append(c)
        print(f"  theta={th}: x2={c['x2_pooled']}, ahat={c['ahat_med']:.4f}, "
              f"ic={c['intercept_med']:.2f}, n={c['n_ok']}", flush=True)
    results['theta_calibration'] = cal
    json.dump(results, open(OUT, 'w'), indent=1)
    THETAS = [0.5, 2.0, 6.0]
    print('== main grid ==', flush=True)
    MUS, ALPHAS = [0.5, 1.37, 2.0], [0.0, 0.005, 0.01, 0.02, 0.04, 0.08]
    for mu in MUS:
        for al in ALPHAS:
            for th in THETAS:
                c = W.run_cell(mu, al, th, N_REP_MAIN, rng_master)
                results['cells'].append(c)
                print(f"[{time.strftime('%H:%M:%S')}] mu={mu} a={al} th={th}: ahat={c['ahat_med']:.4f} "
                      f"[{c['ahat_lo']:.4f},{c['ahat_hi']:.4f}] ic={c['intercept_med']:.2f} "
                      f"n={c['n_ok']}", flush=True)
                json.dump(results, open(OUT, 'w'), indent=1)
        json.dump(results, open(OUT, 'w'), indent=1)
    print('== alpha=0 null ==', flush=True)
    null = []
    for mu in MUS:
        for th in THETAS[:1]:
            c = W.run_cell(mu, 0.0, th, N_REP_NULL, rng_master)
            null.append(c)
            print(f"  mu={mu} th={th}: ahat={c['ahat_med']:.5f} n={c['n_ok']}", flush=True)
    results['null'] = null
    json.dump(results, open(OUT, 'w'), indent=1)
    print('== degradation ==', flush=True)
    for cen in [1.0, 0.9, 0.75]:
        c = W.run_cell(1.37, 0.02, 1.0, N_REP_DEG, rng_master, censor=cen)
        results['degradation'].append(c)
        print(f"  censor={cen}: ahat={c['ahat_med']:.4f} n={c['n_ok']}", flush=True)
    for dr in [0.15, 0.3]:
        c = W.run_cell(1.37, 0.02, 1.0, N_REP_DEG, rng_master, drop=dr)
        results['degradation'].append(c)
        print(f"  drop={dr}: ahat={c['ahat_med']:.4f} n={c['n_ok']}", flush=True)
    json.dump(results, open(OUT, 'w'), indent=1)
    print('DONE ->', OUT, flush=True)

if __name__ == '__main__':
    main()
