# Data — Higgs-Twitter (SNAP)

The paper-reproduction scripts read the public SNAP Higgs-Twitter dataset
(companion paper: *Terminal-state theorems for a two-stage Maki–Thompson
variant: final size, stifler composition, and non-identifiability from pooled
statistics*, preprint doi [10.48550/arXiv.2610.41206](https://doi.org/10.48550/arXiv.2610.41206)).
Download both files into a local `data/` directory at the repository root:

```
mkdir -p data
wget https://snap.stanford.edu/data/higgs-twitter.zip
unzip higgs-twitter.zip higgs-activity_time.txt.gz higgs-retweet_network.edgelist.gz -d data/
# rename to the expected names:
mv data/higgs-activity_time.txt.gz data/higgs-activity.txt.gz
mv data/higgs-retweet_network.edgelist.gz data/higgs-retweet.edgelist.gz
```

Cite: A. De Domenico et al., "The anatomy of a scientific rumor,"
Scientific Reports 3, 2980 (2013). Dataset: SNAP, Stanford University.
The data files themselves are NOT redistributed in this repository.

## Control naming map

Main-text §6.2 (full treatment in SI Sec. S5) controls vs. keys in `results/w7_negctl_results.json`: (C1) timestamp shuffling = `C1_time_shuffle`; (C2) source shuffling = `C2_source_shuffle`; (C4) activity-preserving shuffling = `C4_activity_shuffle` (historical key name kept for archival continuity; there is no C3); the burst-label randomization (by-construction null) = `null_b` in `w7_nullb_results.json` and the burst-label entries of `w7_negctl_results.json`.


## Figure-to-script map (established v0.1.5; unchanged in v0.1.6)

Manuscript figures (main Figs. 3-7 and SI Figs. S1-S4) are regenerated one-to-one
by the `scripts/render_fig*.py` scripts from the archived figure-level source
data in `results/*.json`; the
final PDF/PNG outputs shipped with this release are in `results/figs_main/` (main-text Figs. 3-7) and `results/figs_si/` (SI Figs. S1-S4); filenames follow the current manuscript numbering.

## 图-脚本-数据映射（对应现手稿 manuscript261201 编号，2026-12-01）

**主文符号核图（Figure 3–7）**（Figure 1/2 为机制示意图，非 symer 产出）：

| Manuscript figure | Asset (results/) | Script | Source data (results/) |
|---|---|---|---|
| Fig. 3 (Law I: saturation and the tail trichotomy) | `figs_main/fig3-law1.pdf` | `render_fig3.py` | `w3_law1_data.json`；尾斜率锚点 `w2_tails_results.json` |
| Fig. 4 (Law II: final-size law and fingerprint calibration) | `figs_main/fig4-law2-16bin.pdf` | `render_fig49_16bin.py` (part A) | `w3_law2_data.json` |
| Fig. 5 (pooled vs. history-resolved, networks) | `figs_main/fig5-networkledger.pdf` | `render_fig5.py` | `w6_network_ledger_data.json` |
| Fig. 6 (validity phase diagram + failure boundary) | `figs_main/fig6-phase.pdf` | `render_fig6_phase.py` | `w7_gstar.json`, `w7_network_ci.json`, `w6_boundary_data_mu{1,2}.json`, `w6_failure_boundary_data.json` |
| Fig. 7 (real-cascade inversion, Higgs-Twitter) | `figs_main/fig7-realcascades-16bin.pdf` | `render_fig49_16bin.py` (part B) | `w5_main_results.json` |

**SI 图（Figure S1–S4）**（由主文移入 SI 的图沿用渲染谱系档案名）：

| SI figure | Asset (results/) | Script | Source data (results/) |
|---|---|---|---|
| Fig. S1 (mean-field failure boundary, configuration models) | `figs_si/figS1-boundary.pdf` | `render_fig6.py` | `w6_failure_boundary_data.json` |
| Fig. S2 (composition deviation: graph uncertainty & parameter sweeps) | `figs_si/figS2-networkci.pdf` | `render_fig7.py` | `w7_network_ci.json` |
| Fig. S3 (the lone spreader / finite-N theorem) | `figs_si/figS3-lonespreader.pdf` | `render_fig8.py` | `w3_finiten.json` |
| Fig. S4 (simulated-archive validation of the inversion pipeline) | `figs_si/figS4-simarchive.pdf` | `render_fig10.py` | `w7_simarchive_results_16bin.json`；种子稳健性 `w7_seed_variation.json` |

v0.1.5 起资产文件名按现手稿编号修订：fig9→fig7-realcascades-16bin、fig6-boundary→figS1-boundary、fig7-networkci→figS2-networkci、fig8-lonespreader→figS3-lonespreader、fig10-simarchive→figS4-simarchive，其余沿用渲染谱系名；图件内容与 R1d 定稿包逐字一致（R1d 包与 SI 构建链用旧名，对照即上表）。

The current manuscript (manuscript261201, 2026-12-01) quotes exactly these files: main-text
Figs. 3-7 and SI Figs. S1-S4 are regenerated from the archived results/*.json
by `scripts/render_fig*.py` (see the mapping above). Regenerate all nine with
`for f in scripts/render_fig*.py; do python3 "$f"; done`: each renderer writes
its final PDF+PNG directly into `results/figs_main/` or `results/figs_si/`
(override with `SYMER_FIGOUT`). The main-text Fig. 6 (phase diagram + failure
boundary) is rendered by `scripts/render_fig6_phase.py` from `w7_gstar.json`,
`w7_network_ci.json`, `w6_boundary_data_mu{1,2}.json` and
`w6_failure_boundary_data.json`. (v0.1.5: the legacy `figs/`, `figs_16bin/` and
`figs_rev/` directories were removed; renderers now write the finals directly.)


## Derived-summary provenance (results addendum, merged in v0.1.5)

Three derived-summary JSONs document where the paper's remaining cited numbers
come from (each carries `paper_claim` + `verified_against_paper: true`;
field mappings in `addendum_README.md`):

| File | Paper anchor | Source key |
|---|---|---|
| `results/ci_overlap_summary.json` | §5.1 / Fig. 5(a): CI overlap 100% | `w6_network_ledger_data.json` → `summary.ci_overlap_frac` |
| `results/w5_reply_view_summary.json` | §6.2 / Fig. 7(b): reply view (x₂≈3.2%, α≈4.3%, 8 cascades; B=2000, seed=20261018) | `w5_main_results.json` → `re_view`, `per_cascade_RE_6h` |
| `results/w7_nullb_rho_summary.json` | SI S5: mechanism-null ρ/IQR | `w7_nullb_results.json` per-cascade `D` |

With these merged, the Data-availability statement "every number regenerates
from the released scripts" holds literally.
