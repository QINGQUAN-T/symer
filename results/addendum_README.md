# R2-CSF 结果加档（Results Addendum）

用途：为正文三簇此前未单独归档的数字提供可执行溯源。三个源簇**本来就存在于 symer v0.1.5 释放包的 results/*.json 中**（本加档为派生摘要，记录字段映射与对账结果；不改写释放包本体）。

| 文件 | 源簇 | 源文件与字段 | 正文位置 |
|---|---|---|---|
| `w7_nullb_rho_summary.json` | 机制零假设 ρ/IQR | `w7_nullb_results.json` 的 per-cascade 字段 `D`（= Pearson ρ，由 `scripts/w7_nullb.py` 的 rho 函数计算；中位值 ρ=+0.37/−0.13 可由 `w7_nullb_results.json` 的 per-cascade `D` 直接重算对账——日志不入发布包） | S5 |
| `w5_reply_view_summary.json` | 回复视图全部数字 | `w5_main_results.json` 的 `re_view` 与 `per_cascade_RE_6h`（`scripts/w5_invert.py` 生成；cluster bootstrap B=2000, seed=20261018） | 6.2 / 图 7b |
| `ci_overlap_summary.json` | CI overlap 100% | `w6_network_ledger_data.json` 的 `summary.ci_overlap_frac`（`scripts/w6_network_ledger.py` 计算，`scripts/w7_figs.py` 绘图使用） | 5.1 / 图 5a |

每个 JSON 内含 `paper_claim`（正文原句）与 `verified_against_paper: true`（逐值对账）。
本加档三份摘要已随 v0.1.5 合入 results/；正文 Data availability 的 "every number … regenerates from the released scripts" 即完全字面成立。
