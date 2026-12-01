# symer 更新日志 / Changelog

## v0.1.5（2026-12-01 发布；前一公开发布 = v0.1.4）

相对公开发布 v0.1.4 的全部变更：

- **与论文定稿（arXiv:2610.41206）对齐**：A2SP 统一命名贯穿元数据与代码注释；
  README 数值口径对齐论文 §6.1–6.2。
- **R1d 定稿同步**：新增/更新论文级渲染器 render_fig3/5/6/7/10.py 与
  render_fig49_16bin.py；定稿图归档 results/figs_main/（主文图 3–7）与 results/figs_si/
  （SI 图 S1–S4），PDF+PNG 共 18 份，内容与 R1d 定稿包逐字一致；文件名按现手稿编号修订
  （原 R1d 名 fig9→fig7、fig6-boundary→figS1、fig7-networkci→figS2、fig8-lonespreader→figS3、fig10-simarchive→figS4）；
  补收数据 w3_finiten.json、w2_tails_results.json、w7_seed_variation_16bin*.json、
  w7_simarchive_results_16bin.json；数值更新 w7_simarchive_results.json
  （对齐论文定稿的重跑版，SI 图 S4 数据源；其余 results/*.json 与 v0.1.4 逐位一致）。
- **主文 Fig 6（相图+失效边界）入册**：scripts/render_fig6_phase.py +
  results/figs_main/fig6-phase.pdf/png + results/w6_boundary_data_mu{1,2}.json。
- **仓库清理（删除 19 个文件，旧文件由 Zenodo v0.1.4 永久保全）**：
  - logs/（11 份运行日志）——种子与相对路径已记录于 results/*.json 头部，
    .gitignore 本就排除 *.log；
  - results/figs/（8 份旧图 PDF）——被 results/figs_main/、results/figs_si/ 定稿图取代。
- 代码逻辑未改：symer/ 引擎与配置未动（仅 `__init__.py` 增加 `__version__`）；
  tests/（49 项，断言未动，仅注释措辞微调）、examples/ 未改动；cli/ 仅加空输入防护与 --min-events 更名。既有 results/*.json 除下述两处外与 v0.1.4 逐位一致：
  `w7_simarchive_results.json` 数值更新（对齐论文定稿重跑），
  `w5_main_results.json` 仅更新元数据（版本号与定理号，数值不动）。

## v0.1.4（2026-11-06，公开发布）

- 与论文定稿版（manuscript_1030 = arXiv:2610.41206）对齐：A2SP 命名、
  common partner-pool factor 口径、step-growth polymerization 术语、
  数值口径对齐 §7.2；CITATION.cff/.zenodo.json 同步；49 项回归测试。
- 版本 DOI：[10.5281/zenodo.24002980](https://doi.org/10.5281/zenodo.24002980)。

## v0.1.3

- 账本守恒断言扩充至 49 项、元数据与论文数值一致性修正。
- 版本 DOI：[10.5281/zenodo.23477878](https://doi.org/10.5281/zenodo.23477878)。

## v0.1.2

- 二轮修订归档：缺陷脚本修复、图级数据补齐、负控制扩充 C4。

## v0.1.1

- 首轮审稿修订归档（W7 复现脚本）。

## v0.1.0

- 基础归档：[10.5281/zenodo.23282848](https://doi.org/10.5281/zenodo.23282848)。
- 概念 DOI（所有版本）：[10.5281/zenodo.23282847](https://doi.org/10.5281/zenodo.23282847)。
