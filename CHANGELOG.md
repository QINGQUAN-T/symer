# symer 更新日志 / Changelog

## v0.1.6（2026-12-28 修订；评审驱动的代码与数据修正）

- 对齐论文附录→SI 迁移后的编号：孤传播者定理 Theorem 5→**Theorem 4**（SI 节 S8/S3）、
  附录 A→**SI 节 S8**、Table 3→**Table S1（SI）**；README、README.en、.zenodo.json、
  CITATION.cff 与相关脚本注释同步。
- 补充内核公式的文献渊源说明：公共因子消去在经反应中间体的逐步聚合中早有报道
  （Kihara N, Komatsu S, Takata T, Endo T, *Macromolecules* 1999, 32, 4776–4783, doi 10.1021/ma981835l）。
- 注明配套 A2SP toolkit 单独归档（Zenodo, doi 10.5281/zenodo.25679443）。
- **HMF 退休通量修正（评审意见 M1）**：w3_lib.hmf_final 将退休库存 x1, x2
  纳入 ODE 状态同步积分（原实现为轨迹网格上的事后梯形积分，早期通量漏积）；
  积分至 t = 10⁶，残余通量 ≤ 1.4×10⁻¹¹，逐度类终态组成 x2,k/(x1,k+x2,k) = α/(α+μ)
  核对偏差 ≤ 7×10⁻⁵。
- **w6_failure_boundary.py 参数化（--mu/--alpha/--out）并重生成三臂归档 JSON**
  （w6_failure_boundary_data.json、w6_boundary_data_mu1/2.json）：输出口径改为
  reach = 1 − i_f/N、retired = (x1+x2)/N、share = x2/(x1+x2) 三者分离（旧版
  reach 字段实为 retired，HMF 曲线误用现存 spreader 池）；quenched SSA 与
  旧版逐位一致（同种子协议）。主文 §5.2 与 SI 图 S1 相应重写/重制。
- **渲染器修正**：render_fig6/6_phase/7 轴标签改为相对偏差口径，S2 误差棒
  明确为 ±1 SD（非 bootstrap CI）。
- **v0.1.6b（复审修正）**：HMF 度分布改为孤立类条件化（与 quenched 端
  删除孤立点、同一种子比例、同一有效节点总体的口径对齐，w6_failure_boundary.py
  --mu/--alpha/--out），三臂 JSON 重生成；Fig 6(a) 区域标注改为
  "relative error <2% / >2%"，g=1 仅作 classical MT 参考线；Fig S1(a)
  纵轴自适应、(b) 参考线标 2%；Fig S2 删除指数 CI 标注、(b) 改 ±1 SD；
  Fig 5 删除 "95% CI overlap" 标注（改为经验运行区间重叠表述）。
- **SI 图 S1–S4 重制（results/figs_si/ 同步更新）**：由归档 JSON 重跑渲染脚本生成，分辨率统一 300 dpi（原 S1–S3 约 220 dpi）；图 S3 右轴标签 1−R_f → **1−φ_f**（与论文定理 4 的记号一致）。源数据 results/*.json 与代码逻辑零变更。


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
