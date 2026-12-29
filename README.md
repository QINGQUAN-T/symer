# symer —— 非对称两步配对（A2SP）过程的符号核 v0（本发布 v0.1.6）

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23282847.svg)](https://doi.org/10.5281/zenodo.23282847)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

[English version](README.en.md)

**symer** is a configurable symbolic-dynamics kernel implementing the
**asymmetric two-step pairing (A2SP)** mechanism（非对称两步配对）: one engine
covers both step-growth polymerization (AA+BB polycondensation, the
Flory/Carothers family) and two-stage rumor spreading (a modified
Maki–Thompson/Daley–Kendall cascade). Every channel rate carries a common
*partner-pool factor* that
cancels **exactly** in the trajectory equations, leaving closed-form, fit-free
laws — e.g. the final-size law of the terminal stifler pool（论文 Law II，
定理 2、式 (7)）
$(x_1,x_2)=(\mu,\alpha)/(\alpha+\mu)$, inverted linearly to recover $\alpha$
from real cascade ledgers (Higgs-Twitter pooled: $\hat\alpha=2.21\%$, joint
cascade-level cluster-bootstrap 95% CI $[1.63,2.95]\%$; the per-cascade
distribution is zero-inflated — median $0$, upper quartile $2.2\%$ at
$\theta=6\,\mathrm{h}$ — and the simulated archives of SI Sec. S4 show a
systematic downward intercept bias, $3.2\times$/$2.3\times$ below the
real-data intercepts $0.41$/$1.08$ at $\theta=2$/$6\,\mathrm{h}$).
Companion paper: *Terminal-state theorems for a two-stage Maki–Thompson
variant: final size, stifler composition, and non-identifiability from pooled
statistics* — preprint [arXiv:2610.41206](https://doi.org/10.48550/arXiv.2610.41206)
(code archived on Zenodo, DOI badge above). 49 regression tests, all passing.

可配置的符号动力学内核，实现伴随论文统一命名的**非对称两步配对**机制
（A2SP, asymmetric two-step pairing）：同一套引擎同时覆盖**逐步聚合**
（step-growth polymerization；AA+BB 缩聚，Flory/Carothers 家族）与
**两阶段谣言传播**（Maki–Thompson/Daley–Kendall 改良）两类系统。
可引用代码资产（伴随论文发布）。安装：仓库根目录 `pip install -e .`（或直接以
根目录为工作目录 `import symer`；版本号 `symer.__version__`）。

## 核心思想

A2SP（非对称两步配对）系统——每个基本事件都是成对接触、两步取自不同伙伴池
且可携带不等反应性——的通道速率都乘以同一**公共伙伴池因子**（common
partner-pool factor）：聚合家族是消耗型公共因子 [A]（A-单体池），谣言家族是
催化型公共因子 S（传播者池，`partner_consumed=False` 的"催化家族接口"）。
在轨迹方程 dY/dX 中该公共因子**完全消去**，留下只含
无量纲参数的闭式可解方程（这一内核公式在经反应中间体、两步取自不同伙伴池的逐步聚合文献中早有报道：Kihara, Komatsu, Takata, Endo, *Macromolecules* 1999, 32, 4776–4783；配套的 A2SP toolkit 单独归档于 Zenodo，doi 10.5281/zenodo.25679443）：

| 家族 | 公共因子 | 引擎 | 共振线 |
|---|---|---|---|
| 聚合 | [A]（消耗） | db1/db0 = −1 + (α/2)·b1/b0 | α = 2（对数尾） |
| 谣言·合并层 | S（催化） | dS/di = −1 + μ·S/i | μ = 1（代数尾） |
| 谣言·职业层 | S（催化） | ds1/di = −1 + γ·s1/i, γ = α+μ | γ = 1（对数支） |

## 目录

```
symer/symer/         符号核 Python 包（同目录下 import symer）
  spec.py            Channel / ReactionSystem：状态、通道、守恒律配置化
  engine.py          轨迹推导 + 公共因子消去校验 + 闭式求解 + 残差归零
  configs/polymer.py AA+BB 两步缩聚（ChemRxiv 原文模型）
  configs/rumor.py   两阶段谣言级联（v1.0-lock，W1 锁定版）
tests/
  test_polymer_anchors.py  T1 Carothers / T2 Flory Đ=2 / T3 原文轨迹式（16 项）
  test_rumor_gate1.py      R1–R8 引擎闭式解、α 盲性、终尺寸律、ODE/SSA 交叉（33 项）
examples/
  demo_deviations.py       模型锁定论证演示（备忘录 §五：S×S 出传通道 + 账本指纹）
scripts/             论文级可复现脚本与图级数据生成器（v0.1.1–0.1.5，见下表）
results/             图级源数据 JSON；定稿图 results/figs_main/（主文图 3–7）与
                     results/figs_si/（SI 图 S1–S4），文件名按现手稿编号
cli/                 x1_invert.py 真实级联反演命令行
run_tests.py         一键回归（49 项全部通过；2026-12-27 复核）
```

## 运行

```bash
pip install -r requirements.txt
python run_tests.py          # 全量回归（49 项 = 聚合物 16 + 谣言 33：sym 13 / num 17 / ssa 3；
                             #  动态计数由套件计数器给出，部分检查点跨参数格循环展开）
RUMOR_STAGE=sym python tests/test_rumor_gate1.py   # 只跑符号段
```

## 主要结果（W1 闸门 1）

1. **聚合三锚点全部复现**：Carothers Xn=(1+r)/(1+r−2pB)；α=1 时
   1−pB=√b0 且 Đ=1+p→2（Flory 最可几）；轨迹式
   b1=2(b0^{α/2}−b0)/(2−α) 及 α=2 对数支；SI 数值锚点
   X̄w(r=0.8,pB=0.45)=3.016736、冻结态 (α=3,r=0.9)：b0f=0.05676、
   b1f=0.08648、Xn=19。
2. **谣言版引擎闭式可解**：ds1/di = −1 + (α+μ)s1/i，公共因子 S 完全消去，
   残差恒 0（含 γ=1 对数支）。
3. **合并层 α 盲性（符号证明）**：dS/dt = k1·S·i − k2·S² 与 α 和
   S1/S2 分工无关——边际统计量完全不携带 α。
4. **终尺寸律（论文 Law II，定理 2、式 (7)；包内沿用旧称冻结库存律）**：
   终态出传者池职业构成
   (x1,x2) = (μ,α)/(α+μ)，与种子规模无关；α = μ·x2/x1（线性反演）。
5. **饱和与尾部分类**：对一切 μ>0 均为渐近饱和、不存在有限时刻饱和
   （硬冻结已被解析排除，见论文定理 1 与 SI 节 S8）；μ>1 代数尾 S/i → 1/(μ−1)；
   μ=1 对数临界；μ<1 幂律尾 i∼t^{−1/μ}。（早期文档中"μ<1 有限时刻饱和"
   的说法不准确，已在 v0.1.2 更正。）
6. **随机仿真交叉**：Gillespie SSA（N=6×10⁴，6 seeds/格点）终态职业
   构成与终尺寸律最大偏差 0.95%（x₁ 口径；x₂ 份额口径 ≤0.32%，处于蒙特
   卡洛噪声底），满足 W2 ±2% 闸门的前置预期；种子规模扫描
   （种子数 εN=60→6000，固定 N）各种子数下的最大偏差 0.95%→0.28%；单点涨落
   不足以判定单调趋势（与论文 Fig. 4 口径一致）。

模型锁定细节与偏离说明见论文正文 §2 与附录 D（W1 备忘录内容已并入
论文，不再随包单独发布）。

---

## v0.1 新增：真实级联的 x₁ 反演 CLI（W5）

`cli/x1_invert.py` —— 在转发级联档案上执行终尺寸反演（论文式 (10)）：

```bash
python3 cli/x1_invert.py --activity <activity_time.txt.gz> --rtype RT \
    --out demo --theta-hours 6 2 24
```

输出：逐级联账本（x̂₁, x̂₂）、免拟合恒等式检验（轨迹回归截距，理论 +1）、
μ̂ 与 α̂ = μ̂·x̂₂/x̂₁ 及层级 bootstrap 置信带。已在 Higgs-Twitter
（SNAP，354,930 转推事件）上验证：截距中位 1.08（θ=6h，N=298 级联，与
results/w7_measure.json 一致）。注意口径：CLI 的层级 bootstrap 重采样的是
每级联 α̂ 的中位数（逐组口径：中位 0，上四分位 2.2%，θ=6 h），不产生级联
聚合的 α̂ = 2.21% [1.63%, 2.95%]；头条聚合估计由 scripts/w7_measure.py 的
cluster_bootstrap 生成。映射约定与误差预算见论文 §6.1–6.2 与 SI S4–S6。

## v0.1.1 新增：审稿修订复现脚本（W7）

响应审稿意见新增的全部数值结果，现由 `scripts/` 下的可复现脚本生成：

| 脚本 | 内容 | 论文对应 |
|---|---|---|
| `w7_sim_archives.py` | 档案模拟 SSA + 终尺寸反演（端到端校准） | SI S4 |
| `w7_nullb.py` | Null B 机制区分（耦合升级 vs 非耦合再爆发） | SI S5 |
| `w7_network_ci.py` | 网络双账本 CI 重叠 | §5.1, Fig. 5 |
| `w7_negative_controls.py` | 负对照（失配/打乱） | SI S5 |
| `w7_gstar.py` | g† 相图与分支检查 | §5.2，Table S1（SI） |
| `w7_measure.py` | 实测级联统计量 | §6.1 / SI S4 |
| `w7_figs.py` | 图级数据统一生成（旧编号快速渲染器，输出 results/figs_legacy/；正式定稿渲染用 render_fig*.py） | 数据 results/ |
| `analyze16.py` | 16-bin 重跑数字对账脚本 | SI S4 |
| `w7_seed_variation.py` | 模拟档案种子稳健性扫描（10 生成器种子 × 18 分支，匹配阈值） | SI S4 |
| `w3_lib.py` / `w5_invert.py` | 共享引擎与反演管线 | — |

运行方式（先按 [data_README.md](data_README.md) 下载 Higgs-Twitter 数据到 `data/`）：

```bash
python3 scripts/w7_gstar.py            # 无需外部数据
python3 scripts/w7_sim_archives.py     # 需 SSA，约数分钟（--quick 可冒烟测试）
python3 scripts/w7_network_ci.py       # 合成网络，无需外部数据
python3 scripts/w7_nullb.py            # Null B 机制区分
python3 scripts/w7_measure.py          # 真实数据测量统计（需 data/）
python3 scripts/w7_negative_controls.py  # 真实数据负控制（需 data/）
python3 scripts/w3_figs_data.py        # 图 3/4 数据（闭式解 + SSA）
python3 scripts/w4_lone_spreader.py    # SI 图 S3 数据（批量向量化 SSA）
python3 scripts/w6_network_ledger.py   # 图 5 数据（网络 CTMC）
python3 scripts/w6_failure_boundary.py # SI 图 S1 数据（触达边界 + HMF + scale-free）
python3 scripts/render_fig3.py           # 主文 Fig. 3
python3 scripts/render_fig5.py           # 主文 Fig. 5
python3 scripts/render_fig49_16bin.py    # 主文 Fig. 4 与 Fig. 7
python3 scripts/render_fig6_phase.py     # 主文 Fig. 6（相图+失效边界）

python3 scripts/render_fig6.py           # SI 图 S1
python3 scripts/render_fig7.py           # SI 图 S2
python3 scripts/render_fig8.py           # SI 图 S3
python3 scripts/render_fig10.py          # SI 图 S4
```

各脚本的参考输出（论文数字来源）在 `results/*.json`，图级源数据与图
PDF 分别在 `results/*.json` 与定稿图 `results/figs_main/`、`results/figs_si/`。
日志不入库（`.gitignore` 排除 `*.log`；重跑时可用 `python3 scripts/<脚本> 2>&1 | tee <脚本名>.log`
即可再生成）。

## v0.1.5 变更（相对公开发布 v0.1.4，2026-12-01 发布）

**① 与论文定稿（arXiv:2610.41206）对齐**：A2SP（asymmetric two-step pairing）
统一命名贯穿 README/CITATION/.zenodo.json 与代码注释；README 数值口径对齐
§6.1–6.2（反演 2.21% [1.63,2.95]%、per-cascade 零膨胀、S4 档案截距系统偏低）；stepwise→step-growth、载体→公共因子等术语修订。

**② R1d 定稿同步与数据补收**：新增论文级渲染器 `scripts/render_fig3/5/6/7/10.py`
与 `render_fig49_16bin.py`（R1d 定稿版）；定稿图归档 `results/figs_main/`（主文图 3–7）与
`results/figs_si/`（SI 图 S1–S4），PDF+PNG 共 18 份（主文图与 R1d 定稿包逐字一致；SI 图 S1–S4 于 v0.1.6 重制为 300 dpi，图 S3 轴标签 1−φ_f）；文件名按现手稿编号修订（原 R1d 名 fig9→fig7、fig6-boundary→figS1-boundary、fig7-networkci→figS2-networkci、fig8-lonespreader→figS3-lonespreader、fig10-simarchive→figS4-simarchive，其余沿用）；补收图源数据
`results/w3_finiten.json`（SI 图 S3 孤传播者定理）、`results/w2_tails_results.json`
（Law I 线性化尾斜率锚点）、`results/w7_seed_variation_16bin*.json` 与
`w7_simarchive_results_16bin.json`（16-bin 稳健性）；数值更新
`results/w7_simarchive_results.json`（对齐论文定稿的重跑版，SI 图 S4 数据源；
其余 results/*.json 与 v0.1.4 逐位一致）。

**③ 主文 Fig 6（相图+失效边界）入册**：新增 `scripts/render_fig6_phase.py`
（默认输出 `results/figs_main/`，可用 `SYMER_FIGOUT` 覆盖），补收数据
`results/w6_boundary_data_mu{1,2}.json`，定稿图
`results/figs_main/fig6-phase.pdf/png`。

**④ 仓库清理（相对 v0.1.4 删除 19 个文件）**：
- `logs/`（11 份运行日志）——种子与相对路径已记录于 `results/*.json` 头部，
  日志冗余且 `.gitignore` 本就排除 `*.log`；
- `results/figs/`（8 份旧图 PDF）——被 `results/figs_main/`、`results/figs_si/` 定稿图取代。
- 旧文件均由 Zenodo v0.1.4 记录永久保全，可随时取回；论文/SI 引用的全部
  数据与脚本无一删除。除 `results/w5_main_results.json`（仅元数据）与
  `results/w7_simarchive_results.json`（数值更新）外，其余 results/*.json
  与 v0.1.4 逐位一致；`symer/` 逻辑未改，仅 `__init__.py` 增加 `__version__`。

- **引用**：见 `CITATION.cff`。引用最新版本（v0.1.6）请用其版本 DOI
  （见 Release 页）；引用任意版本可用概念 DOI：[10.5281/zenodo.23282847](https://doi.org/10.5281/zenodo.23282847)。

## v0.1.6（2026-12-28 修订，评审驱动的代码与数据修正）

代码与数据变更：HMF 退休通量改为 ODE 状态同步积分（`w3_lib.hmf_final`，原实现为轨迹
网格上的事后梯形积分）；`w6_failure_boundary.py` 参数化（--mu/--alpha/--out）并重生成
三臂归档 JSON；HMF 度分布孤立类条件化（与 quenched 端口径对齐）；渲染器轴标签与
误差棒修正（v0.1.6b）。文档同步：论文编号迁移对齐（Theorem 4 / SI S8 / Table S1）、
补 Kihara 1999 内核渊源引用、注明配套 A2SP toolkit DOI、SI 图 S1–S4 重制为 300 dpi。
详见 CHANGELOG.md。

## 许可

MIT © 2026，见 [LICENSE](LICENSE)。
