# D1 v8 修订说明与新一轮审稿意见逐条回应

**稿件：** *Random-walk propagation over a degree baseline for cancer-driver prioritisation: a multi-network benchmark*
**基础版本：** v7（提交评审的版本，tag `v3.0-rc2`）
**v8 发布：** tag `v4.0-rc1`（annotated，未签名）
**日期：** 2026-12-18

本次修订对应 91 分复评报告中的 N1–N5。主分析模型、候选预算比较和重连有限交换诊断未重跑；新增的是冻结候选列表的 eligible-pool 通路背景敏感性，以及主检验 P/q/TOST 的完整精度整理。

## 一、逐条回应

### N1 通路超几何背景与 eligible-pool 敏感性

**意见：** 当前 P 值以全 Reactome 3,953 基因为背景，而候选只从每折 eligible test genes 中选；需要明确估计目标并补条件背景敏感性。

**已做：**
- 保留全局 Reactome 背景作为主分析，并在 §2.10 明确其估计目标：候选列表相对于全部注释基因的背景富集。
- 新增 `scripts/run_v8_pathway_background.py`。冻结原 RWR、degree、random 候选列表与种子、原 driver-enriched reference sets、逐 draw BH 与 20% draw 门槛，仅把背景改为每折 `U = test genes ∩ Reactome universe`：
  `M=|U|, K=|S∩U|, n=候选数, x=|候选∩S|, P(X≥x)=hypergeom.sf(x−1, M, K, n)`。
  `K=0` 的基因集 `p=1`；每臂 100 折全部使用（无跳过折），`M` 范围 401–857。
- 结果写入新 Table 8 与 §3.7。Reactome 内三个非空参考目录的 driver-enriched share 排序在两套背景下均保持：Open Targets all 0.772 vs 0.363（全局 0.792 vs 0.384）；无文献 0.812 vs 0.435（0.849 vs 0.456）；IntOGen 2024 0.313 vs 0.059（0.379 vs 0.062）。
- 同时如实报告绝对命中数下降：全局背景 Reactome 内 RWR driver-hit 为 232/231/25，eligible 背景为 230/216/15；STRING 网络从 25–31 降至 1–16。Open Targets 无文献的 driver-hit 绝对数方向随背景改变（全局 231 vs 242；eligible 216 vs 210），因此正文只保留“share 较高”的有限陈述，不声称绝对 driver-hit 一律更多。
- 补充限制：20% draw 规则是稳定性筛选，不是最终 hit 集合或 pooled share 的 5% FDR 保证；合并完全相同成员集合不消除 Reactome 层级重叠；Reactome 同时是网络与注释源，结果仍是注释一致性而非独立机制验证。

**位置：** §2.10、§3.7、Table 8、§4.1、§4.3、Table 10；`scripts/run_v8_pathway_background.py`、`results/tables/v8_pathway_background_network.tsv`、`v8_pathway_background_overall.tsv`、`v8_pathway_background_compare.tsv`、`v8_pathway_background_diag.tsv`。

### N2 空参考目录与 Figure 4 零值语义

**意见：** 多处称 Reactome 内 RWR 在“全部标签”更高，但 newest-driver 参考集为空；Figure 4 中 random 0 hits 被写成 NA，B 图未清楚显示 undefined 与 not evaluable。

**已做：**
- 摘要、§3.7、§4.1、Table 10 全部改为“each of the three catalogues with a non-empty reference set”；newest-driver 参考集为空，endpoint 不可评价，算术 0 是结构性结果。
- Figure 4 重绘：A 面板 random pick 的 0 hits 明确标为 0（定义明确的计数，不是缺失）；B 面板横轴上方写明 random pick 0 hits、0/0 share undefined；newest-driver 用灰色区域并标注 “not evaluable (empty reference)”，不再依靠零高柱的 hatching；B 面板柱上标出 pooled 分子/分母。
- 图注只描述可见元素，并说明 pooled 值混合不同贡献网络；标题改为 driver-enriched share of hits，避免与 precision 混淆。

**位置：** Abstract、§3.7、Table 7 注、Fig. 4、§4.1、Table 10；`figures/v8/fig4_pathway_landing.png`。

### N3 单侧 P、双侧区间、TOST 与多重校正

**意见：** 需写明主 P 是 40 个 repeat 均值的单侧配对 t 检验（df=39），BH 对 24 臂校正，BY 为任意依赖敏感性；TOST 使用相同 repeat 单位与 90% t 区间；不要把 24/24 区间排除 0 与 23/24 正向检验混同。

**已做：**
- §2.6 增加完整定义：`t = mean/(SD_repeat/√40)`，`df=39`，`H1: mean>0`，`p=P(T39≥t)`；BH 对 24 个主检验；共享阳性只是依赖的动机，不证明 PRDS；BY 同样 23/24 拒绝，最弱正向臂 RNA co-expression × newest driver `p=1.26×10⁻⁷`、`BY q=4.97×10⁻⁷`。
- 明确 24/24 双侧 split-repeat 区间排除 0 与 23/24 单侧正向检验不矛盾：Reactome × newest-driver 向负方向排除 0，但不支持 `H1>0`。
- 写明 TOST 使用同样 40 个 repeat 均值、df=39，两方向单侧 P 均<0.05 等价于 90% t 区间完全位于 ±0.05 内；6 臂通过。
- 新增完整精度表 `results/tables/v8_primary_pvalues_full.tsv`（含 mean、SD、SE、t、单/双侧 P、BH/BY q、TOST P 与 90% 区间）；Table 2 同步更新抽样单位、检验与校正定义。

**位置：** §2.6、Table 2；`scripts/run_v8_primary_pvalues.py`、`results/tables/v8_primary_pvalues_full.tsv`。

### N4 删除“下界”措辞与数值显示统一

**意见：** 正文仍有事后最强基线的 lower-bound framing；Table 5 写 final column；K=100 的 FunMap 配对差 −0.575 与表 6 范围 −0.57 舍入不一致。

**已做：**
- 删除 §3.1 的 “conservative lower-bound framing”，改为 post hoc descriptive sensitivity；Table 4 与 Table 10 也统一为 post hoc descriptive comparator/sensitivity，不再提统计下界。
- Table 5 图注改为 “The third column counts…”。
- K=100 正文 FunMap 改为 −0.575（IntAct −0.540、Reactome −0.430、RNA −0.050），Table 6 三个 K 的 range 统一为三位小数（K=100: [−0.575, +35.730]）。
- 结论仍保留 H1 未确认；未检出来源类别效应不等于等效；26 癌种不是 26 个独立验证；外部方法结果仅限实现与任务。

**位置：** §3.1、Table 4 注、Table 5 注、§3.3、Table 6、Table 10、§5。

### N5 最终版本、LF 哈希与验证闭环

**意见：** 回复仍标 rc1 而主文 rc2；两项文本文件 CRLF 清单哈希与 Git LF 字节不一致；验证器应检查发布字节及语义；NPZ 大矩阵不在 Git 中应说明生成方式。

**已做：**
- v8 稿件、4 幅图、10 张表、验证报告、回复、修订记录和发布清单统一归档在新 tag `v4.0-rc1`；回复与主文引用同一 tag。
- 发布清单中的文本文件哈希按规范化 LF 字节计算（`bytes_lf` 与 `sha256_lf` 明列），验证脚本对工作文件做 LF 规范化后复核；不再混用 CRLF 工作副本哈希。
- 验证器升级为 v8 检查：新增 N1 敏感性表数值、N2 三非空目录与图注、N3 主 P/BY/TOST、Table 8–10 编号及“10 表 4 图”检查；明确 PASS 只覆盖数值/结构/文本一致性，不替代独立复现。
- 在 Data and code availability 中说明：`results/scores_v40/*.npz` 大型评分矩阵未直接跟踪在 Git 树中，可按冻结输入与公开脚本重新生成；对应 manifest 记录 24 个文件的 α=0.5、shape 与哈希。未伪造不存在的归档位置。
- 输入版本未解决项（BioGRID Latest-Release、Reactome current 与 v86、IntOGen 内部 header、DepMap release tags）继续保留为限制。

**位置：** README、Data and code availability、`review/release_manifest_v8.json`、`review/verification_report_v8.txt`、`review/input_manifest_v7.tsv`（v8 沿用并重新按 LF 记录）、`scripts/verify_v8_claims.py`。

## 二、未改变的主结果与边界

主终点、候选预算比较、有限重连诊断、节点删除与 H2 数值未变：ΔAUROC 中位 +0.0809、23/24 正向；事后最强经典基线 +0.0461、19/24；K=100 配对阳性差 +7.2、20/24；重连有限交换对比 22/24 p<0.05；监督增益 +0.0077、18/24，最新 driver 六臂均不为正。N1 只改变通路背景解释；N3 只补全检验定义与精度；N4/N5 为表述、显示和发布一致性修订。

仍保留的限制：有限 2×|E| 交换且 B≤100，未校准为配置模型显著性；区间只反映固定数据划分变异；通路按两个背景分析但仍共享 Reactome 与目录知识来源；空参考目录不可评价；curator lag 是相容但未检验假说；不主张新 driver 发现或临床泛化。
