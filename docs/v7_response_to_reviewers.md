# D1 稿件 v7 修订说明与审稿意见逐条回应

**稿件：** *Random-walk propagation over a degree baseline for cancer-driver prioritisation: a multi-network benchmark*
**基础版本：** v6 更新图表版（commit `991b5a0`）
**v7 发布：** tag `v3.0-rc1`
**日期：** 2026-12-17

本次修订不新增生物实验，也不增加新的数据集；工作集中在落实复评报告中的 R1–R8，以及据此同步修正方法描述、统计口径、表格、图件和版本记录。下文中的“修改”均指已在 v7 正文、结果表或仓库脚本中实际执行的内容。

## 一、总体修改摘要

| 复评意见 | v7 处理结果 |
|---|---|
| R1 重连混合诊断 | 删除无效的“完全混合期望”公式；改为配置模型桩配对参考并明确其非精确性；用小图精确枚举做单元测试；把邻居比例改为“保留至少一个原邻居”的正确补集；补充 2×/5×/10×、两随机种子的诊断；撤去“必然保守/增益被低估”的方向性断言，把结论限定为相对于实际执行的有限次交换方案。 |
| R2 嵌套结构、区间与样本单位 | 方法改为实际实现：外层训练保留 4 个原折，作为 4 个内层分区；每个分区用其余 3 个分区生成 OOF 特征；外层测试用全部 4 个外层训练折的阳性。明确主/次要终点为 split-repeat 百分位 bootstrap，监督增益与候选回收为 40 个 repeat 均值的 95% t 区间；新增含 fold/repeat、种子、α、区间算法的 Table 2；重画 Figure 2 并区分区间类型与中心化含义。 |
| R3 同预算端点与 α 谱系 | 新增共享 top-K 函数（按分数降序、同分按基因名升序），secondary 与 candidate 均调用同一函数，显式从 `alphas` 数组定位并断言 α = 0.5；重算两张表并验证 K_eff×Δprecision@K = Δpositives 在每个 K 上严格成立；重新生成 score manifest（实际 α 仅 0.5，附 SHA-256）。 |
| R4 事后选择与修订记录 | §2.13 明确写出：split-repeat 区间是在看到排除零的臂数由 23/24 变为 24/24 之后选择；作为已披露的事后方法选择，不作为原始预注册规则被确认。H1 维持 not confirmed。修订文件新增 §A7 日期化状态登记表，逐项标记被取代的旧结论；原文保留不删。 |
| R5 curator lag | 全文统一改为“与观察相容、尚未直接检验的假说”；说明 D-09/D-11/D-12 只表明在相应规格下覆盖、阳性集大小、单次种子抽样不足以解释差异，未测量整理日期，也未排除结构/标签解释；因 D-11 亦使 Reactome × IntOGen 2024 转负，时间特异性未确立。 |
| R6 通路分层与空参考 | Table 7 增加网络×目录×scorer 的命中数、driver 命中数和 precision；明确 pooled 是跨不同贡献网络的描述量，只有 Reactome 可作同网络比较；区分 no hits（0/0，未定义）与空参考集（结构性 0）；Figure 4 加入 NA 与 empty reference 标记；正文逐项报告 Reactome 与 STRING 的差异。 |
| R7 节点删除 | 明确仅 hub 5% 与 random 5% 匹配目标 k，hub 10% 为剂量敏感性；按代码实际写 k=min(round(fN), |deletable|)；分别报告目标 k、实际删除节点、无向边、孤立测试点与孤立种子；说明孤立种子仍保留重启质量但不能传播；修正 k 与边数口径及 Fig. 2C 误引。 |
| R8 版本、输入与验证 | v7 稿件、图、表、脚本、验证报告、回复和说明统一归档在 tag `v3.0-rc1`；新增 `review/input_manifest_v7.tsv`（67 个处理后输入文件的 SHA-256）和 `docs/v7_input_provenance.md`（含未能核定的原始版本）；新增最小 AI 使用日志、输入清单、验证脚本、提交哈希与最终 DOCX 哈希；验证加入 top-K 恒等式、α 元数据、混合度字段补集、图/文档哈希等语义检查。 |

## 二、主要数值变化（均由脚本重算）

1. **次要终点与同预算端点统一**：Δprecision@50 中位 +0.0630，@100 +0.0721，@500 +0.0223；@50/100/500 正向臂数分别为 22/24、20/24、23/24。此前 K=500 的 precision 为 22/24 而阳性计数为 23/24，源于 `argpartition` 与 `lexsort` 在同分时选取不同基因；统一共享 top-K 后，三个 K 上逐折恒等式最大绝对误差为 0，方向性计数一致。K=100 的候选结果保持中位 40.6 overlap、59.4 RWR-only、+7.2 positives（20/24 臂）。
2. **重连诊断**：2×|E| 交换后保留原边 3.8–11.2%，保留至少一个原邻居的节点 19.5–53.6%；5× 为 2.1–10.2% 与 11.0–36.3%；10× 为 2.0–10.2% 与 10.7–36.2%。不再报告无依据的“完全混合 0.04–0.14%”。22/24 臂经验 p<0.05、19/24 z>5、20 臂位于 p 分辨率下限的结果不变，但适用范围改为“相对于实际执行的有限次交换方案”。
3. **节点删除**：hub 5% 与 random 5% 目标 k 平均 388.3，实际删除节点 447.8 vs 427.5，无向边 63,343 vs 13,048；孤立测试点 15.5 vs 11.1，孤立种子 3.0 vs 1.4。hub 10% 目标 k 平均 776.3，实际删除 881.0 节点、89,279 条无向边、27.4 个孤立测试点、5.0 个孤立种子。
4. **通路**：Open Targets all 的 pooled driver-enriched share 为 RWR 0.825 vs degree 0.384，但贡献网络不同（RWR 为 Reactome + 两个 STRING，degree 仅 Reactome）。Reactome 内同网络比较：Open Targets all 232/293 vs 194/505；无文献 231/272 vs 242/531；IntOGen 25/66 vs 31/501；最新 driver 0/40 vs 0/536（空参考，结构性 0）。最新 driver 的参考集为空，precision 终点在该标签不可用于区分 scorer。
5. **H1 与区间**：主 ΔAUROC 中位 +0.0809、23/24 臂为正；split-repeat 区间下 1 臂显著为负，gene-cluster 区间下 20/24 为正；H1 未确认。摘要和 §3.1 均分别说明两种区间，不再以“24/24 排除零”作为正向支持依据。

## 三、对 R1–R8 的逐条回应

### R1 重连混合诊断

**意见要点：** 期望共享边公式错误；邻居比例转述方向反了；残边不能推出零分布均值偏高或检验保守；需给出有限交换与目标随机图零模型的区别。

**已做修改：**
- 在 `scripts/verify_rewiring_mixing.py` 中删除 `Σd_i(d_i−1)/(2m−1)` 作为“完全混合期望”的用法；改为配置模型桩配对参考 `Σ_{(u,v)∈E} d_u d_v/(2m−1)`，并在代码注释、正文与 Table 8 中明确它忽略简单图约束，不是精确均匀简单图期望。
- `scripts/test_rewiring_mixing.py` 对四节点度均为 1 的图枚举 3 种完美匹配，精确期望 2/3，参考公式 2/3，测试通过；同一测试还检查 `frac_nodes_no_shared_neighbour + frac_nodes_with_shared_neighbour = 1`。
- 诊断字段同时输出 `frac_nodes_no_shared_neighbour` 与 `frac_nodes_with_shared_neighbour`，并新增连通分量数与同配性；在 2、5、10 倍边数交换、每网络 2 个种子下重跑（`review/rewiring_mixing_summary_v7.tsv`）。
- 正文 §2.7、§3.4、§4.3 和 Table 8 改为：残边在固定度序列下可以自然存在；残边可能提高或降低 T，偏差方向未估计；因此结论限定为“相对于执行的有限次度保持重连方案”，不称为校准后的配置模型显著性检验。
- Figure 3A 标题改为 “Finite-swap degree-preserving rewiring (2× edges; B = 98–100)”，图注同步。

**证据位置：** `scripts/verify_rewiring_mixing.py`、`scripts/test_rewiring_mixing.py`、`results/tables/rewiring_mixing_check.tsv`、`_5x.tsv`、`_10x.tsv`、`review/rewiring_mixing_summary_v7.tsv`；v7 §2.7、§3.4、§4.3、Table 8、Fig. 3A。

### R2 嵌套结构、区间算法与样本单位

**意见要点：** 方法误写为内层 5 折；监督增益和候选回收使用 t 区间而正文写 bootstrap；各子实验的 fold/repeat/聚合单位需列清楚；图 2 的中心化显示需说明零线含义。

**已做修改：**
- §2.8 改为：每个外层折测试时，其余 4 个原折直接作为 4 个内层分区；为某个内层分区生成 OOF 特征时，只用其余 3 个分区的阳性作为种子；外层测试特征使用全部 4 个外层训练折的阳性。明确说明内层与外层特征的信息量差异，不再称为 five inner folds。
- §2.6/§2.8/§2.9 明确：主终点与次要终点采用 40 个 repeat 均值的 split-repeat 百分位 bootstrap；监督增益和候选回收采用 40 个 repeat 均值的 95% t 区间；并给出各自样本单位。
- Table 2 重排为含“Design and repeated-sampling units”“Interval or inference”“Status”的完整对照表，逐项列出主分析、重连（10×5）、置换（5×40）、seed null（100 次重抽）、监督增益、候选、通路（5×20=100 折；20 次随机抽样/折）、节点删除（3 网络×2 目录×10×5）、H2（10,000 次置换）等。
- Figure 2 三个面板的标题分别写明 percentile bootstrap 或 95% t interval；x 轴写 “centred on estimate (0 = estimate, not zero effect)”；图注解释中心化只用于比较区间宽度，不能用于判断跨零；Figure 1 图注说明 Table 3 只列 A 面板区间，B/C 的区间见 Fig. 2 及相应结果表。
- §3.5 改为“六个最新 driver 点估计均为负，其中五个区间低于零，STRING full 700 区间跨零”。

**证据位置：** v7 §2.6、§2.8、§2.9、Table 2、Table 8、Fig. 1–2；`results/tables/v4_supervised_gain_arms.tsv`、`v4_candidate_gain_arms.tsv`。

### R3 同预算端点与 α 输入谱系

**意见要点：** K=500 时 Δprecision 与 Δ阳性数方向不一致；secondary 使用 argpartition，candidate 使用 lexsort，同分可能选不同基因；secondary 直接取 `rwr[0]`，manifest 却列 0.3,0.5,0.7；需显式定位 α 并记录实际输入哈希。

**已做修改：**
- 新增 `d1/engine/ranking.py::topk_indices`：分数降序、同分按基因名升序，返回索引与有效 K；secondary 与 candidate 均调用该函数，不再各自实现。
- 两脚本均显式读取 `alphas` 数组，要求恰好有一个 α = 0.5 的切片；若不满足直接报错。实际发布的 `scores_v40/*.npz` 中 α 数组均为 `[0.5]`。
- 重算 `v4_secondary_endpoints.tsv` 与 `v4_candidate_gain_*.tsv`。逐折及 arm 均值上，K_eff×Δprecision@K = Δpositives 的最大绝对误差为 0；K=500 的 precision 正向臂数由 22/24 变为 23/24，与阳性计数一致。
- 重写 `scripts/refresh_scores_manifest.py`，从实际 NPZ 读取 shape、repeat/fold 数、`alphas` 与阳性数，并重算 SHA-256，生成新的 `stats_per_gene_scores_manifest.tsv`（24 行，alphas 列均为 0.5，另含 `alpha_primary`、`rwr_shape`）。
- 正文 §2.4、§2.9、§3.2、§3.3、Table 5、Table 6 使用重算值并说明共享 top-K 与同分规则。

**证据位置：** `d1/engine/ranking.py`、`scripts/run_v4_secondary.py`、`scripts/run_v4_candidate_gain.py`、`scripts/refresh_scores_manifest.py`、`results/tables/v4_secondary_endpoints.tsv`、`v4_candidate_gain_arms.tsv`、`stats_per_gene_scores_manifest.tsv`；v7 §2.4、§2.9、§3.2、§3.3、Table 5–6。

### R4 看过结果后的分析选择

**意见要点：** Amendment 2 的 A2.5 承认区间选择发生在看到 23/24→24/24 之后，正文未直接说明；旧修订文件仍以当前结论保留旧 H1/C33/通路解释，需加替代登记。

**已做修改：**
- §2.13 增加明确时间说明：“The decision to use the split-repeat interval was made after the authors had seen that the number of arms whose interval excluded zero changed from 23/24 ... to 24/24 ... We treat it as a disclosed post hoc methodological choice ... not as confirmation of the original pre-registered rule.” 并明确 H1 未确认、gene-cluster 为 20/24。
- Table 2 将“Pre-registered endpoint; interval amended post hoc”“Not confirmed”“Post hoc”等状态分列，不再把“已记录 amendment”当作结果未受影响的证明。
- `docs/pre_registration_amendments.md` 顶部增加状态提示，保留全部历史文字；文末新增 §A7 状态登记表，逐项将旧 H1/C33/通路/重连混合度/节点 10% 比较等标为 superseded，并给出替代值与原因。
- 新增 `docs/v7_revision_notes.md` 记录本次变化。

**证据位置：** v7 §2.13、Table 2；`docs/pre_registration_amendments.md` 顶部与 §A7；`docs/v7_revision_notes.md`。

### R5 curator lag

**意见要点：** 现有敏感性分析未直接测量整理日期/边新增时间；不应由“未被这些控制消除”推导机制；需列出其他未排除解释；将推荐用途限定为候选排序与注释探索。

**已做修改：**
- §3.1、§3.9、§4.2、Table 9 统一改为：这些控制在相应规格下不能解释 Reactome × 最新 driver 的差异，但未测量整理日期、边新增时间或遗漏知识；网络结构、种子可达性、标签定义、目录构成仍是竞争解释；D-11 也使 Reactome × IntOGen 2024 为负，因此时间特异性未成立。
- 删除“supported explanation among alternatives”“best current explanation”等表述；保留 D-09/D-11/D-12 的数字与样本量，标明其仅为探索性控制。
- 结论与推荐用途限定为对既有候选列表的排序/注释探索，不作新 driver 发现或独立机制验证。

**证据位置：** v7 §3.1、§3.9、§4.2、§4.3、Table 8–9。

### R6 通路网络分层、空参考与无命中

**意见要点：** pooled precision 来自不同贡献网络；无命中 precision 为 0/0，未定义；最新 driver 参考集为空，precision=0 是结构性；需网络分层分子分母、图 4 标注 no hits/NA、说明 20×5 与每 draw BH。

**已做修改：**
- Table 7 扩展为“All six pooled”与网络层（Reactome、STRING full 700、STRING phys. 700）逐行给出 hits、driver-enriched hits、share；注明单位是 network × gene-set 命中，未列出的 FunMap/IntAct/RNA 与 random 均无命中。
- 正文 §3.7 明确 pooled 混合贡献网络，只有 Reactome 能作同网络比较；逐项报告 Reactome 与 STRING 的命中及 driver 数差异；最新 driver 的参考集为空，0 为结构性值；random 为 0/0 未定义；唯一集敏感性结果保留。
- Figure 4 在随机对照柱上写 NA，Panel B 对无命中写 “NA (no hits)”；最新 driver 柱用阴影并标 “empty ref.”；图注说明单位与空参考。
- §2.10 写明 20 repeats × 5 folds = 100 折、20 次随机抽样/折、2,000 次 random draws、每次 draw 内 BH、20% 命中阈值、`n_draws` 分母与网络层精度定义。

**证据位置：** v7 §2.10、§3.7、Table 7、Fig. 4；`results/tables/v4_pathway_landing_network.tsv`、`v4_pathway_landing_overall.tsv`。

### R7 节点删除的匹配范围与计数口径

**意见要点：** 5% 为匹配对照，10% hub 不能与 random 5% 作为等预算对照；k 实际由全网络 N 计算；边数需用无向边；孤立测试点与种子处理不同；修正 Fig. 2C 误引与删除计数表述。

**已做修改：**
- §2.11 与 §3.6 明确 hub 5% vs random 5% 为匹配目标 k；hub 1%/10% 是剂量敏感性，不作等预算比较。
- 写明 k = min(round(fN), |deletable|)，N 为全网络节点数，deletable 排除受保护种子与测试基因。
- 重跑 `scripts/run_v4_node_perturbation.py`，结果表新增目标 k、实际删除节点、无向边、对称矩阵非零项、孤立种子数、孤立测试点数；Table 8 与 §3.6 逐项报告。
- 更正孤立点评分：孤立测试点得 0 分；孤立种子保留重启项在自身节点的质量，但不能向其他节点传播。
- 删除节点结果段落中的 Fig. 2C 引用，改为 Fig. 3B 与 Table 8。
- Figure 3B 标题标为 “5% hub/random matched; 10% hub dose”。

**证据位置：** v7 §2.11、§3.6、Table 8、Fig. 3B；`scripts/run_v4_node_perturbation.py`、`results/tables/v4_node_perturbation_folds.tsv`、`_summary.tsv`。

### R8 最终 Word、tag、输入清单与验证闭环

**意见要点：** 最终 Word/图/表/验证需在同一 tag；验证器从关键词提升为语义/数值关系；补输入来源与 SHA-256；补最小 AI 日志；核对回复中的定位与表格。

**已做修改：**
- v7 稿件、4 幅图、9 张表、全部脚本、验证报告、回复和说明统一在 `v3.0-rc1` 标签；稿件中的 tag 引用已更新。
- 新增 `scripts/verify_v7_claims.py`：从结果表重算 212 个量，检查主/次/候选/重连/节点/通路/H2 关键数值，检查 K_eff×Δprecision = Δpositives、α 元数据、混合度字段补集、引文双向、图存在与哈希、DOCX 存在与哈希；报告写入 `review/verification_report_v7.txt`（当前为 76 PASS / 0 FAIL）。验证脚本明确声明只覆盖数值/结构与文本一致性，不替代统计与生物学解释。
- 新增 `review/input_manifest_v7.tsv`（67 个处理后输入文件的路径、字节数、SHA-256、快照日期）与 `docs/v7_input_provenance.md`；对无法核定的 BioGRID/Reactome/IntOGen/DepMap 原始版本逐项列为限制。
- 新增 `docs/ai_use_log_v7.md`，记录日期范围、工具/模型后端、用途、涉及文件类型与人工复核责任；稿件仍保留泛化的三段式声明。
- 回复与修订说明中的定位改为 v7 实际章节/表号；Table 8 已包含删除计数，不再引用不存在的“第 9 行”。

**证据位置：** `review/input_manifest_v7.tsv`、`review/ground_truth_v7.tsv`、`review/verification_report_v7.txt`、`docs/v7_input_provenance.md`、`docs/ai_use_log_v7.md`、`scripts/verify_v7_claims.py`；v7 §2.14、Data and code availability。

## 四、上一轮遗留的“部分关闭”项同步

| 旧项 | v7 补充 |
|---|---|
| Major 2 重连零模型 | 见 R1；不再把残边解释为保守，明确有限交换范围。 |
| Major 3 区间与依赖 | 见 R2；主/次为百分位 bootstrap，监督/候选为 t 区间，Table 2 统一列出。 |
| Major 4 H1/H2 与预注册 | 见 R4；补时间线与 A7 登记；H2 仍为探索性。 |
| Major 6 监督增益 | 见 R2/R3；嵌套结构与区间算法按代码写明，0/6 最新 driver 臂为正。 |
| Major 8 通路背景与命中 | 见 R6；网络分层、空参考、无命中标识、每 draw BH 与 20×5 设计均已写明。 |
| Major 9 通路机制与用途 | §3.7、§4.1、§4.4 与结论均限定为条件性注释一致性，不写独立机制。 |
| Major 10 同预算候选与发现性 | 见 R3；K=500 端点一致；候选发现性仍未建立。 |
| Major 11 外部与时间验证 | 见 R5；curator lag 降为相容但未检验假说；补充版本/样本量限制。 |
| Major 12 节点扰动 | 见 R7；仅 5% 匹配，10% 为剂量。 |
| Major 14 版本与 AI 记录 | 见 R8；tag、输入清单、AI 日志、验证报告与 DOCX 哈希闭环。 |

## 五、图表与文字细节

- Figure 1：图注说明 Table 3 只列 A 面板区间，B/C 见 Fig. 2 与相应结果表。
- Figure 2：分别标明主动画分位 bootstrap 与 B/C 的 95% t 区间；x 轴与图注写明中心化显示不代表零效应。
- Figure 3：A 面板标明 finite-swap 2× 边数；B 面板标明 5% hub/random 匹配、10% 为 dose 敏感性。
- Figure 4：随机零命中写 NA；无命中 precision 未定义；最新 driver 为空参考并加阴影/文字。
- Table 1：Coverage 注明为四个目录覆盖率的未加权平均；BioGRID 版本未捕获列为限制。
- Table 2：扩充为分析方法/样本单位/区间/状态总表。
- Table 4：将 per-arm strongest baseline 明确为 post hoc 比较器，不称为统计下界。
- Table 5/6：与共享 top-K 结果一致；Table 5 顺序为 @50、@100、@500。
- Table 7：增加 pooled 与网络层行、分母与空参考/无命中说明。
- Table 8：新增混合诊断、节点删除实际节点/无向边/孤立种子/测试点行；区分两类 z。
- Table 9：与最新 H1、基线、通路、curator lag 状态一致。
- 删除 §3.6 中 Fig. 2C 误引；统一 “unlabelled background”等术语；摘要区间归属与“事后最强基线”措辞已修正。

## 六、验证与未解决限制

- **验证范围：** v7 验证覆盖数值/结构一致性、引文、图表存在与哈希、输入 α 元数据、top-K 恒等式和混合度字段补集；它不验证统计解释是否正确，也不替代独立复现。
- **仍保留的限制：** 重连只执行 2×|E| 交换、B≤100，未校准到配置模型；主终点与次要区间仅反映固定数据上的划分变异；检验为固定网络/目录的转导任务；通路参考集与网络/标签共享来源；最新 driver 的参考集为空；整理滞后仍未被直接检验；部分原始输入版本未能从现有元数据核定。
- **未新增：** 湿实验、临床队列、新的外部验证集；本次不以增加分析数量代替对已有结果的口径修正。
