"""Build the post-defence report deck: a figure-only PowerPoint (one figure
per page, no text, no background) and a companion Word document that
explains each figure in detail and lists what was not finished.

The figures come from scripts/make_post_defence_figures.py.
"""
from __future__ import annotations

import pathlib
import sys

sys.stdout.reconfigure(encoding="utf-8")
ROOT = pathlib.Path(__file__).resolve().parents[1]
FIG = ROOT / "figures" / "post_defence"
OUT = ROOT / "docs"
DST = pathlib.Path(r"D:\Grade3\swxxx\final\D1\1202汇报")

FIGURES = [
    ("01_split_design.png", "切分设计比较：fold × repeat 的改进"),
    ("02_functional.png", "功能层：候选池内谁都无法区分必需基因"),
    ("03_mutation_vs_network.png", "突变优先 vs 网络优先：互补而非重复"),
    ("04_permutation.png", "标签置换审计：机器不制造 margin"),
    ("05_rewiring.png", "第二个 learner 下的完整重连网格"),
    ("06_topology.png", "拓扑先验套件：不是“拓扑打赢度”"),
    ("07_depmap.png", "DepMap 必需基因作第五份目录"),
    ("08_complementarity.png", "跨方法互补：跑第二个方法不是同一份清单"),
    ("09_pathway.png", "通路层面：先验指向驱动基因的通路"),
    ("10_decomposition.png", "网络贡献的分解：既不是度也不是发表量的贡献"),
    ("11_graphsage.png", "真 GraphSAGE 对照"),
    ("12_temporal.png", "四代时间迁移矩阵：增量随策展年龄衰减"),
    ("13_h2.png", "H2 的量化：类效应与尺度共线（已被正式检验取代）"),
    # the six figures added after the 12-2 discussion with the supervisor
    ("16_perturbation.png", "扰动：种子扰动——少一半种子，margin 只掉约一成"),
    ("17_positive_control.png", "阳性对照：管线复现已发表的表与规模—增益关系"),
    ("18_pathway_bubble.png", "通路层面：先验的候选落在 ERBB2 / RAS / MAPK 通路"),
    ("19_pathway_network.png", "通路图：通路与其中的 IntOGen 2024 驱动基因"),
    ("20_new_candidates.png", "基因层面：教科书驱动基因 vs 无目录基因"),
    ("21_node_perturbation.png", "网络扰动：删掉 hub 后 margin 不降反升"),
    ("14_gene_case.png", "基因层面：一个驱动基因，六张分子图"),
    ("22_label_dimension.png", "标签维度：第五份目录不带来独立的第二票"),
    ("23_h2_adjusted_test.png", "H2 的预注册检验：类效应不支持"),
    ("24_netmix2_milp.png", "免许可的 NetMix2：只有邻近图赢过 hub 基线"),
    ("25_study_design.png", "图 1｜研究设计：输入、锁定学习器、端点、对照与落地"),
    ("26_hero.png", "图 2｜一个图讲完整个故事：增量在哪、落地在哪、不能声称什么"),
    ("27_mechanism.png", "图 8 机制图｜先验把 ERBB2-RAS-MAPK 级联排在最前"),
]

EXPLANATIONS = [
    ("切分设计比较（fold × repeat 的改进）",
     "老师答辩时问：能不能换别的交叉验证设计（比如 10 × 10），并说说哪个最好。我们在同一批 24 个臂、"
     "同样的六张网络与四份目录、同一个端点（α = 0.5）上跑了六种设计：5 × 10、5 × 20、5 × 40、"
     "10 × 10、10 × 20、20 × 10（前三种是已发布面板的子集，后三种是同一基准种子的新切分）。",
     "结果：六种设计的中位 margin 只从 +0.0803 变到 +0.0839，23/24 个臂始终为正，基因簇区间的通过数 "
     "在每一种设计里都是 20/24，不认证的永远是同样那四个臂——**判定对折数不敏感**。唯一随设计变的是"
     "保守区间的宽度：相对预注册设计最多差 2.3 %（10 折最宽 +1.6/+2.3 %），重复数几乎不影响。"
     "所以主结果仍以预注册的 5 × 40 为准，其余设计作为敏感性分析。"),
    ("功能层：候选池内谁都无法区分必需基因",
     "把度分层之后，在候选池内部，功能必需基因（DepMap CERES < −0.5 且有表达）与其余基因对任何打分"
     "都不可区分：先验的 AUROC 0.5007、度 0.4948、把度正交化后的残差 0.5003，都是随机水平。",
     "顺带纠正了已发布表格的一个读法：顶层度分层里，**同层随机选 30 个也有 81.7 % 的细胞系“显著富集”**，"
     "所以“度基线 69.2 %”测的是“样本来自哪一层”而不是“有没有挑中必需基因”。功能任务不能用来仲裁"
     "先验与基线——谁都没赢。"),
    ("突变优先 vs 网络优先：互补而非重复",
     "在有突变数据的测试宇宙里，突变证据（IntOGen 2024 的突变分）确实比网络先验强（0.838 vs 0.748）；"
     "但去掉 IntOGen 驱动基因后，突变分掉到随机（0.512），而先验仍有 0.693——**那个优势来自两份目录的重叠**。",
     "两者**相加**在 6/6 个网络里最好（中位 0.882，比单用突变分多 +0.045）。附带一个对我们不利但诚实的"
     "结果：在已知驱动基因里，先验分不出“反复突变”（0.553），发表量（0.568）还更高——不能声称网络里有"
     "反复突变的生物学信号。"),
    ("标签置换审计：机器不制造 margin",
     "把阳性标签在基因层面置换（阳性数不变），重跑**整条管线**（置换后的标签决定种子 → 种子决定分数 → "
     "分数用置换后的测试标签评估），每臂 20 次。",
     "24 个臂的零假设均值都在零附近（−0.0028 到 +0.0106）；观测 margin 在 **19/24** 个臂里超出零假设的 "
     "95 % 区间；剩下 5 个臂全部是时间切分标签（最新驱动基因那组，margin 最小、甚至为负）——与论文里"
     "“最新目录那格最弱”的既有解释一致。"),
    ("第二个 learner 下的完整重连网格",
     "在第二个打分器（到最近种子的距离）下，把保度重连零模型跑成完整网格：6 网络 × 4 目录 × 每个网络"
     "100 个重连（Reactome 98）。",
     "效应量 z 在 **24/24** 个臂里为正（中位 +10.16），即使在邻近度打分器自己的 margin 为负的 8 个臂里"
     "重连后也变得更负——“增量来自连线的形状而不是度序列”这个结论不依赖某个打分器。"),
    ("拓扑先验套件：不是“拓扑打赢度”",
     "把度、betweenness、1 跳种子计数、2 跳种子计数与扩散先验放在同一协议下比较。",
     "**betweenness 不赢度**（中位 −0.0098，7/24 为正）——所以“拓扑贡献”不是随便哪个拓扑量都有的通例；"
     "赢度的是“**离种子有多近**”这一族：1 跳种子计数 +0.0732、2 跳 +0.0584、扩散 +0.0809。扩散相对"
     "最朴素的 1 跳计数只有 +0.0086 的额外优势——机制的诚实说法是“靠种子多近”。"),
    ("DepMap 必需基因作第五份目录",
     "把 DepMap 必需基因（在至少 1/5/10/20 % 的 1,361 个细胞系里必需）当成第五份标签，整套协议重跑。",
     "**H1 在功能答案键上成立**：24/24 个臂为正，中位 margin +0.1236。但要一起说机制：margin 与“度基线"
     "自身有多弱”强负相关（ρ = −0.77），与阳性基因是否枢纽无关（ρ = −0.59，被否证）——所以这是传播效应"
     "（必需基因在网络里成模块），不是“网络发现功能”。与 Control 24 不矛盾：两问的种子不同。"),
    ("跨方法互补：跑第二个方法不是同一份清单",
     "六个打分器在同样的折与 top-100 上比较**候选重合度**。",
     "两两 Jaccard 只有 0.059–0.462（最像的是先验与 1 跳计数 0.462，最不像的是邻近度与先验 0.059）；"
     "六个方法共同挑的基因只有 3.1 个；每个方法都有别人挑不到的基因（邻近度 65.7 个/100）。"
     "所以“用哪个方法”不是形式问题——它改变下一步看哪些基因。"),
    ("通路层面：先验指向驱动基因的通路",
     "从 Reactome 原始文件的通路注释建“通路→基因”，再看每个打分器的 top-100 命中了多少“驱动基因富集"
     "的通路”（置换作零假设）。",
     "先验命中 **97.4** 个、度基线 63.7、随机 6.7；先验在 18/24 个臂里高于度基线。它给基因层的增量一个"
     "生物学读法：**增量不是排序里的一点微差，而是指向驱动基因真正所在的通路**。"),
    ("网络贡献的分解：既不是度也不是发表量的贡献",
     "把度、发表量分别/同时从先验分数里回归掉，再看残差对驱动基因标签的 AUROC；并用“度+发表量 ± 网络分"
     "数”的逻辑回归做自写模型。",
     "**发表量单独就是最强的单一预测因子**（0.8072 > 先验 0.7051）；但双正交化后的残差仍在 **20/24** 个臂"
     "里高于随机（0.5783），自写模型加上网络分数后 AUROC 在 **23/24** 个臂里提高——**网络确有“既不是度"
     "也不是发表量”的贡献，但不大**，且与可见度重叠很大。"),
    ("真 GraphSAGE 对照",
     "旧 GNN 臂是自写的 Node2Vec（p=q=1）。补一个真 GraphSAGE：两层、均值聚合、可学习 self/neighbour "
     "参数、身份嵌入表，读出规则与旧臂完全一致（与训练阳性质心的余弦），自监督（链接预测）训练——因为"
     "监督版会塌成记忆（身份嵌入表是自由参数 → 测试 AUROC 恰为 0.500）。",
     "margin 中位：扩散 **+0.0809** > Node2Vec 臂 **+0.0283** > 真 GraphSAGE **+0.0049**。结论不变，且对"
     "扩散先验更不利——无特征基因图上均值聚合的 GNN 几乎只能得到度本身的平滑版。"),
    ("四代时间迁移矩阵：增量随策展年龄衰减",
     "IntOGen 没有 2021/2022 发布，所以“逐年”做不了；用四代链（2019-11-12 / 2020-02-01 / 2023-05-31 / "
     "2024-09-20）做迁移矩阵：种子 = 训练年目录的驱动基因，测试阳性 = 测试年新增的基因。",
     "36 格里 **35 格为正**，且 margin 随时间间隔衰减：83 天 +0.0984 → 1.3 年 +0.0444 → 3.3/3.6 年 "
     "+0.0440/+0.0580 → 4.6/4.9 年 +0.0376/+0.0482。唯一非正的格是 reactome 2023→2024（−0.0005 ≈ 零，"
     "正是对最新驱动基因覆盖最弱的网络）。回答“网络对手工策的新基因还有用吗”：**有用，但只有一半**。"),
    ("H2 的量化：类效应与尺度共线（已被正式检验取代）",
     "H2（“同一来源类别的网络行为是否一致”）之前记为“不可检验”。收集到 11 张网络、每类 4 张（含按 "
     "FunMap 规模截取的 BioGRID）后，做调整后检验：把 margin 对网络尺寸与覆盖度回归，再看类别效应。",
     "类效应 **p = 0.0750**（原始 = 调整后，说明类别与尺度共线）；尺寸+覆盖度解释约 1/3 的方差；类别排序"
     "调整后不变（蛋白 +0.0253 / RNA +0.0029 / 策展 −0.0283）。这一页只说明“为什么单靠收网救不了它”，"
     "正式结论看图 23：预注册 v2 §9 冻结判据后一次跑完，置换 p = 0.0870 → **H2 不支持**。"),
    ("H2 的正式检验：判据先冻结，再跑一次，然后收口",
     "预注册 v2 第 9 节（2026-12-03 冻结）在结果之前写死了：观察量 = 每张网在四份目录上的中位 margin；"
     "模型 = margin ~ 1 + log10(n_nodes) + coverage + class；统计量 = class 项的偏 F（2 df）；"
     "零分布 = 把类别标签在 11 张网之间置换（类大小保持 4/3/4），10,000 次，种子 20261203。",
     "**F = 4.129，置换 p = 0.0870** → 按事先写下的判定规则：**H2 不支持（此面板上检不出类效应）**。"
     "类系数（以蛋白为参照）RNA −0.0632、策展 −0.0582；原始中位里蛋白类比另两类高约 6 个百分点，"
     "但过不了调整后的检验。要说清两件事：不支持 ≠ 证明没有来源效应；也不再收网——"
     "同类网络只增加来源变异、不增加独立重复。"),
    ("第五份目录：CGC tier 1（593 基因）是不同策展机制",
     "COSMIC/CGP Cancer Gene Census tier 1（593 基因）按体细胞突变证据策展，与四份规范目录的机制不同；"
     "它不是 DepMap 功能答案键，也不是 NCG 仲裁集。与四份目录的最大 Jaccard = **0.467**（低于计划里 0.5 的"
     "独立性门槛），与最新的那份只有 0.08。六个新臂从零跑完：中位 ΔAUROC +0.0934，六个臂全为正。",
     "标签主效应从 **34.78 % 降到 31.35 %**；决定性的数是标签因子占增益的份额：**97.8 % → 97.9 %**"
     "（ClinGen 那份 98.2 %）。**按不同机制策展的第五份目录并没有带来独立的第二票**——"
     "这正是“四份目录是一份策展维度”的最强形式。注意边界：593 基因的中等规模、"
     "它是可选目录而不是预注册的那一份，因此是探索族结论。"),
    ("免许可的 NetMix2：把整数规划改写成 MILP，用 HiGHS 求解",
     "NetMix2 的子网络步是 MIQCP（边密度约束是两个二值变量的乘积），受限许可直接拒绝。"
     "我们把同一个程序写成 **MILP**（对二值乘积用 McCormick 包络），用 `scipy.optimize.milp` 的 HiGHS 求解，"
     "不需要任何商业许可；其余管线是已发表的那一套（突变热 → 泊松 p 值 → 上游自带的 local FDR → PPR 核 → "
     "相似度阈值 → 同样的 alpha 与 rho）。6 张网络 × 4 份目录全部最优解。",
     "相对 hub 基线的中位是 **−0.0324**，24 个臂里 **11 个为正**；按网络看，FunMap +0.077 与 RNA 共表达 "
     "+0.087 高于基线，STRING physical −0.026、Reactome −0.072、IntAct −0.090、STRING full −0.121 低于基线。"
     "**与标签独立的突变优先策略整体并不比 hub 基线强**，只在编码了空间邻近/表达关系的图上占优。"
     "要说清：这是重实现（McCormick 是近似），不是原文的 Gurobi 结果。"),
    ("基因层面：增量是重排，不是新基因",
     "逐基因图谱给出每个网络每个基因的百分位排名，先验与度基线在同一空间里比。",
     "先验进入自己 top 1 % 的 1,659 个 (基因, 臂) 行里，只有 **6** 个是度基线排在该网络后半段的；"
     "top-1 % 基因的度百分位中位数 0.012（越小越是枢纽）。239 个基因在至少四分之一臂里进 top 1 %，"
     "其中 112 个是目录里的教科书驱动基因（阳性对照）；**没有任何目录列出的 127 个基因是漏掉的驱动基因**"
     "（12 个是核心机制，其余是未被策展的普通基因）。**答案是否定的，而且要老实说**："
     "+0.08 AUROC 的增量是把枢纽名单重新排了一遍，不是另一批基因。"),
]

NOT_DONE = [
    ("HotNet2 全面板", "方法本身的个性化 PageRank 矩阵是 O(n²)，只跑得动最小的 reactome；其余网络超出"
     "内存。NetMix2 的免许可重实现（ MILP + HiGHS）已经补上了这一族的正面回答。"),
    ("预注册 v2 上传", "草稿已写完（docs/pre_registration_v2.md），上传 Zenodo 需要浏览器（本机 API 403）。"),
    ("release v1.0-rc16 的 zip 上传与 DOI 回填", "zip 与校验和已备好，上传与 DOI 是浏览器步骤。"),
    ("预注册的第五份驱动目录", "CGC tier 1 与 ClinGen 都是可选目录/探索族；预注册里那一份还没有拿到，"
     "而它是零凭据取不到的（NCG 站点不通、ICGC API 已下线、CIViC 410、CGI 404、cBioPortal 400；"
     "COSMIC/OncoKB 需要账号或 token）。"),
]


def build_pptx() -> None:
    import pptx
    from PIL import Image
    from pptx.util import Inches
    prs = pptx.Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]
    max_w, max_h = 12.63, 6.95
    for fname, _title in FIGURES:
        p = FIG / fname
        if not p.exists():
            continue
        slide = prs.slides.add_slide(blank)
        # the image fills the slide, keeping its own aspect ratio
        with Image.open(p) as im:
            w_in, h_in = im.size[0] / 200.0, im.size[1] / 200.0
        scale = min(max_w / w_in, max_h / h_in)
        w, h = w_in * scale, h_in * scale
        left = (13.333 - w) / 2
        top = (7.5 - h) / 2
        slide.shapes.add_picture(str(p), Inches(left), Inches(top),
                                 width=Inches(w), height=Inches(h))
    out = OUT / "post_defence_figures.pptx"
    prs.save(str(out))
    import shutil
    shutil.copy2(out, DST / out.name)
    print(f"the PPTX: {out} (and {DST / out.name})")


def build_docx() -> None:
    import docx
    doc = docx.Document()
    doc.add_heading("答辩后的工作：图表逐页详解", 0)
    for i, (title, *paras) in enumerate(EXPLANATIONS, 1):
        doc.add_heading(f"{i}. {title}", 1)
        for para in paras:
            doc.add_paragraph(para)
    doc.add_heading("没来得及做（和原因）", 1)
    for title, why in NOT_DONE:
        doc.add_heading(title, 2)
        doc.add_paragraph(why)
    out = OUT / "post_defence_explanation.docx"
    doc.save(str(out))
    print(f"the DOCX: {out}")
    # a copy into the report folder
    import shutil
    shutil.copy2(out, DST / out.name)


def main() -> int:
    build_pptx()
    # build_docx() is deliberately NOT called: the detailed report is
    # generated by scripts/make_progress_report.py, and this older writer
    # would overwrite it with the stale per-slide notes.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
