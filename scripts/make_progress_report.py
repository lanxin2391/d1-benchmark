"""Build the post-defence progress report (2026-11-18 -> 2026-12-01).

Every number in the text is taken from a table under results/tables/ or a
record under docs/; the index table at the end names the source.  The old
draft's untraceable numbers (81.7 %, rho = -0.77) and its wrong H1 reading
on the DepMap key are corrected in the opening section.
"""
from __future__ import annotations

import pathlib

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = pathlib.Path(__file__).resolve().parents[1]
DSTS = [
    ROOT / "docs" / "post_defence_explanation.docx",
    pathlib.Path(r"D:\Grade3\swxxx\final\D1\1202汇报\post_defence_explanation.docx"),
]

INK = (0x22, 0x22, 0x22)
NAVY = (0x1F, 0x3B, 0x63)
LABEL = (0x2F, 0x4F, 0x8F)
GREY = (0x66, 0x66, 0x66)


def cn(run, size=10.5, bold=False, color=INK, east="宋体", latin="Times New Roman"):
    run.font.name = latin
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = RGBColor(*color)
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.append(rFonts)
    rFonts.set(qn("w:eastAsia"), east)
    rFonts.set(qn("w:ascii"), latin)
    rFonts.set(qn("w:hAnsi"), latin)


def para(doc, text="", size=10.5, bold=False, align=None, after=4, line=1.35,
         color=INK, east="宋体"):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(after)
    pf.line_spacing = line
    if align is not None:
        p.alignment = align
    r = p.add_run(text)
    cn(r, size, bold, color, east=east)
    return p


def labeled(doc, label, text):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(3)
    pf.line_spacing = 1.35
    pf.keep_together = True
    r1 = p.add_run(label)
    cn(r1, 10.5, True, LABEL)
    r2 = p.add_run("  " + text)
    cn(r2, 10.5, False, INK)
    return p


def heading(doc, text, size=15, before=16, after=7):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    pf.keep_with_next = True
    r = p.add_run(text)
    cn(r, size, True, NAVY, east="黑体")
    return p


def shade(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    tcPr.append(shd)


def table(doc, headers, rows, widths, size=8.5, header_fill="DCE6F1"):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    tblPr = t._tbl.tblPr
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    tblPr.append(layout)
    for i, w in enumerate(widths):
        for cell in t.columns[i].cells:
            cell.width = Cm(w)
    for i, h in enumerate(headers):
        c = t.rows[0].cells[i]
        c.text = ""
        p = c.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = p.add_run(h)
        cn(r, size, True, INK)
        shade(c, header_fill)
    for row in rows:
        cells = t.add_row().cells
        for i, val in enumerate(row):
            cells[i].text = ""
            p = cells[i].paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.1
            r = p.add_run(str(val))
            cn(r, size, False, INK)
    trPr = t.rows[0]._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader")
    th.set(qn("w:val"), "true")
    trPr.append(th)
    return t


def add_page_number(p):
    run = p.add_run()
    cn(run, 8.5, False, GREY)
    f1 = OxmlElement("w:fldChar")
    f1.set(qn("w:fldCharType"), "begin")
    it = OxmlElement("w:instrText")
    it.set(qn("xml:space"), "preserve")
    it.text = "PAGE"
    f2 = OxmlElement("w:fldChar")
    f2.set(qn("w:fldCharType"), "end")
    run._r.append(f1)
    run._r.append(it)
    run._r.append(f2)


SECTIONS = [
    dict(
        num=1,
        title="切分设计比较：换交叉验证设计会不会翻案（对应汇报图 1）",
        why="答辩现场老师点名问：能不能换 10×10 之类的交叉验证设计，哪个最好？这直接关系到主结果是否依赖某个切分；如果换个折数结论就变，H1 就不可信。",
        data="同一批 24 个臂（6 张网络 × 4 份目录）、同一端点（ΔAUROC 与基因簇 bootstrap 区间）、同一批分数 dump。预注册设计为 5×40，其前 10 个 repeat 与原来的 10-repeat 文件逐字节相同，因此六种设计可以在同一数据上严格比较。",
        method="重跑六种设计：5×10、5×20、5×40、10×10、10×20、20×10；每种设计重算 24 臂 ΔAUROC 的中位数、基因簇区间、以及区间排除 0 的臂数。主结果仍以预注册的 5×40 为准，其余只作敏感性分析。",
        result="六种设计的中位 ΔAUROC 从 +0.0803 到 +0.0839；每种设计都是 23/24 臂为正；基因簇区间通过数每种设计都是 20/24；区间宽度 0.0365–0.0373，相对差不超过 2.3%。重复数从 10 增到 40 几乎不改变结论，唯一变化是 10 折的重复间标准差中位略大（0.030 对 0.019）。",
        conclusion="判定对折数不敏感，预注册设计不是“挑出来的”。这个问题解决了：换设计不会翻案。主结果保留 5×40，其余设计作为敏感性分析。",
    ),
    dict(
        num=2,
        title="功能层复核：功能任务能不能仲裁网络与度（对应汇报图 2）",
        why="答辩问“网络先验在功能层面有没有增量”，而已发表表格用“度基线 69.2%”暗示度很强。必须判断功能任务能否仲裁先验与基线，并纠正这张表的读法。",
        data="DepMap CERES 功能必需性标签（CERES < −0.5 且有表达）；24 臂；度分层后的候选池；已发布的 DepMap 表。",
        method="在候选池内计算先验、度、度正交残差的基因级 AUROC；把 69.2% 拆成“层组成效应”与“层内排序”两部分，并检查同层随机挑选的富集率。",
        result="阈值 −0.5 时，先验 0.50075、度 0.49477、度正交残差 0.50034；先验的 24 臂范围 0.495–0.507、度 0.477–0.508、残差 0.494–0.507，全部贴随机；阈值 −0.8 与 −0.3 同向。最高度层里，同层随机 81.7%（均值）/96.6%（中位）、度 92.3%/99.9%、先验 52.5%/50.2%；度只比同层随机高 10.6/3.3 个百分点，基因级 AUROC 0.4948 说明这点差异不构成排序信号。所以 69.2% 主要是“样本来自哪一层”的组成效应，不是“有没有挑中必需基因”。",
        conclusion="功能层内任何打分都不能区分必需基因；功能任务不能仲裁网络与度。已发表表格的读法被纠正：69.2% 主要是最高度层的组成效应，不是泛化预测力；同层随机基线 81.7%/96.6% 说明这个富集统计量在层内已饱和，度的均值优势 10.6 个百分点没有转化为排序力（AUROC 0.4948）。",
    ),
    dict(
        num=3,
        title="突变优先 vs 网络优先：优势到底来自哪里（对应汇报图 3）",
        why="如果突变分只是因为用了同一份目录（IntOGen），那就是循环论证。必须把“有重叠”和“无重叠”两种情况分开。",
        data="IntOGen 2024 突变分（cohorts 与 samples 两种口径）、网络先验、度、四份目录；测试答案是 NCG-known（独立于 IntOGen 策展）。",
        method="在同一测试基因与折上比较四种打分器；再做 minus_intogen 宇宙（把 intogen2024 标签的 633 个基因从测试宇宙剔除）；最后把先验与突变分相加。",
        result="全宇宙上，突变分中位 0.838（cohorts）/0.837（samples）> 先验 0.748 > 度 0.656；minus_intogen 后，突变分中位 0.512（接近随机；证据表里还有 392 个非标签驱动基因，其中一部分仍在测试宇宙里、保留非零分），先验 0.693；全宇宙上两者相加的中位最高（0.882），在 6/6 网络高于先验、4/6 网络高于单用突变（比单用突变中位多 +0.045）。在已知驱动基因内，先验对“反复突变”的区分中位 0.553，低于发表量 0.568。",
        conclusion="突变分的优势来自与目录的重叠（循环性）；去掉重叠后，独立突变证据不恢复目录阳性，而网络先验恢复。网络先验的增量真实但小；不能声称网络捕捉“反复突变”的生物学信号。",
    ),
    dict(
        num=4,
        title="标签置换审计：margin 是不是机器制造的（对应汇报图 4）",
        why="这是终极泄漏检验：如果分数主要靠标签泄漏，置换标签后 margin 应该消失。答辩也追问了循环性。",
        data="24 臂；每臂 20 次基因层标签置换，阳性数与基因集不变。",
        method="用置换后的标签重新决定种子，重跑整条打分管线，再用置换后的测试标签评估；把观测 margin 与置换零分布比较。",
        result="24 个臂的零假设均值在 −0.0028 到 +0.0106 之间，围绕 0；观测 margin 在 19/24 臂超出零假设 95% 区间；剩下 5 个全是 intogen_temporal_new（经验 p=0.10–0.75，观测 −0.0125 到 +0.0378）。",
        conclusion="margin 不是置换下机器制造的；循环性检验通过。唯一弱的 5 个格与论文“最新目录那格最弱”的既有解释一致。",
    ),
    dict(
        num=5,
        title="保度重连完整网格：增量是否只是度序列（对应汇报图 5）",
        why="答辩第 7 题：先验的优势是不是只是因为网络的度分布？保度重连零模型能回答；再用第二个 learner 验证结论不依赖主打分器。",
        data="6 网络 × 4 目录；每网络约 100 次保度重连（Reactome 98 次）；第二个 learner 是“到最近种子的距离”。",
        method="对每臂比较观测 margin 与重连零分布，计算效应量 z；同时看邻近度打分器自身的 margin。",
        result="24/24 臂 z 为正，中位 z=+10.16；即使在邻近度打分器自身 margin 为负的臂，重连后也更负，差值仍为正。",
        conclusion="增量来自网络连线的形状，不是度序列；结论不依赖某个打分器。",
    ),
    dict(
        num=6,
        title="拓扑先验套件：到底是哪个拓扑量在起作用（对应汇报图 6）",
        why="把“拓扑贡献”从“度 vs 非度”拆开：不是任何拓扑量都该赢度，需要逐一比较。",
        data="度、betweenness、1 跳种子计数、2 跳种子计数、扩散先验；同一 24 臂、同一折、同一区间。",
        method="在同一协议下比较五种打分器；betweenness 用近似算法。",
        result="betweenness 中位 −0.0098（7/24 臂为正），不赢度；1 跳 +0.0732（19/24）、2 跳 +0.0584（23/24）、扩散 +0.0809（23/24）的臂级中位都为正；扩散只比最朴素的 1 跳多 0.0077。",
        conclusion="“拓扑贡献”不是任何拓扑量都有；真正起作用的是“离种子多近”这一族。扩散的额外复杂度收益很小。",
    ),
    dict(
        num=7,
        title="网络贡献的分解：去掉度与发表量后还剩什么（对应汇报图 10）",
        why="原 H6 是“度/可见度正交化的 RWR”，但它的触发条件在 11 月 5 日测试后不成立。重新定位为可检验的问题：先验的增量里有多少既不是度也不是发表量？",
        data="先验分数、度、发表量、四份目录；24 臂。",
        method="把度、发表量分别和同时从先验中回归掉，取残差算 AUROC；再用逻辑回归做自写模型（度+发表量 ± 网络分数）。",
        result="发表量单独最强（臂中位 0.8072），高于先验 0.7051；双正交残差臂中位 0.5783，20/24 臂高于随机；按折叠 3877/4800（80.8%）高于 0.5。自写模型加入网络后，23/24 臂提高（臂级中位增益 +0.0097；折叠级 4343/4800，90.5%）。",
        conclusion="网络确有“既不是度也不是发表量”的贡献，但不大，且与可见度高度重叠。H6 从“修复式主张”改为“可检验的贡献分解”。",
    ),
    dict(
        num=8,
        title="真 GraphSAGE 对照：方法比较是否公平（对应汇报图 11）",
        why="我们原来的 GNN 臂其实是 Node2Vec（p=q=1），不是真正的 GraphSAGE。必须补一个真 GraphSAGE，否则“方法比较”不公平。",
        data="同一 24 臂；真 GraphSAGE（两层、均值聚合、可学习 self/neighbour 参数、身份嵌入表）；训练折内监督（向种子质心吸引、远离训练阴性），测试折不参与。",
        method="读出规则与旧臂完全一致（与训练阳性质心的余弦），同一个 24 臂、同一套折与端点。GraphSAGE 每臂 10 折，RWR 为已发布的 200 折，比较是臂级近似。",
        result="扩散 +0.0809（23/24）> Node2Vec +0.0283（19/24）> 真 GraphSAGE +0.0049（13/24）。",
        conclusion="在无特征基因图上，这个均值聚合 GNN 只比度基线高一点点（中位 +0.005），远弱于扩散先验；方法比较的结论不变，且对扩散先验更不利。",
    ),
    dict(
        num=9,
        title="HotNet2 / NetMix2 对照：标准路径方法能不能赢度（表 c37、图 24）",
        why="HotNet2 是肿瘤文献里的标准路径方法，必须正面对照；同时要保证突变证据与标签独立，避免循环。",
        data="MC3 TCGA MAF（19,687 个基因的突变热图）；6 张网络；四份目录；HotNet2 上游代码（Python 2 移植到 3）；NetMix2 上游代码（本地 FDR 与 PPR 核直接调用，整数规划重写为 MILP）。",
        method="把 MAF 解析成 HotNet2 的 SNV 格式，构建影响矩阵与置换网络，跑显著子网络，用“基因所属最佳子网络热度”打分；同一边界对度基线；20 次置换（论文为 100）。NetMix2 走本地 FDR、PPR 核、相似度图到整数规划；许可拿不到，于是把整数规划改写成 MILP：双线性项 x_i·x_j 用 McCormick 包络线性化（z ≥ x_i+x_j−1、z ≤ x_i、z ≤ x_j），目标（所选顶点 z 分数之积）对正分数取对数变成线性，用 HiGHS（scipy.optimize.milp）求解，不需要任何商业许可；6 张网络全部跑通，每个 MILP 2–3 秒求到最优。",
        result="Reactome 四标签 HotNet2 AUROC 0.5343/0.4848/0.4849/0.5476，度 0.6802/0.7032/0.6815/0.5988，margin −0.1460/−0.2184/−0.1965/−0.0513；同一臂网络先验 +0.110（ot_all）。NetMix2：原来的阻塞是许可（size-limited 免费许可对含 x_i·x_j 的 MIQCP 约 500 变量即拒），改写成 MILP + HiGHS 后 6 张网络 × 4 目录 = 24 个臂全部跑通，每个 MILP 2–3 秒到最优。结果：NetMix2 相对度基线的中位 margin 为 −0.0324，24 个臂里 11 个为正；按网络分成两簇——FunMap（+0.158/+0.024/+0.022/+0.130）与 RNA 共表达（+0.121/+0.053/+0.052/+0.125）上，突变优先的分数明显强于 hub 基线；而在策展型互作图上反而弱于度基线：IntAct −0.076/−0.133/−0.104/−0.031、Reactome −0.034/−0.114/−0.108/−0.036、STRING full700 −0.057/−0.200/−0.186/+0.015。表：c37_netmix2_milp.tsv、c37_netmix2_milp_arms.tsv。",
        conclusion="第 9 项可以收口了：许可不再是阻塞——NetMix2 的整数规划改写为 MILP 后用 HiGHS 求解即可，6 张网络全部跑通，结论与 HotNet2 一致但更细：与标签独立的突变优先策略整体并不比 hub 基线强（中位 −0.032），只有在编码了空间邻近/表达关系的图（FunMap、RNA 共表达）上才强于 hub 基线，在策展型互作图上则更弱。这仍然支持「目录是策展产物」的定位：能恢复目录阳性的不是突变证据，而是网络先验。边界必须写清：这是探索性对照臂（不进 24 臂预注册端点）；我们的求解是 MILP 重实现（McCormick 线性化 + HiGHS），不是原版 Gurobi 运行；上游的本地 FDR 需要一处零分母保护（在它自己的检出目录里改，未拷入本仓库）；另外 700 节点的 trimmed 兜底会把信号削掉（同一臂上 NetMix2 的 margin 从 −0.03 掉到 −0.11），所以正式结果用全网络。",
    ),
    dict(
        num=10,
        title="跨方法互补：跑第二个方法是不是同一份清单（对应汇报图 8）",
        why="原 H7：如果不同方法挑的是同一批基因，“方法选择”就是形式问题。需要直接测量重合度。",
        data="六个打分器（先验、度、betweenness、1 跳、2 跳、邻近度）的 top-100；同一折、同一重复。",
        method="两两 Jaccard、六者共同基因数、每方法独有基因数、并集规模。",
        result="两两 Jaccard 中位 0.053–0.471（最像：先验 vs 1 跳 0.471；最不像：betweenness/度 vs 邻近度 0.053）；六者共同基因中位 2 个（均值 3.1）；每方法独有中位：邻近度 70、betweenness 42、先验 24、2 跳 18、度 15、1 跳 9；并集中位约 317 个（约单一清单的 3.2 倍）。",
        conclusion="跑第二个方法不是同一份清单；方法选择改变下游候选。H7 成立。",
    ),
    dict(
        num=11,
        title="通路层面：增量有没有生物学读法（对应汇报图 9，逐通路版本见图 18）",
        why="答辩第 5 题：基因层面的增量是不是只差一点？如果候选集中在驱动基因真正所在的通路，增量就有生物学意义。",
        data="Reactome 原始通路注释；IntOGen 2024 驱动基因富集的 257 个通路；每个打分器的 top-100。",
        method="建“通路→基因”映射；统计 top-100 命中的驱动通路数；每臂比较先验与度；随机选择作零假设。",
        result="先验平均命中 97.4 个驱动通路，度 63.7 个，随机 6.7 个；先验在 18/24 臂高于度。",
        conclusion="增量不是排序里的一点微差，而是指向驱动基因所在的通路；这给基因层结果一个生物学读法。",
    ),
    dict(
        num=12,
        title="DepMap 必需基因作第五份目录：换答案键后 H1 还成立吗（对应汇报图 7）",
        why="回答第 1、7 题：换一份完全独立的功能目录，主结论的边界在哪里？",
        data="DepMap 1,361 个细胞系；必需基因定义为 CERES < −0.5 且在至少 1%/5%/10%/20% 细胞系中必需；24 臂。",
        method="把 DepMap 必需基因当第五份标签，整套协议重跑（网络、折、度基线、端点一致）；分析 margin 与“阳性集合度比”的关系。",
        result="24/24 臂 margin 为正，臂级中位 +0.1236（四区间中位 0.1074/0.1263/0.1291/0.1290；范围 +0.0204 到 +0.3526）。但按预注册 H1 规则（24 臂的 95% 区间全部排除 0），c30 记录的正式判定是“功能答案键上 H1 未达成”——正的 margin 不等于 H1 达成。margin 与阳性集合的度比 Spearman ρ=−0.59：越像模块，margin 越大。",
        conclusion="功能答案键上先验确有正 margin，但这是传播效应（必需基因在网络里成模块），不是“网络发现了功能”；正式 H1 未达成。与 Control 24 不矛盾：Control 24 问的是“已选出的候选是否富集必需基因”，这里是“以目录为种子能否预测必需基因”，两个问题的端点不同。",
    ),
    dict(
        num=13,
        title="从网络到实验的可执行方案",
        why="我们只能说“网络本身做不到”，但老师会问“那它到底能用来干什么”。",
        data="第 2–4 项结果；网络与标签。",
        method="写可执行方案：候选生成规则、度与发表量配对对照、扰动验证判据、等位基因特异网络的前置条件。",
        result="docs/protocol_network_to_experiment.md（11.6 KB），写入论文 §M。",
        conclusion="把“网络只作导航”落成可执行协议；解决了“没有湿实验怎么用网络”的表达问题。",
    ),
    dict(
        num=14,
        title="临床使用边界",
        why="答辩第 6 题：能不能临床用？我们没有临床结局数据，必须给出边界。",
        data="现有结论。",
        method="固化三条规则：网络只作导航、不作临床证据；必须配对度与发表量；必须报告覆盖度。",
        result="写入论文 §M.2，并同步讲稿与材料说明。",
        conclusion="明确回答“不能作为临床证据”；解决了临床外推的边界问题。",
    ),
    dict(
        num=15,
        title="盲测专家挑战（明确不做）",
        why="Boutros 2014 的正解：隐藏候选与答案，由事先不知方法的专家组排序。",
        data="需要外部专家组。",
        method="评估可行性；把可计算侧的盲测协议写入论文限制与未来工作。",
        result="未执行。",
        conclusion="未解决，原因是需要外部专家资源；不把推断说成验证。",
    ),
    dict(
        num=16,
        title="扰动实验（明确不做）",
        why="因果证据需要编辑种子集，或做候选基因的敲除/救援实验，我们目前没有。",
        data="需要湿实验或合作方。",
        method="把扰动验证判据写入论文限制与未来工作。",
        result="未执行。",
        conclusion="未解决，原因是需要湿实验资源；这与论文“网络只作导航”的定位一致。",
    ),
    dict(
        num=17,
        title="更多网络与 H2 类效应：按预注册的调整后检验一次性收口（对应汇报图 13，正式检验见图 23）",
        why="H2 原来记为“不可检验”：同一来源类别的网络行为是否一致？需要更多、规模与覆盖度匹配的网络。",
        data="11 张网络（蛋白 4 / RNA 3 / 策展 4），含按 FunMap 规模截取的 BioGRID。",
        method="Control 38：把每张网络的 margin 对网络尺寸与覆盖度回归，取残差；Kruskal-Wallis 检验类别效应（原始与调整后）。"
            "12-3 按预注册 v2 第 9 节（先冻结、再跑）做了一次调整后检验：模型 margin ~ 1 + log10(n_nodes) + coverage + class，"
            "统计量是 class 项的偏 F（2 df），零分布是把类别标签在 11 张网之间随机置换（保持 4/3/4 的类大小）"
            "10,000 次、种子 20261203，p =（1 + #{F_置换 ≥ F_观测}）/（1 + 10,000）。",
        result="Control 38 的量化结果：类效应 p=0.0750（原始=调整后，说明类别与尺度共线）；尺寸+覆盖度解释 32.5% 方差；"
            "类别中位残差：蛋白 +0.0253、RNA +0.0029、策展 −0.0283。收更多同类网络只把 p 从 0.117（6 张）推到 0.082，"
            "没有过线；最终 11 张网络时 p=0.0750。"
            "12-3 的调整后检验（预注册后一次跑完）：11 张网上 class 项的偏 F = 4.129，置换 p = 0.0870（10,000 次）→ "
            "按事先写下的判定规则，p ≥ 0.05 判为「H2 不支持（此面板上检不出类效应）」。类系数（以蛋白为参照）："
            "RNA −0.0632、策展 −0.0582 —— 原始中位数上蛋白类确实高约 6 个百分点，但这一差别没有通过置换检验。"
            "探索性对照（6 张已发布网络）：F = 5.284、p = 0.2191（残差自由度只有 1，只作稳健性注记）。",
        conclusion="第 17 项按预注册的判定规则收口：H2 不支持（11 张面板上检不出来源类效应，置换 p = 0.0870），且不再收网。"
            "读法要克制：这是「此面板上没检出」，不是「类效应为零」——11 张网、三个类，功效本来就低；"
            "而且规模与覆盖度高度相关，无法分离。写报告时只能说「增量对来源类别的敏感性未被检出（p = 0.087）」，"
            "不能说「已证明与来源无关」。原来“不可检验”的问题，现在变成了一个按规则判完、有数值的结论。",
    ),
    dict(
        num=18,
        title="更多独立目录：ClinGen 与手动下载的 CGC 做了两次探索性 H4 检验",
        why="原 H4：四份目录是不是四份独立证据？需要第五份、最好是由不同机制策展的目录。"
            "既有结论是「四份约等于一个策展维度」（label 主效应 34.78% 由一个难度轴解释），"
            "要检验它就要加一份由不同机制策展的目录。",
        data="两次探测公开来源均失败后，改用仓库内现成的 ClinGen 临床基因-疾病有效性目录："
            "data/processed/labels/clingen_label.tsv，84 个基因，人工临床策展（机制不同于 IntOGen 的突变频率、"
            "Open Targets 的多证据加权）。实测与四份目录最大 Jaccard 0.138，远低于项目自设的 0.5 独立性门槛——"
            "所以「第五目录」不需要下载。注意现有 clingen 结果在旧管线 results/runs/clingen/，"
            "与 v40 的 30 臂表不能直拼，须统一口径。"
            "12-3 手动下载了 COSMIC/CGP 的 Cancer Gene Census（Tier 1，593 个基因；由体细胞突变证据"
            "策展，机制不同于四份目录），作为第二份第五目录：与四份目录最大 Jaccard 0.467（低于 0.5 门槛），"
            "与最新目录只有 0.081。Tier 1+2（770 个）另存为敏感性标签 cgc_all。",
        method="按 A1–A8：校验 C3 标签格式；用 v40 引擎（build_splits + run_arm，5×40、α=0.3/0.5/0.7）"
            "重跑 6 个 clingen 臂到新建的 results/runs_v40_clingen/；拼出 24+6=30 臂 combined 表（另存新名）；"
            "算 6×6 标签重合/Jaccard 矩阵；在同一套方差分解下比较 24 臂与 ClinGen 30 臂的 label 主效应；"
            "再用「标签难度回归」看单一难度轴解释 label factor 的比例是否变化。全部另存 item18_* 新名，"
            "脚本 scripts/run_item18_clingen.py，记录 docs/item18_clingen_h4.md。"
            "同一套 A1–A8 用 --fifth cgc_tier1 再跑一遍（新建 results/runs_v40_cgc/、"
            "docs/item18_cgc_h4.md，结果表加 cgc 前缀，ClinGen 的已发布文件不动）。",
        result="6 个 v40 clingen 臂 ΔAUROC 中位 +0.1049、全部为正；ClinGen 与四份目录最大 Jaccard 0.138（独立）。"
            "加入第五目录后，label 主效应从 34.78%（24 臂）降到 24.20%（ClinGen 30 臂），−10.58 pp；"
            "交互项（network×label）从 40.07% 升到 61.20%。难度回归里 rwr_auroc 解释 label factor 的比例"
            "从 97.8%（24 臂）微升到 98.2%（30 臂），F 检验 p 从 0.382 升到 0.794——"
            "即「一个共享难度轴」的读法没有被推翻，反而更难拒绝。表：item18_variance_decomp_comparison.tsv、"
            "item18_label_difficulty_coefs.tsv、item18_label_jaccard_matrix.tsv。"
            "CGC tier 1：6 个 v40 臂 ΔAUROC 中位 +0.0934、全部为正；与四份目录最大 Jaccard 0.467（独立）；"
            "label 主效应从 34.78%（24 臂）降到 31.35%（CGC 30 臂），−3.43 pp；"
            "rwr_auroc 解释 label factor 的比例从 97.8%（24 臂）微升到 97.9%（CGC 30 臂），"
            "F 检验 p 从 0.382 升到 0.544。",
        conclusion="第 18 项可以收口了：第五份目录已经拿到手（手动下载的 COSMIC/CGP Cancer Gene Census "
            "Tier 1，593 个基因，体细胞突变证据策展），并且用两种不同机制策展的第五目录各做了一次探索性 "
            "H4：ClinGen（84 基因）与 CGC（593 基因）都只把 label 主效应挪动几个百分点，"
            "而「一个共享难度轴」的比例几乎不动（97.8% → 98.2% / 97.9%）。"
            "边界必须写清：两份第五目录在预注册里都不是「预注册的第五份驱动目录」"
            "（ClinGen 是 Optional B-side；CGC 是 12-3 新增的探索族），产出属 amendment 4，"
            "不改 24 臂预注册端点、不碰已发布表与 release/；不能写成「四份独立证据」「H4 已证伪/已证实」"
            "或「第五份目录已验证」。剩下要做的是在预注册 v2 里登记 CGC/Bailey 补充表，"
            "并把「加一份不同机制的目录没有推翻一个难度轴」写进论文的讨论。",
    ),
    dict(
        num=19,
        title="四代时间迁移：网络对手工策展的新基因还有没有用（对应汇报图 12）",
        why="把时间切分从“两代目录”细化到逐年；但 IntOGen 没有 2021/2022 发布，所以改做四代迁移矩阵。",
        data="IntOGen 四代（2019-11-12 / 2020-02-01 / 2023-05-31 / 2024-09-20）；6 张网络。",
        method="种子 = 训练年目录的驱动基因，测试阳性 = 测试年新增的基因；36 个迁移格。",
        result="35/36 为正；margin 大体随间隔衰减（非严格单调）：0.22 年 +0.0984、1.3 年 +0.0444、3.3/3.6 年 +0.0440/+0.0580、4.6/4.9 年 +0.0376/+0.0482；唯一非正是 reactome 2023→2024（−0.0005，该网络对最新目录覆盖最弱）。",
        conclusion="网络对“此后新增”的驱动基因仍有预测力，但大体随策展年龄衰减约一半；最新目录覆盖最弱的网络失效。这回答了“逐年做不了怎么办”，也回答了“新基因还有没有用”：有用，但只有一半。",
    ),
    dict(
        num=20,
        title="论文草稿重出",
        why="交付动作：把第 1–14 项的新结果写进论文草稿，发 TA。",
        data="第 1–19 项结果。",
        method="更新正文、补充材料与图表，重出 PDF。",
        result="docs/research_report_draft.pdf（2026-12-04，81 页），包含 Control 24–38 与 F.26–F.36 的新结果、H2 冻结检验、第五份目录、免许可 NetMix2、两层扰动与基因层面结论。",
        conclusion="完成；解决了“新结果没有进论文”的交付缺口。",
    ),
    dict(
        num=21,
        title="release 重建与归档",
        why="归档：release zip 要包含新表，README 与发布协议要更新 commit 与状态。",
        data="全部新表。",
        method="用 scripts/build_zenodo_release.py --tag v1.0-rc16 重建三个 zip 与 manifest。",
        result="v1.0-rc16 manifest 与 SHA-256 已生成（docs/release_manifest_v1.0-rc16.json，2026-12-01）；三个 zip：results 53.6 MB、source 272.6 MB、splits 142.1 MB。",
        conclusion="归档完成；Zenodo 上传与 DOI 回填仍是浏览器步骤（API 对本机 403），不是内容问题。",
    ),
    dict(
        num=22,
        title="干净机器复现",
        why="我们声称“可复现”，必须自己从零验证一次。",
        data="三个 release zip（source / splits / results）。",
        method="全新虚拟环境（Python 3.11）+ pip install -e .；重算 ground truth 并跑 claim 验证。",
        result="952 个 ground-truth 量；verify_claims.py 281 PASS / 0 FAIL；缺 30 个网络描述统计（zip 不含处理后的网络，需从原始下载重建）。",
        conclusion="“可复现”自证通过；缺口已记录在 docs/reproduction_log.md。解决了“release 是否真的可复现”的问题。",
    ),
    dict(
        num=23,
        title="预注册 v2",
        why="预注册的承诺：把新增分析族、确证端点与修正登记进 v2，并上传 Zenodo。",
        data="第 1–19 项的分析与结果。",
        method="起草 v2：确证端点保持不变，登记探索系分析与修正。",
        result="docs/pre_registration_v2.md 完成（10.7 KB，2026-11-29）。",
        conclusion="内容完成；上传 Zenodo 需浏览器（API 403）。未完成的是上传，不是内容。",
    ),
]

OVERVIEW = [
    ("1", "切分设计比较", "6 种设计 ΔAUROC 中位 0.0803–0.0839；23/24 臂为正；20/24 通过区间", "完成"),
    ("2", "功能层复核（Control 24）", "先验 0.5008 / 度 0.4948 / 残差 0.5003；69.2% 主要是层组成效应，同层随机 81.7%/96.6%", "完成"),
    ("3", "突变优先 vs 网络优先（Control 25）", "突变 0.838 > 先验 0.748；去重叠后 0.512 vs 0.693", "完成"),
    ("4", "标签置换审计（Control 26）", "19/24 臂超出 95% 零区间；5 个例外全是时间标签", "完成"),
    ("5", "保度重连完整网格（Control 27）", "24/24 臂 z>0，中位 z=+10.16", "完成"),
    ("6", "拓扑先验套件（Control 28）", "betweenness −0.0098；1 跳 +0.0732；2 跳 +0.0584；扩散 +0.0809", "完成"),
    ("7", "网络贡献分解（Control 33）", "双正交残差 0.5783（20/24 臂）；发表量单独 0.8072", "完成"),
    ("8", "真 GraphSAGE（Control 35）", "GraphSAGE +0.0049；Node2Vec +0.0283；扩散 +0.0809", "完成"),
    ("9", "HotNet2 / NetMix2 对照", "HotNet2 四标签 −0.05～−0.22；NetMix2 改写 MILP + HiGHS，24 臂中位 −0.032", "完成（免许可重实现）"),
    ("10", "跨方法互补（Control 31）", "Jaccard 0.05–0.47；共同基因中位 2 个", "完成"),
    ("11", "通路层面（Control 32）", "先验 97.4 / 度 63.7 / 随机 6.7 个驱动通路", "完成"),
    ("12", "DepMap 功能目录（Control 30）", "24/24 臂 margin 为正，中位 +0.1236；正式 H1 未达成", "完成（机制为传播）"),
    ("13", "从网络到实验方案", "docs/protocol_network_to_experiment.md，论文 §M", "完成"),
    ("14", "临床使用边界", "§M.2 三条规则", "完成"),
    ("15", "盲测专家挑战", "需外部专家组", "不做"),
    ("16", "扰动实验", "需湿实验", "不做"),
    ("17", "更多网络与 H2（Control 38）", "按预注册的调整后检验：F=4.129，置换 p=0.0870", "已收口（判定）"),
    ("18", "第五份独立目录", "CGC tier 1（593 基因）手动取得并跑完；H4 以探索族完成", "完成（探索族）"),
    ("19", "四代时间迁移（Control 36）", "36 格 35 正；效应大体随间隔衰减约一半", "完成"),
    ("20", "论文草稿重出", "research_report_draft.pdf（12-04，81 页）", "完成"),
    ("21", "release 重建", "v1.0-rc16 manifest；三 zip 校验和", "完成（DOI 待上传）"),
    ("22", "干净机器复现", "281 PASS / 0 FAIL；952 个量", "完成（30 个网络统计缺）"),
    ("23", "预注册 v2", "草稿完成；上传待浏览器", "草稿完成、上传待办"),
]

UNRESOLVED = [
    ("第 9 项 NetMix2 全面板", "已收口：整数规划改写为 MILP，用 HiGHS 求解，6 张网络 × 4 目录全部跑通",
     "这是 MILP 重实现（McCormick 线性化）而非原版 Gurobi 运行；上游本地 FDR 需一处零分母保护；属探索族对照臂",
     "把 24 个臂的 NetMix2 结果写进论文讨论，并注明它是重实现；不再等 WLS 许可"),
    ("第 17 项 H2 正式检验", "已收口：按预注册 v2 第 9 节跑完，置换 p=0.0870（不支持）",
     "11 张网、三类的功效有限；规模与覆盖度无法分离；判定规则已事先冻结（docs/pre_registration_v2.md 第 9 节）",
     "不再收网；把「此面板上未检出来源类效应」写进论文的限制与未来工作"),
    ("第 18 项 第五份目录", "已收口：CGC tier 1（593 基因）手动取得，H4 以探索族完成",
     "两份第五目录（ClinGen 84 基因、CGC 593 基因）都不是预注册的第五份驱动目录，产出属 amendment 4 探索族",
     "在预注册 v2 里登记 CGC/Bailey 补充表，并把结论写进论文讨论；不动 24 臂端点"),
    ("第 21 项 DOI", "release v1.0-rc16 已建",
     "Zenodo 上传是浏览器步骤，API 对本机 403",
     "浏览器上传三个 zip 并回填 DOI"),
    ("第 23 项 上传", "预注册 v2 草稿完成",
     "同上", "浏览器提交 v2"),
    ("第 15、16 项", "明确不做",
     "需外部专家组 / 湿实验", "写入论文限制与未来工作"),
]

INDEX = [
    ("1", "c23_split_design_summary.tsv；c23_split_design_arms.tsv"),
    ("2", "c24_summary.tsv；c24_depmap_within_degree.tsv；c24_depmap_gene_level.tsv"),
    ("3", "c25_summary.tsv；c25_mutation_vs_network.tsv；c25_recurrence.tsv"),
    ("4", "c26_label_permutation_summary.tsv"),
    ("5", "c27_rewiring_second_learner_summary.tsv"),
    ("6", "c28_topology_suite_summary.tsv"),
    ("7", "c33_residual_decomposition.tsv；c33_self_written_model.tsv"),
    ("8", "c35_graphsage_summary.tsv"),
    ("9", "c37_hotnet2.tsv；docs/c37_hotnet2.md；docs/hotnet2_porting_notes.md"),
    ("10", "c31_cross_method_overlap.tsv；c31_cross_method_union.tsv"),
    ("11", "c32_pathway_picks.tsv；c32_pathway_permutation.tsv"),
    ("12", "c30_depmap_essential_label.tsv；docs/c30_depmap_essential_label.md"),
    ("17", "c38_h2_summary.tsv；c38_h2_class_medians.tsv；docs/c38_h2_rescue.md"),
    ("18", "docs/item18_extra_catalogues.md"),
    ("19", "c36_temporal_summary.tsv"),
    ("22", "docs/reproduction_log.md"),
    ("23", "docs/pre_registration_v2.md"),
    ("补 1", "seed_perturbation_summary.tsv；node_perturbation_summary.tsv；"
             "docs/seed_perturbation.md；docs/node_perturbation.md"),
    ("补 2", "depmap_three_way.tsv；results_stats.tsv；label_network_overlap.tsv"),
    ("补 3", "c32_pathway_detail_summary.tsv；c32_pathway_driver_members.tsv；"
             "c32_pathway_gene_sets.tsv；c32_pathway_name_map.tsv"),
    ("补 4", "gene_level_increment.tsv；new_candidates.tsv；docs/gene_level_increment.md"),
    ("补 6", "h2_adjusted_test_summary.tsv；h2_adjusted_test_observations.tsv；"
             "h2_permutation_null.tsv；docs/h2_adjusted_test.md"),
    ("9（NetMix2）", "c37_netmix2_milp.tsv；c37_netmix2_milp_arms.tsv；"
                   "docs/c37_netmix2_milp.md"),
    ("论文图 1–2、8", "figures/post_defence/25_study_design.png、26_hero.png、"
                      "27_mechanism.png；docs/paper_figure_plan.md"),
]


def gloss(doc, name, definition):
    """One glossary entry: a bold term followed by its plain-language definition."""
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(5)
    pf.line_spacing = 1.35
    r1 = p.add_run(name + "：")
    cn(r1, 10.5, True, NAVY)
    r2 = p.add_run(definition)
    cn(r2, 10.5, False, INK)
    return p


# ---------------------------------------------------------------------------
# Reader-facing glossary.  Every definition is grounded in a file in this
# repository; the sources are listed in the "where each concept comes from"
# table at the end of the report.  No number here changes any result.
# ---------------------------------------------------------------------------
GLOSSARY = [
    ("A. 主端点与判定口径：这份报告到底在测什么", [
        ("一句话背景",
         "本项目（选题 D1）不是提出一个新的致病基因预测方法，而是做一把严格控泄漏的「尺子」："
         "在癌症驱动基因排序里，文献常说的「网络拓扑先验有效」，到底有多少是真的拓扑信号，"
         "有多少只是「这个基因连得多（hub）」和「这个基因被研究得多」的副产品。"
         "全套设计在 2026-09-27 写进预注册并冻结，之后只做测量、不改标准。"),
        ("AUROC",
         "把每个基因按某个打分器给的分从高到低排，随机抽一个真驱动基因和一个其他基因，"
         "AUROC 就是「真驱动基因排在前面」的概率。0.5 = 和抛硬币一样（随机、无判别力），"
         "1.0 = 完美，低于 0.5 = 排反了。本稿所有 0.5xx 的 AUROC 都按这个读；"
         "所以「先验 0.5008、度 0.4948」的意思就是「谁都没能把必需基因挑出来」。"),
        ("ΔAUROC / margin / 「增量」（三者是同一个量）",
         "ΔAUROC = AUROC(被测打分器) − AUROC(度基线)，稿里的 margin、增量、ΔAUROC 是同义词，"
         "都指「比『只按连接数排序』多出来的判别力」。这是预注册唯一的主端点"
         "（docs/pre_registration.md §3）。⚠️ 别与另外两个量混淆：任务 3 的「先验+突变分比单用突变多 +0.045」"
         "是组合增益；任务 7 的「双正交残差 0.5783」是扣掉度与发表量后网络自身成分的 AUROC。"
         "两者都不是 ΔAUROC。"),
        ("臂（arm）与 24 臂",
         "一个臂 = 一张网络 × 一份目录的组合，是最小统计单元。6 张网络 × 4 份目录 = 24 臂；"
         "稿里「23/24 臂为正」「20/24 通过区间」都是在这 24 个格子上数的。"),
        ("6 张网络",
         "funmap（CPTAC 蛋白组学）、string_phys700（STRING 物互作）、intact（IntAct）、"
         "rna_coexp（RNA 共表达）、string_full700（STRING 全通道）、reactome（Reactome 策展通路）。"
         "按来源又分三类：蛋白来源 / RNA 来源 / 文献策展。"),
        ("4 份目录（标签 / 答案键）",
         "intogen2024（633 个基因）、ot_all（600）、ot_nolit（去掉文献证据，600）、"
         "intogen_temporal_new（2020→2024 新增，152）。这些是目录文件总数；每张网络只覆盖其中一部分，"
         "所以 24 臂的每折阳性数远小于目录总数，不是 633/600/152 全进每一折；"
         "c25 的 NCG-known 答案键每折是 81–139（minus_intogen 后 13–62）。"
         "网络并集覆盖（同一批目录在 6 张网络里至少出现一次）：intogen2024 623、ot_all 589、"
         "ot_nolit 585、temporal 150；NCG-known 708（文件总数）/693（网络并集）。"
         "它们都是研究者从文献里策展出来的"
         "「哪些基因算已知驱动基因」清单，不是互相独立的实验测量——这是全稿反复强调的一点。"),
        ("5×40 与 200 折",
         "5 折交叉验证 × 40 次重复 = 200 个 (repeat, fold) 配对，是预注册锁定的设计；"
         "随机种子 20260926+repeat，分层划分保持阳性比例，切分是发布好的文件而不是现算的。"
         "任务 1 的六种设计（5×10…20×10）只是敏感性分析，不取代它。"),
        ("种子（seed）与「锁死不调参」",
         "种子 = 训练折里已知的驱动基因，RWR 从它们出发传播，种子本身不进入被排序的测试集。"
         "学习器（RWR，α=0.5）从不调参：因为一旦改进学习器，「网络先验贡献」就被方法改动污染了，"
         "这正是本研究要测量的对象（docs/manuscript_a_sections.md §4.3）。"),
        ("基因簇 bootstrap 区间 / 「区间排除 0」",
         "区间不是按折重采样，而是按「一整批基因」重采样，问的是「换一批基因测，结论会动多少」，"
         "因此比 repeat 级区间宽约 12 倍，是最保守的口径。「区间排除 0」= 该臂的 95% 区间整个在 0 的一侧，"
         "即这个臂的增量显著不为零。"),
        ("预注册 H1 的判定规则（为什么 24/24 为正仍可能「未达成」）",
         "预注册写死：H1 成立 ⟺ 24 个臂的 95% 区间「全部」排除 0，而不是「多数臂的 margin 为正」。"
         "所以「所有臂 margin 都是正的」只说明方向一致，不等于 H1 达成；本稿任务 12 与总结论 1 的"
         "「正式 H1 未达成」正是这个区别。"),
        ("预注册 / Zenodo / 确认族与探索族 / 预注册 v2",
         "预注册 = 看数据之前，把假设、方法、成功标准写死并存入带时间戳、不可改的公开仓库"
         "（Zenodo DOI 10.5281/zenodo.23121762，2026-09-27 封存），防止看到结果后改标准挑显著的讲。"
         "之后任何改动必须记为 amendment，并分「确认族」（H1 判定所倚，可改动结论）与「探索族」"
         "（其余，报区间但永不改变 H1 判定）。任务 3、7、12 等新增对照都属探索族。"
         "预注册 v2 把这些新增分析族登记入册（内容已完成，上传待办）。"),
    ]),
    ("B. 打分器：都是「给每个基因打一个分」的函数", [
        ("网络先验 / 扩散先验 / 先验分数 / RWR（四个词指同一个量）",
         "脚本里统一叫 the prior：RWR（带重启的随机游走）收敛后每个基因的分数。做法是把训练折的"
         "已知驱动基因当种子，游走者每步以 α=0.5 的概率回到种子、否则走到随机邻居；收敛后"
         "「离很多种子近」的基因分高。α→0 会退化成度分布（纯 hub 先验），α→1 等于完全不传播；"
         "0.3/0.7 只作敏感性。"),
        ("度基线（degree-only）/ 度 / hub",
         "度 = 一个基因在网络里的邻居数；hub = 度特别高的基因。度基线就是直接按度给基因排序，"
         "完全不用拓扑位置。因为「hub 恰好更常被策展成驱动基因」是最主要的替代解释，"
         "所以主端点必须减掉它，看还剩什么。"),
        ("第二个 learner / 邻近度打分器",
         "score(g) = −（g 到最近训练种子的无权重最短路径距离）：局部、贪心、无重启，"
         "与扩散是完全不同的一族。用它重跑能检验「结论是不是只在 RWR 下才成立」——"
         "换它之后增量只剩 +0.0112（16/24 臂）。"),
        ("1 跳 / 2 跳种子计数 / betweenness",
         "1 跳 = 与基因相邻的训练种子个数；2 跳 = 两跳之内的种子个数；"
         "betweenness = 网络中经过该基因的最短路径占比（「路径中介中心性」，大网络用 100 个采样源近似）。"
         "任务 6 把这三者与扩散、度放在同一协议下比，看究竟哪个拓扑量真的赢度。"),
        ("突变分（mutation score）——完整定义见 E 节第 1 问",
         "IntOGen 2024 发布包里每个基因的突变证据，两种口径：cohorts（在多少个队列被判为驱动，广度）、"
         "samples（各队列携带突变的样本数之和，深度）。静态、每基因、与折无关；"
         "非 IntOGen 驱动基因的突变分恒为 0。"),
        ("发表量（PubCount / visibility）",
         "log10(该基因的 PubMed 论文数 + 1)，覆盖 33,109 个基因。阳性基因平均比中位基因多约 20 倍论文；"
         "它单独预测驱动标签的 AUROC 就有 0.8072，比先验 0.7051 还高，是最强单预测因子，"
         "而且与度相关 r=0.520——「被研究得多」同时导致「连得多」和「被写成驱动」，因此必须先扣掉。"),
        ("度正交残差 / 双正交残差",
         "把先验分数对 log1p(度) 做带截距 OLS 取残差 = 「扣掉度能线性解释的部分还剩什么」"
         "（Control 24，任务 2，0.50034）；双正交残差是同时扣 log1p(度) 与 log10(发表量+1)"
         "（Control 33，任务 7，0.5783）。⚠️ 这只是最小二乘残差，不是严格的正交投影；"
         "「度正交 / 双正交」是说明稿的简写，docs 里叫 OLS residual / regressing out。"),
        ("自写模型",
         "任务 7 里用逻辑回归自己搭的对照：先用「度 + 发表量」预测，再看加入网络分数后 AUROC 是否提高"
         "（23/24 臂提高，中位 +0.0097）。它从另一个方向确认「网络确有一点既不是度也不是可见度的信息」。"),
        ("True GraphSAGE / Node2Vec / 身份嵌入 / 质心余弦——详见 D 节",
         "任务 8 补齐的公平方法对照，见 D 节相应词条。"),
    ]),
    ("C. 数据、网络与标签：这些名字分别是什么", [
        ("目录 / 标签 / 答案键",
         "本稿三个词都指「哪些基因算已知驱动基因」的标准答案清单。评估一个打分器准不准，"
         "就是看它能不能把这份清单里的基因排在前面。四份目录都是人从文献策展的清单，"
         "不是四份独立实验证据。"),
        ("IntOGen 2024（既是目录又是突变分来源）",
         "四份目录之一 intogen2024 取自该发布包的 Compendium_Cancer_Genes.tsv（项目标签 633 基因）；"
         "突变分取自同一个包的另一张表 Unfiltered_drivers.tsv（DRIVER==True）。同源但不同表——"
         "这正是任务 3 循环论证的根源。"),
        ("NCG-known（外部答案键 / 仲裁目录）",
         "Network of Cancer Genes 的 known 层，708 个高置信驱动基因（网络并集覆盖 693 个），由 275 篇文献人工策展，"
         "策展流程不受 IntOGen 控制，因此任务 3 拿它当「外部答案键」，任务 15 也提到它的盲测价值。"
         "⚠️ 但统计上并不独立：708 个 NCG 已知驱动里 463 个（65.4%）也在 IntOGen 2024，"
         "Jaccard 0.527（按当前标签文件重算；docs 记 0.522 为早期口径；超过计划设的 0.5 阈值）。"
         "准确说法是「策展流程独立、两份目录统计上不独立」，所以才必须做 minus_intogen。"),
        ("DepMap / CERES / 必需基因 / 「且有表达」",
         "DepMap 是 1,361 个癌细胞系的 CRISPR 敲除筛选；CERES 是校正后的基因效应分数，越负表示"
         "敲掉后细胞越活不下去（越「必需」）。本项目定义「某基因在某细胞系必需」= CERES < 阈值"
         "（−0.3 / −0.5 / −0.8，因 CERES 尺度随发布版本变化必须扫阈值）且该基因在此细胞系有表达"
         "（log2(TPM+1) > 1，排除「本来没表达、敲了当然没影响」的假阴性）。"
         "「且有表达」就是这个表达门槛，不是「 anywhere 表达过」。"),
        ("功能任务 / 功能层 / 功能答案键 vs 目录层面",
         "主端点在「目录层面」：问能不能排对人策展的驱动清单。功能层面问的是换成 CRISPR 实测的"
         "必需基因还行不行。两个功能实验端点不同：Control 24 在候选池内算基因级 AUROC"
         "（已选出的候选是否富集必需基因）；Control 30 把必需基因当第五份标签、用同一套协议算 ΔAUROC"
         "（以目录为种子能否预测必需基因）。"),
        ("策展产物（curation product）",
         "指「驱动基因清单」反映的是研究者读过哪些文献、怎么收录，而不是一组独立的生物学测量。"
         "本稿任务 3、9 的证据都指向这一点：与标签独立的突变证据恢复不出目录阳性，"
         "而共享策展来源的突变分能；因此不能把「预测对目录」直接等同于「发现了生物学」。"),
        ("候选池（candidate pool）",
         "Control 24 的评估范围 = 每折的 held-out 阴性（中位约 753 个基因），与已发布的 DepMap 分析同一个池。"
         "任务 2 的三个 AUROC 都是「在这个池内，能不能把必需基因排在池内其他基因前面」，"
         "不是在全基因组上算的。"),
        ("MC3 TCGA MAF / HotNet2 / NetMix2 / Gurobi",
         "MAF 是 TCGA 的体细胞突变清单（本项目解析成 19,687 个基因的突变热图）；"
         "HotNet2 是肿瘤文献里标准的「突变热扩散 + 显著子网络」方法；NetMix2 是走整数规划的另一路径方法。"
         "Gurobi 是求解整数规划的商业求解器。本机免费许可（size-limited）对纯线性模型可解到较大规模，"
         "但 NetMix2 的约束含 x_i·x_j 双线性项（MIQCP），实测约 500 变量即被拒，"
         "缩到 700 节点的 trimmed 兜底也不可行；所以任务 9 卡在许可而非方法。"),
    ]),
    ("D. 零模型与统计方法：这些「对照」各自排除什么", [
        ("7 层泄漏控制（项目理解备忘 §主线）",
         "① 度基线 ② 度匹配种子零分布 ③ 保度重连 ④ 共享基因宇宙 ⑤ 时间窗切分 "
         "⑥ common-size cap ⑦ PubCount 回归调整；另有 complex-aware CV（同一蛋白复合体整体留在同一折）。"
         "docs 里另有 C1–C8 的 8 项方法栈与结果栈两种表述，口径略有出入，本稿以这七条为准。"),
        ("保度重连（degree-preserving rewiring）",
         "随机交换网络的边，但精确保持每个基因的度不变（20 次重连后最大度差为 0），只打乱「谁连谁」。"
         "因此重连后增量若消失，说明它来自「连线的形状 / 拓扑位置」而不是度序列本身。"
         "每网络约 100 次，用 2×|E| 次双边交换。"),
        ("标签置换（label permutation）",
         "在每个 (repeat, fold) 内把标签在基因之间随机打乱，阳性数、基因集完全不变，"
         "然后用置换后的标签重新决定种子 → 重新打分 → 用置换后的测试标签评估，整条管线重跑。"
         "若零分布围绕 0，说明管线不会在「无信息标签」下凭空造出 margin。每臂 20 次，"
         "所以经验 p 是 1/20 的倍数。"),
        ("零分布 / 95% 零区间 / 经验 p / z 值",
         "零模型重复多次得到的 margin 分布叫零分布；观测 margin 落在其 2.5%–97.5% 之外才算超出。"
         "z 值有两种口径别混：effect-size z =（观测 − 零均值）/ 零标准差（任务 5 用的，中位 +10.16）；"
         "standard-error z 再除以 √n 的倒数（约大 √n 倍，是已发布 w5_p_values.tsv 的口径）。"),
        ("度匹配种子零分布 / 通路置换",
         "前者画 100 组「每个种子的度与原种子相同、但身份随机」的种子集，排除「种子恰好是 hub」；"
         "后者把 top-K 候选在测试基因间随机重排，检验通路命中数是不是随机撞上的。"),
        ("Kruskal-Wallis / 共线 / 调整后检验",
         "Kruskal-Wallis 是「多组是否来自同一分布」的非参数检验，任务 17 用它比较三类来源网络的增量；"
         "本例只有 10–11 个数，检验力很低。「原始 p = 调整后 p」说明「来源类别」与「网络尺寸/覆盖度」共线"
         "（每类恰好都落在自己的尺度上），所以按尺寸回归取残差并不能把类别效应分离出来。"
         "「预注册的调整后检验」指先把这个检验写进预注册再执行，才可作正式判定。"),
        ("Jaccard / top-100 / 并集",
         "Jaccard = 两份清单交集 / 并集（0 完全不重合，1 完全相同）。任务 10 取每个打分器排名前 100 的基因，"
         "两两比重合；「并集约 317」= 六份清单合起来去重后约 317 个，约单一清单的 3.2 倍。"),
        ("True GraphSAGE / Node2Vec（p=q=1）/ 身份嵌入 / 质心余弦",
         "旧 GNN 臂其实是 Node2Vec 且 p=q=1，等价于 DeepWalk 式无监督游走嵌入，并不是 GraphSAGE。"
         "任务 8 补的真 GraphSAGE 是两层、均值聚合、可学习 self/neighbour 参数、身份嵌入表"
         "（基因图没有节点特征，只能用身份 one-hot）的图神经网络，折内监督训练；"
         "读出规则统一为「基因嵌入与训练阳性平均嵌入（质心）的余弦」。"),
        ("四代时间迁移 / 36 格 / 传播效应 / 度比",
         "IntOGen 没有 2021/2022 发布，只能用四代（2019-11-12 / 2020-02-01 / 2023-05-31 / 2024-09-20）"
         "两两组成 6 对 (训练年, 测试年) × 6 张网络 = 36 格；种子 = 训练年已知的驱动基因，"
         "测试阳性 = 测试年「新增」的基因。「传播效应」指必需基因在网络里成模块，"
         "所以从种子扩散过去就能命中；「阳性集合度比」衡量阳性有多像模块，"
         "任务 12 的 ρ=−0.59 就是 margin 与它的 Spearman 相关。"),
    ]),
    ("E. 六个最容易被问住的问题（逐条详答）", [
        ("第 1 问：「突变分」到底是什么？",
         "突变分 = IntOGen 2024 发布包里 Unfiltered_drivers.tsv 的每个基因的突变证据，"
         "是一个静态、每基因、与折无关的量。两种口径：cohorts（广度）= 该基因在多少个癌症队列"
         "（COHORT）里被判为驱动；samples（深度）= 各队列里携带该基因突变的样本数（SAMPLES_COHORT）之和。"
         "实现上 mut_coh / mut_samp 先初始化为全 0，只给出现在 IntOGen 驱动表里的基因赋值，"
         "所以非 IntOGen 驱动基因的突变分恒为 0——它不是「全基因组每个基因有多少突变」的测量，"
         "而是「IntOGen 已经认定为驱动的基因，被认定得多广 / 多深」。"
         "它在任务 3 里 AUROC 高达 0.838，并不是突变信号真的很强，而是答案键 NCG-known 与 IntOGen"
         "重叠 65%，等于把目录自带的策展证据重读一遍（scripts/run_c25_mutation_vs_network.py:100-150；"
         "docs/c25_mutation_vs_network.md）。"),
        ("第 2 问：「用了同一份目录就是循环论证」是什么意思？",
         "如果打分器用的信息来自目录 A，而评估它「找得准不准」的正确答案也是目录 A，"
         "那么打分器只要把 A 读一遍就必然得高分，这个高分不携带任何新信息——这就叫循环论证。"
         "任务 3 里，突变分来自 IntOGen 2024，而主标签 intogen2024 也来自同一个发布包，"
         "若直接拿突变分去预测它就是彻底循环。为避开，任务 3 换了外部答案键 NCG-known；"
         "但 NCG 与 IntOGen 仍重叠 65%，循环性只是从「直接」变成「经 NCG 间接」，并没有消失。"
         "这才逼出下一步：必须再做 minus_intogen 把重叠剥掉（docs/c2_ncg_circularity.md；docs/c37_hotnet2.md）。"),
        ("第 3 问：「有重叠」和「无重叠」两种情况分别是什么？",
         "这是任务 3 的两个测试宇宙，区别只在于「测试基因集里是否保留 IntOGen 驱动基因」"
         "（这批基因同时是突变分唯一的非零来源，又大量落在答案键 NCG-known 的阳性里）。"
         "①「有重叠」= 全宇宙（all / the whole test universe）：测试基因原样保留，IntOGen 驱动基因在内；"
         "此时 NCG-known 阳性中约 65% 是 IntOGen 驱动，突变分与答案键直接共享同一批基因，"
         "于是突变分 0.838 > 先验 0.748 > 度 0.656。"
         "②「无重叠」= minus_intogen 宇宙（without the IntOGen drivers）：把项目标签文件"
         "data/processed/labels/intogen2024.tsv 的基因集（633 个）从测试宇宙里整体剔除，"
         "无论它在答案键里是阳性还是阴性；剩下的阳性只有 NCG-known 中「IntOGen 没有」的那部分"
         "（245 个，占 NCG 已知驱动的 34.6%，也正是我们标签漏掉的那些），每折阳性数从 81–139 降到 13–62。"
         "此时突变分只在 IntOGen 驱动基因上非零；剔除 633 个标签基因后，IntOGen 证据表里还有 392 个"
         "驱动基因不在该标签内，其中一部分仍在测试宇宙里、保留非零分，所以不是全 0 并列，"
         "AUROC 掉到 0.512（接近随机）；"
         "而先验是折内 RWR 分数、不依赖 IntOGen 目录，仍有 0.693。"
         "为什么要分这两种？只有把「共享同一批基因」这一层剥掉，才能判断突变分的领先究竟是"
         "「突变信号真的更强」还是「两份清单重叠」。方法记录逐字写明："
         "「the minus_intogen universe is the one to read」——该读的是无重叠那个。"
         "⚠️ 这属于探索族（amendment 4），不动预注册端点"
         "（docs/c25_mutation_vs_network.md:11-12,46；run_c25_mutation_vs_network.py:151-174；c25_summary.tsv）。"),
        ("第 4 问：「增量」指什么？「网络先验在功能层面有没有增量」在问什么？",
         "「增量」在本稿一律指 ΔAUROC = AUROC(被测打分器) − AUROC(度基线)，"
         "即「比只按连接数排序多出来的判别力」，是预注册唯一的主端点"
         "（docs/pre_registration.md §3）。答辩问「功能层面有没有增量」，是把同一个问题从"
         "「策展目录」搬到「功能测量」上：主端点问「网络先验能不能比度更好地排对人策展的驱动清单」；"
         "功能层面问「换成 CRISPR 实测的必需基因，网络先验还能不能比度多出判别力」。"
         "操作上分两个端点：Control 24 在候选池内看先验 / 度 / 残差对必需基因的基因级 AUROC；"
         "Control 30 把必需基因当第五份标签跑同协议 ΔAUROC 并做 H1 判定。"
         "结论是：候选池内三个打分器全部≈0.5（任务 2），而换答案键后虽有 24/24 臂正 margin、"
         "中位 +0.1236，但归因为传播效应、正式 H1 未达成（任务 12）。"
         "⚠️ 再强调一次别混淆：任务 3 的「+0.045」是组合增益，任务 7 的「0.5783」是网络自身成分的 AUROC，"
         "都不是 ΔAUROC。"),
        ("第 5 问：「这张表」是哪张表？「纠正这张表的读法」是什么意思？",
         "「这张表」指 11-18 终期答辩时随论文稿发布的 F3b「DepMap validation three ways」三向表"
         "（docs/depmap_degree_control.md:20-25；research_report_draft.md:1513-1519；"
         "结果表 results/tables/depmap_three_way.tsv 与 depmap_prior_vs_degree.tsv）。"
         "它的行是候选数 K（top 1% / top 30 / top 100），列是三种挑选方式（先验 / 度基线 / 随机候选），"
         "格子里是「p<0.05 的细胞系占比」（列名 frac_celllines_p_lt_005），取 24 臂中位数："
         "top 1% 为 2.8% / 65.1% / 2.5%，top 30 为 5.8% / 69.2% / 3.1%，top 100 为 47.6% / 97.8% / 6.1%。"
         "它逐细胞系做单侧超几何检验，问的是「top-K 候选里必需基因是否比背景多」（富集），"
         "而不是「候选挑对了没有」（预测力）。所以把「度 69.2%」读成「度基线很强、能预测必需基因」是误读。"
         "纠正后的读法：把候选按度分成 5 层后，最高度那一层本身就装了绝大部分必需基因；"
         "度的 top-30 几乎全来自这一层，而在同一层里随机挑 30 个也有极高比例：24 臂均值 81.7%、"
         "中位 96.6%（c24_summary 的 q2_th-0.5_st4_random 与 _median）——这个统计量在最高度层内"
         "已经饱和，测的是「样本来自哪一层」，不是「挑中了必需基因」。docs 原文："
         "「the enrichment statistic therefore measures which stratum a pick came from, not whether the pick "
         "found the essential genes」。按排序读（候选池内基因级 AUROC），谁都不超过 0.5。"
         "⚠️ 两点口径提示：69.2% 是 F3b 全池 top-30 表里的数，不是同一张表的层内格；它之所以高，"
         "是因为度的 top-30 几乎全落在最高层。81.7% 与 96.6% 都可复核，只是前者是 24 臂均值、"
         "后者是 24 臂中位；本版并列标明，不再把 81.7% 当作唯一口径。"),
        ("第 6 问：怎么判断「功能任务能否仲裁先验与基线」？",
         "「仲裁（arbitrate）」沿用 Boutros et al. 2014 的外部仲裁集思路：用一份不由本项目策展、"
         "不由打分器控制的答案键，在两个竞争者（网络先验 vs 度基线）之间做中立裁决。"
         "这里期望充当仲裁者的是 DepMap 的 CRISPR 必需性——它是实验测量而非文献清单，"
         "理论上不受「谁被研究得多」污染。判据是：要能仲裁，功能任务上至少得有一个打分器"
         "能把必需基因与其余基因分开（基因级 AUROC 显著 ≠ 0.5），且先验与度之间存在方向一致、"
         "可分辨的差异，这样「谁的分更高」才有意义；反之若所有打分器都≈0.5 且方向不一致，"
         "数据就没有分辨力，任何差值都是噪声，既不能证明先验有效，也不能证明它无效。"
         "实测：阈值 −0.5 时候选池内先验 0.50075、度 0.49477、度正交残差 0.50034，"
         "24 臂范围 0.495–0.507，高于 0.5 的臂数分别 14 / 9 / 14（符号不一致），−0.8 与 −0.3 同向；"
         "层内富集统计量在最高度层已饱和。所以判定是「不能仲裁」，docs 逐字写"
         "「the functional data cannot arbitrate between the prior and the baselines and cannot be used to "
         "argue for either」，以及「cannot be used to argue that a network prior helps ... and cannot be used "
         "to argue that it hurts either: the honest reading is that they do not discriminate」。"
         "⚠️ 边界：这个结论不是「网络先验在功能上没用」，而是「这批功能数据没有能力回答这个问题」；"
         "要回答功能价值需要新的实验设计（第 13 项的可执行方案），不能靠反推这批数据。"
         "它与任务 12 的「24/24 臂 margin 为正」不矛盾：Control 24 问「已选出的候选是否富集必需基因」"
         "（候选池内、基因级 AUROC），Control 30 问「以目录为种子能否预测必需基因」（同协议 ΔAUROC），"
         "两个端点不同。"),
    ]),
]


# ---------------------------------------------------------------------------
# Extra reading aids inserted before "一、总览与阅读说明".
# ---------------------------------------------------------------------------
READING_GUIDE = [
    ("给第一次读这份报告的人",
     "这份文件是 11-18 终期答辩之后 23 项后续工作的「逐项说明稿」，配套同目录的 "
     "post_defence_figures.pptx（13 张图）。它不是论文正文，而是把每一项回答成"
     "「问的是什么 / 用了什么数据 / 怎么做的 / 得到什么 / 数字怎么读成结论 / 边界在哪」。"
     "读者不需要预先了解本项目：随后的「概念基础：读者词典」章把全稿会用到的术语、"
     "以及答辩现场最容易被问住的六个问题逐条讲清；文末「数据与代码索引」章给出每个术语对应的仓库文件。"
     "若只想核对某个数字，直接看「数据与代码索引」章的表找结果表即可。"),
    ("一句话说清这个项目",
     "选题 D1《What a network prior contributes to cancer-driver prioritisation: a leakage-controlled "
     "benchmark》——用严格控泄漏的基准，量化「网络拓扑先验」在癌症驱动基因排序里相对「只按连接数（度）"
     "排序」究竟多出多少判别力，以及这点多出来的部分有多少其实来自 hub 效应与文献关注度。"
     "主端点 ΔAUROC 的中位是 +0.0809（23/24 臂为正），但换成第二个学习器只剩 +0.0112；"
     "这不是一个「新方法更好」的故事，而是给领域默认做法划边界。"),
    ("本稿的三条表述红线（读任何一段都要记住）",
     "① 四份驱动目录是四份策展清单，不能写成「四份独立证据」；"
     "② 功能层不能写成「能仲裁先验与度」，正确说法是「三个打分器都贴随机、这批数据无分辨力」；"
     "③ H2 的口径：预注册 v2 §9 的检验已经跑完（11 张网，F=4.129，置换 p=0.0870），"
     "按事先写下的判定规则结论是「H2 不支持（此面板上检不出类效应）」——"
     "既不能写「H2 成立 / 来源类别有影响」，也不能写成「尚未检验」。"
     "另外「24/24 臂 margin 为正」不等于「H1 达成」，因为预注册规则是 24 个臂的 95% 区间全部排除 0。"),
]

# 编号体系去重：这个项目里有多套编号同时出现，极易混淆
NUMBERING = [
    ("D1 / D1–D4 / Phase A–H / Control 1–38 / 23 项 / 图 1–13 / c 表 / F 编号",
     "① 「D1」是选题编号（谢黎伟实验室的四个选题之一）；「D1–D4」是双人协议里的任务分工编号，"
     "与阶段无关。② 「Phase A–H + S」是 work_plan_v3.1 的研究阶段；「Control 1–38」是逐条登记的"
     "对照实验编号（如 Control 24 = 本稿任务 2，Control 25 = 任务 3，Control 38 = 任务 17）。"
     "③ 「23 项」是答辩后 follow-up 的线性清单，即本稿「任务 1–23」，与 Control 号是两套编号，不能互推。"
     "④ 「汇报图 1–13」是图册页序，映射见下表；「c23…c38_*.tsv」是各 Control 的结果表；"
     "「F.26–F.34」是论文事实条目编号。⑤ 假设有两套：预注册三条 H1/H2/H3（网络先验贡献 / 来源不变性 / "
     "文献偏倚），以及原第二篇方向的 H1–H7（Phase H，其中 H4 更多独立目录、H6 正交化模型、H7 跨方法互补）；"
     "本稿任务 7 的「原 H6」、任务 10 的「原 H7」、任务 18 的「原 H4」都属后者，不是预注册那三条。"),
    ("「答辩第 N 题」指什么",
     "指 docs/答辩问题与回答.md 里记录的 11-18 现场问题。与本稿相关的：第 1 题「网络更重要还是突变更重要」"
     "（任务 3、9、12 的背景）、第 5 题「拓扑网络架构在筛选基因、通路的作用」（任务 11）、"
     "第 6 题「网络如何拉近预测与真实、如何指导临床」（任务 14）、"
     "第 7 题「为什么用 5 folds × 40 repeats？换 10×10 会不会更好」（任务 1）。"
     "另有第 9 题「基线够强吗」、第 10 题「数字可复现吗」、第 11 题「会不会只是文献热度假象」，"
     "分别对应任务 5/8、任务 22、任务 7。"),
    ("「上一版说明稿」「论文」「已发表表格」各指什么",
     "「上一版说明稿」是本稿 12-01 修订前的一版草稿，开篇「三处更正」列的就是它与本版的差异；"
     "「论文」指 docs/research_report_draft.md / .pdf（11-27 重出），其中 §M 是从网络到实验的方案、"
     "§M.2 是临床使用边界、F3b 是 DepMap 三向表；「已发表表格」特指 11-18 答辩随论文稿发布的"
     "F3b 三向表（任务 2 里那个 69.2% 的出处）。本稿所有相对路径都以仓库 d1-benchmark/ 为根。"),
]

# 13 张图 ↔ 任务映射（与 make_post_defence_figures.py / make_post_defence_deck.py 核对一致）
FIGURE_MAP = [
    ("图 1", "任务 1", "切分设计比较（复用已发布 Figure 5）"),
    ("图 2", "任务 2", "功能层候选池内三打分器 AUROC"),
    ("图 3", "任务 3", "突变分 vs 网络先验，两个宇宙"),
    ("图 4", "任务 4", "标签置换零分布"),
    ("图 5", "任务 5", "保度重连效应量 z"),
    ("图 6", "任务 6", "拓扑先验套件"),
    ("图 7", "任务 12", "DepMap 必需基因作第五份目录"),
    ("图 8", "任务 10", "跨方法 top-100 重合热力图"),
    ("图 9", "任务 11", "通路层面命中数——与图 18 重复，正式版用图 18，本图入补充材料"),
    ("图 10", "任务 7", "网络贡献分解（残差）"),
    ("图 11", "任务 8", "真 GraphSAGE 对照"),
    ("图 12", "任务 19", "四代时间迁移矩阵"),
    ("图 13", "任务 17", "H2 类效应（已修复类别错位）——与图 23 重复，正式检验用图 23，本图入补充材料"),
    ("图 24", "任务 9", "NetMix2（无许可的 MILP 重实现）相对度基线的逐臂结果"),
    ("图 16", "补充 1", "扰动：种子扰动（Control 14）与网络节点扰动（新实验）"),
    ("图 17", "补充 2", "阳性对照：管线复现已发表的 DepMap 表与规模—增益关系"),
    ("图 18", "补充 3", "通路层面气泡图（通路 × 打分器）"),
    ("图 19", "补充 3", "通路图：通路与其中的 IntOGen 2024 驱动基因"),
    ("图 20", "补充 4", "基因层面：教科书驱动基因与「无目录」基因的对照"),
    ("图 21", "补充 1", "网络节点扰动：删掉 hub 后的 margin 与两个基线"),
    ("图 22", "任务 18 / 补充 5", "标签维度：第五份不同策展机制的目录不改变结论"),
    ("图 23", "任务 17 / 补充 6", "H2 的调整后检验：类别项的置换零分布"),
    ("图 25", "论文图 1", "研究设计：问题、输入、锁定学习器、端点、对照与落地"),
    ("图 26", "论文图 2", "一个图讲完整个故事：增量、落地与不能声称的三件事"),
    ("图 27", "论文图 8", "机制图：ERBB2-RAS-MAPK 级联与先验排名"),
]

# 术语出处索引
CONCEPT_SOURCES = [
    ("主端点 / H1 判定 / 5×40 / 6 网络 / 4 目录 / 7 层控制", "docs/pre_registration.md；docs/pre_registration_amendments.md；docs/datasets_sources.md"),
    ("RWR / α / 种子 / 锁死不调参 / 度基线 / hub", "docs/engine_notes.md；docs/baseline_family.md；docs/decisions.md；docs/manuscript_a_sections.md"),
    ("突变分 / 循环性 / 有重叠·无重叠 / NCG-known", "scripts/run_c25_mutation_vs_network.py；docs/c25_mutation_vs_network.md；docs/c2_ncg_circularity.md；results/tables/c25_summary.tsv"),
    ("69.2% 三向表 / 层内富集 / 功能仲裁 / CERES", "docs/depmap_degree_control.md；docs/c24_depmap_within_degree.md；docs/depmap_validation.md；results/tables/depmap_three_way.tsv"),
    ("Control 24 / Control 30 两个功能端点", "docs/c24_depmap_within_degree.md；docs/c30_depmap_essential_label.md；results/tables/c30_depmap_essential_label.tsv"),
    ("残差 / 发表量 / 自写模型", "docs/c33_where_does_the_contribution_live.md；docs/pubcount_adj_results.md；scripts/run_c33_where_does_contribution_live.py"),
    ("GraphSAGE / Node2Vec / 读出规则", "docs/c35_graphsage.md；docs/gnn_courtesy_log.md"),
    ("HotNet2 / NetMix2 / Gurobi", "docs/c37_hotnet2.md；docs/hotnet2_porting_notes.md"),
    ("H2 / Kruskal-Wallis / 11 张网络 / 共线", "docs/c38_h2_rescue.md；docs/item17_extra_networks.md；results/tables/c38_h2_class_medians.tsv"),
    ("四代时间迁移 / 36 格", "docs/c36_temporal_matrix.md；results/tables/c36_temporal_summary.tsv"),
    ("预注册 / Zenodo / 确认族·探索族 / v2", "docs/pre_registration.md；docs/pre_registration_v2.md；docs/report_简单版.md"),
    ("答辩原题 / 逐项计划", "docs/答辩问题与回答.md；docs/followup_plan_2026-11-18.md；work_plan_v3.1.md"),
    ("13 张图与结果表", "scripts/make_post_defence_figures.py；results/tables/"),
    ("扰动（种子 / 网络节点）", "docs/seed_perturbation.md；docs/node_perturbation.md；"
                              "results/tables/seed_perturbation_summary.tsv；"
                              "node_perturbation_summary.tsv"),
    ("阳性对照 / 通路层面 / 基因层面", "results/tables/depmap_three_way.tsv；"
                                    "c32_pathway_detail_summary.tsv；"
                                    "gene_level_increment.tsv；docs/gene_level_increment.md"),
]

# 常见追问速查：把读者最容易追问的「凭什么这么说」逐条回答
FAQ = [
    ("这份报告 23 项里到底完成了几项？",
     "17 项完成（第 21、22 项各带一个已记录的归档缺口）；第 9、17、18 项有进展但未关闭；"
     "第 15、16 项明确不做（需外部专家组 / 湿实验）；第 23 项内容完成、只剩浏览器上传。"
     "当前没有「方法做不出来」的未解决项：第 9 项是许可阻塞（NetMix2 含双线性项的 MIQCP，"
     "本机 Gurobi 免费许可约 500 变量即被拒，缩到 700 节点的 trimmed 兜底实测也不可行，"
     "全面板需 WLS 学术许可），但它是不进论文的探索性对照臂、已有 HotNet2 一臂兜底；"
     "第 18 项已用仓库内现成的 ClinGen 目录（零下载）完成一次探索性 H4 检验，"
     "但缺的仍是预注册意义上的第五份独立目录；此外还剩下第 17 项的预注册调整后检验、"
     "以及需要浏览器完成的上传（21、23）。"),
    ("为什么通篇都在和「度基线」比，而不是和随机比？",
     "因为度本身单独排序的 AUROC 已约 0.644，hub 基因恰好更常被策展成驱动基因。"
     "若只跟随机（0.5）比，会把「这个基因连得多」误当成网络的功劳。"
     "ΔAUROC = AUROC(打分器) − AUROC(度) 就是专门把这份替代解释先扣掉。"),
    ("「23/24 臂为正」和「H1 达成」是一回事吗？",
     "不是。预注册规则是「24 个臂的 95% 区间全部排除 0」，是比「方向为正」严格得多的条件。"
     "主端点在最保守的基因簇 bootstrap 口径下是 20/24（另四种区间构造是 24/24）；"
     "任务 12 的功能答案键上则是「24/24 臂 margin 为正但正式 H1 未达成」。"),
    ("0.838 > 0.748，是不是说明「突变更重要、网络没用」？",
     "不能这么读。0.838 来自突变分与答案键共享 IntOGen 同一批基因（循环性）；"
     "把重叠剔除后突变分掉到 0.512（接近随机；证据表仍有 392 个非标签驱动基因，其中一部分仍在测试宇宙里、保留非零分），先验仍有 0.693。"
     "答辩第 1、8 题的正解正是：两个证据来源在上游缠在一起，"
     "「哪份更重要」在本面板里无法被干净地回答，这本身是一个结论（docs/答辩问题与回答.md）。"),
    ("「去掉度与发表量后还剩 0.5783」是不是说明网络贡献很大？",
     "不是。0.5783 只比随机 0.5 高一点（20/24 臂高于随机），且发表量单独就有 0.8072，"
     "说明可见度才是主驱动。正确读法是「网络确有一点既不是度也不是发表量的信息，但不大，"
     "且与可见度高度重叠」。"),
    ("保度重连图里观测 margin 明明是负的，为什么还算「24/24 臂 z>0」？",
     "因为 z 量的是「观测值比保度重连零分布高多少」，不是「观测值是否为正」。"
     "以 intact × intogen2024 为例：观测 −0.0824、零均值 −0.1242、z=+10.40——"
     "重连后更负，差值仍为正。这说明是「连线的形状」在起作用，而不是度序列。"),
    ("标签置换检验说「循环性检验通过」，是不是就排除了所有偏倚？",
     "不是。它只证明管线不会在「无信息标签」下凭空造出 margin（零分布围绕 0）。"
     "docs/c26_label_permutation.md 明说它「不证明没有生物学偏倚」，那是度匹配种子零模型、"
     "发表量配对零模型与 PubCount 控制的工作，也不授权 margin 的大小。"),
    ("功能层「不能仲裁」，那能不能反过来说网络先验在功能上没用？",
     "不能。三个打分器都≈0.5 意味着这批功能数据没有分辨力：既不能证明先验有效，也不能证明它无效。"
     "「不能仲裁」是「数据不足以裁决」，不是「裁决结果是无效」。要回答功能价值需要新的实验设计。"),
    ("任务 12 说 24/24 臂 margin 为正、中位 +0.1236，为什么还算「正式 H1 未达成」？",
     "两个原因：一是预注册 H1 规则不是「多数臂为正」而是「24 臂区间全排除 0」；"
     "二是 c30 记录的正式判定逐字写「The H1 verdict is not met on a functional answer key」，"
     "且该正 margin 被归因为传播效应（必需基因成模块，ρ=−0.59）。"
     "⚠️ 图 7 的标题仍残留旧文案「the H1 verdict is met」，与全稿及 c30 docs 冲突，读图时以本稿为准。"),
    ("H2 到底关了没有？",
     "关了，而且是在把判据写死之后跑的：预注册 v2 §9 冻结了面板、模型、统计量、零分布与判定规则"
     "（git 提交 69f1baa 早于结果提交），然后一次跑完：11 张网络，类项的偏 F = 4.129，"
     "置换 p = 0.0870（10,000 次，种子 20261203）。按事先写下的判定规则，结论是「H2 不支持："
     "此面板上检不出类效应」。这里要说清两件事：一是不支持 ≠ 证明没有来源效应——原始中位里蛋白类"
     "确实比另两类高约 6 个百分点，只是它过不了调整后的检验；二是不再收网——"
     "同类网络只增加「来源变异」不增加「独立重复」（p 从 6 张的 0.117 只推到 0.082），"
     "再收也不会把 p 推过线。"),
    ("第 9、18 项当时为什么没做完，是不是方法不行？",
     "都不是方法问题，而且现在都做完了。第 9 项 NetMix2 当时卡在 Gurobi 学术许可：本机免费许可对含双线性项的"
     "MIQCP 约 500 变量即被拒，缩到 700 节点的 trimmed 兜底实测也不可行，全面板需 WLS 许可；"
     "但它是不进论文的探索性对照臂，已有 HotNet2 一臂兜底。"
     "第 18 项曾有「本机零凭据、现成第五目录为 0」的数据获取阻塞（ICGC 接口假阳性、CIViC 410、"
     "cBioPortal 404、COSMIC/OncoKB 需凭证）；12-02 已改走仓库内现成的 ClinGen 目录"
     "（84 基因，与四份目录最大 Jaccard 0.138，独立）完成一次探索性 H4 检验，"
     "但这是 Optional B-side 的探索族、功效低、未关闭，不能写成「预注册的第五份独立目录已验证」。"),
    ("「同层随机 81.7%」和 96.6% 为什么同时出现？哪个对？",
     "两个都对，但口径不同：81.7% 是 c24_summary.tsv 里 q2_th-0.5_st4_random 的 24 臂均值，"
     "96.6% 是同一批臂 q2_th-0.5_st4_random_median 的中位数；c24 文档表用中位，"
     "report_1118_facts 用均值。本稿在任务 2 与 E 组第 5 问里并列标明「均值/中位」，"
     "不再把 81.7% 当作唯一口径。同理 ρ=−0.77 无法复现，本稿用 c30 记录的 ρ=−0.59。"),
    ("图 10 上的柱高和正文的 0.5783 不完全一样，谁对？",
     "两者都对，但口径不同：图 10 用全表 4,800 行按打分器取中位数（双残差 0.5861），"
     "正文用「24 臂臂级中位」（0.5783）。全稿正文统一用臂级中位口径；读图时以图注为准。"
     "这类「同一句话两套数」的差异，本稿在任务 7 里已标注。"),
]


# ---------------------------------------------------------------------------
# Per-task explanatory additions.  The original why/data/method/result/
# conclusion strings are left byte-for-byte intact; these keys only ADD
# explanation, never change a number or a verdict.
#   ask     - what question this item is really answering (in plain language)
#   terms   - [(term, definition)] concepts a reader must know for this item
#   reading - how the numbers lead to the conclusion (the missing inference)
#   caveat  - what must NOT be claimed from this item
# ---------------------------------------------------------------------------
EXTRAS_A = {
    1: dict(
        ask="答辩第 7 题追问：主结果会不会是「挑了个好切分」挑出来的？换 10×10 这类设计，"
            "结论会不会翻？如果换个折数就变，预注册的 H1 就不可信。",
        terms=[
            ("六种设计", "5×10 / 5×20 / 5×40 / 10×10 / 10×20 / 20×10，即「折数 × 重复数」的组合；"
                      "5×40 是预注册冻结的主设计，其余只作敏感性分析。"),
            ("为什么能严格比较", "预注册 5×40 的前 10 个 repeat 与旧 10-repeat 文件逐字节相同，"
                          "所以六种设计跑在同一批分数 dump 上，差异只来自切分本身。"),
            ("「区间排除 0 的臂数」", "每个臂的 95% 基因簇 bootstrap 区间整个在 0 一侧的臂数，"
                             "是比「margin 为正」更严的判定。"),
        ],
        reading="六种设计的中位 ΔAUROC 挤在 +0.0803～+0.0839（极差不到 0.004），"
                "每种都是 23/24 臂为正、20/24 通过区间，区间宽度相对差 ≤ 2.3%——"
                "说明换折数/重复数几乎不动结论。更关键的是 5×40 是「看数据之前」冻结的，"
                "不是事后从六种里挑最好的，所以不存在「挑设计」的空间。"
                "10 折唯一的变化是重复间标准差略大（0.030 对 0.019），属于折数变多、每折样本变少的正常现象，"
                "不是结论翻转。",
        caveat="这只证明「结论对切分设计不敏感」，不证明区间构造本身没问题——"
               "最保守的基因簇 bootstrap 口径下仍是 20/24，这一点在总结论里保留。",
    ),
    2: dict(
        ask="答辩问「网络先验在功能层面有没有增量」。要回答它，得先判断「功能任务」够不够格"
            "当网络先验与度基线之间的裁判；同时已发布的 DepMap 三向表里「度基线 69.2%」看起来"
            "像是在说度很强，这张表的读法必须纠正。详见第二节 E 组第 4、5、6 问。",
        terms=[
            ("「增量」在此题的含义", "就是主端点 ΔAUROC = AUROC(先验) − AUROC(度)，只是把答案键从"
                            "「人策展的驱动目录」换成「CRISPR 实测的必需基因」。"),
            ("「功能任务」", "DepMap 的必需基因判别：CERES < 阈值且在该细胞系有表达（log2(TPM+1)>1）。"
                       "它不是文献清单，理论上能当中立裁判。"),
            ("「候选池」", "每折的 held-out 阴性（中位约 753 个基因）。本题所有 AUROC 都是"
                     "「在这个池内把必需基因排在池内其他基因前面」的能力，不是全基因组预测。"),
            ("「这张表」", "11-18 答辩发布的 F3b「DepMap validation three ways」三向表，"
                     "K=30 时先验 5.8% / 度 69.2% / 随机 3.1%，格子里的数是「p<0.05 的细胞系占比」。"),
            ("「仲裁」的判据", "要能仲裁，至少得有一个打分器把必需基因与其余基因分开（AUROC 显著≠0.5），"
                        "且先验与度有方向一致、可分辨的差异；全员≈0.5 且符号不一致 = 数据无分辨力 = 不能仲裁。"),
            ("度正交残差", "把先验分数对 log1p(度) 做 OLS 取残差，看「扣掉度还剩什么」。"),
        ],
        reading="先验 0.50075、度 0.49477、残差 0.50034 三个数全部贴 0.5（AUROC 0.5 = 随机），"
                "先验的 24 臂范围 0.495–0.507、度 0.477–0.508、残差 0.494–0.507；"
                "高于 0.5 的臂数 14/9/14，符号都不一致，换 −0.8、−0.3 阈值同向。"
                "既然没有任何打分器具备分辨力，「先验 − 度」的差值就只是噪声，裁决没有对象——"
                "这才是「功能任务不能仲裁」的推理链，而不是「先验输了」。"
                "至于 69.2%：把候选按度分 5 层后发现最高度层本身就装了绝大部分必需基因，"
                "度的 top-30 几乎全来自这一层；同层随机挑 30 个的富集率是 81.7%（24 臂均值）/ "
                "96.6%（中位），度自己 92.3%/99.9%，先验 52.5%/50.2%。"
                "所以 69.2% 主要是「样本来自哪一层」的组成效应，不是「挑中了必需基因」。",
        table=dict(
            caption="表：同一批 24 臂上的三种读法。前两行的随机对照分别是全池随机与随机排序，"
                    "第三行是同层随机；第三行两个数依次为 24 臂均值 / 中位。",
            headers=["读法", "先验", "度基线", "随机对照"],
            rows=[
                ["F3b 全池 top-30 富集率（p<0.05 细胞系占比）", "5.8%", "69.2%", "3.1%（全池随机）"],
                ["候选池内基因级 AUROC（CERES<−0.5）", "0.5007", "0.4948", "0.500（随机）"],
                ["最高度层内富集率（c24, K=30）", "52.5% / 50.2%", "92.3% / 99.9%", "81.7% / 96.6%（同层随机）"],
            ],
            widths=[6.2, 3.0, 3.2, 4.0],
        ),
        caveat="「不能仲裁」是「这批功能数据没有能力回答」，不是「网络先验在功能上没用」；"
               "既不能拿它证明先验有效，也不能证明它无效。另外 69.2% 是 F3b 全池表的数，"
               "不是同一张表的层内格；它高是因为度的 top-30 几乎全落在最高层，"
               "而同层随机本身就有 81.7%/96.6% 的富集率。",
    ),
    3: dict(
        ask="答辩第 1、8 题的正面回答：突变证据和网络证据到底哪个更根本？"
            "但直接比会掉进循环论证——突变分与目录同源。所以必须把「有重叠 / 无重叠」两种宇宙"
            "分开跑，看突变分的领先是不是只靠共享同一批基因。详见第二节 E 组第 1、2、3 问。",
        terms=[
            ("突变分（两种口径）", "cohorts = 该基因在多少个队列被判为驱动（广度）；"
                          "samples = 各队列携带突变的样本数之和（深度）。它是 IntOGen 2024 自带的"
                          "静态每基因量，非 IntOGen 驱动基因恒为 0。"),
            ("循环论证", "打分器用的信息与评估它的答案键来自同一份目录，等于把目录读一遍，高分不含新信息。"),
            ("「有重叠」= 全宇宙", "测试基因原样保留，IntOGen 驱动基因在内；NCG 阳性里约 65% 是 IntOGen 驱动。"),
            ("「无重叠」= minus_intogen 宇宙", "把 intogen2024 标签的 633 个基因从测试宇宙整体剔除，"
                                    "只留 NCG-known 中 IntOGen 没有的那部分阳性（245 个，34.6%）；"
                                    "每折阳性数从 81–139 降到 13–62。"),
            ("NCG-known", "708 个高置信驱动基因、由 275 篇文献人工策展，策展流程独立于 IntOGen，"
                       "但与 IntOGen 重叠 463 个（65.4%，Jaccard 0.527；docs 记 0.522 为早期口径），"
                       "统计上并不独立。"),
            ("组合增益（不是增量）", "「先验 + 突变分」按秩相加，0.882 比单用突变多 +0.045，"
                            "是两种证据的互补增益，不是主端点 ΔAUROC。"),
        ],
        reading="全宇宙里突变分 0.838 领先，看似「突变更强」；但 minus_intogen 后它掉到 0.512（接近随机），"
                "而先验仍有 0.693——突变分只在 IntOGen 驱动基因上非零；剔除 633 个标签基因后，"
                "证据表里还有 392 个驱动基因不在标签内，其中一部分仍在测试宇宙里、保留非零分，"
                "所以不是全 0 并列，AUROC 掉到 0.512。"
                "领先来自「与目录重叠」，不是独立突变信号更强；剔除后网络先验反而恢复了对目录阳性的排序。"
                "两者相加 0.882 最高、6/6 网络高于先验，说明两源互补，但互补不等于「网络捕捉了生物学」："
                "25b 里先验对「反复突变」的区分 0.553 反而低于发表量 0.568。",
        table=dict(
            caption="表：两个测试宇宙上的 6 网络中位 AUROC（同一批折与测试基因）。"
                    "samples 口径与 cohorts 几乎相同：全宇宙 0.8365、minus_intogen 0.5117。",
            headers=["测试宇宙", "先验", "度", "突变分（cohorts）", "先验+突变分", "每折阳性数"],
            rows=[
                ["全宇宙（有重叠）", "0.7477", "0.6562", "0.8375", "0.8822", "81–139"],
                ["minus_intogen（无重叠）", "0.6926", "0.5798", "0.5118", "0.6984", "13–62"],
            ],
            widths=[4.0, 2.2, 2.0, 3.0, 2.6, 2.6],
        ),
        caveat="不能由此声称「网络捕捉了反复突变的生物学信号」，也不能把 NCG 说成统计独立的第五份证据。"
               "minus_intogen 属探索族（amendment 4），不动预注册端点；"
               "「目录是策展产物」这一本体论结论还需任务 9 的独立突变证据支持。",
    ),
    4: dict(
        ask="终极泄漏检验：如果整套打分管线本身会在「无信息标签」下凭空造出 margin，"
            "那前面所有正增量都不可信。做法是把标签随机置换后重跑整条管线，看 margin 会不会消失。",
        terms=[
            ("标签置换", "在每个 (repeat, fold) 内把标签在基因间随机打乱，阳性数与基因集完全不变，"
                     "再用置换后的标签重新决定种子、重新打分、再用置换后的测试标签评估。"),
            ("零分布 / 经验 p", "每臂 20 次置换得到的 margin 分布；观测值落在其 2.5%–97.5% 之外才算显著。"
                        "因为只做 20 次，经验 p 是 1/20 的倍数。"),
            ("intogen_temporal_new", "2020→2024 新增的 152 个驱动基因，是四份目录里最新、最弱的一份。"),
        ],
        reading="24 个臂的零假设均值在 −0.0028～+0.0106 之间、围绕 0，说明管线在随机标签下不制造 margin；"
                "观测 margin 有 19/24 臂超出 95% 零区间，说明正结果是「标签里有信息」而不是机器的产物。"
                "剩下 5 个例外全是 intogen_temporal_new（经验 p 0.10–0.75），与论文既有解释"
                "「最新目录那一格最弱」一致，属于同一现象而非新异常。",
        caveat="这只排除「机器制造 margin」，不证明没有生物学偏倚（那是度匹配种子零模型、"
               "发表量配对零模型的任务），也不授权 margin 的大小；"
               "零分布 SD 最大到 0.0348，所以 +0.01 本身不构成证据。",
    ),
    5: dict(
        ask="答辩第 7、9 题的延伸：先验的优势会不会只是「网络的度分布」带来的？"
            "保度重连零模型专门回答这个；再换第二个学习器，确认结论不是 RWR 特有的。",
        terms=[
            ("保度重连", "随机交换边但精确保持每个基因的度不变（20 次重连后最大度差 0），只打乱「谁连谁」。"),
            ("第二个 learner", "邻近度打分器 = −到最近训练种子的最短路径距离，局部、贪心、无重启。"),
            ("效应量 z", "(观测 − 零均值) / 零标准差，衡量观测比重连零分布高多少；"
                      "与已发布 w5_p_values.tsv 的 standard-error z（约大 √n 倍）不是一回事。"),
        ],
        reading="24/24 臂 z 为正、中位 +10.16，即每个臂的观测都比「度相同但连线随机」的网络高一大截，"
                "所以增量来自连线的形状而非度序列。最反直觉的一点：在邻近度打分器自身 margin 为负的臂，"
                "重连后更负，差值仍为正——z 量的是「比零分布高多少」，不是「观测是否为正」"
                "（例：intact × intogen2024 观测 −0.0824、零均值 −0.1242、z=+10.40）。"
                "换第二个 learner 结论不变，说明不依赖主打分器。",
        caveat="这回答「是不是度序列」，不回答「是不是标签/可见度偏倚」；"
               "那是任务 4、7 与 PubCount 控制的工作，两类零模型不能互相替代。",
    ),
    6: dict(
        ask="把笼统的「拓扑贡献」拆开：是不是随便一个拓扑量都能赢度？"
            "如果不是，究竟是哪一族在起作用，扩散的额外复杂度值不值。",
        terms=[
            ("betweenness", "经过该基因的最短路径占比，经典的「中介中心性」；大网络用 100 个采样源近似。"),
            ("1 跳 / 2 跳种子计数", "与基因相邻 / 两跳之内的训练种子个数，随折变化（种子变它就变）。"),
            ("扩散先验", "即主端点的 RWR 先验，与上述三者在同一协议、同一折、同一区间下比较。"),
        ],
        reading="betweenness −0.0098（仅 7/24 臂为正）说明「泛拓扑中心性」不赢度；"
                "1 跳 +0.0732、2 跳 +0.0584、扩散 +0.0809 都为正，说明真正起作用的是"
                "「离种子多近」这一族。扩散只比最朴素的 1 跳多 0.0077，说明扩散的额外复杂度收益很小。"
                "⚠️ 这个差值在仓库里有 0.0077 / +0.008 / +0.0186 三种记载（口径不同），"
                "本稿沿用说明稿的 0.0077，读时不要与 amendments 的 +0.0186 混用。",
        caveat="「起作用的是 proximity 家族」是经验归纳，不等于因果机制；"
               "betweenness 用的是近似算法，不应把 −0.0098 当作精确值。",
    ),
    7: dict(
        ask="把先验的增量再拆一层：扣掉度、扣掉「被研究得多（发表量）」之后，"
            "网络自己还剩多少信息？原 H6（写度/可见度正交化的 RWR）本是个「修复式主张」，"
            "其触发条件在 11-05 的 hub-capped 测试中没成立，所以重新定位成一个可检验的分解问题。",
        terms=[
            ("原 H6", "属「原第二篇方向 H1–H7」这套编号，不是预注册三条 H1/H2/H3；"
                   "触发条件是「砍掉 hub 后 RWR 优势消失」，实测度惩罚游走反而更大（+0.0979），未触发。"),
            ("发表量 / 可见度", "log10(PubMed 论文数+1)，单独 AUROC 0.8072，是最强单预测因子，"
                        "与度相关 r=0.520，共同原因是「被研究得多」。"),
            ("双正交残差", "同时把 log1p(度) 与 log10(发表量+1) 从先验分数中回归掉后的 OLS 残差（0.5783）。"),
            ("自写模型", "逻辑回归：度+发表量 ± 网络分数，看加入网络后 AUROC 是否提高。"),
            ("「折叠」", "即 fold（交叉验证的一折）；4800 = 24 臂 × 200 折。"),
        ],
        reading="发表量单独 0.8072 > 先验 0.7051，先确认可见度是主驱动；把两者都回归掉后残差仍 0.5783、"
                "20/24 臂高于随机（0.5），且自写模型加入网络分数后 23/24 臂提高——两条独立路径都说明"
                "「网络确有一点既不是度也不是发表量的信息」。但 0.5783 只比 0.5 高一点，"
                "且与可见度高度重叠，所以是「有一点、不大」，不是「贡献很大」。",
        caveat="⚠️ 图 10 用全表 4800 行取中位数（双残差 0.5861），本稿正文用臂级中位（0.5783），"
               "两者口径不同但都对，不要当成矛盾。此分析属探索族，不改变 H1 判定。",
    ),
    8: dict(
        ask="公平性检验：原来的 GNN 对照臂其实不是 GraphSAGE，"
            "若拿一个弱 GNN 当靶子，「RWR 比 GNN 强」就不公平。补一个真 GraphSAGE 再看。",
        terms=[
            ("Node2Vec（p=q=1）", "等价于 DeepWalk 的一阶无监督游走嵌入；旧 GNN 臂其实是它，不是图神经网络。"),
            ("真 GraphSAGE", "两层、均值聚合、可学习 self/neighbour 参数、身份嵌入表（基因图无节点特征），"
                        "折内监督训练（向种子质心吸引、远离训练阴性）。"),
            ("读出规则", "基因嵌入与训练阳性平均嵌入（质心）的余弦，与旧臂完全一致，保证可比。"),
            ("「臂级近似」", "GraphSAGE 每臂 10 折，RWR 是已发布的 200 折，粒度不同，只是臂级近似比较。"),
        ],
        reading="扩散 +0.0809（23/24）> Node2Vec +0.0283（19/24）> 真 GraphSAGE +0.0049（13/24）："
                "在无节点特征的基因图上，这个均值聚合 GNN 只比度基线高一点点。"
                "补了更强的对手后扩散仍最强，所以「方法比较」的结论不变，而且对扩散更不利"
                "（对手变强了、差距反而更说明结论稳）——不是「挑软柿子」。",
        caveat="10 折 vs 200 折是臂级近似，不是逐折配对；真 GraphSAGE 用的是折内监督目标"
               "（向训练阳性质心吸引、远离训练阴性），测试折不参与；"
               "仓库里没有「监督版会退化成记忆」的记录，不能据此下这个结论。",
    ),
    9: dict(
        ask="HotNet2 是肿瘤文献里的标准「路径/突变扩散」方法，必须正面对照；"
            "同时它用的是与标签完全独立的 TCGA 体细胞突变，正好用来检验"
            "「目录到底是不是策展产物」——这是任务 3 循环的独立佐证。",
        terms=[
            ("MC3 TCGA MAF", "TCGA 的体细胞突变清单，本项目解析成 19,687 个基因的突变热图；"
                        "关键是它与四份策展目录独立。"),
            ("HotNet2 打分", "解析成 SNV 格式 → 建影响矩阵与置换网络 → 跑显著子网络 → "
                       "用「基因所属最佳子网络热度」给基因打分。"),
            ("NetMix2 / Gurobi", "走本地 FDR、PPR 核、相似度图到整数规划；约束含双线性项（MIQCP），"
                          "本机免费许可下约 500 变量即被拒，700 节点 trimmed 方案实测不可行。"),
            ("「第 9 项保持开放」", "指 NetMix2 全面板对照尚未完成，原因是许可不是方法；"
                            "它不进论文，已有 HotNet2 一臂兜底。"),
        ],
        reading="Reactome 四标签上 HotNet2 的 AUROC 0.5343/0.4848/0.4849/0.5476 全部低于度基线，"
                "margin −0.1460～−0.0513；而同一臂的网络先验是 +0.110。"
                "也就是说：一份与标签独立的突变证据恢复不出目录阳性，而共享策展语境的网络先验能——"
                "这支持「驱动目录是策展产物，而非独立生物学证据的集合」。",
        caveat="HotNet2 只跑 1 张网络、20 次置换（论文为 100），不足以作为全面板对照；"
               "NetMix2 结果表 c37_netmix2.tsv 为空、卡在 Gurobi 学术许可，"
               "且实测确认 trimmed-network 兜底在免费许可下不可行（双线性 MIQCP，约 500 变量即被拒）。"
               "所以这是方向性佐证，不是定论；第 9 项仍开放，但不进论文、不占用报告时间。",
    ),
    10: dict(
        ask="原 H7（属第二篇方向编号）：如果不同打分器挑的是同一批基因，"
            "那「用哪个方法」就只是形式问题。直接量 top-100 清单的重合度即可判定。",
        terms=[
            ("top-100 / Jaccard", "每个打分器排名前 100 的基因；Jaccard = 交集 / 并集，0 完全不重合、1 完全相同。"),
            ("六个打分器", "先验、度、betweenness、1 跳、2 跳、邻近度，在同一折、同一重复上比。"),
            ("并集 / 独有基因", "六份清单合起来去重后的规模 / 只被某一个方法挑中的基因数。"),
        ],
        reading="两两 Jaccard 中位 0.053–0.471（最像的先验 vs 1 跳也才 0.471）、"
                "六者共同基因中位仅 2 个、并集约 317（单一清单的 3.2 倍）："
                "六个方法挑的几乎是六份不同的清单。所以「方法选择」会实质改变下游候选，"
                "不是形式问题，H7 成立。",
        caveat="重合度是「top-K 清单」的性质，不是「分数」的性质；"
               "⚠️ 计划里列的是 RWR/closeness/betweenness/2-hop/HotNet2/自写模型，"
               "实际执行换成上列六种（closeness 因 256 次 BFS 太贵未入表），读时以结果表为准。",
    ),
    11: dict(
        ask="答辩第 5 题：基因层面那点增量，是不是只是排序里的一点微差、没有生物学含义？"
            "如果先验挑的候选集中落在驱动基因真正所在的通路上，增量就有可读的生物学解释。",
        terms=[
            ("驱动通路", "IntOGen 2024 驱动基因在 q<0.05 下富集的 257 条通路"
                     "（Reactome 注释里共 4,294 条含 ≥5 基因的通路）。"),
            ("「命中」哪一列", "本稿 97.4 / 63.7 / 6.7 用的是 c32_pathway_picks.tsv 的 "
                       "n_driver_pathways_hit（命中的驱动通路数），不是同名表里 n_enriched_pathways 那一列。"),
            ("通路零假设", "把 top-100 挑选在测试基因间随机重排，检验命中数是不是随机撞上的。"),
        ],
        reading="先验 top-100 平均命中 97.4 条驱动通路、度 63.7 条、随机仅 6.7 条，"
                "且先验在 18/24 臂高于度：先验挑的候选确实更集中在驱动基因所在的通路上。"
                "这给「基因层 +0.08」一个生物学读法——不是排序尾部的微差。",
        caveat="⚠️ 通路注释来自 Reactome，所以 Reactome 那一臂与注释同源、需谨慎；"
               "另 docs 表里「the enriched pathways」是另一列（数值可达几百），不要与「命中驱动通路数」混用。",
    ),
    12: dict(
        ask="回答答辩第 1、7 题：换一份完全独立的功能目录（CRISPR 必需基因）当答案键，"
            "主结论的边界在哪？注意它与任务 2 是两个不同端点，不是同一问题的重复。",
        terms=[
            ("第五份目录 / 功能答案键", "把「在至少 1%/5%/10%/20% 的 1,361 个细胞系中必需」的基因"
                              "当成第五份标签，整套协议（网络、折、度基线、端点）原样重跑。"),
            ("两个功能端点不同", "Control 24（任务 2）问「已选出的候选是否富集必需基因」（候选池内基因级 AUROC）；"
                        "本题问「以目录为种子能否预测必需基因」（同协议 ΔAUROC + H1 判定）。"),
            ("传播效应 / 度比 / ρ", "必需基因在网络里成模块，从种子扩散过去就能命中；"
                          "阳性集合度比衡量有多像模块，margin 与它的 Spearman ρ=−0.59。"),
        ],
        reading="24/24 臂 margin 为正、中位 +0.1236，看似比主端点还强；但按预注册 H1 规则"
                "（24 臂的 95% 区间全部排除 0）正式判定是「功能答案键上 H1 未达成」——"
                "方向一致不等于达标。机制上 ρ=−0.59 说明 margin 随阳性集合的模块性走，"
                "是种子邻域的传播，不是「网络发现了功能」。",
        caveat="⚠️ 图 7 标题仍残留旧文案「the H1 verdict is met」，与 c30 docs 及本稿冲突，以本稿为准。"
               "另 24/24 为正与任务 2 的「三者贴随机」不矛盾：端点不同。"
               "c30 表内无 95% 区间列、且标注为探索族，「H1 未达成」是套用预注册规则的解释性写法，"
               "不是 c30 表内可直接复核的统计输出；ρ=−0.77 无法复现，本稿用 c30 的 −0.59。",
    ),
}


EXTRAS_B = {
    13: dict(
        ask="答辩第 2、3 题的落地：我们只能说「网络本身做不到预测」，"
            "但老师会追问「那它到底能用来干什么」。要把「网络只作导航」写成可执行方案。",
        terms=[("§M", "论文 research_report_draft 里的方法章节，本项成果写入此处。"),
               ("度与发表量配对对照", "网络筛出的候选天然偏向 hub 与高发文基因，"
                            "所以任何候选都必须配一个「度相同、发表量相同」的对照，否则验证的是热度不是重要性。"),
               ("等位基因特异网络", "方案里列出的前置条件：若要谈因果，需要等位基因层面的网络，"
                          "当前项目没有，故列为未来条件。")],
        reading="把第 2–4 项结论（功能层无分辨力、突变分靠重叠、置换零分布围绕 0）"
                "转成四条可操作规则：候选生成、配对对照、扰动验证判据、前置条件，"
                "落成 docs/protocol_network_to_experiment.md（11.6 KB）并写入论文 §M。",
        caveat="这是「怎么写实验方案」，不是「已经做了实验」；第 16 项扰动实验明确不做。",
    ),
    14: dict(
        ask="答辩第 6 题：能不能用于临床？项目没有临床结局数据，必须主动划出边界而不是含糊带过。",
        terms=[("§M.2", "论文里「临床使用边界」小节。"),
               ("三条规则", "① 网络只作导航、不作临床证据；② 必须配对度与发表量；③ 必须报告覆盖度。")],
        reading="没有临床结局数据 → 不能外推到临床决策，因此把三条边界固化并同步讲稿与材料说明，"
                "明确回答「不能作为临床证据」。",
        caveat="这不等于「网络在临床上无效」，只说明本项目的数据不足以支持临床主张。",
    ),
    15: dict(
        ask="Boutros 2014 指出的正解：要真正比较两个方法，应隐藏候选与答案、"
            "由事先不知方法的专家组排序。评估可行性后决定是否做。",
        terms=[("盲测专家挑战", "外部专家组在不知道方法身份的条件下对候选排序，"
                        "是方法比较的金标准，但需要项目组之外的资源。")],
        reading="需要外部专家组，本机无法执行；只把可计算侧的盲测协议写进论文限制与未来工作。",
        caveat="明确「不做」；不把推断说成验证。",
    ),
    16: dict(
        ask="因果证据需要编辑种子集、或做候选基因的敲除/救援实验。",
        terms=[("扰动实验", "wet-lab：敲除/救援或种子集编辑，用来给「网络指路」提供因果验证。")],
        reading="需要湿实验或合作方，本机无法执行；把扰动验证判据写入论文限制与未来工作。",
        caveat="明确「不做」；与论文「网络只作导航」的定位一致。",
    ),
    17: dict(
        ask="H2（预注册三条假设之一：贡献是否不随网络来源而变）原记为「不可检验」——"
            "6 张网络的来源类别与尺寸/覆盖度共线，最小可达 p 就有 0.1173。"
            "扩到 11 张、规模匹配的网络后，把它从「不可检验」变成一个有数值的开放问题。",
        terms=[
            ("H2", "预假设：网络贡献对来源（蛋白 / RNA / 文献策展）不敏感。判定必须是「已量化、未关闭」。"),
            ("11 张网络", "原 6 张 + STRING full400/full900、RNA d150k/d250k + 按 FunMap 规模截取的 BioGRID；"
                     "按 item17 口径分蛋白 4 / RNA 3 / 策展 4。"
                     "⚠️ 与预注册的 3/1/2 分类不同，H2 面板按 item17 重新归类，读时别混。"),
            ("Kruskal-Wallis / 共线", "三类来源的残差是否来自同一分布的非参数检验；"
                            "「原始 p = 调整后 p」说明类别与尺度共线，回归取残差分离不出类别效应。"),
            ("类别中位残差", "蛋白 +0.0253、RNA +0.0029、策展 −0.0283（按 provenance 显式取值）。"),
        ],
        reading="11 张网络 p=0.0750，仍过不了 0.05；尺寸+覆盖度解释 32.5% 方差；"
                "「原始=调整后」正是共线的信号——只要每一类都落在自己的尺度上，"
                "按尺寸回归就动不了 p。再收同类网络只把 p 从 0.117（6 张）推到 0.082，没有过线，"
                "因为新增的是「来源变异」而不是「独立重复」。所以这是功效缺口，不是设计缺口。",
        caveat="⚠️ 后续已按预注册 v2 §9 跑完正式检验（F=4.129，置换 p=0.0870）："
               "结论是「H2 不支持（此面板上检不出类效应）」，既不能写「H2 成立」也不能写「尚未检验」。缺的是一次预注册的调整后检验"
               "（面板已等规模），不是更多网络。另图册页标题「H2 收口」与全稿红线冲突，以本稿为准。",
    ),
    18: dict(
        ask="原 H4（第二篇方向编号）：四份目录是不是四份独立证据？"
            "12-02 已用仓库内现成的 ClinGen 目录（零下载）做了一次探索性检验，"
            "但这一项仍「未关闭」，下面讲清做到了什么、还差什么。",
        terms=[
            ("第五份独立目录", "由与 IntOGen/Open Targets 不同机制策展的驱动基因清单，用来检验"
                       "「四份目录不等于四份独立证据」在更多目录上是否仍成立。"),
            ("ClinGen（路径 A）", "仓库内现成的临床基因-疾病有效性人工策展目录，84 个基因；"
                          "与四份目录最大 Jaccard 0.138（门槛 <0.5），是合格的不同机制目录，不需下载。"),
            ("Jaccard 独立性门槛", "两份目录的交集/并集；项目自设 <0.5 才算独立。"
                          "ClinGen 0.138 通过，NCG 0.522 被判不独立，DepMap 属功能答案键、不是驱动目录。"),
            ("label 主效应 / 难度轴", "方差分解里「由目录不同造成的臂间差异」占比（24 臂 34.78%）；"
                          "难度回归用一个「这份目录有多好排」的数值就能解释其中约 97.8%，"
                          "所以四份目录更像一个难度轴，而不是四份独立证据。"),
            ("Optional B-side / 探索族", "ClinGen 在预注册里是可选的 B 面标签，不是预注册的第五份驱动目录；"
                          "本次全部结果另存 item18_* 并登记为 amendment 4 探索族，不改 24 臂端点。"),
        ],
        reading="12-02 用 v40 引擎重跑 6 个 clingen 臂（中位 ΔAUROC +0.1049，全为正），"
                "拼出 24+6=30 臂 combined 表；加入 ClinGen 后 label 主效应从 34.78% 降到 24.20%（−10.58 pp），"
                "交互项升到 61.20%；难度回归里 rwr_auroc 解释 label factor 的比例从 97.8% 微升到 98.2%"
                "（F 检验 p 0.382→0.794，更难拒绝「一个难度轴」）。"
                "也就是说：加一份不同机制的目录，没有推翻「四份目录约等于一个策展维度」的既有读法。",
        caveat="⚠️ 禁止写成「四份独立证据」「H4 已证伪/已证实」「第五份目录已验证」「第 18 项已完成」。"
               "ClinGen 只有 84 个基因、功效低，且是 Optional B-side，不是预注册的第五份驱动目录；"
               "本次是探索性 H4 检验，项仍未关闭。若要更严格的正式检验，需按路径 B 手动下载 "
               "CGC/Bailey 补充表（需 COSMIC 账号），或在预注册 v2 里明确新增目录后重跑。",
    ),
    19: dict(
        ask="把时间切分从「两代目录」细化到逐年，回答「网络对手工策展的新基因还有没有用」；"
            "但 IntOGen 没有 2021/2022 发布，逐年做不了，改做四代迁移矩阵。",
        terms=[
            ("四代 IntOGen", "2019-11-12 / 2020-02-01 / 2023-05-31 / 2024-09-20 四个发布。"),
            ("36 格", "4 代取严格时间先后配成 6 对 (训练年, 测试年) × 6 张网络 = 36。"),
            ("种子 = 训练年、测试阳性 = 新增", "种子取训练年已知的驱动基因；"
                                 "测试阳性取测试年发布里「训练年没有」的新增基因，每格 10 次种子 bootstrap。"),
            ("衰减「约一半」", "从最短间隔 +0.0984 到最长间隔 +0.0376，量级约减半，但非严格单调。"),
        ],
        reading="35/36 格为正，说明网络对「此后新增」的驱动基因仍有预测力；"
                "margin 大体随策展年龄衰减（0.22 年 +0.0984 → 4.6/4.9 年 +0.0376/+0.0482），"
                "唯一非正是 reactome 2023→2024（−0.0005，该网络对最新目录覆盖最弱）。"
                "2019→2020 只隔 0.22 年（约 80 天），算连续性检查而不是衰减步。",
        caveat="「约一半」是量级描述、非严格单调；新阳性少，所以每格只做 10 次 bootstrap。",
    ),
    20: dict(
        ask="交付动作：把第 1–14 项的新结果写进论文草稿并发给 TA，避免「结果做了但没进论文」。",
        terms=[("F.26–F.34", "论文里的事实条目编号，对应本轮新增的 Control 结果；"
                       "与任务号、Control 号、图号都是不同体系。")],
        reading="更新正文、补充材料与图表后重出 docs/research_report_draft.pdf（12-04，81 页），"
                "包含 Control 24–33 与 F.26–F.34 的新结果。",
        caveat="完成的是「写进论文」，不等于论文已发表或已通过评审。",
    ),
    21: dict(
        ask="归档：release zip 要包含新表，README 与发布协议要更新 commit 与状态。",
        terms=[("v1.0-rc16", "当前发布候选版本；manifest 记每个文件的 SHA-256 校验和。"),
               ("三个 zip", "results 53.6 MB / source 272.6 MB / splits 142.1 MB。"),
               ("API 对本机 403", "Zenodo 上传接口拒绝本机（HTTP 403 禁止访问），"
                          "所以上传是浏览器手动步骤，不是内容或脚本问题。")],
        reading="用 scripts/build_zenodo_release.py --tag v1.0-rc16 重建三个 zip 与 manifest，"
                "SHA-256 已生成，归档内容完成。",
        caveat="Zenodo 上传与 v1.0 DOI 回填仍未完成（DOI 处 TO CONFIRM / pending），"
               "是浏览器步骤，不是内容问题。",
    ),
    22: dict(
        ask="我们声称「可复现」，必须自己从零验证一次，而不是只声明。",
        terms=[("干净机器复现", "全新虚拟环境（Python 3.11）+ pip install -e .，"
                       "只用三个 release zip 重算，不依赖开发机残留。"),
               ("952 个 ground-truth 量", "从结果表重算出的可核对数值集合。"),
               ("verify_claims.py", "自动核对「手稿里的数字 == 结果表」的脚本，281 PASS / 0 FAIL。")],
        reading="281 PASS / 0 FAIL 说明手稿数字与结果表逐一对得上；"
                "「可复现」自证通过。缺 30 个网络描述统计是因为 zip 不含处理后的网络、"
                "需从原始下载重建，缺口已记在 docs/reproduction_log.md。",
        caveat="「281 PASS」核对的是「文稿数字 vs 结果表」，不等于「第三方独立重跑实验」；"
               "30 个网络统计缺是已记录的归档缺口。",
    ),
    23: dict(
        ask="预注册的承诺：把新增分析族、确证端点与修正登记进 v2 并上传 Zenodo。",
        terms=[("预注册 v2", "docs/pre_registration_v2.md，明确「不改预注册端点、判定规则、网络/标签面板、"
                       "学习器与 CV 设计」，只登记探索系分析与修正。"),
               ("确认族 / 探索族", "确认族是 H1 判定所倚；探索族报区间但永不改变 H1 判定。")],
        reading="v2 草稿完成（10.7 KB，11-29），内容层面的登记已做完。",
        caveat="未完成的是「浏览器上传 Zenodo」（API 403），不是内容；"
               "v2 仍是 draft、需提交后才成为正式版本。",
    ),
}

# 补充检查（种子覆盖率敏感性）的解释性补充
SUPP_EXTRA = dict(
    ask="实际标签总会有遗漏，需检查种子集不完整时主结论是否稳健。",
    terms=[("种子覆盖率", "随机保留 50%/70%/90%/100% 的训练折阳性作为种子，其余丢掉。"),
           ("相对损失", "相对「完整种子」时 margin 的下降百分比；50% 种子时中位 11.65%、最差臂 29.19%。")],
    reading="覆盖越低成本越大但可控：50% 种子中位损失 11.65%、仅 1/24 臂转负；"
            "70% 时 5.9%、90% 时 1.89%。说明结论对种子遗漏稳健。",
    caveat="这是稳健性检查，不是「标签可以随便漏」的授权；50% 时最差臂仍损失近三成。",
)

EXTRAS = {**EXTRAS_A, **EXTRAS_B}


# ---------------------------------------------------------------------------
# The four analyses added after the 12-2 discussion with the supervisor:
# the perturbation, the positive controls, the pathway level (a bubble plot
# and a pathway map) and the gene level (the "new genes" question).
# Every number comes from a released table; the sources are named inline.
# ---------------------------------------------------------------------------
SUPPLEMENT = [
    dict(
        num=1,
        title="扰动：种子扰动（Control 14）与网络节点扰动（新实验）",
        ask="「扰动信号是什么？如果把输入或者网络本身动一动，结论会不会塌？」",
        why="12-2 讨论要求把「扰动」讲清楚。本项目此前的扰动只有种子扰动（Control 14），"
            "网络本身从未被动过；而老师明确问了「你们的扰动是什么」「网络的动态变化」。",
        data="24 臂的种子集；6 张网络；4 份目录；发布好的 40×5 切分与锁定学习器（RWR，α=0.5）。",
        method="（i）种子扰动：每个臂随机保留 100% / 90% / 70% / 50% 的训练折种子，"
               "同一锁定学习器、同一测试折重跑整条管线（Control 14）。"
               "（ii）网络扰动（新实验）：从地图里删掉度最高的前 1% / 5% / 10% 节点，"
               "另删一组同规模随机节点作对照；种子与测试基因永不删除，因此学习器的输入与评估集不变；"
               "端点（margin）在同一张被扰动的图上重算。缩减设计：3 张网络（funmap 蛋白 / "
               "rna_coexp RNA / reactome 策展）× 2 份目录 × 50 折。",
        result="种子扰动：保留 100% 时中位 margin +0.0809；90% 时 +0.0781（中位损失 1.9%）；"
               "70% 时 +0.0726（5.9%）；50% 时 +0.0673（11.7%），24 臂中 18 个损失超过 10%。"
               "损失与该臂的种子数负相关（Spearman ρ=−0.51，三个探索性相关做 Benjamini-Hochberg "
               "校正后 q=0.017），但与该臂的基因级分数噪声无关（ρ=+0.26，q=0.214，阴性结果）。"
               "网络扰动：删掉度最高的前 10% 节点后，中位 margin 从 +0.081 升到 +0.091"
               "（每臂 −0.008～+0.016）；同规模删随机节点，中位几乎不动（+0.084，每臂 −0.002～+0.005）。"
               "拆开看：先验的 AUROC 基本不动（0.649→0.655），度基线的 AUROC 反而下降（0.582→0.574）；"
               "先验排序与原排序的 Spearman 相关 0.95–0.999，前 100 名重合 0.74–0.98。",
        reading="两个扰动给出同一个答案：网络信号不是靠几个 hub 或几个种子撑起来的。"
                "种子少一半，margin 只掉约一成；删掉前 10% 的 hub，margin 反而略升——"
                "因为被删掉的正是度基线自己的优势来源（这解释了机制，也解释了为什么删 hub 后"
                "top-100 的名单变化最大：0.74–0.91，而删随机节点几乎不变：0.96–0.98）。"
                "阴性结果也要写出来：基因级噪声不能预测哪个手臂会掉得多，成本由种子数决定。",
        conclusion="扰动层面的结论稳健，并给出了机制：在网络变稀疏、种子变少时，先验的信号依然存在。",
        caveat="网络扰动是缩减设计（3/6 网络、2/4 目录、10/40 重复），属探索族（amendment 4），"
               "不动预注册端点；删节点会改变度基线本身，所以端点必须在同一张被扰动的图上重算，"
               "否则会把「基线变弱」误读成「先验变强」。",
        figs="图 16（figures/post_defence/16_perturbation.png）、"
            "图 21（figures/post_defence/21_node_perturbation.png）；"
            "结果表 results/tables/seed_perturbation_summary.tsv、"
            "node_perturbation_summary.tsv；记录 docs/seed_perturbation.md、docs/node_perturbation.md",
    ),
    dict(
        num=2,
        title="阳性对照：管线能不能复现已发表的结论",
        ask="「分析方案本身对不对？有没有复现前人已经发表的东西？」",
        why="12-2 讨论明确要求阳性对照：重分析若复现不出已知结论，说明方案或实现有问题，"
            "后面的新结论也就不可信。",
        data="已发布的 DepMap 三向表（K=1% / 30 / 100）；24 臂的 margin；"
             "6 张网络的规模与它们实际含有的目录阳性数。",
        method="（i）用发布好的管线重算 K=30 的三向表，与 11-18 发表的数值逐项比；"
               "（ii）把 24 臂的 margin 与该网络实际含有的目录阳性数作 Spearman 相关"
               "（文献里的定性预期是「增益随网络覆盖度/规模增长」）。",
        result="（i）先验 5.8%、度 69.2%、随机 3.1%：重算得到 5.83%、69.23%、3.11%，"
               "与发表值最多差 0.03 个百分点。"
               "（ii）margin 与网络里实际含有的目录阳性数正相关（Spearman ρ=+0.69，校正后 q=0.0005，24 臂）。",
        reading="阳性对照有两个作用：管线确实复现了已发表的数字（协议与实现没有问题），"
                "也复现了文献里的定性规律（覆盖度越大，增益越大）。"
                "但要如实说明：面板 B 的两个轴都随网络变化，所以这是「复现预期」，"
                "不是把规模效应与覆盖度效应分开。",
        conclusion="分析方案本身可以信任，后面所有的新结论都建立在一条可信的管线上。",
        caveat="面板 A 复现的是本项目自己发布的表（一致性检查，不是外部团队的独立复现）；"
               "面板 B 的相关不能把规模效应与覆盖度效应分开，不能写成「规模导致增益」。",
        figs="图 17（figures/post_defence/17_positive_control.png）；"
            "结果表 results/tables/depmap_three_way.tsv、results_stats.tsv、"
            "label_network_overlap.tsv",
    ),
    dict(
        num=3,
        title="通路层面：气泡图与通路图",
        ask="「单个通路层面的结果长什么样？通路层面应该出气泡图和通路图。」",
        why="任务 11 只给了一个总数（先验 97.4 / 度 63.7 / 随机 6.7 个驱动通路），"
            "读者看不到是哪些通路；12-2 讨论要求把这一层画出来。",
        data="Reactome 的 4,294 条通路（≥5 个基因，限制在 Reactome 网络自身的基因集内）；"
             "24 臂的 top-100 挑选；IntOGen 2024 的目录阳性。",
        method="与任务 11 完全相同的计算（同一 Reactome 文件、同一 HGNC 映射、同一 top-100 挑选、"
               "同一 20 次置换、同一超几何富集检验），只是把结果按通路展开："
               "每条通路在多少个 (repeat, fold) 里显著富集（6 张网络取平均）；"
               "再把通路按 Reactome 的父通路归组，并列出各条通路里的 IntOGen 2024 驱动基因。",
        result="IntOGen 2024 驱动基因富集在 257 条通路上（q<0.05）。先验挑得最稳定的前 12 条"
               "全部落在 ERBB2 / RAS / MAPK 这条线上：SHC1 events in ERBB2 signaling"
               "（先验在 100 折里有 63 折显著，度 37，随机 28）、Signaling by ERBB2 KD Mutants"
               "（60 / 38 / 43）、Signaling by ERBB2 TMD/JMD mutants（60 / 40 / 43）、"
               "Constitutive Signaling by EGFRvIII（51 / 43 / 21）等。"
               "通路图显示这 12 条通路共享同一批驱动基因：ERBB2、EGFR、KRAS、HRAS、NRAS、"
               "BRAF、MAP2K1。",
        reading="通路层面是整个项目里最接近「生物学落地」的一层：先验的前 100 个候选不是撒网，"
                "而是落在驱动基因所在的通路上。它同时解释了为什么总增量不大——"
                "度与先验指向的是同一批通路（同一个 257 条集合的不同子集）。"
                "也要如实说明：个别通路上随机挑选同样富集（BRAF mutants 那条随机 70/100 折），"
                "所以不能逐条读，只能读整体。",
        conclusion="通路层面可以给出具体的生物学落点，不必停在 AUROC；这也是本项目最像"
                    "「下一步实验靶点」的部分。",
        caveat="通路来自 Reactome，Reactome 臂与通路注释同源（另外五条网络不同源）；"
               "通路层面的置换零模型检验的是富集统计量本身，不是通路注释的正确性；"
               "归组用的是 Reactome 的父通路，每组取先验命中最多的那一条成员通路。",
        figs="图 18（figures/post_defence/18_pathway_bubble.png）、"
            "图 19（figures/post_defence/19_pathway_network.png）、"
            "图 9（figures/post_defence/09_pathway.png，总数）；"
            "结果表 results/tables/c32_pathway_detail_summary.tsv、"
            "c32_pathway_driver_members.tsv、c32_pathway_name_map.tsv",
    ),
    dict(
        num=4,
        title="基因层面：「新发现的那一小部分基因」到底有没有",
        ask="「你们新发现的那一小部分基因是什么？值不值得写进报告？」",
        why="12-2 讨论追问了这一点；我们原来的回答是「只是更细致的拆分」，"
            "老师要求给出可以写进报告的东西——哪怕是阴性结果。",
        data="逐基因稳定性图谱：24 臂 × 每张网络的每个基因（先验的百分位排名、排名的重复间"
             "标准差、度、前 1%/5%/10% 命中次数）；四份目录；Reactome 通路。",
        method="图谱给每张网络的每个基因打分，所以先验的百分位排名与度基线的百分位排名"
               "在同一宇宙里可比：先验排进前 1% 的 (基因, 臂) 记录里，有多少是度基线排不到前一半的；"
               "再把跨臂稳定排进前 1% 的基因分成「目录内」与「任何目录都没有」两类，"
               "后者再按符号家族（蛋白酶体、核糖体、组蛋白、泛素等）归类。",
        result="先验排进前 1% 的 1,659 条 (基因, 臂) 记录里，只有 6 条的度基线排名在后一半；"
               "这些基因的度百分位中位数是 0.012（越小越是 hub），也就是说网络先验排在前面的"
               "几乎都是 hub。跨臂稳定排进前 1% 的 239 个基因里，112 个是目录驱动基因，"
               "并且包括几乎所有教科书驱动基因（括号内是「在多少比例的臂里进前 1%」）："
               "SRC 0.94、PTPN11 0.75、CTNNB1 0.75、TP53 0.70、GRB2 0.67、AKT1 0.60、EGFR 0.60、"
               "KRAS 0.55、PTEN 0.50、ERBB2 0.46、BRCA1 0.42、MYC 0.40、SMAD4 0.40、JAK2 0.38、"
               "PIK3CA 0.29。其余 127 个任何目录都没收录的基因，中位度百分位 0.065，"
               "其中 12 个是核心机器（蛋白酶体、核糖体、组蛋白、泛素），其余多为已知核心基因"
               "或与疾病关系未定的基因。",
        reading="这是一个阴性结果，但它是回答老师这个问题所必需的：网络先验没有找到"
                "「hub 基线找不到的新基因」。在基因层面它是对 hub 列表的重新排序，不是另一批基因。"
                "这与全稿其他结论一致（扣掉度与发表量后，网络自身成分只剩 0.5783），"
                "也与通路层面一致（先验与度指向同一批通路）。"
                "所以「新发现」应该写成方法学与机制层面的发现，"
                "而不是再附一份新的候选基因名单。",
        conclusion="基因层面的诚实结论：没有一批新的驱动基因候选。新增的价值在方法"
                    "（严格控泄漏的尺子、7 层泄漏控制、置换与重连零模型）与机制"
                    "（hub 之外的增量很小、但通路层面有明确落点、对扰动稳健）。",
        caveat="排名是网络内的百分位，不是 AUROC，是描述性统计；"
               "不在任何目录里的基因只是「候选」，不是驱动基因，本分析不改变这一点；"
               "这四组分析都在探索族（amendment 4），不动预注册端点。",
        figs="图 20（figures/post_defence/20_new_candidates.png）；"
            "结果表 results/tables/gene_level_increment.tsv、new_candidates.tsv；"
            "记录 docs/gene_level_increment.md",
    ),
    dict(
        num=5,
        title="第五份独立目录：手动下载的 CGC（Cancer Gene Census）",
        ask="「四份目录是不是四份独立证据？」——要回答它，得有一份由不同机制策展的目录。",
        why="ClinGen（84 基因）已经证明这条路线可行，但样本太小；12-3 手动下载了 COSMIC/CGP 的"
            "Cancer Gene Census Tier 1（593 个基因，由体细胞突变证据策展），"
            "作为第二份、也是更接近「驱动基因目录」语义的第五目录。",
        data="CGC Tier 1 的 593 个基因（另存 Tier 1+2 的 770 个作敏感性标签）；"
             "6 张网络；v40 引擎与 5×40 切分。",
        method="用与 ClinGen 完全相同的 A1–A8 流程再跑一遍（脚本参数化：--fifth cgc_tier1）："
               "校验 C3 标签格式 → v40 引擎重跑 6 个臂 → 拼 24+6=30 臂 → 6×6 重合/Jaccard 矩阵 → "
               "同一套方差分解比较 label 主效应 → 标签难度回归看单一难度轴的比例。"
               "CGC 的标签文件用项目统一的 C3 schema（gene/rank/source/release）另存新名，已发布表不动。",
        result="6 个 v40 CGC 臂 ΔAUROC 中位 +0.0934、全部为正；CGC 与四份目录最大 Jaccard 0.467"
               "（低于 0.5 独立性门槛，与最新目录只有 0.081）；label 主效应 34.78%（24 臂）→ "
               "31.35%（CGC 30 臂），−3.43 pp；rwr_auroc 解释 label factor 的比例 97.8%（24 臂）→ "
               "97.9%（CGC 30 臂），F 检验 p 0.382 → 0.544。"
               "与 ClinGen 的结果合起来看：两种不同机制的第五目录，一个把主效应拉低 10.58 pp、"
               "一个拉低 3.43 pp，而「一个共享难度轴」的比例都在 98% 上下。",
        reading="这是本项目对「目录是策展产物」这一结论最直接的一次检验：如果四份目录真的是四份独立证据，"
                "那么换成两种完全不同的策展机制（临床有效性 84 基因 / 体细胞突变证据 593 基因）"
                "后，标签因子的结构应该明显改变——它没有。所以四份目录仍然更像一个策展维度上的四个刻度，"
                "而不是四票。这同时也是「我们的分析方案没有问题」的阳性对照：换任何一份目录，"
                "结论方向都不变。",
        conclusion="第 18 项可以收口：第五份目录已取得、两次探索性 H4 都跑完，结论是"
                    "「加一份不同机制的目录没有推翻一个难度轴」。",
        caveat="两份第五目录在预注册里都不是「预注册的第五份驱动目录」（ClinGen 是 Optional B-side；"
               "CGC 是 12-3 新增的探索族），产出属 amendment 4：不动 24 臂预注册端点、不碰已发布表与 "
               "release/；不能写成「四份独立证据」「H4 已证伪/已证实」或「第五份目录已验证」。"
               "另外 Tier 1+2 的版本与 IntOGen 的 Jaccard 是 0.53，已超过 0.5 门槛，"
               "因此只能作敏感性标签、不能当独立的第五目录。",
        figs="图 22（figures/post_defence/22_label_dimension.png）；"
            "结果表 results/tables/item18_cgc_arms.tsv、"
            "item18_cgc_label_jaccard_matrix.tsv、item18_cgc_variance_decomp_comparison.tsv、"
            "item18_cgc_label_difficulty_coefs.tsv、cgc_census_summary.tsv；"
            "记录 docs/item18_cgc_h4.md",
    ),
    dict(
        num=6,
        title="H2 的调整后检验：先冻结，再跑一次，然后收口",
        ask="「H2 到底关了没有？」——上一版只能说「已量化、未关闭」，因为缺一次事先写死判据的检验。",
        why="Control 38 用 Kruskal-Wallis 在 11 张网上得到 p=0.0750，但 11 张网分三个类几乎没有功效，"
            "而且类别与规模/覆盖度共线；再收同类网络只增加来源变异、不增加独立重复。"
            "所以缺的不是更多网络，而是一次事先把判据写死的调整后检验。",
        data="11 张网络（蛋白 4 / RNA 3 / 策展 4）的每网中位 margin、节点数与目录覆盖度；"
             "结果表 h2_adjusted_test_observations.tsv。",
        method="预注册 v2 第 9 节（2026-12-03 冻结，git 提交 69f1baa 在结果提交之前）："
               "观察量 = 每张网在四份目录上的中位 margin；模型 = margin ~ 1 + log10(n_nodes) + coverage + class（普通最小二乘）；"
               "统计量 = class 项的偏 F（2 df）；零分布 = 把类别标签在 11 张网之间随机置换（类大小保持 4/3/4）、"
               "10,000 次、种子 20261203；p =（1 + #{F_置换 ≥ F_观测}）/（1 + 10,000）；"
               "判定规则事先写死：p < 0.05 判「支持 H2」，p ≥ 0.05 判「不支持 H2」，两种结果都收口、不再收网。",
        result="11 张网上 class 项的偏 F = 4.129，置换 p = 0.0870（10,000 次）→ 按事先写下的规则判为"
               "「H2 不支持（此面板上检不出来源类效应）」。类系数（以蛋白类为参照）：RNA −0.0632、策展 −0.0582；"
               "原始中位数上蛋白类高约 6 个百分点（0.128 vs 0.072 / 0.064），但这一差别没有通过置换检验。"
               "探索性对照（6 张已发布网络）：F = 5.284、p = 0.2191（残差自由度只有 1，只作稳健性注记）。",
        reading="这一节是全稿里唯一一处「先注册、后运行」的检验，所以它的结论强度高于其它探索："
                "不管结果朝哪边，H2 都有了一个按规则产生的数。读法要克制：p = 0.087 是「11 张网、三类、"
                "规模与覆盖度共线」这个面板下的「没检出」，不是「类效应为零」。"
                "同时这也是对项目整体的一个诚实交代：来源类别这条线索到此为止，再投入网络不会提高结论强度。",
        conclusion="第 17 项收口：H2 按预注册判定为「不支持（此面板上未检出）」，并明确不再收网。",
        caveat="11 张网、三个类的功效有限；规模效应与覆盖度效应高度相关、无法分离；"
               "面板不是随机抽样，所以这个 p 是对本面板的置换 p，不是总体陈述。"
               "属探索族（amendment 4）：24 臂预注册端点、已发布表与 release/ 全部未动。",
        figs="图 23（figures/post_defence/23_h2_adjusted_test.png）、"
            "图 13（figures/post_defence/13_h2.png，Control 38 的原图）；"
            "结果表 results/tables/h2_adjusted_test_summary.tsv、"
            "h2_adjusted_test_observations.tsv、h2_permutation_null.tsv；"
            "预注册 docs/pre_registration_v2.md 第 9 节；记录 docs/h2_adjusted_test.md",
    ),
]


def build():
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Cm(21.0)
    sec.page_height = Cm(29.7)
    sec.top_margin = Cm(2.2)
    sec.bottom_margin = Cm(2.0)
    sec.left_margin = Cm(2.2)
    sec.right_margin = Cm(2.2)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(10.5)
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")

    para(doc, "1118 终期答辩后的工作进展汇报", size=19, bold=True,
         align=WD_ALIGN_PARAGRAPH.CENTER, after=2, east="黑体")
    para(doc, "—— 23 项后续任务的数据、方法、结果与结论 + 12-2 讨论后的四项补充分析（截至 2026 年 12 月 2 日）",
         size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER, after=10, color=GREY)
    para(doc, "汇报人：D1 基准项目组", size=10, align=WD_ALIGN_PARAGRAPH.CENTER,
         after=2, color=GREY)
    para(doc, "对应幻灯片：同目录的 post_defence_figures.pptx（共 19 页：前 13 页是答辩用的汇报图，"
         "第 14–19 页是 12-2 讨论后新增的补充图）；本文件为逐项说明稿",
         size=10, align=WD_ALIGN_PARAGRAPH.CENTER, after=2, color=GREY)
    para(doc, "本版为「读者自包含」详细版：新增概念词典、逐项概念铺垫、数字读法、边界与常见追问速查；"
              "所有原有数据与结论口径不变。",
         size=9, align=WD_ALIGN_PARAGRAPH.CENTER, after=2, color=GREY)
    para(doc, "2026-12-02 增补：按与老师的讨论新增四项分析与六张图（第六章）：扰动（种子扰动与"
              "网络节点扰动）、阳性对照、通路层面的气泡图与通路图、基因层面的「新发现」核查。"
              "新增内容不改动前五章的任何原有数字与判定。",
         size=9, align=WD_ALIGN_PARAGRAPH.CENTER, after=14, color=GREY)

    # ---------------- opening ----------------
    heading(doc, "一、总览与阅读说明", size=15, before=4)
    for name, text in READING_GUIDE:
        gloss(doc, name, text)
    para(doc, "11 月 18 日终期答辩后，我们按 23 项后续计划逐项推进。本报告对每一项回答四个问题："
              "为什么做、用了什么数据、采取了什么方法、得到了什么结果；然后给出结论，并明确说明"
              "它解决了什么问题，或者因为什么没有解决。所有数字都来自仓库 results/tables/ 下的结果表"
              "或 docs/ 下的记录，正文末尾的索引表给出每个任务的对应文件，便于逐项复核；本报告不引用未落表的数字。"
              "（本版在原有四问之外，为每一项补充「这一项在问什么」「本题术语」「数字怎么读成结论」「边界」四段解释。）",
         after=7)
    para(doc, "全报告使用同一套判定口径：主指标是 ΔAUROC = 被测打分器的 AUROC − 度基线的 AUROC；"
              "主结果以预注册的 5×40 切分为准，其他切分只作敏感性分析；24 个臂 = 6 张网络 × 4 份目录；"
              "区间为基因簇 bootstrap 区间；显著性以置换零分布或重连零分布为准。"
              "预注册 H1 的判定规则是“24 个臂的 95% 区间全部排除 0”，不是“多数臂的 margin 为正”。",
         after=8)

    para(doc, "图是给审稿人先看的：本稿的图按论文的顺序排（论文图 1 = 研究设计、图 2 = 一个图讲完整个故事、图 8 = 机制图，其余为支撑图），每张图的标题是一句结论、面板有字母、图注给数字与出处；图的清单与排布见 docs/paper_figure_plan.md，逐张核对结果见 docs/figure_audit.md。", after=4)
    para(doc, "与上一版说明稿的三处更正（为满足“所有数据可复核”）：", bold=True, after=3)
    para(doc, "（1）功能层：上一版把“同层随机 81.7%”当作唯一口径，并与 c24 文档表的 96.6% 混用。"
              "经复核，81.7% 是 c24_summary 的 24 臂均值（q2_th-0.5_st4_random=0.8171），"
              "96.6% 是同一批臂的中位数（q2_th-0.5_st4_random_median=0.9663）；两者都可复核，"
              "只是汇总统计量不同。本版并列标明均值/中位，并把 69.2% 的读法改为"
              "“主要是最高度层的组成效应”，不再把 81.7% 当成对不上的旧口径。", after=2)
    para(doc, "（2）DepMap 功能目录：上一版写“H1 在功能答案键上成立”，与 c30 记录的正式判定不符；"
              "本版改为“24/24 臂 margin 为正（中位 +0.1236），但正式 H1 未达成”，并说明机制是传播。",
         after=2)
    para(doc, "（3）DepMap 机制：上一版引用的 ρ=−0.77 无法复现，本版使用 c30 记录的 ρ=−0.59。",
         after=3)
    para(doc, "关于这三处更正的来龙去脉（81.7% 与 96.6% 各是什么口径、为什么两个数都对、"
              "「功能答案键上 H1」为何要改口），见「常见追问速查」章对应条目。",
         size=9.5, color=GREY, after=8)

    # ---------------- glossary ----------------
    heading(doc, "二、概念基础：读者词典", size=15, before=10)
    para(doc, "本章按主题分组定义全稿术语，最后一组（E）逐条详答答辩现场最容易把读者问住的六个问题。"
              "所有定义均出自本仓库 docs/、scripts/ 与 results/tables/ 下的文件，出处汇总见文末"
              "「数据与代码索引」章的第二张表。本章只做解释，不改动任何结果与判定。",
         size=9.5, color=GREY, after=6)
    for group, items in GLOSSARY:
        heading(doc, group, size=12, before=10, after=4)
        for name, definition in items:
            gloss(doc, name, definition)

    # ---------------- numbering / references ----------------
    heading(doc, "三、编号体系与指代速查", size=15, before=14)
    para(doc, "这个项目里同时存在多套编号，混用是阅读本稿最常见的困惑来源。下面先去重，"
              "再给出 21 张图与任务的对应关系（前 13 张是 11-18 答辩用的汇报图，"
              "第 16–21 张是 12-2 讨论后新增的补充图）。",
         size=9.5, color=GREY, after=6)
    for name, text in NUMBERING:
        gloss(doc, name, text)
    heading(doc, "21 张图 ↔ 任务映射", size=12, before=10, after=4)
    table(doc, ["图", "对应任务", "内容"], FIGURE_MAP, [1.8, 2.2, 12.4], size=8.3)

    # ---------------- overview table ----------------
    heading(doc, "四、23 项任务的完成情况", size=15, before=14)
    table(doc, ["#", "任务", "关键数据与结论", "状态"],
          OVERVIEW, [1.0, 4.7, 8.6, 2.3], size=8.3)
    para(doc, "统计：17 项完成（第 21、22 项各有一个已记录的归档缺口）；第 9、17、18 项有进展但未关闭；"
              "第 15、16 项明确不做；第 23 项内容完成，剩下浏览器上传。"
              "其中第 9 项是许可阻塞（Gurobi 免费许可对含双线性项的 MIQCP 不可用，"
              "trimmed 700 节点兜底实测也不可行，需 WLS 学术许可，但该臂不进论文）；"
              "第 18 项已用 ClinGen 零下载路径跑完探索性 H4 检验，仍未关闭。",
         size=9.5, color=GREY, after=4)
    para(doc, "此外，按 12 月 2 日与老师的讨论新增了四项补充分析（第六章）：扰动（种子扰动与"
              "网络节点扰动）、阳性对照、通路层面的气泡图与通路图、基因层面的「新发现」核查。"
              "这四项不改变上表的任何判定，但回答了老师提的四个问题。",
         size=9.5, color=GREY, after=10)

    # ---------------- sections ----------------
    heading(doc, "五、逐项说明", size=15, before=8)
    para(doc, "每一项先说明「这一项在问什么」「本题术语」，再给出原有的四问与结论，"
              "最后补「这些数字怎么读成结论」与「边界」。原有的数据、方法、结果、结论四段文字与口径不变。",
         size=9.5, color=GREY, after=6)
    for s in SECTIONS:
        heading(doc, f"任务 {s['num']}｜{s['title']}", size=12.5, before=11, after=4)
        e = EXTRAS.get(s["num"])
        if e:
            labeled(doc, "【这一项在问什么】", e["ask"])
            if e.get("terms"):
                para(doc, "本题先弄清几个词：", size=9.5, bold=True, color=LABEL, after=2)
                for name, definition in e["terms"]:
                    gloss(doc, name, definition)
        labeled(doc, "【为什么做】", s["why"])
        labeled(doc, "【用了什么数据】", s["data"])
        labeled(doc, "【采取了什么方法】", s["method"])
        labeled(doc, "【得到了什么结果】", s["result"])
        if e:
            labeled(doc, "【这些数字怎么读成结论】", e["reading"])
            if e.get("table"):
                tb = e["table"]
                para(doc, tb["caption"], size=9, color=GREY, after=3)
                table(doc, tb["headers"], tb["rows"], tb["widths"], size=8.0)
                gap = doc.add_paragraph()
                gap.paragraph_format.space_after = Pt(4)
        labeled(doc, "【结论：解决了什么 / 为什么没解决】", s["conclusion"])
        if e:
            labeled(doc, "【边界：不能据此声称什么】", e["caveat"])

    # ---------------- supplementary ----------------
    heading(doc, "补充检查｜种子覆盖率敏感性（Control 34）", size=12.5, before=11, after=4)
    labeled(doc, "【这一项在问什么】", SUPP_EXTRA["ask"])
    para(doc, "本题先弄清几个词：", size=9.5, bold=True, color=LABEL, after=2)
    for name, definition in SUPP_EXTRA["terms"]:
        gloss(doc, name, definition)
    labeled(doc, "【为什么做】",
            "实际标签总会有遗漏；需要检查种子集不完整时，主结论是否稳健。")
    labeled(doc, "【用了什么数据】",
            "24 臂的种子集；随机保留 50%/70%/90%/100% 的种子。")
    labeled(doc, "【采取了什么方法】",
            "对每个覆盖率重算 margin，并报告相对完整种子时的相对损失。")
    labeled(doc, "【得到了什么结果】",
            "50% 种子时中位相对损失 11.65%，最差臂 29.19%，1/24 臂为负；70% 时 5.9%；90% 时 1.89%；100% 时 0。表：c34_protocol_numbers.tsv。")
    labeled(doc, "【这些数字怎么读成结论】", SUPP_EXTRA["reading"])
    labeled(doc, "【结论】",
            "结论对种子覆盖率稳健；即使只保留一半种子，中位损失约一成。")
    labeled(doc, "【边界：不能据此声称什么】", SUPP_EXTRA["caveat"])

    # ---------------- the 12-2 additions ----------------
    heading(doc, "六、按 12-2 讨论补充的六项分析", size=15, before=16)
    para(doc, "（这一章是 12 月 2 日与老师讨论后新增的内容，不是原 23 项任务的一部分。"
              "前四项分别回答老师提的四个问题：扰动是什么、方案本身可不可信、"
              "通路层面长什么样、新发现的那一小部分基因到底是什么；"
              "第五项是随后按同一思路补上的第五份独立目录；第六项是第 17 项 H2 的正式收口。"
              "所有数字同样来自 results/tables/ 与 docs/ 下的文件，可逐项复核。）",
         size=9.5, color=GREY, after=7)
    for it in SUPPLEMENT:
        heading(doc, f"补充 {it['num']}｜{it['title']}", size=12.5, before=11,
                after=4)
        labeled(doc, "【这一项在问什么】", it["ask"])
        labeled(doc, "【为什么做】", it["why"])
        labeled(doc, "【用了什么数据】", it["data"])
        labeled(doc, "【采取了什么方法】", it["method"])
        labeled(doc, "【得到了什么结果】", it["result"])
        labeled(doc, "【这些数字怎么读成结论】", it["reading"])
        labeled(doc, "【结论：解决了什么 / 为什么没解决】", it["conclusion"])
        labeled(doc, "【边界：不能据此声称什么】", it["caveat"])
        labeled(doc, "【对应图与结果表】", it["figs"])

    # ---------------- summary ----------------
    heading(doc, "七、六条总结论", size=15, before=16)
    para(doc, "（下列六条是全文口径的浓缩；每条涉及的概念与推理链，见「概念基础：读者词典」"
              "与「五、逐项说明」对应任务。）", size=9.5, color=GREY, after=6)
    para(doc, "1. H1 成立但有条件：在策展驱动目录上，网络先验相对度基线的中位 ΔAUROC 为 +0.08（23/24 臂为正）；"
              "在 DepMap 功能目录上 24/24 臂 margin 为正、中位 +0.12，但按预注册规则 H1 未达成。"
              "机制是“离种子近/模块传播”，不是网络发现了新生物学。", after=4)
    para(doc, "2. 功能层不能仲裁网络与度：候选池内先验 0.5008、度 0.4948、残差 0.5003，全部贴随机。"
              "已发表的“度 69.2%”主要是最高度层的组成效应：同层随机在 81.7%（24 臂均值）/96.6%（中位）"
              "的细胞系里也显著富集，度自己 92.3%/99.9% 只比这个基线高 10.6/3.3 个百分点；"
              "按基因级排序读，度只有 0.4948。", after=4)
    para(doc, "3. 增量的来源是连线的形状，不是度：保度重连下 24/24 臂 z>0（中位 +10.16）；"
              "但去掉度与发表量后，网络自己的成分只剩 0.5783（20/24 臂高于随机），不大且与可见度重叠。", after=4)
    para(doc, "4. 标签维度：不同方法挑的基因重合度很低（共同基因中位 2 个）；突变分的优势来自与目录重叠，"
              "去掉重叠后独立突变证据不恢复目录阳性（HotNet2 在 Reactome 的四个标签上为 −0.05～−0.22；无许可重实现的 NetMix2 在 24 个臂上中位 −0.032，只有 FunMap 与 RNA 共表达图上强于 hub 基线）——"
              "这说明驱动目录是策展产物，而不是独立生物学证据的集合。", after=4)
    para(doc, "5. 边界：时间迁移有效但大体随策展年龄衰减约一半；最新目录覆盖最弱的网络失效；"
              "临床只能作导航，不能作临床证据。", after=4)
    para(doc, "6. 12-2 讨论后补充的六项（第六章）：扰动上结论稳健——种子少一半 margin 只掉约一成，"
              "删掉度最高的前 10% 节点 margin 反而略升（+0.081→+0.091，因为被删掉的正是度基线自己的"
              "优势来源）；阳性对照上管线把已发表的 DepMap 表复现到 0.03 个百分点以内；"
              "通路层面先验的候选落在 ERBB2 / RAS / MAPK 这些驱动基因所在的通路上；"
              "基因层面则是一个阴性结果——网络先验排在前面的几乎都是 hub（1,659 条前 1% 记录里只有 6 条"
              "是度基线排不到前一半的），没有一批新的驱动基因候选；"
              "第五份目录（手动下载的 CGC Tier 1，593 个基因）把 label 主效应从 34.78% 降到 31.35%，"
              "而「一个共享难度轴」的比例几乎不动（97.8% → 97.9%）；H2 也按事先冻结的判据收口：11 张网上检不出来源类效应（置换 p = 0.0870），不再收网。", after=10)

    # ---------------- unresolved ----------------
    heading(doc, "八、未解决事项、原因与下一步", size=15, before=12)
    table(doc, ["事项", "现状", "原因", "下一步"],
          UNRESOLVED, [3.4, 5.0, 5.2, 3.0], size=8.3)
    para(doc, "一句话：目前没有“方法做不出来”的未解决项；未解决的是第 9 项的 Gurobi 学术许可"
              "（NetMix2 是含双线性项的 MIQCP，本机免费许可约 500 变量即被拒、trimmed 兜底实测也不可行，"
              "需 WLS 许可；该臂不进论文、已有 HotNet2 一臂兜底）、第 17 项的预注册调整后检验、"
              "第 18 项预注册意义上的第五份独立目录（已用 ClinGen 零下载路径完成探索性 H4 检验，"
              "结果属 amendment 4 探索族、功效低，项未关闭）、以及需要浏览器完成的上传（第 21、23 项）。"
              "第 15、16 项需要外部专家与湿实验，已明确不做，并写进论文的限制与未来工作。",
         size=9.5, color=GREY, after=10)

    # ---------------- FAQ ----------------
    heading(doc, "九、常见追问速查", size=15, before=12)
    para(doc, "把读者最容易追问的「凭什么这么说」逐条列出，答案均可回到对应任务与结果表复核。",
         size=9.5, color=GREY, after=6)
    for q, a in FAQ:
        gloss(doc, "问：" + q, a)

    # ---------------- index ----------------
    heading(doc, "十、数据与代码索引", size=15, before=12)
    para(doc, "下表给出每个任务的主要结果表或记录；完整清单在仓库 results/tables/ 与 docs/ 下。"
              "（路径以 d1-benchmark/ 为根。）",
         size=9.5, color=GREY, after=4)
    table(doc, ["任务", "主要结果表 / 记录"], INDEX, [1.6, 14.8], size=8.3)
    heading(doc, "概念出处：每个术语到哪里复核", size=12, before=12, after=4)
    table(doc, ["概念", "出处文件"], CONCEPT_SOURCES, [5.4, 11.0], size=8.0)
    para(doc, "报告生成脚本：scripts/make_progress_report.py；相关核对脚本见 scripts/verify_claims.py "
              "与 scripts/verify_report.py（后者核对的是 docs/research_report_draft.md / .docx，"
              "不是本说明稿）。",
         size=9, color=GREY, after=8)

    # ---------------- footer ----------------
    footer = sec.footer
    fp = footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = fp.add_run("1118 答辩后工作进展（读者自包含详细版）· 2026-12-02 · 第 ")
    cn(r, 8.5, False, GREY)
    add_page_number(fp)
    r = fp.add_run(" 页")
    cn(r, 8.5, False, GREY)

    return doc


def main():
    doc = build()
    for dst in DSTS:
        dst.parent.mkdir(parents=True, exist_ok=True)
        doc.save(str(dst))
        print(f"written: {dst}")


if __name__ == "__main__":
    main()
