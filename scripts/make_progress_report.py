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
        method="在候选池内计算先验、度、度正交残差的基因级 AUROC；把表里的 69.2% 还原为“最高度层内的富集率”，并检查同层随机挑选的富集率。",
        result="阈值 −0.5 时，先验 0.50075、度 0.49477、度正交残差 0.50034，24 臂范围 0.495–0.507，全部贴随机；阈值 −0.8 与 −0.3 同向。最高度层里，度和同层随机挑选都有很高的“显著富集”比例（c24 层内表），所以 69.2% 测的是“样本来自哪一层”，不是“有没有挑中必需基因”。",
        conclusion="功能层内任何打分都不能区分必需基因；功能任务不能仲裁网络与度。已发表表格的读法被纠正：69.2% 是分层富集，不是泛化预测力。",
    ),
    dict(
        num=3,
        title="突变优先 vs 网络优先：优势到底来自哪里（对应汇报图 3）",
        why="如果突变分只是因为用了同一份目录（IntOGen），那就是循环论证。必须把“有重叠”和“无重叠”两种情况分开。",
        data="IntOGen 2024 突变分（cohorts 与 samples 两种口径）、网络先验、度、四份目录；测试答案是 NCG-known（独立于 IntOGen 策展）。",
        method="在同一测试基因与折上比较四种打分器；再做 minus_intogen 宇宙（把 IntOGen 驱动基因从测试宇宙剔除）；最后把先验与突变分相加。",
        result="全宇宙上，突变分中位 0.838（cohorts）/0.837（samples）> 先验 0.748 > 度 0.656；minus_intogen 后，突变分中位 0.512（随机），先验 0.693；两者相加的中位最高（0.882），在 6/6 网络高于先验、4/6 网络高于单用突变（比单用突变中位多 +0.045）。在已知驱动基因内，先验对“反复突变”的区分中位 0.553，低于发表量 0.568。",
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
        title="HotNet2 / NetMix2 对照：标准路径方法能不能赢度（表 c37）",
        why="HotNet2 是肿瘤文献里的标准路径方法，必须正面对照；同时要保证突变证据与标签独立，避免循环。",
        data="MC3 TCGA MAF（19,687 个基因的突变热图）；Reactome 网络；四份目录；HotNet2 上游代码（Python 2 移植到 3）。",
        method="把 MAF 解析成 HotNet2 的 SNV 格式，构建影响矩阵与置换网络，跑显著子网络，用“基因所属最佳子网络热度”打分；同一边界对度基线；20 次置换（论文为 100）。NetMix2 则走本地 FDR、PPR 核、相似度图到整数规划。",
        result="Reactome 四标签 HotNet2 AUROC 0.5343/0.4848/0.4849/0.5476，度 0.6802/0.7032/0.6815/0.5988，margin −0.1460/−0.2184/−0.1965/−0.0513；同一臂网络先验 +0.110（ot_all）。NetMix2 管线通到整数规划，但 Gurobi 免费许可只支持 2,000 个变量，最小的 Reactome 也有 3,953 个节点；需要正式学术许可，结果表 c37_netmix2.tsv 目前为空。",
        conclusion="与标签独立的突变优先策略不恢复目录阳性，而网络先验恢复，支持“目录是策展产物”的定位。但 HotNet2 只有 1 张网络、20 次置换，不足以作为全面板对照；NetMix2 未完成，原因是许可而不是方法。第 9 项保持开放。",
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
        title="通路层面：增量有没有生物学读法（对应汇报图 9）",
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
        title="更多网络与 H2 类效应：从“不可检验”到“已量化”（对应汇报图 13）",
        why="H2 原来记为“不可检验”：同一来源类别的网络行为是否一致？需要更多、规模与覆盖度匹配的网络。",
        data="11 张网络（蛋白 4 / RNA 3 / 策展 4），含按 FunMap 规模截取的 BioGRID。",
        method="把每张网络的 margin 对网络尺寸与覆盖度回归，取残差；Kruskal-Wallis 检验类别效应（原始与调整后）。",
        result="类效应 p=0.0750（原始=调整后，说明类别与尺度共线）；尺寸+覆盖度解释 32.5% 方差；类别中位残差：蛋白 +0.0253、RNA +0.0029、策展 −0.0283。收更多同类网络只把 p 从 0.117（6 张）推到 0.082，没有过线；最终 11 张网络时 p=0.0750。",
        conclusion="H2 已量化、未关闭；再收同类网络救不了它，缺的是预注册的调整后检验（面板已等规模）。原来“不可检验”的问题，现在变成了一个有数值的开放问题。",
    ),
    dict(
        num=18,
        title="更多独立目录：第五份目录为什么还没做成",
        why="原 H4：四份目录是不是四份独立证据？需要第五份、最好是由不同机制策展的目录。",
        data="逐个探测公开来源（两次复查）；评估论文补充材料路线。",
        method="检查每个来源的 API/站点是否可用、是否需要账号；把可下载的论文补充材料列为备选。",
        result="ICGC 的 API 在 12 月 1 日复查时只返回 26 字节的“Redirecting to /index.html”——11 月 26 日记录的 200 是首页，不是接口，属于假阳性；NCG 站点在 11 月 26 日 DNS 不解析（12 月 1 日首页可打开，未复测目录接口）；CIViC 返回 410（gone）；cBioPortal 的具体 study 返回 404；COSMIC 需登录；OncoKB 返回 401、需 token。本机零凭据可直接用的现成第五目录仍为 0。可行替代是 CGC（Sondka 2018, Nat Rev Cancer, PMC6450507）或 Bailey 2018（Cell, 299 个驱动基因）的补充材料，一次下载即可；探测当晚 Europe PMC 返回 503。记录见 docs/item18_extra_catalogues.md（含 12-01 复查）。",
        conclusion="未完成，原因不是方法而是数据获取（账号/站点下线）。下一步：手动下载 CGC 或 Bailey 补充表 → 建第五标签 → 重跑方差分解与 H4。原问题还没有在第五份目录上验证。",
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
        result="docs/research_report_draft.pdf（2026-11-27，1.34 MB），包含 Control 24–33 与 F.26–F.34 的新结果。",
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
    ("2", "功能层复核（Control 24）", "先验 0.5008 / 度 0.4948 / 残差 0.5003；69.2% 是分层富集", "完成"),
    ("3", "突变优先 vs 网络优先（Control 25）", "突变 0.838 > 先验 0.748；去重叠后 0.512 vs 0.693", "完成"),
    ("4", "标签置换审计（Control 26）", "19/24 臂超出 95% 零区间；5 个例外全是时间标签", "完成"),
    ("5", "保度重连完整网格（Control 27）", "24/24 臂 z>0，中位 z=+10.16", "完成"),
    ("6", "拓扑先验套件（Control 28）", "betweenness −0.0098；1 跳 +0.0732；2 跳 +0.0584；扩散 +0.0809", "完成"),
    ("7", "网络贡献分解（Control 33）", "双正交残差 0.5783（20/24 臂）；发表量单独 0.8072", "完成"),
    ("8", "真 GraphSAGE（Control 35）", "GraphSAGE +0.0049；Node2Vec +0.0283；扩散 +0.0809", "完成"),
    ("9", "HotNet2 / NetMix2 对照", "HotNet2 四标签 −0.05～−0.22；NetMix2 卡在 Gurobi 许可", "部分完成，项开放"),
    ("10", "跨方法互补（Control 31）", "Jaccard 0.05–0.47；共同基因中位 2 个", "完成"),
    ("11", "通路层面（Control 32）", "先验 97.4 / 度 63.7 / 随机 6.7 个驱动通路", "完成"),
    ("12", "DepMap 功能目录（Control 30）", "24/24 臂 margin 为正，中位 +0.1236；正式 H1 未达成", "完成（机制为传播）"),
    ("13", "从网络到实验方案", "docs/protocol_network_to_experiment.md，论文 §M", "完成"),
    ("14", "临床使用边界", "§M.2 三条规则", "完成"),
    ("15", "盲测专家挑战", "需外部专家组", "不做"),
    ("16", "扰动实验", "需湿实验", "不做"),
    ("17", "更多网络与 H2（Control 38）", "11 张网络，类效应 p=0.0750", "已量化、未关闭"),
    ("18", "第五份独立目录", "ICGC 接口为假阳性；CGC/Bailey 补充材料可破", "未完成（数据获取）"),
    ("19", "四代时间迁移（Control 36）", "36 格 35 正；效应大体随间隔衰减约一半", "完成"),
    ("20", "论文草稿重出", "research_report_draft.pdf（11-27，1.34 MB）", "完成"),
    ("21", "release 重建", "v1.0-rc16 manifest；三 zip 校验和", "完成（DOI 待上传）"),
    ("22", "干净机器复现", "281 PASS / 0 FAIL；952 个量", "完成（30 个网络统计缺）"),
    ("23", "预注册 v2", "草稿完成；上传待浏览器", "草稿完成、上传待办"),
]

UNRESOLVED = [
    ("第 9 项 NetMix2 全面板", "管线通到整数规划；c37_netmix2.tsv 为空",
     "Gurobi 免费许可 2,000 变量，最小网络 3,953 节点；学术许可需申请",
     "申请许可后跑全面板；或按预注册的 trimmed-network 方案"),
    ("第 17 项 H2 正式检验", "已量化：p=0.0750",
     "正式检验要预注册；再收同类网络只增加来源变异，不增加独立重复",
     "在 11 张面板上冻结预注册，做调整后检验"),
    ("第 18 项 第五份目录", "现成可用的第五目录 0 个",
     "ICGC 接口为假阳性、NCG 站点当时不可用、CIViC 410、cBioPortal 具体 study 404、COSMIC/OncoKB 需凭证",
     "手动下载 CGC 或 Bailey 补充表，建第五标签"),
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
    para(doc, "—— 23 项后续任务的数据、方法、结果与结论（截至 2026 年 12 月 1 日）",
         size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER, after=10, color=GREY)
    para(doc, "汇报人：D1 基准项目组", size=10, align=WD_ALIGN_PARAGRAPH.CENTER,
         after=2, color=GREY)
    para(doc, "对应幻灯片：同目录的 post_defence_figures.pptx（共 13 页）；本文件为逐项说明稿",
         size=10, align=WD_ALIGN_PARAGRAPH.CENTER, after=14, color=GREY)

    # ---------------- opening ----------------
    heading(doc, "一、总览与阅读说明", size=15, before=4)
    para(doc, "11 月 18 日终期答辩后，我们按 23 项后续计划逐项推进。本报告对每一项回答四个问题："
              "为什么做、用了什么数据、采取了什么方法、得到了什么结果；然后给出结论，并明确说明"
              "它解决了什么问题，或者因为什么没有解决。所有数字都来自仓库 results/tables/ 下的结果表"
              "或 docs/ 下的记录，正文末尾的索引表给出每个任务的对应文件，便于逐项复核；本报告不引用未落表的数字。",
         after=7)
    para(doc, "全报告使用同一套判定口径：主指标是 ΔAUROC = 被测打分器的 AUROC − 度基线的 AUROC；"
              "主结果以预注册的 5×40 切分为准，其他切分只作敏感性分析；24 个臂 = 6 张网络 × 4 份目录；"
              "区间为基因簇 bootstrap 区间；显著性以置换零分布或重连零分布为准。"
              "预注册 H1 的判定规则是“24 个臂的 95% 区间全部排除 0”，不是“多数臂的 margin 为正”。",
         after=8)

    para(doc, "与上一版说明稿的三处更正（为满足“所有数据可复核”）：", bold=True, after=3)
    para(doc, "（1）功能层：上一版引用的“同层随机 81.7%”无法在结果表中定位，本版删去，改用 c24 的"
              "基因级 AUROC 与层内富集表作结论。", after=2)
    para(doc, "（2）DepMap 功能目录：上一版写“H1 在功能答案键上成立”，与 c30 记录的正式判定不符；"
              "本版改为“24/24 臂 margin 为正（中位 +0.1236），但正式 H1 未达成”，并说明机制是传播。",
         after=2)
    para(doc, "（3）DepMap 机制：上一版引用的 ρ=−0.77 无法复现，本版使用 c30 记录的 ρ=−0.59。",
         after=8)

    heading(doc, "二、23 项任务的完成情况", size=13, before=6, after=5)
    table(doc, ["#", "任务", "关键数据与结论", "状态"],
          OVERVIEW, [1.0, 4.7, 8.6, 2.3], size=8.3)
    para(doc, "统计：17 项完成（第 21、22 项各有一个已记录的归档缺口）；第 9、17、18 项有进展但未关闭；"
              "第 15、16 项明确不做；第 23 项内容完成，剩下浏览器上传。",
         size=9.5, color=GREY, after=10)

    # ---------------- sections ----------------
    heading(doc, "三、逐项说明", size=15, before=8)
    for s in SECTIONS:
        heading(doc, f"任务 {s['num']}｜{s['title']}", size=12.5, before=11, after=4)
        labeled(doc, "【为什么做】", s["why"])
        labeled(doc, "【用了什么数据】", s["data"])
        labeled(doc, "【采取了什么方法】", s["method"])
        labeled(doc, "【得到了什么结果】", s["result"])
        labeled(doc, "【结论：解决了什么 / 为什么没解决】", s["conclusion"])

    # ---------------- supplementary ----------------
    heading(doc, "补充检查｜种子覆盖率敏感性（Control 34）", size=12.5, before=11, after=4)
    labeled(doc, "【为什么做】",
            "实际标签总会有遗漏；需要检查种子集不完整时，主结论是否稳健。")
    labeled(doc, "【用了什么数据】",
            "24 臂的种子集；随机保留 50%/70%/90%/100% 的种子。")
    labeled(doc, "【采取了什么方法】",
            "对每个覆盖率重算 margin，并报告相对完整种子时的相对损失。")
    labeled(doc, "【得到了什么结果】",
            "50% 种子时中位相对损失 11.65%，最差臂 29.19%，1/24 臂为负；70% 时 5.9%；90% 时 1.89%；100% 时 0。表：c34_protocol_numbers.tsv。")
    labeled(doc, "【结论】",
            "结论对种子覆盖率稳健；即使只保留一半种子，中位损失约一成。")

    # ---------------- summary ----------------
    heading(doc, "四、五条总结论", size=15, before=16)
    para(doc, "1. H1 成立但有条件：在策展驱动目录上，网络先验相对度基线的中位 ΔAUROC 为 +0.08（23/24 臂为正）；"
              "在 DepMap 功能目录上 24/24 臂 margin 为正、中位 +0.12，但按预注册规则 H1 未达成。"
              "机制是“离种子近/模块传播”，不是网络发现了新生物学。", after=4)
    para(doc, "2. 功能层不能仲裁网络与度：候选池内先验 0.5008、度 0.4948、残差 0.5003，全部贴随机。"
              "已发表的“度 69.2%”是最高度层内的富集率，测的是层，不是预测力。", after=4)
    para(doc, "3. 增量的来源是连线的形状，不是度：保度重连下 24/24 臂 z>0（中位 +10.16）；"
              "但去掉度与发表量后，网络自己的成分只剩 0.5783（20/24 臂高于随机），不大且与可见度重叠。", after=4)
    para(doc, "4. 标签维度：不同方法挑的基因重合度很低（共同基因中位 2 个）；突变分的优势来自与目录重叠，"
              "去掉重叠后独立突变证据不恢复目录阳性（HotNet2 在 Reactome 的四个标签上为 −0.05～−0.22）——"
              "这说明驱动目录是策展产物，而不是独立生物学证据的集合。", after=4)
    para(doc, "5. 边界：时间迁移有效但大体随策展年龄衰减约一半；最新目录覆盖最弱的网络失效；"
              "临床只能作导航，不能作临床证据。", after=10)

    # ---------------- unresolved ----------------
    heading(doc, "五、未解决事项、原因与下一步", size=15, before=12)
    table(doc, ["事项", "现状", "原因", "下一步"],
          UNRESOLVED, [3.4, 5.0, 5.2, 3.0], size=8.3)
    para(doc, "一句话：目前没有“方法做不出来”的未解决项；未解决的都是数据获取或许可（第 9、18 项）、"
              "预注册的调整后检验（第 17 项）、以及需要浏览器完成的上传（第 21、23 项）。"
              "第 15、16 项需要外部专家与湿实验，已明确不做，并写进论文的限制与未来工作。",
         size=9.5, color=GREY, after=10)

    # ---------------- index ----------------
    heading(doc, "六、数据与代码索引", size=15, before=12)
    para(doc, "下表给出每个任务的主要结果表或记录；完整清单在仓库 results/tables/ 与 docs/ 下。",
         size=9.5, color=GREY, after=4)
    table(doc, ["任务", "主要结果表 / 记录"], INDEX, [1.6, 14.8], size=8.3)
    para(doc, "报告生成脚本：scripts/make_progress_report.py；相关核对脚本见 scripts/verify_claims.py "
              "与 scripts/verify_report.py。",
         size=9, color=GREY, after=8)

    # ---------------- footer ----------------
    footer = sec.footer
    fp = footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = fp.add_run("1118 答辩后工作进展 · 2026-12-01 · 第 ")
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
