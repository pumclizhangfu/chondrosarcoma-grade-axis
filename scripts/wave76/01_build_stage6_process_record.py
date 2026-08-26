#!/usr/bin/env python3
"""Build the Chinese Stage-6 paper-creation process record and compile it with LaTeX."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "release/wave76_stage6_process_summary"
RESULTS = ROOT / "results/wave76_stage6_process_summary"
REPORT = ROOT / "reports/193_wave76_stage6_process_summary.md"
STATE = ROOT / "results/wave75_stage5_finalize/wave75_pipeline_state.json"
TECTONIC = Path("/Applications/ChatGPT.app/Contents/Resources/plugins/openai-bundled/plugins/latex/bin/tectonic")
DATE_CN = "2026年8月26日"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


PROCESS_RECORD = r"""# 常规型中央性软骨肉瘤公共数据研究：文章创建过程记录

**论文题目：** Cross-platform and single-cell dissection identifies a proliferation-dominant grade axis in conventional central chondrosarcoma  
**记录版本：** Wave76 / Stage 6  
**记录日期：** 2026年8月26日  
**当前状态：** 科学分析、稿件构建、最终完整性核验和期刊中立投稿包均已完成；尚未选择目标期刊，作者与基金等行政信息仍待填写。

## 1. 执行摘要

本项目从“骨与软组织肿瘤方向还能选择什么病种”开始，最终确定常规型中央性软骨肉瘤，并把问题收敛为：能否在患者级、跨平台和单细胞层面识别与组织学分级相关的可重复转录轴，同时严格区分生物学收敛、预测性能、因果机制和临床可用性。

研究采用纯公共数据和门控式分析。核心工作包括完整的113种机器学习流程、200次匹配标签置换、一次性外部评价、单细胞患者感知定位、空间转录组审计、虚拟敲除和调控网络、真实扰动、网络药理/网络毒理、功能药理基因组、甲基化与CNV、MR与共定位、生存分析，以及多轮外部深度研究审阅。最终没有把所有分析机械堆入主叙事，而是将稿件重构为“增殖主导的分级轴”，并将大量阴性或不可评估结果作为证据上限保留。

最终科学结论是：存在一个跨平台可检测、主要定位于P7样增殖型恶性细胞的分级转录轴；但复杂机器学习未证明优于PCA5+Ridge，外部判别能力中等且固定阈值灵敏度低，空间、可迁移扰动、药物和人类遗传升级总体不支持。因此本文适合作为机制定位和证据分层研究，而不是临床诊断工具、独立预后标志物或治疗靶点论文。

## 2. 最终交付物

| 类别 | 最终交付物 | 状态 |
|---|---|---|
| 主稿 | Clean和double-blind Markdown/DOCX；合并投稿稿 | 完成 |
| 行政文件 | Title Page、作者行动清单、质量清单 | 占位符待作者填写 |
| 表与图注 | 主表、六张主图图注、补充材料 | 完成 |
| 主图 | 6张主图、30个面板；PDF和TIFF | Wave74冻结，完成 |
| 补充图 | S1–S24合并PDF | 完成 |
| 完整性 | 51篇参考文献、62个引用语境、26项中心主张、78项跨文件数字合同 | 全部通过 |
| 投稿包 | Wave75期刊中立ZIP | 32/32质控通过 |
| 过程记录 | 本Markdown、LaTeX和PDF | Wave76完成 |

主要交付入口为 `release/wave75_stage5_journal_neutral_v3.zip`。其SHA256为 `fab4b305e2cc63dcd74b279f6494acba54bb2872c730892144a5066b2d4968a6`。旧Wave72包已明确标记为被Wave75取代，不应投稿。

## 3. 起点、病种选择与研究问题收敛

用户已有骨肉瘤、骨转移、尤文肉瘤和脊索瘤研究经历，并提出：“参考第二篇来做，你觉得哪个病种最合适呢？……还有别的合适的吗”。结合公共数据可得性、未被充分整合的多组学资源和骨肿瘤专业契合度，项目选择常规型中央性软骨肉瘤。

随后用户给出工作量目标：“由于是纯生信分析，我想尽量往上堆积工作量，比如单细胞、空间转录、机器学习、虚拟敲除、网络毒理学、孟德尔随机化、过表达，能加的都加上。”这一要求决定了项目的广度，但也带来范围膨胀风险。为避免把分析数量误当作证据质量，后续采用Gate式冻结、预注册、一次性外部评价和证据等级裁决。

用户进一步明确：“机器学习我想加那种113种的，而不是简单几个。”因此开发阶段不是比较少数算法，而是完整运行113个预注册工作流，同时嵌套选择、保留全部失败记录并设置PCA5+Ridge简约基线。

## 4. 分阶段创建过程

### 4.1 数据与角色冻结

各公共队列在查看终点前分配不重叠角色：GSE184118用于患者感知单细胞发现与定位；E-MTAB-7264用于bulk开发；GSE299759用于一次性外部评价；GSE280135/CHROME用于同患者跨组学比较；其他队列和平台用于第三队列、空间、扰动、药理、CNV和遗传证据审计。这样避免外部队列反向参与建模，也避免重复患者被包装成额外独立验证。

### 4.2 113工作流与开发阶段

113/113个工作流和100/100个外层测试折完成。11,300次外层workflow fit中11,249次成功，失败集中于小内层分区中的非正则AIC stepwise模型并被完整记录。嵌套113选择过程AUROC为0.7783，PCA5+Ridge为0.7557；差值0.0226的条件bootstrap 95%CI为−0.0362至0.0875，Brier亦未改善。由此严格执行冻结裁决：保留PCA5+Ridge作为主模型，113流程用于展示搜索空间和稳健性，不能宣称复杂模型优于简约模型。

200次完整标签置换中没有一次达到观察到的嵌套AUROC，校正经验P=0.005，支持“存在非随机分级信息”，但不支持“113流程取得临床级优势”。

### 4.3 一次性外部评价

用户明确授权解封GSE299759外部表达矩阵后，冻结模型在47例G2/G3肿瘤中进行一次性评价。AUROC为0.6954（95%CI 0.5287–0.8467），AUPRC为0.6378，Brier为0.2158。冻结阈值下灵敏度仅0.2778、特异度0.8966。

用户随后直接质疑：“0.695是不是挺低的了。这真的是有用吗”。这一问题促使稿件不再把0.695包装成强验证，而是把它界定为“保留中等程度跨平台排序信息”，同时在摘要、结果和讨论中保留低灵敏度与宽区间，禁止临床部署表述。

### 4.4 单细胞定位与增殖核心

冻结30基因模型在GSE184118中30/30覆盖。患者是唯一生物学重复，细胞仅用于定位。模型分数主要集中于cycling/P7状态；30个模型基因中12个进入P7 top-50，BH FDR为2.71×10^-23。该12基因集合形成Core12。

患者级方向在细胞数平衡抽样中稳定，但严格患者级分级检验受6位患者限制。bulk去重叠细胞周期调整使分级效应衰减63.0%–65.5%；去除P7-high细胞后，单细胞model30/core12对比衰减87.4%/96.1%。因此中心解释从“新恶性谱系程序”修正为“患者间比例可变的增殖状态主导大部分分级信号”。

用户还注意到30基因UMAP“绿色占绝大多数”，并追问其含义。经核对，原viridis中绿色代表接近中心值而非高表达。用户选择以0为中心的蓝—白—红发散色标，降低读者把绿色误解为阳性的风险。这是一次由视觉质疑触发的统计语义澄清。

### 4.5 调控、虚拟敲除与功能延伸

FOXM1和MYC通过外部ChIP先验与患者感知GRN门，FOXM1为优先计算候选。但逐患者虚拟敲除未通过预注册的跨患者支持门，故不能声称获得稳健上游因果调控因子。CellOracle和scTenifoldKnk均被限定为in silico网络扰动，不等于真实CRISPR、敲低或过表达。

CAL-78 CRISPR中Core12有7/12稳健依赖、5/12强依赖，PLK1效应最强；该结果仅支持单模型有丝分裂依赖收敛。Enasidenib响应显示细胞背景交互，不能外推为通用药物逆转。患者复现LIANA提供通讯候选，但不等同于物理互作或因果配体活性。

### 4.6 空间、真实扰动、药物和遗传升级

空间GeoMx去重叠增殖方向仅1/4病例为正，不能作为空间复现。疾病匹配真实扰动的预注册主终点为0/7，活性闭环为0/4。药物跨平台Tier 1/2均为0。MR没有FDR阳性结果，0/20共定位通过。第三队列Core12单调趋势未复现且G3仅2例。GSE320217甲基化衍生CNV的主比较P=0.516，只保留为补充性、非确认性背景。

这些阴性结果没有被删除，而是共同确定文章的证据上限：本文不能升级为可迁移驱动机制、可部署诊断、广泛药物敏感性或人类遗传因果证据。

### 4.7 跨组学与生存证据

44个完全同患者RNA—CHROME配对中，model30与CHROME风险分数Spearman rho=0.325，置换P=0.033，44/44 leave-one-patient-out估计均为正；但bootstrap区间接近跨0，grade和IDH调整后P=0.341。该结果被表述为同患者正交组学的轻度收敛，不是独立甲基化验证。

开发队列中Core12与总生存相关，HR/SD=2.08（95%CI 1.19–3.61；12个死亡），但没有外部结局验证或充分多变量独立性，因此仅作为探索性临床相关性。

### 4.8 写作、外审与JTM标准升级

首轮稿件完成后，内部多角色审阅给出Major Revision。此后多次整理材料交给ChatGPT深度研究进行独立方法学和图形审阅，并形成至少6份外审/复审交接包。用户明确纠正目标：“我的目标期刊并不是JBO，而是JTM，所以要求要更加的严格。”从此稿件按照更严格的转化医学证据边界、可重复性和图形标准整改，而非沿用JBO定位。

外审一度认为稿件分析过多但论点分散。用户提出：“未达到我的预期，能怎么挑选一点阳性证据吗。”据此形成Wave65阳性核心重构：标题、摘要和六张主图优先呈现非随机分级信息、P7/Core12、模块保存、跨组学收敛和状态分解；第三队列、空间、扰动、药物、MR/CNV阴性结果仍保留，但不再占据主视觉中心。

### 4.9 图形生产与视觉纠偏

用户反复要求：“所有的图、配色都需要参考既往发表的文章，不要自己新创”，并多次指出具体面板“太丑”“不够高级”“字被挡住”“点和线太多”“两张都是气泡图太单调”。这些反馈触发了逐面板published-prototype lock、170×225 mm版面统一、字体嵌入与越界检查、颜色语义审计和六图视觉系统统一。

用户并非只评价审美，还持续审查信息层级：拒绝把难看的校准图放入主图；质疑Figure 3只有三个面板、Figure 5工作量不足、Figure 6某些面板过挤；要求阳性结果进入主图；要求删除Targeted spatial audit descriptive n等画布级副标题；要求缺失结果找回或重跑，不允许使用provisional标记。

最终Figure 2中“No demonstrated gain over PCA5+Ridge”等两行大段结论从画布删除，完整数字仍保留在Results和图注。新版Figure 2保持五个科学面板、统计值、配色和图形语法不变，只做显示层清理。六张主图在Wave74冻结。

### 4.10 最终完整性与投稿包

Wave71 Stage 4.5从头复核51/51篇参考文献、62/62个引用语境、26/26项中心主张、21/21个机器可读数字源组和78/78项跨文件数字合同；6张主图和24张补充图引用均有效；7种AI研究失败模式无硬失败。稿件SHA256保持为 `a6b55ebae95eb491478c675686455abcb1ffb98f8a50520a1731b387b5e70564`。

Figure 2显示层更新后，Wave74再次证明主稿与图注哈希未改变，科学面板、统计、配色和图形语法均未改变。Wave75期刊中立投稿包通过32/32项质控，9/9个DOCX可重新打开，12/12个主图PDF/TIFF与批准冻结版逐字节一致，ZIP文件名、内容和清单全部匹配。

## 5. 关键决策时间线

| 决策 | 用户干预 | 对最终稿的影响 |
|---|---|---|
| 病种选择 | 从既往已做病种转向软骨肉瘤 | 避免重复已有研究线 |
| 分析规模 | “能加的都加上” | 形成多层公共数据资产，但采用门控防止过度解释 |
| 机器学习 | 明确要求113种工作流 | 完成大规模比较，同时证明复杂模型无明确净收益 |
| 外部评价 | 授权解封GSE299759 | 完成一次性47例外部测试 |
| 期刊标准 | 从JBO纠正为JTM | 提高方法、证据边界和图形要求 |
| 结果叙事 | 质疑0.695、要求阳性结果进主图 | 形成阳性核心、阴性边界结构 |
| 视觉原则 | 只参考已发表图形语法 | 建立逐面板prototype lock |
| 色彩语义 | 追问绿色占多数 | 将中心值显示改为白色，减少误读 |
| 图形清理 | 删除副标题、NE、叉号、provisional和大段结论 | 提高主图投稿可读性 |
| 最终封存 | 批准Wave75 | Stage 5通过并进入过程总结 |

## 6. 迭代与工作量统计

| 指标 | 可审计数量 | 说明 |
|---|---:|---|
| 报告文件 | 188 | 包括Gate、Wave、审稿、图形和完整性报告 |
| Python脚本 | 232 | 覆盖分析、制图、审计和封装 |
| 结果目录 | 167 | 每轮结果和质控分开保存 |
| 图形目录 | 85 | 含候选、冻结和灰度检查版本 |
| 配置/冻结文件 | 141 | 参数、队列角色、图形prototype和版本锁 |
| 最终参考文献 | 51 | 51/51权威元数据核验通过 |
| 引用语境 | 62 | 62/62逐句核验通过 |
| 主图/面板 | 6/30 | 每张170×225 mm |
| 补充图 | 24 | S1–S24 |
| 最终包质控 | 32/32 | 全部PASS |

项目文件规模约16 GB、超过100,000个文件。这体现了重跑、审计和候选图版本的完整保留，但不能作为论文质量本身的证据；论文质量仍由研究问题、独立性、统计边界和可复现性决定。

## 7. 最终证据地图

### 7.1 可作为主结论的阳性证据

- 嵌套过程AUROC 0.7783且200次匹配置换均未达到观察值，支持非随机分级信息。
- 一次性外部AUROC 0.6954，支持中等程度跨平台排序保留。
- Model30与P7重叠12/30，BH FDR=2.71×10^-23。
- Core12/P7在两个主平台间保留中等至强模块保存。
- 去重叠细胞周期调整解释约三分之二bulk分级效应。
- P7-high状态组成解释大部分单细胞model30/core12对比。

### 7.2 只能探索性表述的证据

- 同患者RNA—CHROME rho=0.325、置换P=0.033，但调整后不显著且非独立患者集。
- 开发队列Core12总生存HR/SD=2.08，但事件少且缺乏外部结局验证。
- CAL-78单模型Core12依赖，不代表疾病普遍治疗靶点。
- FOXM1/E2F/G2M活性收敛，不等于直接因果调控。

### 7.3 必须保留的阴性边界

- 113流程未证明优于PCA5+Ridge，Brier未改善。
- 外部冻结阈值灵敏度仅0.2778。
- 第三队列单调趋势未复现。
- 空间去重叠方向仅1/4病例为正。
- 疾病匹配扰动、药物跨平台和MR/共定位未完成证据升级。
- GSE320217 CNV主比较P=0.516，不能算独立验证。

## 8. AI自我反思报告

### 8.1 行为概述

AI完成了大量计算、版本管理、图形生成、审稿响应和完整性核验，但早期过度响应“增加工作量”，没有足够早地压缩中心问题，导致分析层级膨胀。图形阶段也多次在没有先锁定具体发表原型和信息层级的情况下尝试新组合，产生大量用户认为“不高级”或“很丑”的候选版本。后期通过published-prototype lock、阳性核心重构和严格证据边界才实现收敛。

### 8.2 可量化行为指标的限制

早期流程没有持续记录 `[DA-DECISION]`、`[DA-REBUTTAL]` 和 `[HEALTH-CHECK]` 结构化标签，因此DA concession rate、连续让步和跳过检查点的精确分母不可重建，不能补造数字。可核验的是：Stage 4.5与Stage 5两个强制关口均得到用户明确确认；至少8类重大方向覆盖由用户推翻或重定向，包括期刊定位、113流程、阳性证据层级、校准图取舍、配色语义、主图面板数量、published-prototype要求和Figure 2画布文字删除。

### 8.3 迎合风险筛查

由于结构化让步率不可计算，本项目不能机械套用LOW/MEDIUM/HIGH阈值。定性判断为**MEDIUM**：AI曾多次立即接受审美反馈并继续试图微调，而不是在较早阶段暂停、建立视觉参考板并要求明确选择，这增加了低效迭代和迎合风险。另一方面，复杂模型无优势、第三队列不复现、空间/扰动/MR阴性等反证最终均被保留，说明科学结论层面的迎合风险得到较好控制。

### 8.4 框架锁定与收敛

没有启用正式ARS cross-model模式，因此不存在可报告的cross-model disagreement计数。多次ChatGPT深度研究外审属于外部审阅，不等同于正式跨模型协议。项目至少经历四次意图转换：病种探索→工作量扩展；扩展→JTM严格标准；JTM堆叠→阳性核心重构；分析研究→投稿工程。早期存在“工作量越多越好”的框架锁定风险，后期通过外审和用户追问把论文改为证据层级研究。

### 8.5 AI做错或做得不够好的地方

- 没有在最早阶段用统一的中心假设限制分析树，导致后期需要大规模删减和重排。
- 多轮图形尝试未充分遵守用户“先找已发表原型”的要求，造成不必要的点线图、拥挤面板和配色反复。
- 曾让负面/方法学结论以大段文字占据Figure 2画布，重复Results与图注。
- 对0.695外部AUROC的价值需要用户追问后才更明确地降级为中等排序信息。
- 图形审计脚本曾因正则转义写错而把6张合格图误判为FAIL；修正后6/6通过。
- 首次封装时内部RELEASE_METADATA保留了无法自洽的ZIP自哈希；随后移除内部自引用，只在外部交付摘要保存权威ZIP哈希。

这些错误没有改变最终科学数字，但说明自动化生成仍需独立检查，尤其是图形语义、版本元数据和“看起来很完整”的质控输出。

### 8.6 七类AI研究失败模式最终日志

| 模式 | 最终状态 | 历史与解决方式 |
|---|---|---|
| 实现错误通过自审 | CLEAR（披露引擎边界） | 核心分析独立重放；WGCNA permutation engine未独立重写并明确披露 |
| 虚构引用 | CLEAR | 51/51参考文献与62/62引用语境通过 |
| 虚构实验/计算结果 | CLEAR | 26/26主张、21/21源组、78/78数字合同通过 |
| 依赖捷径 | CLEAR（有限制） | 完整保留113流程、失败、置换、外部冻结和阴性门 |
| 把阴性结果包装成发现 | CLEAR | 第三队列、空间、扰动、药物、遗传和CNV阴性结果仍在稿件中 |
| 方法学捏造 | CLEAR | 虚拟扰动明确标为in silico；未声称完成湿实验、docking或MD |
| 过早框架锁定 | CLEAR | 阳性核心叙事仍保留反证，并拒绝临床工具、普遍靶点和独立预后主张 |

本节由同一AI系统自我生成，本身也可能受其偏差影响；读者应结合机器可读审计表和人工核对理解，而不是把自我反思当作独立外部评价。

## 9. 协作深度轨迹（advisory）

该观察使用Wang与Zhang（2026）框架，属于描述性、非阻断性评估，不评价用户能力，也不评价论文科学质量。

| 阶段 | Zone | DI | CV | CR | 观察 |
|---|---|---:|---:|---:|---|
| 病种与问题收敛 | Zone 3 | 8/10 | 8/10 | 8/10 | 用户委托完整选题，同时根据既往病种经验作出方向判断 |
| 多层分析执行 | Zone 2—Mid | 9/10 | 6/10 | 6/10 | 委托强度很高，但大量“继续”使部分阶段缺少即时质询 |
| 外审与JTM升级 | Zone 3 | 8/10 | 9/10 | 8/10 | 用户通过外部深度研究和期刊定位重新配置证据结构 |
| 图形生产 | Zone 2—High vigilance | 6/10 | 10/10 | 6/10 | 审查极严格，但很多反馈停留在“丑/不高级”的微调层面，协调成本较高 |
| 完整性与封装 | Zone 2—Mid | 8/10 | 8/10 | 6/10 | 强制关口明确批准，但作者/基金/期刊/DOI尚未投入完成 |
| 全流程 | Zone 3（经反向复核） | 8/10 | 9/10 | 7/10 | 高委托和高质疑并存，释放的精力确实用于JTM定位与证据层级重构 |

反向复核的反证包括：许多阶段只回复“继续”；部分视觉反馈缺少具体参考文献或目标样式；作者行政信息和目标期刊尚未完成。尽管如此，用户对0.695意义、色标误读、主图证据优先级和外审结论的多次高层重构，使全流程仍满足三维均为High的Zone 3最低条件。

未来可尝试的协作改进：在制图前一次性提供3–5篇目标文献和逐面板样式卡；每完成一个大分析模块，用一句话明确其对中心假设是支持、反驳还是不可评估；将连续“继续”替换为阶段性验收标准；更早冻结期刊和字数/图数限制。

## 10. 协作质量评价

### 10.1 总分

**协作质量：87/100。** 用户显著提升了证据边界和图形门槛，但过多低信息“继续”以及较晚建立视觉规范，增加了迭代成本。

| 维度 | 分数 | 证据 |
|---|---:|---|
| Direction Setting | 89 | 选定软骨肉瘤、纯生信、113流程和JTM严格标准 |
| Intellectual Contribution | 86 | 质疑0.695价值、色标含义和阳性证据层级 |
| Quality Gatekeeping | 97 | 多次拒绝不达出版要求的配色、拥挤、遮挡和自创图形 |
| Iteration Discipline | 94 | 愿意多轮外审、重跑、找回缺失结果并重新封存 |
| Delegation Efficiency | 69 | 大量任务成功委托，但视觉阶段微调往返过多 |
| Meta-Learning | 87 | 多次借助深度研究复审，并把审查意见转成更严格的冻结规则 |

### 10.2 做得有效的行为

- “机器学习我想加那种113种的”把模糊的“大工作量”转成可审计的完整benchmark。
- “0.695是不是挺低的了”阻止了把中等外部排序能力包装成强临床效用。
- “所有的图、配色都需要参考既往发表的文章”最终形成逐面板prototype lock。
- “缺失的就找回来，或者重新跑，不要标注provisional标记”提高了交付完整性。

### 10.3 错失的机会

- 若在图形生产前提供明确的目标期刊文章和面板级参考，可减少大量审美试错。
- 作者姓名、基金、贡献、利益冲突、伦理措辞、代码仓库和DOI尚未完成，限制了真正的上传准备度。
- 目标期刊尚未最终冻结，因此字数、图数、补充材料和AI披露仍未做期刊特异适配。

### 10.4 下次可执行的改进

1. 在分析开始前写一页“中心主张—关键反证—停止规则”。
2. 对每类新增分析预先说明：什么结果才会改变主结论，什么结果只进入补充材料。
3. 建立图形style board后再批量制图，不在每个候选版本上重新选择配色和形式。
4. 每5个连续“继续”后进行一次完整质量检查，明确保留、删除和暂停项。
5. 在Stage 4.5之前准备作者信息、目标期刊、作者文献清单和公开仓库，以便一次完成上传级封装。

### 10.5 人类与AI的价值分工

人类贡献主要体现在病种与期刊战略、对性能数字是否真正有用的临床判断、对图形误导和审美质量的识别、以及把“分析很多”改成“阳性核心+阴性边界”的叙事决策。这些需要专业背景、审稿直觉和作者偏好，AI不能从计算结果自动推出。

AI贡献主要体现在大规模公共数据处理、113工作流和置换计算、跨平台/单细胞/空间/扰动/遗传分析、可重放脚本、版本哈希、图形生成、引用核验和投稿包封装。最终质量来自两者的互补，而不是任一方单独完成。

## 11. 可复用经验

- 工作量可以增加稿件可信度，但只有预注册、独立角色和停止规则才能把工作量转化为证据。
- 复杂机器学习没有优于简单基线仍是重要结果；完整报告负结果比事后挑选最高AUROC更可信。
- 单细胞的细胞数不能替代患者数；患者感知设计比更复杂的细胞级P值更重要。
- 空间、虚拟敲除、网络药理和MR不是“有模块就必须有阳性”，应作为证据升级门。
- 图形应先锁定已发表原型、信息层级和颜色语义，再开始美化。
- 期刊级投稿工程不仅是图漂亮，还包括引用、数字合同、版本哈希、行政信息、公开代码和最终PDF逐页核对。

## 12. 当前尚未完成的作者事项

- 最终选择目标期刊和文章类型。
- 填写作者、单位、通讯作者、共同贡献和CRediT角色。
- 填写基金、利益冲突、致谢、伦理与同意声明。
- 提供作者姓名和既往文献，用于作者自重叠筛查。
- 建立公开代码/数据仓库并生成稳定URL或DOI。
- 根据目标期刊政策调整AI使用披露和cover letter。
- 由全体作者逐页检查期刊LaTeX或投稿系统生成的最终PDF。

以上事项不否定当前科学完整性PASS，但在完成前，Wave75只能称为“期刊中立、科学内容已核验的投稿材料包”，不能称为“可立即上传的最终投稿”。

## 13. 最终状态

学术研究流水线Stage 1–6已完成。科学内容、六张主图、补充图、引用和数字合同已冻结；Stage 6过程记录完成。后续若选择具体期刊，应作为新的“target-specific formatting and author-completion”分支运行，不应修改冻结统计或把现有阴性结果升级为阳性结论。
"""


def latex_escape(text: str) -> str:
    placeholders: dict[str, str] = {}

    def store(value: str) -> str:
        key = f"ZZPLACEHOLDER{len(placeholders)}ZZ"
        placeholders[key] = value
        return key

    def code_format(raw: str) -> str:
        if re.fullmatch(r"[0-9a-fA-F]{40,}", raw):
            chunks = [raw[index:index + 8] for index in range(0, len(raw), 8)]
            return r"\texttt{" + r"\allowbreak{}".join(chunks) + "}"
        if len(raw) >= 32:
            escaped = latex_escape_plain(raw)
            escaped = escaped.replace(r"\_", r"\_\allowbreak{}").replace("/", r"/\allowbreak{}")
            return r"\texttt{" + escaped + "}"
        return r"\texttt{" + latex_escape_plain(raw) + "}"

    text = re.sub(r"`([^`]+)`", lambda m: store(code_format(m.group(1))), text)
    text = re.sub(r"\*\*([^*]+)\*\*", lambda m: store(r"\textbf{" + latex_escape_plain(m.group(1)) + "}"), text)
    text = re.sub(r"\[([^]]+)\]\((https?://[^)]+)\)", lambda m: store(r"\href{" + latex_escape_plain(m.group(2)) + "}{" + latex_escape_plain(m.group(1)) + "}"), text)
    text = latex_escape_plain(text)
    for key, value in placeholders.items():
        text = text.replace(key, value)
    return text


def latex_escape_plain(text: str) -> str:
    replacements = {
        "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
        "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
        "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
    }
    return "".join(replacements.get(char, char) for char in text)


def table_to_latex(lines: list[str]) -> str:
    rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in lines]
    header = rows[0]
    data = rows[2:]
    ncol = len(header)
    if ncol >= 5:
        widths = [0.100] * (ncol - 1) + [0.300]
    else:
        width = (0.90 - 0.020 * (ncol - 1)) / ncol
        widths = [width] * ncol
    spec = "@{}" + "".join(
        f">{{\\raggedright\\arraybackslash}}p{{{width:.3f}\\textwidth}}" for width in widths
    ) + "@{}"
    out = ["{\\small", f"\\begin{{longtable}}{{{spec}}}", "\\toprule"]
    out.append(" & ".join(r"\textbf{" + latex_escape_plain(cell) + "}" for cell in header) + r" \\")
    out.extend(["\\midrule", "\\endfirsthead", "\\toprule"])
    out.append(" & ".join(r"\textbf{" + latex_escape_plain(cell) + "}" for cell in header) + r" \\")
    out.extend(["\\midrule", "\\endhead"])
    for cells in data:
        if len(cells) < ncol:
            cells += [""] * (ncol - len(cells))
        out.append(" & ".join(latex_escape(cell) for cell in cells[:ncol]) + r" \\")
    out.extend(["\\bottomrule", "\\end{longtable}", "}"])
    return "\n".join(out)


def markdown_to_latex(markdown: str) -> str:
    lines = markdown.splitlines()
    out: list[str] = []
    paragraph: list[str] = []
    list_mode: str | None = None

    def flush_paragraph() -> None:
        nonlocal paragraph
        if paragraph:
            out.append(latex_escape(" ".join(x.strip().rstrip("  ") for x in paragraph)))
            out.append("")
            paragraph = []

    def close_list() -> None:
        nonlocal list_mode
        if list_mode:
            out.append(f"\\end{{{list_mode}}}")
            out.append("")
            list_mode = None

    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("|") and i + 1 < len(lines) and re.match(r"^\|\s*:?-+", lines[i + 1]):
            flush_paragraph(); close_list()
            block = []
            while i < len(lines) and lines[i].startswith("|"):
                block.append(lines[i]); i += 1
            out.append(table_to_latex(block)); out.append("")
            continue
        if not line.strip():
            flush_paragraph(); close_list(); i += 1; continue
        heading = re.match(r"^(#{1,3})\s+(.+)$", line)
        if heading:
            flush_paragraph(); close_list()
            level = len(heading.group(1)); title = latex_escape(heading.group(2))
            if level == 1:
                pass
            elif level == 2:
                out.extend([f"\\phantomsection\\section*{{{title}}}", f"\\addcontentsline{{toc}}{{section}}{{{title}}}"])
            else:
                out.extend([f"\\phantomsection\\subsection*{{{title}}}", f"\\addcontentsline{{toc}}{{subsection}}{{{title}}}"])
            out.append(""); i += 1; continue
        bullet = re.match(r"^-\s+(.+)$", line)
        numbered = re.match(r"^\d+\.\s+(.+)$", line)
        if bullet or numbered:
            flush_paragraph()
            wanted = "itemize" if bullet else "enumerate"
            if list_mode != wanted:
                close_list(); out.append(f"\\begin{{{wanted}}}"); list_mode = wanted
            out.append("\\item " + latex_escape((bullet or numbered).group(1)) + "\\par"); i += 1; continue
        if line.startswith("> "):
            flush_paragraph(); close_list()
            out.extend(["\\begin{quote}", latex_escape(line[2:]), "\\end{quote}", ""]); i += 1; continue
        paragraph.append(line); i += 1
    flush_paragraph(); close_list()
    return "\n".join(out)


def latex_document(body: str) -> str:
    return rf"""\documentclass[12pt,a4paper]{{article}}
\usepackage{{fontspec}}
\usepackage{{xeCJK}}
\usepackage[margin=2.35cm,headheight=16pt]{{geometry}}
\usepackage{{booktabs,longtable,array}}
\usepackage{{enumitem}}
\usepackage{{hyperref}}
\usepackage{{fancyhdr}}
\usepackage{{titlesec}}
\usepackage{{xcolor}}
\setmainfont{{Times New Roman}}
\setCJKmainfont{{Songti SC}}
\setsansfont{{Arial}}
\setmonofont{{Courier New}}
\hypersetup{{colorlinks=true,linkcolor=black,urlcolor=blue!55!black,pdfauthor={{[AUTHORS TO BE COMPLETED]}},pdftitle={{常规型中央性软骨肉瘤文章创建过程记录}}}}
\pagestyle{{fancy}}
\fancyhf{{}}
\fancyhead[L]{{\itshape 文章创建过程记录}}
\fancyhead[R]{{{DATE_CN}}}
\fancyfoot[C]{{\thepage}}
\setlength{{\parindent}}{{2em}}
\setlength{{\parskip}}{{0.55em}}
\emergencystretch=3em
\sloppy
\setlist{{leftmargin=2em,itemsep=0.25em}}
\titleformat{{\section}}{{\Large\bfseries}}{{\thesection}}{{0.8em}}{{}}
\titleformat{{\subsection}}{{\large\bfseries}}{{\thesubsection}}{{0.8em}}{{}}
\begin{{document}}
\begin{{titlepage}}
\centering
\vspace*{{3.0cm}}
{{\Huge\bfseries 常规型中央性软骨肉瘤公共数据研究\par}}
\vspace{{0.7cm}}
{{\LARGE 文章创建过程记录\par}}
\vspace{{1.2cm}}
{{\large Stage 6 / Wave76\par}}
\vfill
{{\large 论文：Cross-platform and single-cell dissection identifies a proliferation-dominant grade axis in conventional central chondrosarcoma\par}}
\vspace{{1.0cm}}
{{\large {DATE_CN}\par}}
\vspace{{1.5cm}}
{{\normalsize 本文件记录人机协作、分析门控、审稿修订、完整性核验与最终封装过程。\par}}
\end{{titlepage}}
\tableofcontents
\clearpage
{body}
\end{{document}}
"""


def update_state(outputs: list[str], metadata: dict) -> dict:
    state = json.loads(STATE.read_text())
    state["current_stage"] = "6"
    state["pipeline_state"] = "completed"
    state["updated_utc"] = datetime.now(timezone.utc).isoformat()
    state["stages"]["5"]["checkpoint_confirmed"] = True
    state["stages"]["6"].update({
        "status": "completed",
        "mode": "auto / Chinese-first",
        "checkpoint_confirmed": True,
        "outputs": outputs,
        "qc": metadata["qc"],
    })
    state["materials"]["stage6_process_record"] = True
    state["materials"]["pipeline_complete"] = True
    state["next_checkpoint"] = "Pipeline complete. A future target-specific formatting branch begins only after journal selection and author-controlled fields are supplied."
    state["unresolved_author_actions"] = [
        "select target journal and article type",
        "complete authors, affiliations, contributions, funding, ethics, conflicts and acknowledgements",
        "provide author bibliography for self-overlap screening",
        "create public repository URL/DOI",
        "approve cover letter and inspect the final target-journal PDF",
    ]
    write_text(STATE, json.dumps(state, indent=2, ensure_ascii=False))
    write_text(RESULTS / "wave76_pipeline_final_state.json", json.dumps(state, indent=2, ensure_ascii=False))
    return state


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    md_path = OUT / "paper_creation_process.md"
    tex_path = OUT / "paper_creation_process_zh.tex"
    pdf_path = OUT / "paper_creation_process_zh.pdf"
    write_text(md_path, PROCESS_RECORD)
    body = markdown_to_latex(PROCESS_RECORD)
    write_text(tex_path, latex_document(body))
    if not TECTONIC.exists():
        raise FileNotFoundError(TECTONIC)
    tectonic_env = os.environ.copy()
    tectonic_env["XDG_CACHE_HOME"] = "/private/tmp/chondrosarcoma_wave76_tectonic_cache"
    tectonic_env["TECTONIC_CACHE_DIR"] = "/private/tmp/chondrosarcoma_wave76_tectonic_cache"
    subprocess.run(
        [str(TECTONIC), "--outdir", str(OUT), "--keep-logs", str(tex_path)],
        cwd=OUT,
        env=tectonic_env,
        check=True,
    )
    if not pdf_path.exists():
        raise RuntimeError("Tectonic completed without producing the Stage-6 PDF")

    readme = f"""# Wave76 Stage 6 process summary

This directory contains the Chinese-first paper-creation process record required by Stage 6.

- Markdown: `paper_creation_process.md`
- LaTeX source: `paper_creation_process_zh.tex`
- Compiled PDF: `paper_creation_process_zh.pdf`

The scientific submission package remains frozen at `release/wave75_stage5_journal_neutral_v3.zip`. This process record does not modify its manuscript, figures or statistics.
"""
    write_text(OUT / "README.md", readme)
    manifest_files = [md_path, tex_path, pdf_path, OUT / "README.md"]
    log_path = OUT / "paper_creation_process_zh.log"
    if log_path.exists():
        manifest_files.append(log_path)
    manifest = "sha256\tbytes\tpath\n" + "\n".join(
        f"{sha256(path)}\t{path.stat().st_size}\t{path.name}" for path in manifest_files
    )
    write_text(OUT / "MANIFEST_SHA256.tsv", manifest)
    metadata = {
        "status": "BUILT_PENDING_QC",
        "stage": "6",
        "language": "Chinese-first (Simplified Chinese, matching the conversation)",
        "markdown": str(md_path.relative_to(ROOT)),
        "latex": str(tex_path.relative_to(ROOT)),
        "pdf": str(pdf_path.relative_to(ROOT)),
        "pdf_sha256": sha256(pdf_path),
        "scientific_submission_package_changed": False,
        "source_submission_release": "release/wave75_stage5_journal_neutral_v3.zip",
        "qc": "pending",
    }
    write_text(RESULTS / "wave76_stage6_build_metadata.json", json.dumps(metadata, indent=2, ensure_ascii=False))
    print(json.dumps(metadata, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
