# 无参转录组（De Novo RNA-seq）分析笔记

> 适用对象：没有参考基因组、参考基因组质量差，或需要发现新转录本 / 新可变剪接的非模式生物 bulk RNA-seq。
>
> 主线：`fastp → Trinity → 最长 isoform → cd-hit-est → TransDecoder / RSEM → DIAMOND / eggNOG-mapper → DESeq2 / edgeR → ORA / GSEA`。
>
> 配套脚本：本仓库 [`scripts/`](../scripts/)；示例数据：[`examples/`](../examples/)（模拟数据，只用于演示格式）。

![无参转录组分析流程](images/pipeline.png)

## 目录

- [0. 先看结论](#0-先看结论)
- [1. 实验设计与数据准备](#1-实验设计与数据准备)
- [2. Trinity 从头组装](#2-trinity-从头组装)
- [3. 最长 isoform、样本前缀与去冗余](#3-最长-isoform样本前缀与去冗余)
- [4. TransDecoder 预测 ORF](#4-transdecoder-预测-orf)
- [5. RSEM 定量与表达矩阵](#5-rsem-定量与表达矩阵)
- [6. 功能注释](#6-功能注释)
- [7. 差异表达分析](#7-差异表达分析)
- [8. 功能富集与 GSEA](#8-功能富集与-gsea)
- [9. 结果报告与可复现性](#9-结果报告与可复现性)
- [10. 常见问题](#10-常见问题)
- [11. 参数速查](#11-参数速查)
- [12. 参考与致谢](#12-参考与致谢)

---

## 0. 先看结论

1. **有可靠参考基因组时，优先做有参分析。** 无参不是“更高级”，而是没有可靠参考时的替代方案。无参的优势是可以发现新转录本、新可变剪接和非模式生物的特有转录本；代价是组装错误、冗余、isoform 歧义、计算量和注释难度都会上升。
2. **无参流程的质量瓶颈在组装。** 后面所有的定量、注释和差异分析都建立在组装结果上。只看“组装出多少条转录本”没有意义，至少还要看：BUSCO 完整性、片段化/重复率、reads 回比率、污染情况、N50/长度分布，以及关键基因是否完整。
3. **差异分析用 count，不用 TPM/FPKM。** TPM/FPKM 适合表达水平展示和样本间粗略比较；DESeq2/edgeR 的统计模型需要原始 count，并在模型内部处理文库大小差异。
4. **注释决定了富集分析的上限。** 非模式生物没有现成的 OrgDb，直接把 Trinity ID 丢给人类注释包通常不合理。优先用 eggNOG-mapper 的 GO/KEGG 注释、Swiss-Prot/NR 同源注释，或经过验证的直系同源映射来构建自己的基因集。
5. **实验设计比软件参数更重要。** 生物学重复、分组、批次、测序深度、建库方式、样本混杂，这些问题在分析阶段很难补救。尤其是 batch 与 group 完全混杂时，统计模型无法把两者分开。
6. **结果要能回溯。** 记录软件版本、命令、参数、随机种子、参考数据库版本和过滤阈值；保留完整结果表，而不只是筛选后的差异基因。

---

## 1. 实验设计与数据准备

### 1.1 什么时候需要无参转录组

以下情况可以考虑无参流程：

- 研究物种没有参考基因组。
- 有参考基因组，但组装质量差（大量 gap、错误拼接、缺少关键基因）。
- 需要发现参考基因组注释中没有的转录本、新的剪接异构体或非编码 RNA。
- 物种是多倍体、高杂合、重复序列比例高，参考基因组比对率低。
- 研究目标是“这个物种在当前条件下的转录本集合是什么”，而不是“已知基因的表达量”。

如果只是做常规的基因水平差异表达，而且参考基因组和注释质量都不错，**有参流程通常更稳定**：基因组坐标固定、基因模型一致、批次和样本更容易比较。

### 1.2 生物学重复、测序深度与饱和度

- **生物学重复**：常规差异表达建议至少 3 个生物学重复/组；3 vs 3 只是最低配置，能检出的效应量有限。重复越多，方差估计越可靠，但成本也越高。技术重复不能替代生物学重复。
- **测序深度**：对于常规 bulk mRNA-seq，20–30 million paired-end reads/sample 是常见的起点；低表达转录本、复杂转录组、需要做可变剪接或融合基因时通常需要更深。不要只看总 reads 数，还要看有效比对/组装利用的 reads 比例。
- **饱和度**：通过 rarefaction/饱和度曲线判断“继续测序是否还能发现新的基因/转录本”。如果曲线已经平台化，继续加测序量主要增加技术重复，而不是新的生物学信息。
- **样本量 vs 测序量**：在预算有限时，增加生物学重复通常比单纯加深每个样本更有价值，因为差异表达检验的瓶颈往往是组内方差，而不是总 reads 数。

### 1.3 建库方式：mRNA 富集还是 rRNA 去除

- **polyA 富集（oligo(dT)）**：适合真核生物、RNA 完整性好的样本，主要捕获带 polyA 的 mRNA。RNA 降解会 preferential 丢失 5' 端或长转录本；原核生物、非 polyA 转录本、降解样本不适合。
- **rRNA 去除（rRNA depletion）**：适合原核生物、降解样本、lncRNA 或需要保留非 polyA RNA 的研究。去除效率因试剂盒和物种 rRNA 序列差异而异，残留 rRNA 会严重浪费测序量并干扰组装。
- **链特异性建库**：可以保留转录本来自正链还是负链的信息。如果项目做反义转录本、重叠基因或链特异性可变剪接，建议使用链特异性建库，并在 RSEM 中正确设置 `--forward-prob`。如果不确定文库类型，先用已知阳性基因或参考数据判断，不要凭感觉设 0 或 1。
- **UMI**：可以减少 PCR 重复，适合低起始量、单细胞或需要精确计数的场景；常规 bulk 差异表达不是必须。
- **spike-in**：ERCC 等外源 spike-in 可用于绝对定量或跨样本标准化，但需要从建库前就加入，并在分析中专门处理。常规相对定量流程不包含这一步。

### 1.4 样本命名与 metadata

开始分析前先把样本表定好，避免后面反复改名：

```text
sample,group,batch
ctrl_1,control,B1
ctrl_2,control,B2
trt_1,treated,B1
trt_2,treated,B2
```

建议：

- `sample` 只用字母、数字、下划线和短横线，不要有空格、中文、括号或逗号；FASTQ 文件名与 metadata 中的 `sample` 必须能一一对应。
- `group` 用简短、明确的英文名，例如 `control`、`treated`、`day3`、`high`；避免 `A`、`B` 这种没有含义的命名。
- 如果有多批测序/建库，加入 `batch`。**batch 要与 group 交叉分布**；如果所有 control 都在 B1、所有 treated 都在 B2，batch 和 group 完全混杂，无法用常规模型校正。
- 保留原始测序编号（SRR/GSM）和实验信息，但最终分析表只保留必要列，避免把内部信息带入公共仓库。

### 1.5 原始数据检查

在组装之前，至少做一次原始数据 QC：

```bash
fastqc -t 16 -o results/qc/raw_fastqc raw/*.fastq.gz
multiqc results/qc/raw_fastqc -o results/qc/multiqc_raw
```

重点看：

- 每个样本的 reads 数、Q20/Q30、GC 含量、长度分布。
- adapter 污染、接头二聚体、polyG/polyA 尾。
- 过度重复序列（overrepresented sequences）——可能是 rRNA、adapter 或污染。
- 样本间质量是否明显不一致；如果有，先查清原因，不要直接进入组装。
- 如果怀疑 rRNA 或宿主污染，可以用 FastQ Screen、Kraken2、SortMeRNA、barrnap 等工具筛查。rRNA 比例高时，先去除再组装，否则会占用大量计算资源并产生大量 rRNA contig。

### 1.6 fastp 过滤

本仓库的 [`01_fastp_trim.sh`](../scripts/01_fastp_trim.sh) 默认参数：

```bash
fastp \
  -i raw/sample_1.fastq.gz -I raw/sample_2.fastq.gz \
  -o results/qc/clean/sample_clean_1.fastq.gz \
  -O results/qc/clean/sample_clean_2.fastq.gz \
  -w 8 -z 4 -l 20 \
  -q 20 -u 30 -n 10 \
  --detect_adapter_for_pe \
  -h results/qc/fastp/sample.fastp.html \
  -j results/qc/fastp/sample.fastp.json
```

参数含义：

| 参数 | 含义 | 备注 |
| --- | --- | --- |
| `-w` | 线程数 | 与机器 CPU 匹配 |
| `-z` | gzip 压缩级别 | 4 是速度/体积的折中 |
| `-l` | 丢弃短于该长度的 reads | 默认 20；太短会降低组装和比对特异性 |
| `-q` | 碱基质量阈值 | `-u` 判断低质量碱基的比例 |
| `-u` | 低质量碱基比例上限 | 默认 30% |
| `-n` | N 碱基数量上限 | 默认 10 |
| `--detect_adapter_for_pe` | 双端自动检测 adapter | 双端数据建议开启 |
| `-h` / `-j` | HTML / JSON 报告 | 方便 MultiQC 汇总 |

过滤后建议再跑一次 FastQC/MultiQC，对比过滤前后的 reads 数、Q30、adapter 残留和 GC 分布。如果过滤后 reads 损失过多（例如 >20–30%），要检查原始数据质量、adapter 类型和参数是否过严。

---

## 2. Trinity 从头组装

### 2.1 Trinity 的三个模块

Trinity 把复杂的转录本重建问题拆成三个相互衔接的模块：

1. **Inchworm**：基于 k-mer（默认 k=25）做贪心延伸，把 reads 组装成初始 contig。
2. **Chrysalis**：把共享 k-1 重叠的 contig 聚类成组件（component），为每个组件构建 de Bruijn 图。
3. **Butterfly**：把 reads 比对回图，解析可变剪接异构体和近缘 paralog，输出最终转录本。

理解这三步有助于解释常见问题：比如组装出大量碎片，可能是覆盖度不足或 k-mer 选择不合适；输出大量相似 isoform，可能是 Butterfly 在解析异构体，也可能是嵌合或重复序列造成的假象。

### 2.2 逐样本组装

本仓库采用逐样本组装，再合并去冗余：

```bash
Trinity \
  --seqType fq \
  --left results/qc/clean/sample_clean_1.fastq.gz \
  --right results/qc/clean/sample_clean_2.fastq.gz \
  --CPU 16 \
  --max_memory 100G \
  --min_contig_length 300 \
  --output results/assembly/sample_trinity
```

常用参数：

| 参数 | 含义 | 注意 |
| --- | --- | --- |
| `--seqType fq` | 输入为 FASTQ | 也支持 `fa` |
| `--left` / `--right` | 双端 reads | 两端 reads 必须配对、顺序一致 |
| `--CPU` | CPU 线程数 | 不是越多越好，受 I/O 和内存限制 |
| `--max_memory` | Trinity 的内存上限 | 这是限制，不是保证；实际内存可能更高 |
| `--min_contig_length` | 输出 contig 的最短长度 | 默认 200；过滤短碎片可提高到 300–500 |
| `--output` | 输出目录 | **目录必须不存在**；Trinity 不会自动覆盖已有目录 |
| `--no_normalize_reads` | 关闭 in silico normalization | 默认开启；大数据集可降低内存，但可能影响低丰度转录本 |
| `--samples_file` | 多样本合并组装 | 与逐样本组装是另一种策略，见 2.3 |

如果 Trinity 中途失败，输出目录会残留在那里；下次运行前要删除或换一个 `--output`。本仓库脚本会跳过已经有 `Trinity.fasta` 的样本，并在检测到不完整目录时停止，避免把半成品当成结果。

### 2.3 逐样本组装 vs 合并组装

| 策略 | 优点 | 缺点 |
| --- | --- | --- |
| 逐样本组装 | 保留样本特异性转录本；样本间独立，某个样本失败不影响其他样本；便于追溯 | 计算总量大；样本间冗余高；每个样本覆盖度较低时容易缺失低丰度转录本 |
| 合并组装（`--samples_file` 或先合并 reads） | 覆盖度更高，低丰度转录本检出更好；总计算量可能更小 | 跨样本嵌合风险增加；可能混合不同条件下的转录本；丢失样本特异性信息；in silico normalization 可能改变样本间相对贡献 |

常见做法：

- **差异表达为主**：逐样本组装 → 合并去冗余，或者用合并组装得到统一参考，再把所有样本定量到同一个参考。两种都可以，但要明确说明。
- **样本数少、每个样本深度高**：逐样本组装通常可行。
- **样本数多、每个样本深度一般**：合并组装或“选代表性样本 + 合并”可能更划算。
- **需要样本特异性转录本**：逐样本组装，或做带有样本标签的组装/比较。

本仓库选择逐样本组装，是为了保留样本来源并方便解释；如果你只想要一个统一参考，可以改用 Trinity 的 `--samples_file`，并在文档中说明。

### 2.4 输出与组装质量评估

Trinity 的主要输出：

- `Trinity.fasta`：组装出的转录本。
- `Trinity.fasta.gene_trans_map`：gene 与 transcript 的对应关系（`TRINITY_DN..._c..._g...` 与 `..._i...`）。
- 中间目录：`inchworm`、`chrysalis`、`butterfly` 等；确认结果后再清理，便于排查问题。

组装质量不要只看转录本数量：

- **BUSCO（transcriptome 模式）**：保守单拷贝基因的完整性，报告 complete / duplicated / fragmented / missing。适合不同物种之间粗略比较，但 lineage 选择会影响结果。
- **seqkit stats**：序列数、总长度、平均长度、N50、最大/最小长度等。转录组的 N50 受 isoform 和冗余影响，不能像基因组那样单独解读。
- **reads 回比率**：把 clean reads 比对回组装转录组，看比对率；太低说明组装不完整、污染或 reads 质量问题太多。
- **长度分布**：大量很短的 contig 可能是碎片；大量超长 contig 可能是嵌合体或未拆分异构体。
- **污染筛查**：rRNA、宿主、细菌/真菌污染；如果目标是非模式真核生物，细菌 contig 会混入并影响注释。
- **关键基因完整性**：如果研究有明确的 marker 基因，检查它们是否完整、是否有多个拷贝/片段。

本仓库的 [`05_assembly_qc.sh`](../scripts/05_assembly_qc.sh) 会运行 seqkit stats，并在 BUSCO 存在时做 transcriptome 模式评估。

### 2.5 Trinity 常见坑

- **输出目录已存在**：Trinity 会报错或拒绝运行。删除旧目录或换新目录，不要直接覆盖。
- **内存不足**：`--max_memory` 不是硬性上限；如果机器内存不够，Trinity 仍可能被 OOM kill。先看日志最后的内存使用和报错。
- **reads 名称不配对**：自己做 `sed` 改 read 名称时容易把 R1/R2 的配对关系破坏。尽量用 fastp 处理，不要手工改 read 名。
- **adapter 未去除**：adapter 会进入组装，产生短 contig 和假转录本；先做 fastp/FastQC。
- **rRNA 污染**：rRNA reads 会消耗大量组装资源，并产生高表达的 rRNA contig；建库/过滤阶段就要处理。
- **把每个样本的组装直接 `cat`**：不同样本的 `TRINITY_DN...` ID 会重复，必须加样本前缀，见下一节。
- **in silico normalization 的影响**：Trinity 默认会对 reads 做归一化以控制内存；对于低丰度转录本或需要保留定量信息的场景，要评估是否关闭或调整。

---

## 3. 最长 isoform、样本前缀与去冗余

### 3.1 为什么取最长 isoform

Trinity 会为同一个 gene 输出多个 isoform（`i1`、`i2`……）。如果直接拿所有转录本做基因水平差异表达，同一个基因的多个 isoform 会被当成多个独立基因，造成：

- 一个基因被重复计数，差异分析结果难以解释。
- 同源异构体之间高度相似，reads 多重比对增加，RSEM 的分配不确定。
- 注释时同一基因的多个 isoform 得到相同/相近的注释，结果冗余。

常见处理：

- **每个 Trinity gene 取最长 isoform**：简单、可重复，适合基因水平差异表达和注释；代价是丢失 isoform 信息。
- **保留所有 isoform，定量后再按 gene 汇总**：更接近转录本水平分析，但需要 `tximport`/`tximeta` 等工具正确处理有效长度和多重比对。
- **用 Corset、EvidentialGene 等工具做转录本聚类/基因模型选择**：适合更严谨的转录本集合构建，但流程更复杂。

本仓库采用“最长 isoform”策略，是为了让基因水平分析清晰可复现。如果研究问题是可变剪接或 isoform 转换，不应使用这个简化策略，应保留 isoform 或使用专门的剪接分析工具。

### 3.2 样本前缀与重复 header

这是无参流程中最容易被忽视、后果又很严重的问题。

Trinity 的转录本 ID 在不同样本中会重复，例如每个样本都可能有：

```text
>TRINITY_DN1_c0_g1_i1
>TRINITY_DN2_c0_g2_i1
```

合并后会出现重复 header。后续用 RSEM、TransDecoder、DIAMOND 或 R 读取时，可能出现：

- 同一个样本的基因被覆盖或合并。
- 定量矩阵行名不唯一。
- 注释表 join 出错。
- 下游富集分析基因 ID 匹配混乱。

解决方式：**在合并之前加样本前缀**，并只保留第一个空格前的 ID，避免 description 导致解析歧义：

```bash
awk -v prefix="$sample" '
  /^>/ {
    id = $1
    sub(/^>/, "", id)
    print ">" prefix "_" id
    next
  }
  { print }
' sample.longest.fa > sample.prefixed.fa
```

合并后检查重复：

```bash
grep '^>' all_longest.fasta | cut -d' ' -f1 | sort | uniq -d | head
```

本仓库的 [`03_prepare_reference.sh`](../scripts/03_prepare_reference.sh) 会自动完成前缀、合并和重复检查。

### 3.3 cd-hit-est 去冗余

合并后的转录本往往存在大量近重复序列（同一样本的不同 isoform、不同样本的同一转录本、组装冗余）。`cd-hit-est` 按序列相似度聚类，保留代表序列：

```bash
cd-hit-est \
  -i all_longest.fasta \
  -o all_cdhit.fasta \
  -c 0.99 \
  -G 0 \
  -aS 0.9 \
  -T 16 \
  -M 0 \
  -d 0
```

参数说明：

| 参数 | 含义 | 建议 |
| --- | --- | --- |
| `-c` | 序列相似度阈值 | 0.99 很严格，只合并几乎相同的序列；0.95 更激进，可能合并 paralog |
| `-G 0` | 使用局部相似度（默认） | 1 表示全局相似度；局部相似度会忽略长度差异 |
| `-aS 0.9` | 较短序列的比对覆盖度 | 防止“短序列被长序列包含”造成误聚类 |
| `-T` | 线程数 | 与机器匹配 |
| `-M` | 内存上限（MB） | 0 为不限；集群上建议设上限 |
| `-d 0` | `.clstr` 描述长度 | 不影响 FASTA 的代表序列 ID；可按需调整 |

阈值怎么选：

- **0.99**：保留几乎全部等位变异和近期重复，冗余降低有限，但适合需要保留细微差异的分析。
- **0.95**：更常用的“去冗余”阈值，可以合并更远的重复；但可能合并真正的 paralog 或不同 isoform。
- **0.90**：更激进，通常用于降低冗余度、提高计算效率，风险也更大。

不要只看聚类前后的序列数，还要看：代表序列长度、BUSCO 完整性是否下降、关键基因是否被合并、下游定量是否更稳定。去冗余过度会让后续差异分析丢失信号。

### 3.4 输出与检查

建议检查：

```bash
grep -c '^>' results/reference/all_longest.fasta
grep -c '^>' results/reference/all_cdhit.fasta
seqkit stats -T -a results/reference/all_cdhit.fasta
```

确认：

- header 唯一。
- 序列数与预期一致。
- 没有明显缩短或丢失关键基因。
- `cd-hit-est` 日志里没有异常内存/线程错误。

### 3.5 其他策略

- **Corset**：利用 reads 对转录本的共享情况做聚类，把 Trinity 的 isoform 聚成 gene-level 簇；适合需要从组装结果构建基因级参考的场景。
- **EvidentialGene**：根据 ORF、同源性和表达证据选择较优的转录本集合。
- **不取最长 isoform，保留全部转录本**：如果研究可变剪接，这是必要的；但要接受下游分析的复杂性。

---

## 4. TransDecoder 预测 ORF

### 4.1 作用

TransDecoder 在转录本序列中寻找开放阅读框（ORF），输出预测的编码区（CDS）和蛋白序列。这些蛋白序列用于：

- DIAMOND blastp 比对 Swiss-Prot/NR。
- eggNOG-mapper 功能注释。
- ColabFold 蛋白结构预测。
- 评估转录本的编码潜力。

### 4.2 基本命令

```bash
TransDecoder.LongOrfs -t results/reference/all_cdhit.fasta
TransDecoder.Predict -t results/reference/all_cdhit.fasta --single_best_only
```

`--single_best_only` 表示每个转录本只保留一个最优 ORF，适合基因水平注释和后续分析；如果研究可变剪接或需要保留多个 ORF，去掉这个参数。

本仓库的 [`04_transdecoder.sh`](../scripts/04_transdecoder.sh) 默认使用 `--single_best_only`，并可通过 `--all-orfs` 改为输出全部 ORF。

### 4.3 输出

典型输出：

- `all_cdhit.fasta.transdecoder.pep`：预测蛋白序列。
- `all_cdhit.fasta.transdecoder.cds`：编码区核苷酸序列。
- `all_cdhit.fasta.transdecoder.gff3`：ORF 在转录本上的位置。
- `all_cdhit.fasta.transdecoder_dir/`：中间文件。

### 4.4 常见问题

- **没有 ORF**：可能是转录本方向反了、序列太短、参数太严，或者转录本本身主要是非编码 RNA。先检查输入 FASTA 的质量和方向，再考虑放宽最小蛋白长度。
- **假 ORF**：非编码 RNA 或 UTR 中也可能出现长 ORF；`--single_best_only` 只是选一个最优，不代表一定是真实编码蛋白。最好结合 Swiss-Prot/NR 同源证据、ORF 完整性和长度判断。
- **同源证据辅助**：如果希望提高 ORF 预测准确性，可以先用 DIAMOND/BLASTP 比对 Swiss-Prot，再把结果作为证据传给 TransDecoder.Predict（例如 `--retain_blastp_hits` 等，具体参数以所用版本为准）。本仓库为了保持流程简单，没有默认启用这一步。
- **header 不一致**：如果输入 FASTA header 有重复或空格，TransDecoder 输出可能难以和定量表对应。提前做好前缀和唯一 ID 检查。

---

## 5. RSEM 定量与表达矩阵

### 5.1 为什么用 RSEM

RSEM（RNA-Seq by Expectation-Maximization）把 reads 比对到转录本，再用 EM 算法估计每个转录本/基因的表达量。它考虑：

- 转录本长度和有效长度；
- reads 多重比对（一个 read 可能来自多个相似转录本）；
- paired-end 片段长度分布；
- 可选的 reads 起始位置分布（`--estimate-rspd`）。

对于无参转录组，参考序列是组装出来的转录本，RSEM 的基因/转录本输出可以直接用于下游。相比简单的“把 reads 计数到转录本”，RSEM 对相似序列和多比对更稳健。

### 5.2 建立索引并定量

```bash
# 建索引
rsem-prepare-reference --bowtie2 results/reference/all_cdhit.fasta results/rsem/index/transcripts

# 每个样本定量
rsem-calculate-expression \
  --paired-end \
  --bowtie2 \
  --num-threads 8 \
  --estimate-rspd \
  --forward-prob 0.5 \
  --no-bam-output \
  results/qc/clean/sample_clean_1.fastq.gz \
  results/qc/clean/sample_clean_2.fastq.gz \
  results/rsem/index/transcripts \
  results/rsem/samples/sample
```

参数说明：

| 参数 | 含义 | 注意 |
| --- | --- | --- |
| `--paired-end` | 双端数据 | 单端数据去掉 |
| `--bowtie2` | 使用 Bowtie2 比对 | 需要建索引时也用 `--bowtie2`；混用 `--star` 会不匹配 |
| `--num-threads` | 线程数 | 与机器匹配 |
| `--estimate-rspd` | 估计 read 起始位置分布 | 对链特异性/降解样本有一定帮助 |
| `--forward-prob` | 正链概率 | 0.5 为无链特异性；0 或 1 为链特异性，具体方向取决于建库试剂盒 |
| `--no-bam-output` | 不输出 BAM | 节省磁盘；需要 alignment 查看时去掉 |
| 输出前缀 | 样本名 | 会生成 `<prefix>.genes.results`、`.isoforms.results`、`.stat/` |

如果数据是链特异性建库，先确认链方向（比如用已知的正/负链基因或 `RSeQC`/`Salmon` 的链特异性检查），再把 `--forward-prob` 设为 0 或 1。方向设反会显著降低有效分配和定量准确性。

### 5.3 输出文件与列

`<sample>.genes.results` 是基因水平定量表，常见列：

| 列 | 含义 |
| --- | --- |
| `gene_id` | 基因 ID（这里对应 Trinity gene 或去冗余后的代表转录本 ID） |
| `transcript_id(s)` | 对应的转录本 ID 列表 |
| `length` | 基因长度 |
| `effective_length` | 有效长度（用于 TPM/FPKM 计算） |
| `expected_count` | 期望 count；**不是整数** |
| `TPM` | Transcripts Per Million；每样本内总和约为 1e6 |
| `FPKM` | FPKM；不推荐作为差异分析输入 |

本仓库的 [`07_merge_expression.R`](../scripts/07_merge_expression.R) 会：

- 读取所有 `*.genes.results`；
- 检查 `gene_id` 顺序是否一致；
- 输出 `rsem_expected_count_matrix.csv`（原始 expected_count）、`rsem_counts_matrix.csv`（四舍五入后的整数 count）、`rsem_tpm_matrix.csv`、`rsem_fpkm_matrix.csv`；
- 写一个矩阵摘要和 `sessionInfo`。

### 5.4 比对率检查

RSEM 会在 `<sample>.stat/<sample>.cnt` 中记录比对统计。重点看 `overall alignment rate`。也可以在 `mapping_rates.tsv` 中汇总（脚本会自动生成）。

比对率低的常见原因：

- 组装不完整，reads 来自未组装的转录本；
- adapter/rRNA/宿主污染；
- 链特异性方向设错；
- 样本与参考不匹配（拿错数据或样本标签错）；
- reads 质量太差，过滤后有效 reads 少；
- 参考转录本有大量重复/碎片，导致多重比对和分配困难；
- 使用了错误的物种/样本参考。

处理顺序：先看 FastQC/MultiQC，再看组装质量（BUSCO/长度/污染），然后检查链特异性和样本对应关系，最后考虑是否重新组装或调整参数。不要只为了提高比对率而盲目放宽比对参数。

### 5.5 count、TPM、FPKM 怎么用

- **count（expected_count 四舍五入）**：用于 DESeq2/edgeR 等基于负二项分布的差异表达模型。模型内部会估计文库大小和离散度，不需要事先做 TPM 标准化。
- **TPM**：用于样本内/样本间表达水平展示、热图、聚类、部分相关性分析。TPM 做了基因长度和文库大小校正，每样本总和约为 1e6。
- **FPKM/RPKM**：历史上常用，但每样本总和不为常数，跨样本比较不如 TPM 直观；差异分析中不推荐直接使用。
- **CPM**：edgeR 的 `cpm()` 可以用于探索性可视化；差异分析仍使用原始 count + TMM 归一化。

更严谨的 RSEM 下游做法是用 `tximport`/`tximeta` 读取 `isoforms.results`，按 `tx2gene` 汇总到基因，并把有效长度/平均长度传入 DESeq2。本仓库为了流程简洁，直接读取 `genes.results` 的 `expected_count` 并四舍五入；两种做法在大多数情况下结论相近，但前者对异构体和有效长度的处理更细致。

### 5.6 常见坑

- **把 TPM 当 count 输入 DESeq2/edgeR**：会破坏负二项模型对 count 的假设，差异结果不可靠。
- **expected_count 非整数**：DESeq2/edgeR 需要整数；四舍五入是常见做法，但要在方法中说明。
- **不同样本的 `genes.results` 基因顺序不一致**：合并矩阵前必须检查，否则基因和样本错位。
- **把多个样本的 RSEM 结果直接 `paste` 后不管 header**：容易错位；用脚本按 `gene_id` 对齐更安全。
- **`--forward-prob` 设错**：链特异性数据方向反了，比对率或有效分配会下降。
- **索引和定量使用不同 aligner**：例如索引用 `--bowtie2`，定量用 `--star`，会失败或结果异常。
- **没有检查 mapping rate**：低比对率下的定量结果不可信，应先做 QC。

---

## 6. 功能注释

### 6.1 注释策略

无参转录本的注释一般分三类证据：

1. **同源序列比对**：DIAMOND/BLAST 把转录本或预测蛋白比对到 Swiss-Prot、NR、UniProt 等蛋白库，得到同源基因、描述、e-value、identity、coverage。
2. **结构域/直系同源注释**：eggNOG-mapper、Pfam、InterProScan、KEGG 等，得到 GO、KEGG、COG、Pfam 等功能条目。
3. **实验/结构证据**：蛋白结构预测（ColabFold）、表达模式、文献/实验验证。

常用组合：

- **Swiss-Prot**：人工审阅、质量高、注释信息可靠；但物种偏倚明显（模式生物多），非模式生物很多基因没有命中。
- **NR**：覆盖广、灵敏度高；但数据库巨大、计算慢、注释质量参差，需要控制 e-value、identity、coverage 和物种范围。
- **eggNOG-mapper**：基于直系同源群，输出 GO/KEGG/COG/Pfam，适合非模式生物的功能推断；但依赖数据库版本和物种范围。
- **Pfam/InterProScan**：结构域层面，适合发现蛋白家族和功能域；计算量较大。
- **ColabFold**：结构预测，适合有明确候选基因时使用；不能替代功能注释。

### 6.2 Swiss-Prot

下载并建库：

```bash
wget https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/swissprot.gz
gunzip swissprot.gz

diamond makedb --in swissprot --db databases/swissprot/swissprot
```

比对：

```bash
# 转录本 vs Swiss-Prot（blastx）
diamond blastx \
  -d databases/swissprot/swissprot \
  -q results/reference/all_cdhit.fasta \
  -o results/annotation/swissprot/swissprot_transcripts.tsv \
  --more-sensitive --max-target-seqs 1 \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore stitle \
  --evalue 1e-5 --threads 8

# 预测蛋白 vs Swiss-Prot（blastp）
diamond blastp \
  -d databases/swissprot/swissprot \
  -q results/orf/all_cdhit.fasta.transdecoder.pep \
  -o results/annotation/swissprot/swissprot_proteins.tsv \
  --more-sensitive --max-target-seqs 1 \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore stitle \
  --evalue 1e-5 --threads 8
```

结果解读时不要只看 e-value，还要看：

- `pident`（序列一致性）和 `qlen`/`slen`（长度）；
- query coverage（比对覆盖了查询序列的多少）；
- 命中是否为多结构域蛋白、是否只命中一个结构域；
- 最佳命中是否合理（例如植物基因命中人类蛋白要谨慎）。

### 6.3 NR

NR 很大，直接全库 DIAMOND 搜索可能非常慢且占磁盘。常用策略是先按分类学范围抽取子库：

1. 用 `taxonkit` 获取目标类群的 taxid 列表。
2. 用 `csvtk` 从 `prot.accession2taxid` 中筛选对应 accession。
3. 用 `seqtk subseq` 从 NR 中抽取序列。
4. 用 `diamond makedb` 建库。
5. 对大查询集用 `seqkit split2` 分块，并行 DIAMOND。

本仓库的 [`09_prepare_nr_subset.sh`](../scripts/09_prepare_nr_subset.sh) 和 [`10_annotate_nr.sh`](../scripts/10_annotate_nr.sh) 实现了这一流程。示例使用 `--taxid 7742`（Vertebrata），其他物种请改成对应的 taxid；不能确定时，查 NCBI Taxonomy。

注意事项：

- 需要本地 taxonomy 数据库（taxdump）。`taxonkit` 默认在 `~/.taxonkit` 找，必要时设置 `TAXONKIT_DB`。
- `prot.accession2taxid` 和 NR 版本要匹配；不要混用不同版本的映射文件。
- 子库范围越窄，速度越快，但可能漏掉远缘同源、水平转移或污染序列；如果研究问题是“这个基因在脊椎动物中的同源”，用 Vertebrata 子库合理；如果看的是更广泛的同源关系，要用更宽的范围。
- NR 子库 FASTA 和 `.dmnd` 都很大，放在仓库外的 `databases/`。
- DIAMOND 的 `--sensitive` / `--more-sensitive` 会影响灵敏度和运行时间；先用小数据测试，再决定。

### 6.4 eggNOG-mapper

下载 eggNOG 数据库并运行：

```bash
wget http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog_proteins.dmnd.gz
wget http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog.db.gz
gunzip eggnog_proteins.dmnd.gz eggnog.db.gz

emapper.py \
  -i results/orf/all_cdhit.fasta.transdecoder.pep \
  -o results/annotation/eggnog/eggnog \
  -m diamond \
  --dmnd_db databases/eggnog/eggnog_proteins.dmnd \
  --data_dir databases/eggnog \
  --cpu 8 \
  --evalue 1e-5
```

输出文件包括：

- `eggnog.emapper.annotations`：每个 query 的注释；
- `eggnog.emapper.hits`：比对命中；
- `eggnog.emapper.seed_orthologs`：seed ortholog 信息。

常见列：`query`、`seed_ortholog`、`evalue`、`score`、`eggNOG_OGs`、`max_annot_lvl`、`COG_category`、`Description`、`Preferred_name`、`GOs`、`EC`、`KEGG_ko`、`KEGG_Pathway`、`KEGG_Module`、`KEGG_Reaction`、`KEGG_rclass`、`BRITE`、`KEGG_TC`、`CAZy`、`BiGG_Reaction`、`PFAMs`。

本仓库的 [`12_parse_eggnog.R`](../scripts/12_parse_eggnog.R) 会把：

- `GOs` 拆成 `eggnog_go_term2gene.tsv`；
- `KEGG_Pathway` 拆成 `eggnog_kegg_pathway_term2gene.tsv`；
- `KEGG_ko` 拆成 `eggnog_kegg_ko_term2gene.tsv`；
- 生成 `eggnog_go_term2name.tsv` 和 `eggnog_kegg_pathway_term2name.tsv`（有 GO.db 时 GO 名称会更可读）。

### 6.5 注释结果整合

建议把不同来源的注释整理成“一行一个基因”的注释表，至少包含：

- 基因 ID；
- Swiss-Prot 最佳命中（sseqid、pident、evalue、stitle）；
- NR 最佳命中；
- eggNOG 的 GO/KEGG/COG/Pfam；
- 是否有 ORF、ORF 长度、蛋白长度；
- 可选的表达量（TPM、log2FC）。

整合时注意：

- 不同数据库的 ID 体系不同；保留原始 ID 和映射关系。
- 一个基因可能有多个 GO/KEGG 条目；不要只留一个。
- 最佳命中不一定是最正确的；对关键基因要人工检查 e-value、coverage、结构域和物种来源。
- 注释版本要记录（Swiss-Prot/NR/eggNOG 下载日期或版本）。

### 6.6 非模式生物的富集分析

这是无参流程里最容易出错的地方。直接把 Trinity 转录本 ID 传给 `org.Hs.eg.db` 通常不行，因为：

- Trinity ID 不是 Entrez/ENSEMBL/SYMBOL；
- 非模式生物和人类没有一对一直系同源；
- 强行映射会引入大量错误或丢失基因。

推荐做法：

1. 用 eggNOG-mapper 得到 GO/KEGG 条目；
2. 用 `12_parse_eggnog.R` 构建 `TERM2GENE`；
3. 用 `clusterProfiler::enricher()` 做 ORA；
4. 如果研究物种有近缘模式生物的 OrgDb，并且做了可靠的直系同源映射，再用 `enrichGO`/`enrichKEGG`；
5. 在方法和结果中说明基因集来源、背景基因集和映射方式。

### 6.7 ColabFold 结构预测

ColabFold 可以在本地或 Colab 上运行 AlphaFold2/ESMFold 类模型。它适合：

- 有明确候选蛋白，需要结构假设；
- 缺乏同源结构但需要判断结构域/活性位点；
- 作为功能注释的补充证据。

注意：

- 结构预测计算量大，GPU 强烈推荐；长蛋白可能 OOM。
- 预测结构是模型，不是实验结构；不能仅凭结构预测断言功能。
- 需要记录模型版本、recycle 次数、模型数量、是否使用模板/MSA 等参数。
- 输出文件可能很大，放在 `results/` 并确保被 `.gitignore` 排除。

### 6.8 rRNA、污染与宿主 reads

无参组装对 rRNA/宿主/细菌污染很敏感：

- rRNA 会占用大量 reads，产生高表达的 rRNA contig；
- 宿主/细菌 contig 会混入目标转录本，影响组装指标和注释；
- 如果研究物种是动物，细菌/真菌污染可能来自皮肤、肠道或环境。

可选筛查工具：FastQ Screen、Kraken2、SortMeRNA、barrnap、rRNAfilter 等。处理策略取决于污染比例和研究问题：可以在组装前去除，也可以在组装后识别并过滤 contig。无论哪种，都要在报告中说明。

### 6.9 注释常见坑

- **数据库路径/版本不对**：DIAMOND 的 `--db` 是前缀（不带 `.dmnd`），eggNOG 的 `--dmnd_db` 指向 `.dmnd` 文件；不要混用。
- **NR 子库 taxid 选错**：物种分类号不对会导致目标序列被漏掉。
- **DIAMOND 结果只看 e-value**：低 e-value 不等于高置信度；要看 identity、alignment length、query coverage 和多结构域。
- **注释结果没有基因 ID**：下游富集分析需要基因 ID，注释表必须能和定量矩阵对上。
- **把同源注释当成功能验证**：同源注释是假设，关键结论需要实验或文献支持。
- **把结构预测当功能注释**：结构相似不等于功能相同。

---

## 7. 差异表达分析

### 7.1 统计模型

RNA-seq count 数据通常用负二项分布建模：

- 均值-方差关系：`Var = μ + α μ²`，其中 `α` 是离散度（dispersion）。
- 不同基因的离散度不同；DESeq2/edgeR 通过经验贝叶斯/跨基因共享信息估计离散度，提高小样本下的稳定性。
- 文库大小、基因长度、批次等通过模型中的 normalization factor 和 design 处理。
- 差异检验得到 p-value，再用 Benjamini-Hochberg（BH）控制 FDR。

DESeq2 和 edgeR 都基于负二项模型，但具体实现不同：

- DESeq2：median-of-ratios 归一化，Wald 检验，`lfcShrink` 收缩 log2FC，独立过滤。
- edgeR：TMM 归一化，`glmQLFit`/`glmQLFTest`（quasi-likelihood F-test），或 `exactTest`（简单两组）。
- 两者结果通常相关，但不完全一致；做关键结论时可以把两种方法作为敏感性分析，并报告一致的方向。

### 7.2 设计矩阵

基本形式：

```r
design <- ~ group
```

有多批/配对/个体效应时：

```r
design <- ~ batch + group
```

注意：

- `batch` 要与 `group` 交叉分布；完全混杂时无法校正。
- 参考水平（reference level）决定 `log2FoldChange` 的方向和 `--reference`/`--test` 的设置。
- 多组比较时，需要明确 contrast；不要把所有组塞进模型后只看默认输出。
- 样本量很小时，模型不要过度参数化；每个参数都需要足够的残差自由度。
- 生物学重复是必需的；技术重复不能替代。

### 7.3 DESeq2

本仓库的 [`14_deseq2_analysis.R`](../scripts/14_deseq2_analysis.R) 流程：

1. 读取 count 矩阵和 metadata，按 metadata 顺序重排样本。
2. 过滤低 count 基因（默认 `rowSums(counts) >= 10`）。
3. 构建设计矩阵（`~ group` 或 `~ batch + group`）。
4. `DESeq()` 估计 size factor 和离散度，拟合负二项 GLM。
5. `results()` 得到 log2FC、p-value、padj。
6. `lfcShrink()` 对 log2FC 做收缩（用于可视化更稳定；本仓库默认 `type = "normal"`）。
7. 输出完整结果、差异基因、排序指标、PCA/MA/火山图/样本距离热图。

要点：

- `alpha` 参数影响独立过滤和结果排序；报告时说明。
- DESeq2 默认会做 independent filtering；`padj` 可能比直接用 BH 更保守/不同。
- `lfcShrink` 适合可视化和解释 effect size，但差异基因筛选通常仍基于 unshrunken padj；不要混淆两者。
- Cook's distance 会标记可能的离群样本/基因；高 Cook's distance 的结果要谨慎解释（本仓库脚本保留所有结果，便于检查）。
- 如果 count 是非整数，先四舍五入并说明；更好的做法是用 `tximport`。

### 7.4 edgeR

本仓库的 [`15_edger_analysis.R`](../scripts/15_edger_analysis.R) 流程：

1. 读取 count 和 metadata。
2. `DGEList()`，用 `filterByExpr()` 过滤低表达基因。
3. TMM 归一化：`calcNormFactors()`。
4. 设计矩阵，`estimateDisp()` 估计离散度。
5. `glmQLFit()` + `glmQLFTest()` 做 quasi-likelihood F 检验。
6. `topTags()` 得到 logFC、F、PValue、FDR。
7. 输出完整结果、差异基因、MDS/BCV/volcano/smear 图。

说明：

- 简单两组且没有 batch 时，`exactTest()` 也很常用；有 batch 时用 GLM 更灵活。
- `filterByExpr()` 的过滤规则会受分组大小和文库大小影响；不同过滤参数可能改变基因数和结果。
- TMM 是 edgeR 的默认推荐归一化方式。
- QL F-test 在小样本下通常比 Wald/LRT 更稳健，但也不要忘记检查离散度估计和 MDS。

### 7.5 阈值与结果解读

常用阈值：

```text
FDR (padj) < 0.05 且 |log2FoldChange| >= 1
```

但要注意：

- 阈值不是绝对的；0.05/1 只是常用起点，应根据数据质量、重复数、效应量和研究问题调整。
- 只报告筛选后的基因是不够的；保留完整结果表，报告检验基因数、差异基因数、上/下调数、模型和阈值。
- p-value 小但 effect size 很小（例如 |log2FC| < 0.5）的基因，生物学意义可能有限。
- 小样本、低表达、高离散度的基因统计功效低；阴性结果不等于没有差异。
- 多个对比时要做多重检验；不要在多个 contrast 中挑最显著的那个作为结论。
- 差异分析结果是统计关联，不是因果关系；关键基因需要独立验证（qPCR、Western blot、功能实验等）。

### 7.6 可视化

- **PCA**：用 VST/rlog 转换后的数据，按 group 着色；看样本聚类、离群点和批次。
- **样本距离热图**：欧氏距离 / Poisson distance；看重复之间是否一致。
- **MA plot**：log2FC vs 平均表达量；看表达量相关的偏差。
- **火山图**：log2FC vs -log10(padj)；标记 up/down；注意阈值线。
- **热图**：选 top 差异基因或感兴趣的基因集，用 Z-score 的 log2(TPM+1) 或 VST 值；不要把原始 count 直接画热图。
- **Boxplot**：检查目标基因在各组的表达和离群样本。
- **GSEA 富集曲线**：看 leading edge 和富集方向。

本仓库脚本会输出 PCA、MA、 volcano、sample distance heatmap、MDS、BCV 等；具体文件名见 README 的输出说明。

### 7.7 常见坑

- **把 TPM/FPKM 当 count**：最常见、最严重的错误之一。
- **不检查样本顺序**：metadata 和 count 矩阵列顺序不一致，会导致分组错配。
- **样本标签写错**：见过把 group 1/2 写反导致所有 log2FC 方向相反；最好用已知基因或 PCA 检查。
- **忽略批次**：batch 与 group 交叉时，不校正会引入假差异；完全混杂时无法校正。
- **设计矩阵不满秩**：比如 group 和 batch 完全共线，DESeq2/edgeR 会报错或给出不可解释的结果。
- **过滤太严/太松**：过滤会改变检验基因集和多重检验校正；要记录阈值。
- **只看 padj 不看 effect size**：统计显著不等于生物学显著。
- **不检查离群样本**：PCA/MDS/距离热图是必要的；必要时做敏感性分析（去掉离群样本后结果是否一致）。
- **用 shrunken LFC 做差异筛选**：可以用于可视化/排序，但筛选阈值通常基于 unshrunken padj 和 LFC。

---

## 8. 功能富集与 GSEA

### 8.1 ORA vs GSEA

- **ORA（over-representation analysis）**：先选差异基因（例如 FDR < 0.05 且 |log2FC| >= 1），再检验这些基因在某个基因集中是否过代表。常用超几何检验/Fisher 精确检验。优点是直观；缺点是依赖阈值，阈值外的基因信息被丢弃。
- **GSEA（gene set enrichment analysis）**：不设差异基因阈值，用全部基因的排序指标（如 DESeq2 的 `stat`、log2FC 或 signed -log10 p）做排序，检验基因集是否在排序列表的顶部/底部富集。优点是利用了全部基因信息，适合温和但一致的表达变化；缺点是解释更复杂，受到排序指标和基因集大小影响。

两者互补：ORA 适合“我有一组明确的差异基因”，GSEA 适合“我想看全局通路趋势”。本仓库同时提供两类脚本。

### 8.2 背景基因集

ORA 的背景基因集非常重要：

- 背景应该是**实际进入差异分析并通过过滤的基因**，而不是全基因组所有基因。
- 如果背景用错，富集结果会偏倚（例如背景太大导致假阳性或假阴性）。
- 本仓库的 `16_functional_enrichment.R` 支持 `--background`；建议传入 `rsem_counts_matrix.csv` 的全部基因 ID（即所有被检验的基因）。
- 基因集文件中不在背景里的基因会被忽略；要检查有多少差异基因/背景基因能匹配到基因集。

### 8.3 GO / KEGG ORA

用 `clusterProfiler`：

- **自定义模式**（推荐用于无参/非模式生物）：用 `enricher()`，输入 `TERM2GENE`（term-gene 两列）和可选的 `TERM2NAME`。
- **OrgDb 模式**（模式生物或可靠直系同源映射）：用 `enrichGO()` 和 `enrichKEGG()`，需要对应的 OrgDb 包和正确的 keyType。

本仓库的 [`16_functional_enrichment.R`](../scripts/16_functional_enrichment.R) 支持这两种模式。常用参数：

```bash
Rscript scripts/16_functional_enrichment.R \
  --genes results/deseq2/deseq2_deg_genes.txt \
  --background results/matrix/tested_genes.txt \
  --mode custom \
  --term2gene results/annotation/eggnog/eggnog_go_term2gene.tsv \
  --term2name results/annotation/eggnog/eggnog_go_term2name.tsv \
  --out-dir results/enrichment/go
```

注意：

- `--genes` 文件的第一列是基因 ID；可以是纯文本一行一个，也可以是 CSV 的第一列（脚本会去掉常见表头）。
- `--background` 同样是基因 ID 列表。
- `pvalueCutoff`/`qvalueCutoff` 不是越低越好；0.05 是常用起点，但最终要看基因集大小、匹配率和结果的可解释性。
- GO 条目有冗余（父子关系/重叠基因），显著结果可能需要 `simplify()` 或人工合并；本仓库脚本没有自动做 GO 简化，以避免引入额外依赖。
- KEGG 富集需要正确的物种/ID 类型；非模式生物如果没有 KEGG 注释，不要强行用人类 KEGG。

### 8.4 GSEA

用 `fgsea` 做 pre-ranked GSEA：

```bash
Rscript scripts/17_gsea_analysis.R \
  --ranked results/deseq2/deseq2_ranked.csv \
  --metric-col stat \
  --gmt databases/msigdb.v7.5.1.symbols.gmt \
  --out-dir results/gsea
```

要点：

- 排序指标：DESeq2 用 `stat`（Wald statistic）或 log2FC；edgeR 可以用 `logFC` 或 signed -log10(P)。不要用未经排序/没有方向的指标。
- 基因集大小：常见默认 15–500；太大/太小的基因集统计功效或解释性较差。
- 多重检验：看 `padj`/FDR，不要只看 nominal p-value。
- NES（normalized enrichment score）正负表示富集方向：正 = 在排序列表顶部（例如 treated 中上调），负 = 底部。
- leading edge：贡献最大的一批基因，适合做后续解释。
- fgsea 新版本使用 `nPermSimple`，老版本使用 `nperm`；本仓库脚本会自动检查函数参数，兼容两者。
- 结果要结合基因集来源和物种映射解释；非模式生物的 MSigDB 映射要特别谨慎。

### 8.5 MSigDB 与非模式生物

MSigDB 主要面向人类/模式生物。用于非模式生物时：

- 需要把基因映射到人类同源基因（直系同源映射），并记录映射方法和覆盖度；
- 映射会丢失基因、引入错误同源；结果只能作为假设；
- 也可以用 eggNOG 的 GO/KEGG 条目构建自定义基因集，更贴近本物种；
- 不要直接把非模式生物的 Trinity ID 当成 MSigDB 的 gene symbol。

### 8.6 结果解读

- 富集分析是假设生成，不是功能验证；要结合差异基因、表达方向、基因集大小、文献和实验背景。
- 一个通路显著，不等于该通路所有基因都差异；看 leading-edge 基因和方向。
- GO/KEGG 条目之间有重叠；不要把所有显著条目当成独立发现。
- 如果 ORA 和 GSEA 结果一致，可信度更高；不一致时要检查阈值、背景、基因集和排序指标。
- 报告时写清：基因集来源/版本、背景基因数、匹配基因数、检验方法、阈值、软件版本。

### 8.7 常见坑

- **基因 ID 不匹配**：差异基因是 Trinity ID，基因集是 SYMBOL/ENTREZID，导致 0 个匹配；先检查 ID 体系和映射。
- **背景基因集错误**：背景不是被检验的基因，富集 p-value 会失真。
- **只报告显著条目**：应保留完整结果，说明检验了多少基因集。
- **GO 冗余**：多个相似条目同时显著，需要简化/合并解释。
- **GSEA 用 p-value 排序**：没有方向和效应量的 p-value 不适合作为排序指标；优先用 stat/log2FC 或 signed -log10 p。
- **把 MSigDB 人类结果直接套到非模式生物**：需要同源映射并说明局限。
- **多重检验**：不要只挑 nominal p < 0.05 的条目。

---

## 9. 结果报告与可复现性

### 9.1 建议报告的指标

一个完整的无参转录组分析，至少应报告以下内容：

| 阶段 | 指标 / 内容 | 说明 |
| --- | --- | --- |
| 数据质控 | 样本数、reads 数、Q30、adapter 残留、过滤后 reads 比例 | 每个样本一行 |
| 组装 | 转录本数、总长度、平均长度、N50、最长/最短 | 去冗余前后分别报告 |
| 组装质量 | BUSCO complete/duplicated/fragmented/missing | 注明 lineage 和 BUSCO 版本 |
| 定量 | RSEM 版本、参考转录本数、每样本比对率 | 低比对率样本要说明原因 |
| 注释 | Swiss-Prot/NR/eggNOG 命中数、命中比例、数据库版本 | 区分转录本水平和蛋白水平 |
| 差异分析 | 检验基因数、差异基因数（上/下）、模型公式、阈值、软件版本 | DESeq2/edgeR 分别报告 |
| 富集 | 基因集来源、背景基因数、匹配数、检验方法、阈值、显著条目数 | ORA 和 GSEA 分开 |
| 可复现性 | 软件版本、命令、参数、随机种子、数据库版本 | 放入补充材料/仓库 |

### 9.2 结果解读顺序

建议按“从上游到下游”的顺序排查和解读：

1. **样本 QC**：是否所有样本质量一致？有没有明显离群/污染/标签错?
2. **组装**：完整性、冗余、污染、关键基因是否完整。
3. **定量**：比对率、有效 reads、样本间分布、PCA/距离。
4. **差异表达**：模型是否合理、分组是否清楚、离群样本、阈值。
5. **注释/富集**：基因 ID 匹配率、基因集来源、背景、方向。
6. **生物学解释**：结合实验设计、文献和独立验证。

如果上游 QC 有问题，不要急着解释下游生物学结果；很多“有趣”的差异基因其实是组装/污染/样本标签问题。

### 9.3 可复现性清单

- 记录操作系统、conda 环境、软件版本（`mamba list` / `sessionInfo()`）。
- 记录所有命令行参数、线程数、内存限制。
- 记录参考数据库版本/下载日期（Swiss-Prot、NR、eggNOG、MSigDB、taxdump）。
- 记录随机种子（GSEA、抽样等）。
- 保留完整结果表，不只保留筛选后的差异基因。
- 原始数据、参考库、结果文件不要提交到 Git；用 `.gitignore` 排除。
- 大型数据用公共仓库（GEO/SRA/ENA）或机构存储，Git 只保留脚本、文档、环境文件和少量示例。
- 如果使用 R，保存 `sessionInfo()`；如果使用 Python，保存 `pip freeze`/conda 环境文件。

### 9.4 这个项目适合展示什么

如果把这个流程放进简历/作品集，可以强调：

- **完整的无参分析链路**：从 raw reads 到组装、注释、定量、差异表达和富集，而不是只会跑单个软件。
- **可复现的脚本工程**：参数化脚本、conda 环境、输入输出说明、错误检查、`.gitignore` 防误提交。
- **质量控制意识**：组装/BUSCO、mapping rate、PCA、批次、阈值、多重检验。
- **非模式生物的特殊处理**：taxid 限制的 NR 子库、eggNOG 注释、自定义 TERM2GENE，而不是直接把 Trinity ID 套人类注释。
- **统计与可视化能力**：DESeq2、edgeR、PCA/MA/火山图、GSEA。
- **工程化与文档能力**：README、notes、流程图、参数说明、FAQ。

简历中可以用一两句话概括，例如：

> 整理并开源了一套无参转录组分析流程（Trinity + RSEM + DESeq2/edgeR），包含质控、组装、去冗余、ORF 预测、Swiss-Prot/NR/eggNOG 注释、差异表达与 GO/KEGG/GSEA 富集；提供参数化脚本、conda 环境和完整中文笔记。

（具体表述请按你的真实项目经历调整，避免夸大。）

---

## 10. 常见问题

### Q1：Trinity 组装出很多短转录本/碎片，怎么办？

先检查 reads 质量、adapter、rRNA、覆盖度和 `--min_contig_length`。如果短 contig 很多但 BUSCO 完整，可能是低表达转录本或测序深度不足；如果 BUSCO 也低，可能是组装不完整或污染。可以考虑提高测序深度、合并组装、更换 k-mer/参数或使用其他组装工具。不要只靠提高 `--min_contig_length` 把短转录本“藏起来”。

### Q2：怎么判断组装质量够不够？

至少看 BUSCO（complete/duplicated/fragmented/missing）、seqkit 长度分布、reads 回比率、污染筛查和关键基因完整性。没有绝对阈值；要和同类研究、同类物种、预期转录本数比较。BUSCO 高但大量重复/碎片也要警惕。

### Q3：为什么去冗余后差异基因变少了？

cd-hit-est 可能合并了高度相似的转录本/paralog，导致部分基因的 count 重新分配；如果合并过度，真实差异信号会丢失。检查去冗余阈值（0.99 还是 0.95）、代表序列长度、关键基因是否还在，以及 RSEM 定量是否更稳定。必要时降低去冗余强度或保留全部 isoform。

### Q4：RSEM 比对率低怎么办？

按顺序排查：FastQC/过滤、rRNA/污染、adapter、链特异性方向、样本对应关系、组装完整性/碎片、参考 header 重复、RSEM 索引是否用同一 aligner 构建。低比对率下的定量结果不可信，先解决上游问题。

### Q5：可以不做 TransDecoder，直接用 Trinity 转录本做注释吗？

可以。DIAMOND blastx 可以直接用转录本比对蛋白库；但 TransDecoder 提供蛋白序列，便于 blastp、eggNOG、结构预测和 ORF 完整性评估。是否做取决于研究问题；如果只做基因水平同源注释，blastx 也够用。但用蛋白序列注释通常更灵敏、更符合蛋白功能注释的逻辑。

### Q6：NR 太大跑不动怎么办？

按 taxid 抽取子库（本仓库脚本）、限制物种范围、用 DIAMOND 的 `--sensitive` 而不是 `--more-sensitive`、分块并行、先用小规模测试。注意子库范围会带来灵敏度/偏差的权衡。Swiss-Prot 比 NR 小得多，可以先跑 Swiss-Prot，再用 NR 补充。

### Q7：非模式生物怎么做 GO/KEGG 富集？

优先用 eggNOG-mapper 的 GO/KEGG 注释构建 `TERM2GENE`，用 `clusterProfiler::enricher()` 做 ORA；或者用经过验证的直系同源映射到近缘模式生物的 OrgDb。不要直接把 Trinity ID 传给人类 OrgDb。GSEA 需要自定义 GMT 或同源映射后的 MSigDB，并说明映射覆盖度和局限。

### Q8：DESeq2 和 edgeR 结果不一致，听谁的？

两者模型不同（归一化、离散度、检验统计量、收缩方式），结果不完全一致是正常的。看方向一致、显著性与效应量、离群样本、过滤阈值和设计矩阵；如果结论依赖某一个方法，做敏感性分析并在报告中说明。关键基因用 qPCR/实验验证。

### Q9：只有 2 个生物学重复怎么办？

可以做探索性分析，但统计功效和离群检测能力有限；DESeq2/edgeR 会给出结果，但置信区间较宽。不要过度解读，报告中说明重复数限制。能补样本就补样本；不能补时，用更稳健的方法（如 edgeR QL）并谨慎解释。

### Q10：不同批次/数据集可以合并吗？

可以，但需要：

- 检查批次与分组是否完全混杂；
- 在模型中包含 batch；
- 检查批次效应大小（PCA、样本距离）；
- 必要时用 ComBat/limma removeBatchEffect 做探索性可视化，但差异分析最好在模型中校正，而不是先“校正表达值”再检验；
- 记录合并的数据来源和标准化方法。

### Q11：|log2FC| 阈值选 1 还是 0.5？

取决于研究问题和数据。0.5 更宽松，能检出更多小效应基因，但假阳性/解释难度增加；1 更常见，但可能漏掉温和但一致的表达变化。可以同时报告完整结果，主阈值用 1，敏感性分析用 0.5；结合 GSEA 看通路层面的变化。

### Q12：GSEA 用 `stat` 还是 `log2FC`？

DESeq2 的 `stat` 同时包含效应量和显著性信息，通常更适合 GSEA；`log2FC` 只反映效应量，忽略不确定性。edgeR 可以用 `logFC` 或 signed `-log10(PValue)`。无论用哪个，都要在方法中说明，并检查排序方向。

### Q13：需要做 qPCR 验证吗？

如果要做机制/功能结论，建议验证关键基因；如果只是流程练习/方法展示，统计结果和 QC 是重点。qPCR 验证不能替代生物学重复和正确的统计设计，但可以提高结论可信度。

### Q14：为什么仓库不包含原始数据和结果？

原始数据体积大、可能涉及未发表/隐私/许可问题；Git 不适合存大文件。仓库只保留脚本、文档、环境和少量合成示例。真实数据应放在 GEO/SRA/ENA 或机构存储，结果用单独的报告/附件分享。

### Q15：如何用示例数据检查脚本？

按 README 的“用模拟数据跑通下游”部分，依次运行 14–17 号 R 脚本。示例数据是合成数据，只用于检查输入格式、列名和脚本能否运行，不代表生物学结论。

### Q16：如何更新数据库？

记录当前版本，下载新版后重新建索引/数据库，并用同一批数据比较新旧注释差异。不要混用不同版本的 NR、accession2taxid、eggNOG、MSigDB。大型数据库更新要预留磁盘和时间。

### Q17：链特异性数据怎么设置 RSEM？

先确定建库方向和 reads 方向，再用 `--forward-prob 0` 或 `1`。不同试剂盒（dUTP、ligation-based）方向不同；最可靠的方法是用已知正负链基因或专门的链特异性检查工具确认，而不是照搬别人的参数。

### Q18：可以跳过 BUSCO 吗？

可以，但 BUSCO 是评估组装完整性的重要指标，尤其是非模式生物。没有 BUSCO 时，至少用 seqkit、reads 回比率、关键基因检查和污染筛查。不要只报告“组装了多少条转录本”。

---

## 11. 参数速查

| 工具/脚本 | 关键参数 | 作用 / 建议 |
| --- | --- | --- |
| Trinity | `--CPU`、`--max_memory` | 线程与内存上限；先看机器资源，`--max_memory` 不是硬保证 |
| Trinity | `--min_contig_length` | 过滤短 contig；300–500 常用 |
| Trinity | `--no_normalize_reads` | 关闭 in silico normalization；大数据集可省内存，但可能影响低丰度转录本 |
| cd-hit-est | `-c` | 相似度阈值；0.99 严格，0.95 更激进 |
| cd-hit-est | `-aS`、`-G` | 短序列覆盖度与局部/全局相似度；常用 `-aS 0.9 -G 0` |
| cd-hit-est | `-M`、`-T` | 内存上限与线程数 |
| TransDecoder | `--single_best_only` | 每个转录本一个最优 ORF；需要 isoform 时去掉 |
| TransDecoder | `-m` | 最小蛋白长度；按物种/研究调整 |
| RSEM | `--forward-prob` | 链特异性方向；0.5 无链特异性，0/1 有链特异性 |
| RSEM | `--estimate-rspd`、`--no-bam-output` | 起始位置分布；是否保留 BAM |
| DIAMOND | `--evalue`、`--max-target-seqs` | 灵敏度/速度权衡；最佳命中通常 `--max-target-seqs 1` |
| DIAMOND | `--more-sensitive` / `--sensitive` | 更高灵敏度 vs 更快 |
| eggNOG-mapper | `--evalue`、`--data_dir`、`--dmnd_db` | 注释阈值与数据库路径 |
| DESeq2 | `--reference`、`--test` | 对比方向和参考组 |
| DESeq2 | `--padj`、`--log2fc`、`--min-count` | FDR、效应量、低 count 过滤 |
| edgeR | `--reference`、`--test` | 对比方向 |
| edgeR | `--padj`、`--log2fc` | FDR、效应量 |
| clusterProfiler | `--mode`、`--term2gene`、`--background` | 自定义基因集/背景 |
| fgsea | `--metric-col`、`--min-size`、`--max-size`、`--nperm` | 排序指标、基因集大小、置换次数 |

---

## 12. 参考与致谢

### 工具与文档

- [Trinity](https://github.com/trinityrnaseq/trinityrnaseq/wiki)
- [RSEM](https://github.com/deweylab/RSEM)
- [TransDecoder](https://github.com/TransDecoder/TransDecoder/wiki)
- [CD-HIT](https://github.com/weizhongli/cdhit/wiki)
- [DIAMOND](https://github.com/bbuchfink/diamond/wiki)
- [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper/wiki)
- [BUSCO](https://busco.ezlab.org/)
- [fastp](https://github.com/OpenGene/fastp)
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC](https://multiqc.info/)
- [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html)
- [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- [clusterProfiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html)
- [fgsea](https://bioconductor.org/packages/release/bioc/html/fgsea.html)
- [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/)
- [GSEA](https://www.gsea-msigdb.org/gsea/index.jsp)
- [ColabFold](https://github.com/sokrypton/ColabFold)
- [NCBI Taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/)

### 公开练习数据

- [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)：airway smooth muscle cells 的 dexamethasone 处理数据，常用于 DESeq2/edgeR 教学和练习。本仓库不包含该数据集；需要时从 GEO/ENA 下载。

### 致谢

本笔记的形成参考了基因学苑 RNA-seq 课程、各工具的官方文档、Bioconductor 教程和公开数据集。课程讲义版权归原作者，本仓库未分发其 PDF 或正文；本笔记为个人学习的原创总结。如果发现错误或更好的实践，欢迎通过 GitHub issue 交流。

---

*最后更新：2026-12。*


