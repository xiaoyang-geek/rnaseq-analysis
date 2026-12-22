# 无参转录组（De Novo RNA-seq）分析项目总结

> 一句话版本：从双端 FASTQ 出发，用 **Trinity** 组装、**cd-hit-est** 去冗余、**TransDecoder** 预测 ORF、**RSEM** 定量、**DIAMOND / eggNOG-mapper** 注释，再用 **DESeq2 / edgeR** 做差异表达、**clusterProfiler / fgsea** 做功能富集的一套无参转录组分析流程。

- 仓库：[xiaoyang-geek/rnaseq-analysis](https://github.com/xiaoyang-geek/rnaseq-analysis)
- 作者：xiaoyang · [@xiaoyang-geek](https://github.com/xiaoyang-geek)
- 类型：学习笔记 + 可复用脚本 + 可复现环境
- 适用场景：非模式生物、没有参考基因组、参考基因组质量差，或需要发现新转录本 / 新可变剪接的 bulk RNA-seq

---

## 1. 项目背景与目标

无参转录组不是“没有参考也能随便跑”的流程。没有基因组坐标，后续的定量、注释和差异分析都依赖组装结果，因此项目目标不是只把软件串起来，而是整理出一套：

1. **完整**：从原始 reads 到差异表达和功能富集，覆盖主要分析环节；
2. **可复现**：脚本参数化，环境用 conda 固定，输入输出路径统一；
3. **可检查**：每个阶段有错误检查、日志和中间结果，方便定位问题；
4. **可解释**：不仅给命令，还解释关键参数、统计假设和常见坑；
5. **可展示**：README、流程图、笔记、PDF 和简历描述都能直接使用。

本项目以 **Trinity + RSEM + DESeq2/edgeR** 为主线，重点解决三个问题：

- 没有参考基因组时，如何得到可靠的转录本参考？
- 如何评估组装质量，并把组装结果可靠地定量？
- 非模式生物没有现成的注释包，如何做功能注释和富集分析？

---

## 2. 技术路线

![无参转录组分析流程](docs/images/pipeline.png)

```text
Raw paired-end FASTQ
        │
        ▼
fastp 质控过滤
        │
        ▼
Trinity 逐样本组装
        │
        ▼
最长 isoform + 样本前缀 + cd-hit-est 去冗余
        │
        ├──────────────────────────────┐
        ▼                              ▼
TransDecoder 预测 ORF              RSEM 建索引 + 定量
        │                              │
        ▼                              ▼
DIAMOND / eggNOG-mapper 注释       count / TPM / FPKM 矩阵
        │                              │
        └──────────────┬───────────────┘
                       ▼
          DESeq2 / edgeR 差异表达
                       │
                       ▼
          GO / KEGG ORA + GSEA
                       │
                       ▼
              PCA / MA / 火山图 / 富集图
```

### 四个阶段

| 阶段 | 做什么 | 关键工具 |
| --- | --- | --- |
| 01 数据质控 | adapter 去除、低质量过滤、 reads 统计 | fastp、FastQC、MultiQC |
| 02 从头组装 | 逐样本组装、最长 isoform、样本前缀、去冗余 | Trinity、cd-hit-est |
| 03 注释与定量 | ORF 预测、功能注释、转录本定量、表达矩阵 | TransDecoder、DIAMOND、eggNOG-mapper、RSEM |
| 04 差异与功能 | 差异表达、GO/KEGG 富集、GSEA、可视化 | DESeq2、edgeR、clusterProfiler、fgsea |

---

## 3. 仓库里有什么

| 内容 | 位置 | 说明 |
| --- | --- | --- |
| 项目总览 | [`README.md`](README.md) | 快速开始、脚本索引、环境版本、方法要点 |
| 单文件总结 | [`SUMMARY.md`](SUMMARY.md) | 当前这个文件 |
| 完整笔记 | [`docs/denovo-rnaseq-notes.md`](docs/denovo-rnaseq-notes.md) | 原理、参数、统计方法、FAQ，约 1000 行 |
| PDF 笔记 | [`docs/denovo-rnaseq-notes.pdf`](docs/denovo-rnaseq-notes.pdf) | 31 页，适合直接分享 / 打印 |
| 流程图 | [`docs/images/pipeline.png`](docs/images/pipeline.png) / [`.svg`](docs/images/pipeline.svg) | 可编辑矢量图 |
| 上游与注释脚本 | [`scripts/`](scripts/) | 17 个 Shell/R 脚本 |
| conda 环境 | [`environment/denovo-rnaseq.yaml`](environment/denovo-rnaseq.yaml) | 主流程环境 |
| ColabFold 环境 | [`environment/colabfold.yaml`](environment/colabfold.yaml) | 可选的结构预测环境 |
| 示例数据 | [`examples/`](examples/) | 合成 counts、metadata、TERM2GENE、GMT 等 |
| 演示数据生成器 | [`examples/generate_demo_data.py`](examples/generate_demo_data.py) | 固定随机种子，便于复现 |

**不包含**：真实原始测序数据、参考数据库、组装/定量结果、课程版权 PDF、未发表手稿。详见第 9 节。

---

## 4. 分析流程与脚本

| 阶段 | 脚本 | 作用 |
| --- | --- | --- |
| 质控 | `01_fastp_trim.sh` | 批量 fastp 过滤，输出 clean reads 与 HTML/JSON 报告 |
| 组装 | `02_trinity_assembly.sh` | 逐样本 Trinity 从头组装 |
| 去冗余 | `03_prepare_reference.sh` | 最长 isoform、样本前缀、重复 header 检查、cd-hit-est |
| ORF | `04_transdecoder.sh` | TransDecoder LongOrfs + Predict |
| 组装评估 | `05_assembly_qc.sh` | seqkit stats；BUSCO 完整性（可选） |
| 定量 | `06_rsem_quant.sh` | RSEM 建索引、批量定量、汇总比对率 |
| 表达矩阵 | `07_merge_expression.R` | 合并 RSEM `genes.results` 为 count / TPM / FPKM 矩阵 |
| 注释 | `08_annotate_swissprot.sh` | DIAMOND blastx/blastp 比对 Swiss-Prot |
| 注释 | `09_prepare_nr_subset.sh` | taxonkit + csvtk + seqtk 抽取 NR 子库并建 DIAMOND 库 |
| 注释 | `10_annotate_nr.sh` | DIAMOND 比对 NR，支持转录本分块并行 |
| 注释 | `11_eggnog_annotate.sh` | eggNOG-mapper 注释 |
| 注释 | `12_parse_eggnog.R` | 提取 GO / KEGG TERM2GENE 与注释表 |
| 结构预测 | `13_colabfold_predict.sh` | ColabFold 蛋白结构预测（可选） |
| 差异表达 | `14_deseq2_analysis.R` | DESeq2：过滤、DESeq、PCA、MA、火山图、差异基因表 |
| 差异表达 | `15_edger_analysis.R` | edgeR：TMM、QL GLM、MDS、BCV、火山图 |
| 功能富集 | `16_functional_enrichment.R` | 自定义 TERM2GENE 或 OrgDb 的 GO/KEGG ORA |
| GSEA | `17_gsea_analysis.R` | fgsea 排序富集与 top 通路图 |

---

## 5. 关键设计决策

### 5.1 逐样本组装，再合并去冗余

- 每个样本单独用 Trinity 组装，保留样本来源和样本特异性转录本；
- 合并前给每个转录本 ID 加样本前缀，避免不同样本的 `TRINITY_DN...` ID 冲突；
- 合并后用 `cd-hit-est` 在 99% 相似度、90% 短序列覆盖度下去除近重复序列；
- 同时提供 seqkit 和 BUSCO 作为组装质量评估。

**取舍**：逐样本组装计算量更大、冗余更多；合并组装覆盖度更好，但跨样本嵌合风险更高。流程选择前者，并在笔记里讨论了两种策略的适用场景。

### 5.2 最长 isoform 与基因水平分析

Trinity 的同一个基因可能输出多个 isoform。为了做清晰的基因水平差异表达，流程用 Trinity 自带工具提取每个 gene 的最长 isoform。笔记里也说明了这个简化策略的局限：

- 会丢失 isoform 层面的信息；
- 不适合研究可变剪接或 isoform 转换；
- 如果需要 isoform 水平分析，应保留全部转录本并结合 `tximport` 等方法。

### 5.3 差异分析用 count，不用 TPM/FPKM

- RSEM 输出 `expected_count`、TPM、FPKM；
- 差异分析使用四舍五入后的 `expected_count`，交给 DESeq2/edgeR 的负二项模型处理文库大小和离散度；
- TPM/FPKM 用于可视化、热图和样本间表达水平比较；
- 笔记中说明了 `tximport` 的更严谨做法，以及为什么不能把 TPM 当 count 输入。

### 5.4 非模式生物的注释与富集

非模式生物没有现成的 OrgDb，流程因此：

- 用 DIAMOND 比对 Swiss-Prot；
- 按 taxid 从 NR 中抽取子库，控制计算量和搜索范围；
- 用 eggNOG-mapper 得到 GO / KEGG / COG / Pfam；
- 用 `12_parse_eggnog.R` 构建自定义 `TERM2GENE`，再用 `clusterProfiler::enricher()` 做 ORA；
- 只有在有可靠直系同源映射或近缘模式生物 OrgDb 时，才使用 `enrichGO` / `enrichKEGG`。

这避免了“把 Trinity ID 直接丢给人类注释包”的常见错误。

### 5.5 统计设计与可复现性

- 差异分析支持 `~ group` 和 `~ batch + group` 两种设计；
- 检查 batch 是否与 group 混杂、是否每组只有一个 batch；
- 输出完整结果表、差异基因列表、PCA/MA/火山图、样本距离热图、MDS/BCV 图；
- 记录 `sessionInfo()`、软件版本、阈值和随机种子；
- 用 `.gitignore` 排除原始数据、数据库、结果和 R 中间文件。

---

## 6. 项目亮点与能力展示

- **完整的无参分析链路**：不是只会跑单个软件，而是覆盖质控、组装、去冗余、ORF、定量、注释、差异表达和富集。
- **脚本工程化**：17 个参数化脚本，有参数解析、输入检查、输出检查、日志和跳过已完成步骤的逻辑。
- **可复现环境**：conda YAML + R 包安装脚本，区分主流程和可选的 ColabFold 环境。
- **统计意识**：负二项模型、TMM / median-of-ratios、批次、参考水平、FDR、效应量、GSEA 排序指标。
- **非模式生物经验**：NR taxid 子库、eggNOG 注释、自定义 TERM2GENE、GO/KEGG 结果解释。
- **文档与展示**：README、约 1000 行中文笔记、31 页 PDF、流程图、FAQ、参数速查表。
- **诚实的数据边界**：不伪造真实结果，示例数据明确标注为合成数据，原始数据和版权材料不上传。

---

## 7. 简历 / 作品集写法

### 一句话版本

> 整理并开源了一套无参转录组分析流程（Trinity + RSEM + DESeq2/edgeR），覆盖质控、从头组装、去冗余、ORF 预测、Swiss-Prot/NR/eggNOG 功能注释、差异表达与 GO/KEGG/GSEA 富集；提供参数化脚本、conda 环境、流程图和完整中文笔记。

### 项目符号版本

- 搭建无参转录组分析流程：fastp 质控 → Trinity 逐样本组装 → 最长 isoform + cd-hit-est 去冗余 → TransDecoder ORF → RSEM 定量 → DIAMOND/eggNOG-mapper 注释 → DESeq2/edgeR 差异表达 → clusterProfiler/fgsea 富集。
- 针对非模式生物，使用 taxid 限制的 NR 子库和 eggNOG 注释构建自定义 `TERM2GENE`，避免直接套用模式生物注释包。
- 编写 17 个参数化 Shell/R 脚本，加入输入输出检查、日志、批次设计校验和完整结果输出，并用 conda 固定环境。
- 整理约 1000 行中文分析笔记和 31 页 PDF，包含参数解释、统计假设、常见问题和可复现性清单。

### 面试可展开的点

- 为什么选择无参而不是有参？如何判断组装质量？
- 为什么取最长 isoform？这样做会丢失什么？
- 为什么差异分析用 count 而不是 TPM？
- 非模式生物怎么做 GO/KEGG 富集？背景基因集怎么选？
- DESeq2 和 edgeR 的设计矩阵、归一化和检验有什么区别？
- 如何检查 batch 混杂、样本离群和多重检验？

> 请根据你的真实项目经历调整措辞；这个仓库目前是流程与笔记整理，不包含某个具体物种的真实项目结果。

---

## 8. 验证情况与限制

已经完成的检查：

- 所有 Shell 脚本通过 `bash -n` 语法检查；
- 所有 R 脚本通过 `R` 语法解析；
- `07_merge_expression.R` 和 `12_parse_eggnog.R` 用合成输入实际运行通过；
- `01/02/03/04/06` 用桩程序验证了输入输出路径和样例逻辑；
- Markdown 本地链接、代码块和 PDF 渲染已检查。

尚未完成的部分：

- 本机没有安装 DESeq2/edgeR/clusterProfiler 等 Bioconductor 包，`14–17` 只做了语法解析，没有做完整下游实跑；
- 仓库不包含真实项目数据，因此没有真实组装指标、差异基因数或富集结果；
- 实际使用时需要先按 [`environment/denovo-rnaseq.yaml`](environment/denovo-rnaseq.yaml) 创建环境，并下载 Swiss-Prot、NR、eggNOG、MSigDB 等数据库。

---

## 9. 数据与版权说明

- **不包含原始测序数据**：FASTQ/BAM/SRA 等大文件不进入 Git；
- **不包含参考数据库**：Swiss-Prot、NR、eggNOG、MSigDB 等需要用户自行下载；
- **不包含组装和定量结果**：结果体积大，且可能涉及未发表数据；
- **不包含课程版权 PDF**：原课程讲义标注“版权所有，请勿传播”，未上传；
- **不包含未发表手稿**：原始项目中的论文草稿未上传；
- **示例数据是合成的**：[`examples/generate_demo_data.py`](examples/generate_demo_data.py) 用固定种子生成，只用于演示输入格式，没有生物学意义；
- 脚本中的内部服务器路径和用户名已替换为参数或相对路径。

---

## 10. 快速开始

```bash
git clone https://github.com/xiaoyang-geek/rnaseq-analysis.git
cd rnaseq-analysis

mamba env create -f environment/denovo-rnaseq.yaml
mamba activate denovo-rnaseq

# 上游：质控 → 组装 → 去冗余 → ORF → RSEM → 矩阵
bash scripts/01_fastp_trim.sh --raw-dir raw --out-dir results/qc --threads 8
bash scripts/02_trinity_assembly.sh --clean-dir results/qc/clean --out-dir results/assembly --threads 16 --max-memory 100G
bash scripts/03_prepare_reference.sh --assembly-dir results/assembly --out-dir results/reference --threads 16
bash scripts/04_transdecoder.sh --transcripts results/reference/all_cdhit.fasta --out-dir results/orf
bash scripts/06_rsem_quant.sh --clean-dir results/qc/clean --reference results/reference/all_cdhit.fasta --out-dir results/rsem --threads 8
Rscript scripts/07_merge_expression.R --quant-dir results/rsem/samples --out-dir results/matrix

# 下游：差异表达 → 富集 → GSEA
Rscript scripts/14_deseq2_analysis.R --counts results/matrix/rsem_counts_matrix.csv --metadata my_metadata.csv --out-dir results/deseq2
Rscript scripts/15_edger_analysis.R --counts results/matrix/rsem_counts_matrix.csv --metadata my_metadata.csv --out-dir results/edger
```

完整命令、注释和参数说明见 [`README.md`](README.md) 和 [`docs/denovo-rnaseq-notes.md`](docs/denovo-rnaseq-notes.md)。

---

## 11. 后续可以扩展的方向

- 补充真实项目的组装指标（转录本数、N50、BUSCO、mapping rate）和差异表达结果；
- 把流程改写成 Snakemake / Nextflow，支持断点续跑和集群并行；
- 增加自动化测试和 CI；
- 增加 16S / 宏基因组相关仓库的交叉链接；
- 如果以后做单细胞或全长转录组，可以在此基础上扩展。

---

## 12. 相关链接

- [README.md](README.md) — 项目总览与快速开始
- [完整笔记](docs/denovo-rnaseq-notes.md) — 原理、参数、统计和 FAQ
- [PDF 笔记](docs/denovo-rnaseq-notes.pdf) — 31 页渲染版
- [脚本目录](scripts/) — 17 个脚本
- [环境文件](environment/denovo-rnaseq.yaml) — conda 环境
- [示例数据](examples/) — 合成演示数据
- [16s-analysis](https://github.com/xiaoyang-geek/16s-analysis) — 另一个 16S 扩增子分析仓库
