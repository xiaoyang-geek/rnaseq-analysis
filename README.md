# 无参转录组（De Novo RNA-seq）分析流程

> 从双端 FASTQ 到 Trinity 组装、功能注释、RSEM 定量与差异表达分析的学习笔记和可复用脚本。

> 作者：xiaoyang · GitHub: [@xiaoyang-geek](https://github.com/xiaoyang-geek)

> 想先快速了解整个项目？看单文件总结：[SUMMARY.md](SUMMARY.md)。

![Trinity](https://img.shields.io/badge/Trinity-2.11.0-2E8B57)
![RSEM](https://img.shields.io/badge/RSEM-expression%20quantification-4B8BBE)
![R](https://img.shields.io/badge/R-4.3-276DC3?logo=r&logoColor=white)
![DESeq2](https://img.shields.io/badge/DESeq2-Bioconductor-1F78B4)
![edgeR](https://img.shields.io/badge/edgeR-Bioconductor-2171B5)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20WSL-lightgrey)

## 项目简介

本仓库整理了我学习无参转录组（de novo RNA-seq）分析时形成的笔记、流程命令和可复用脚本。流程以 **Trinity 2.11 / RSEM** 为核心，覆盖从没有参考基因组的双端 FASTQ 到转录本组装、去冗余、ORF 预测、功能注释、表达定量、差异表达和功能富集的完整路径，适用于非模式生物或参考基因组质量不佳的场景。

仓库只保留文档、脚本、环境文件和格式示例，**不包含原始测序数据、参考数据库、组装结果或分析产物**。下游差异表达部分也用公开的 airway 数据集（GSE52778）做过练习；`examples/` 里的 counts 是模拟数据，仅用于演示输入格式和脚本运行。

## 分析内容

- 双端 FASTQ 质控与过滤：fastp，FastQC / MultiQC
- 逐样本 Trinity 从头组装，最长 isoform 提取，样本前缀与 cd-hit-est 去冗余
- 组装质量评估：seqkit 统计、BUSCO 完整性（可选）
- TransDecoder 预测 ORF 与蛋白序列
- RSEM 建立索引并定量，合并 count / TPM / FPKM 矩阵
- 功能注释：DIAMOND 比对 Swiss-Prot 与 NR；按 taxid 抽取 NR 子库；eggNOG-mapper 获取 GO / KEGG / COG / Pfam
- 蛋白结构预测：ColabFold（可选）
- 差异表达：DESeq2 与 edgeR（负二项 GLM、离散度估计；DESeq2 median-of-ratios / edgeR TMM 归一化）
- 功能富集与 GSEA：clusterProfiler / fgsea
- 可视化：PCA、样本距离热图、MA / 火山图、富集点图 / 条形图、GSEA 富集曲线

## 流程总览

![无参转录组分析流程](docs/images/pipeline.png)

> ① 数据质控 → ② 从头组装 → ③ 注释与定量 → ④ 差异与功能。实线为主流程，虚线为可选步骤。可编辑矢量图：[pipeline.svg](docs/images/pipeline.svg)。

一句话版本：

```text
FASTQ → fastp → Trinity → longest isoform → cd-hit-est → TransDecoder / RSEM → DIAMOND / eggNOG-mapper → DESeq2 / edgeR → ORA / GSEA
```

## 仓库结构

```text
rnaseq-analysis/
├── README.md
├── SUMMARY.md                          # 单文件项目总结
├── docs/
│   ├── denovo-rnaseq-notes.md          # 完整的中文分析笔记
│   ├── denovo-rnaseq-notes.pdf         # 笔记的 PDF 版
│   └── images/
│       ├── pipeline.png                # 流程总览图
│       └── pipeline.svg                # 可编辑矢量图
├── environment/
│   ├── denovo-rnaseq.yaml              # 主流程 conda 环境
│   ├── colabfold.yaml                  # 可选的结构预测环境
│   └── install_r_packages.R            # 单独安装 R 包时使用
├── examples/
│   ├── generate_demo_data.py           # 生成模拟示例数据
│   ├── samplesheet.csv                 # 上游样本表格式示例
│   ├── demo_counts.csv                 # 模拟 counts（500 基因 × 6 样本）
│   ├── demo_metadata.csv               # 模拟分组信息
│   ├── demo_deg_genes.txt              # 模拟差异基因列表
│   ├── demo_background_genes.txt       # 模拟背景基因
│   ├── demo_ranked.csv                 # 模拟 GSEA 排序指标
│   ├── demo_term2gene.tsv              # 模拟 TERM2GENE
│   ├── demo_term2name.tsv              # 模拟 TERM2NAME
│   └── demo_genesets.gmt               # 模拟 GMT
├── scripts/
│   ├── 01_fastp_trim.sh                # 双端 FASTQ 质控与过滤
│   ├── 02_trinity_assembly.sh          # 逐样本 Trinity 组装
│   ├── 03_prepare_reference.sh         # 最长 isoform + 前缀 + cd-hit-est
│   ├── 04_transdecoder.sh              # ORF 预测
│   ├── 05_assembly_qc.sh               # seqkit / BUSCO（可选）
│   ├── 06_rsem_quant.sh                # RSEM 建索引与定量
│   ├── 07_merge_expression.R           # 合并 count / TPM / FPKM 矩阵
│   ├── 08_annotate_swissprot.sh        # DIAMOND 比对 Swiss-Prot
│   ├── 09_prepare_nr_subset.sh         # 按 taxid 抽取 NR 子库
│   ├── 10_annotate_nr.sh               # DIAMOND 比对 NR
│   ├── 11_eggnog_annotate.sh           # eggNOG-mapper 注释
│   ├── 12_parse_eggnog.R               # 提取 GO / KEGG TERM2GENE
│   ├── 13_colabfold_predict.sh         # ColabFold 结构预测（可选）
│   ├── 14_deseq2_analysis.R            # DESeq2 差异表达
│   ├── 15_edger_analysis.R             # edgeR 差异表达
│   ├── 16_functional_enrichment.R      # GO / KEGG ORA
│   └── 17_gsea_analysis.R              # fgsea GSEA
├── .gitattributes
└── .gitignore
```

## 快速开始

> 以下命令默认在仓库根目录执行，环境为 Linux / WSL。请按机器内存和 CPU 调整线程数与 `--max-memory`。

### 1. 获取仓库

```bash
git clone https://github.com/xiaoyang-geek/rnaseq-analysis.git
cd rnaseq-analysis
```

### 2. 创建环境

```bash
mamba env create -f environment/denovo-rnaseq.yaml
mamba activate denovo-rnaseq
```

如果使用 conda，把 `mamba` 换成 `conda` 即可。也可以把 R 包单独装到已有的 R 环境中：

```bash
Rscript environment/install_r_packages.R
```

### 3. 准备输入

```bash
mkdir -p raw results
# 把双端 reads 放到 raw/：
# raw/<sample>_1.fastq.gz
# raw/<sample>_2.fastq.gz
```

样本表格式见 [`examples/samplesheet.csv`](examples/samplesheet.csv)；下游差异分析使用的 metadata 只需要 `sample,group` 两列，可选 `batch`：

```text
sample,group
ctrl_1,control
ctrl_2,control
trt_1,treated
trt_2,treated
```

### 4. 上游：质控、组装、定量

```bash
# 1) fastp 过滤
bash scripts/01_fastp_trim.sh --raw-dir raw --out-dir results/qc --threads 8

# 2) 逐样本 Trinity 组装
bash scripts/02_trinity_assembly.sh \
  --clean-dir results/qc/clean --out-dir results/assembly \
  --threads 16 --max-memory 100G

# 3) 最长 isoform、样本前缀、cd-hit-est 去冗余
bash scripts/03_prepare_reference.sh \
  --assembly-dir results/assembly --out-dir results/reference --threads 16

# 4) TransDecoder 预测 ORF
bash scripts/04_transdecoder.sh \
  --transcripts results/reference/all_cdhit.fasta --out-dir results/orf

# 5) 可选：seqkit + BUSCO 组装质量评估
bash scripts/05_assembly_qc.sh \
  --transcripts results/reference/all_cdhit.fasta --out-dir results/qc_assembly --threads 8

# 6) RSEM 建索引并定量所有样本
bash scripts/06_rsem_quant.sh \
  --clean-dir results/qc/clean --reference results/reference/all_cdhit.fasta \
  --out-dir results/rsem --threads 8

# 7) 合并 count / TPM / FPKM 矩阵
Rscript scripts/07_merge_expression.R \
  --quant-dir results/rsem/samples --out-dir results/matrix
```

### 5. 功能注释（可选）

```bash
# Swiss-Prot（需要先下载并解压 swissprot 到 databases/swissprot/swissprot）
bash scripts/08_annotate_swissprot.sh \
  --transcripts results/reference/all_cdhit.fasta \
  --proteins results/orf/all_cdhit.fasta.transdecoder.pep \
  --swissprot-fasta databases/swissprot/swissprot \
  --db databases/swissprot/swissprot \
  --out-dir results/annotation/swissprot --threads 8

# NR：先按 taxid 抽取子库（示例为 Vertebrata 7742），再比对
bash scripts/09_prepare_nr_subset.sh \
  --nr-fasta databases/nr/nr.gz \
  --accession2taxid databases/nr/prot.accession2taxid \
  --db-dir databases/nr/vertebrata --taxid 7742 --threads 8

bash scripts/10_annotate_nr.sh \
  --transcripts results/reference/all_cdhit.fasta \
  --proteins results/orf/all_cdhit.fasta.transdecoder.pep \
  --nr-db databases/nr/vertebrata/nr_7742 \
  --out-dir results/annotation/nr --threads 8

# eggNOG-mapper（GO / KEGG / COG / Pfam）
bash scripts/11_eggnog_annotate.sh \
  --proteins results/orf/all_cdhit.fasta.transdecoder.pep \
  --dmnd-db databases/eggnog/eggnog_proteins.dmnd \
  --data-dir databases/eggnog \
  --out-dir results/annotation/eggnog --threads 8

# 从 eggNOG 输出提取 GO / KEGG TERM2GENE
Rscript scripts/12_parse_eggnog.R \
  --annotations results/annotation/eggnog/eggnog.emapper.annotations \
  --out-dir results/annotation/eggnog

# 可选：ColabFold 蛋白结构预测
bash scripts/13_colabfold_predict.sh \
  --proteins results/orf/all_cdhit.fasta.transdecoder.pep \
  --out-dir results/structure --num-models 1 --num-recycle 3
```

> 数据库体积较大，建议放在仓库外的 `databases/` 目录，`.gitignore` 已排除常见数据库与中间文件。NR 子库构建可能耗时数小时并占用大量磁盘，先确认机器资源。

### 6. 下游：差异表达与功能富集

```bash
# DESeq2
Rscript scripts/14_deseq2_analysis.R \
  --counts results/matrix/rsem_counts_matrix.csv \
  --metadata my_metadata.csv \
  --out-dir results/deseq2 \
  --reference control --test treated

# edgeR（可选，作为敏感性分析）
Rscript scripts/15_edger_analysis.R \
  --counts results/matrix/rsem_counts_matrix.csv \
  --metadata my_metadata.csv \
  --out-dir results/edger \
  --reference control --test treated

# 用 DESeq2 得到的差异基因做自定义 GO ORA
# 背景基因 = 差异分析实际检验的基因（这里取合并矩阵的全部基因）
cut -d',' -f1 results/matrix/rsem_counts_matrix.csv | tail -n +2 > results/matrix/tested_genes.txt

Rscript scripts/16_functional_enrichment.R \
  --genes results/deseq2/deseq2_deg_genes.txt \
  --background results/matrix/tested_genes.txt \
  --mode custom \
  --term2gene results/annotation/eggnog/eggnog_go_term2gene.tsv \
  --term2name results/annotation/eggnog/eggnog_go_term2name.tsv \
  --out-dir results/enrichment/go

# GSEA（用 DESeq2 的 stat 排序）
Rscript scripts/17_gsea_analysis.R \
  --ranked results/deseq2/deseq2_ranked.csv \
  --metric-col stat \
  --gmt databases/msigdb.v7.5.1.symbols.gmt \
  --out-dir results/gsea
```

### 7. 用模拟数据跑通下游

不准备真实数据时，可以直接用 `examples/` 中的模拟数据验证 R 脚本：

```bash
Rscript scripts/14_deseq2_analysis.R \
  --counts examples/demo_counts.csv --metadata examples/demo_metadata.csv \
  --out-dir results/demo_deseq2

Rscript scripts/15_edger_analysis.R \
  --counts examples/demo_counts.csv --metadata examples/demo_metadata.csv \
  --out-dir results/demo_edger

Rscript scripts/16_functional_enrichment.R \
  --genes examples/demo_deg_genes.txt \
  --background examples/demo_background_genes.txt \
  --mode custom \
  --term2gene examples/demo_term2gene.tsv \
  --term2name examples/demo_term2name.tsv \
  --out-dir results/demo_enrichment

Rscript scripts/17_gsea_analysis.R \
  --ranked examples/demo_ranked.csv \
  --gmt examples/demo_genesets.gmt \
  --out-dir results/demo_gsea
```

> `examples/` 里的 counts、分组和基因集均为模拟数据，只用于检查输入格式和脚本是否能运行，没有生物学意义。

## 脚本索引

<details>
<summary>查看全部 17 个脚本</summary>

| 阶段 | 脚本 | 作用 |
| --- | --- | --- |
| 质控 | `01_fastp_trim.sh` | 批量 fastp 过滤，输出 clean reads 与 HTML/JSON 报告 |
| 组装 | `02_trinity_assembly.sh` | 逐样本 Trinity 从头组装 |
| 去冗余 | `03_prepare_reference.sh` | 最长 isoform、样本前缀、重复 header 检查、cd-hit-est |
| ORF | `04_transdecoder.sh` | TransDecoder LongOrfs + Predict |
| 组装评估 | `05_assembly_qc.sh` | seqkit stats；BUSCO 完整性（可选） |
| 定量 | `06_rsem_quant.sh` | RSEM 建索引、批量定量、汇总比对率 |
| 矩阵 | `07_merge_expression.R` | 合并 RSEM `genes.results` 为 count/TPM/FPKM 矩阵 |
| 注释 | `08_annotate_swissprot.sh` | DIAMOND blastx/blastp 比对 Swiss-Prot |
| 注释 | `09_prepare_nr_subset.sh` | taxonkit + csvtk + seqtk 抽取 NR 子库并建 DIAMOND 库 |
| 注释 | `10_annotate_nr.sh` | DIAMOND 比对 NR，支持转录本分块并行 |
| 注释 | `11_eggnog_annotate.sh` | eggNOG-mapper 注释 |
| 注释 | `12_parse_eggnog.R` | 提取 GO / KEGG TERM2GENE 与注释表 |
| 结构 | `13_colabfold_predict.sh` | ColabFold 蛋白结构预测（可选） |
| 差异 | `14_deseq2_analysis.R` | DESeq2：过滤、DESeq、PCA、MA、火山图、差异基因表 |
| 差异 | `15_edger_analysis.R` | edgeR：TMM、QL GLM、MDS、BCV、火山图 |
| 富集 | `16_functional_enrichment.R` | 自定义 TERM2GENE 或 OrgDb 的 GO/KEGG ORA |
| GSEA | `17_gsea_analysis.R` | fgsea 排序富集与 top 通路图 |

</details>

## 环境与版本

| 组件 | 用途 | 版本 / 来源 |
| --- | --- | --- |
| Trinity | 从头组装 | 2.11.0（bioconda） |
| RSEM + Bowtie2 | 转录本定量 | bioconda |
| TransDecoder | ORF / 蛋白预测 | bioconda |
| CD-HIT-EST | 转录本去冗余 | bioconda |
| fastp / FastQC / MultiQC | 质控 | bioconda |
| DIAMOND | Swiss-Prot / NR 比对 | bioconda |
| eggNOG-mapper | 同源功能注释 | bioconda |
| taxonkit / csvtk / seqtk | NR 子库准备 | bioconda |
| BUSCO / seqkit | 组装质量评估 | bioconda |
| ColabFold | 蛋白结构预测（可选） | 独立环境 `environment/colabfold.yaml` |
| R | 下游分析 | 4.3 |
| DESeq2 / edgeR / limma | 差异表达 | Bioconductor |
| clusterProfiler / fgsea | 富集分析 | Bioconductor |

具体版本以 [`environment/denovo-rnaseq.yaml`](environment/denovo-rnaseq.yaml) 为准；不同平台或不同时间解析出的 conda 版本可能略有差异。

> Trinity 的 `get_longest_isoform_seq_per_trinity_gene.pl` 位于 Trinity 安装目录的 `util/misc/` 下。`03_prepare_reference.sh` 会自动尝试 `$TRINITY_HOME`、PATH 和 `$CONDA_PREFIX`；如果找不到，用 `--trinity-home` 指定 Trinity 安装目录。

## 输入与输出

### 输入

| 文件 | 说明 |
| --- | --- |
| `raw/<sample>_1.fastq.gz` / `_2.fastq.gz` | 双端原始 reads |
| `samplesheet.csv` | 上游样本表，示例见 `examples/samplesheet.csv` |
| `metadata.csv` | 下游分组信息：`sample,group`，可选 `batch` |
| Swiss-Prot FASTA | DIAMOND Swiss-Prot 数据库素材 |
| NR FASTA + `prot.accession2taxid` | NR 子库与 DIAMOND 数据库素材 |
| eggNOG `eggnog.db` + `eggnog_proteins.dmnd` | eggNOG-mapper 数据库 |
| MSigDB GMT 或自定义 GMT | GSEA 基因集文件 |

### 主要输出

| 路径 | 内容 |
| --- | --- |
| `results/qc/clean/` | fastp 过滤后的 clean reads |
| `results/assembly/*_trinity/Trinity.fasta` | 每个样本的 Trinity 组装 |
| `results/reference/all_cdhit.fasta` | 去冗余后的参考转录本（后续定量/注释的核心输入） |
| `results/orf/*.transdecoder.pep` | TransDecoder 预测的蛋白序列 |
| `results/rsem/samples/*.genes.results` | RSEM 基因水平定量结果（含 expected_count / TPM / FPKM） |
| `results/matrix/rsem_counts_matrix.csv` | 用于 DESeq2/edgeR 的整数 count 矩阵 |
| `results/deseq2/` | DESeq2 全部结果、差异基因、PCA/MA/火山图 |
| `results/edger/` | edgeR 全部结果、差异基因、MDS/BCV/火山图 |
| `results/enrichment/` | ORA 结果与点图/条形图 |
| `results/gsea/` | GSEA 结果与 top 通路曲线 |

## 方法要点

- **无参流程的质量瓶颈在组装**：没有基因组坐标，后续定量、注释和差异分析都依赖组装结果。建议用 BUSCO、seqkit 统计、reads 回比率和污染筛查综合判断组装质量，而不是只看转录本数量。
- **逐样本组装还是合并组装**：逐样本组装保留样本来源和样本特异性转录本，但计算量和冗余更大；合并组装覆盖度更好，但可能引入跨样本嵌合体。本仓库采用“逐样本 Trinity → 样本前缀 → 合并 → cd-hit-est”的策略。
- **先加前缀再合并**：Trinity 的转录本 ID（`TRINITY_DN...`）在不同样本间会重复。合并前必须加样本前缀，否则 FASTA header 重复会传递到 RSEM、TransDecoder、DIAMOND 和下游表格。
- **差异分析用 count，不用 TPM/FPKM**：TPM/FPKM 适合样本内/样本间表达水平展示，不适合直接作为 DESeq2/edgeR 的输入。RSEM 的 `expected_count` 通常四舍五入后使用；更严谨的做法是用 `tximport` 汇总 isoform 结果并考虑有效长度。
- **非模式生物的富集分析要用对基因集**：不要直接把转录本 ID 丢给人类 `org.Hs.eg.db`。优先用 eggNOG 的 GO/KEGG 注释构建自定义 `TERM2GENE`，或用经过验证的直系同源映射。
- **实验设计要考虑 batch 和混杂**：如果 batch 与 group 完全混杂，模型无法区分二者；应重新设计或在设计矩阵中明确处理。差异分析报告要写清模型公式、阈值、软件版本和重复数。
- **阈值不是越严格越好**：FDR < 0.05 且 |log2FC| ≥ 1 是常用起点；同时报告完整结果表，避免只展示筛选后的基因。富集和 GSEA 结果属于假设生成，需要结合生物学背景和独立验证。

更完整的原理、参数解释和常见问题见 [`docs/denovo-rnaseq-notes.md`](docs/denovo-rnaseq-notes.md)（PDF 版：[`docs/denovo-rnaseq-notes.pdf`](docs/denovo-rnaseq-notes.pdf)）。

## 数据与隐私

- 仓库不包含任何真实测序数据、参考数据库、组装结果或分析产物；`.gitignore` 已排除 RAW FASTQ、BAM、`*.dmnd`、`*.bt2`、`results/` 等大文件与中间文件。
- `examples/` 中的 `demo_*` 文件由 [`generate_demo_data.py`](examples/generate_demo_data.py) 以固定随机种子生成，是合成数据，不代表任何真实样本或生物学结论。
- 脚本中的服务器路径已替换为相对路径或命令行参数；没有包含原课程讲义、未发表手稿或内部账号信息。
- 本仓库是个人学习与作品展示用的流程整理。第三方工具、数据库和公开数据分别遵循其官方许可；课程讲义版权归原作者，本仓库未分发其 PDF。

## 参考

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
- [GEO GSE52778（airway 练习数据）](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

## English Overview

A curated de novo RNA-seq workflow for non-model organisms. It covers paired-end QC with fastp, per-sample Trinity assembly, longest-isoform selection and cd-hit-est redundancy reduction, TransDecoder ORF prediction, RSEM quantification, DIAMOND/eggNOG-mapper functional annotation, optional ColabFold structure prediction, and downstream DESeq2/edgeR differential expression, GO/KEGG over-representation analysis and fgsea GSEA. The repository contains notes, parameterized scripts, conda environment files and format-only examples; raw reads, reference databases and analysis outputs are intentionally excluded.

## 相关仓库

- [16s-analysis](https://github.com/xiaoyang-geek/16s-analysis) — 16S rRNA 扩增子测序分析笔记与 QIIME 2 / LEfSe 流程
