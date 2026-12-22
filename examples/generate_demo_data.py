#!/usr/bin/env python3
"""Generate a small synthetic dataset for the downstream demo scripts.

This file is intentionally synthetic. It is only used to show the expected
input formats and to let the R scripts run without downloading public data.
The numbers have no biological meaning.
"""

from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261222
N_GENES = 500
N_DE_UP = 60
N_DE_DOWN = 60

rng = np.random.default_rng(SEED)
outdir = Path(__file__).resolve().parent

sample_names = ["ctrl_1", "ctrl_2", "ctrl_3", "trt_1", "trt_2", "trt_3"]
groups = ["control", "control", "control", "treated", "treated", "treated"]

gene_ids = [f"TRINITY_DN{i}_c0_g1" for i in range(1, N_GENES + 1)]

# Baseline expression, library-size effects, and a subset of true DE genes.
base_mean = np.exp(rng.normal(np.log(30), 1.1, N_GENES))
fold_change = np.ones(N_GENES)
fold_change[:N_DE_UP] = 4.0
fold_change[N_DE_UP:N_DE_UP + N_DE_DOWN] = 0.25

size_factors = rng.lognormal(mean=0.0, sigma=0.15, size=len(sample_names))
mu = base_mean[:, None] * size_factors[None, :]
mu[:, 3:] *= fold_change[:, None]

# Negative-binomial counts: Var = mu + alpha * mu^2.
alpha = rng.uniform(0.05, 0.25, N_GENES)
shape = 1.0 / alpha
prob = shape[:, None] / (shape[:, None] + mu)
counts = rng.negative_binomial(shape[:, None], prob).astype(int)

counts_df = pd.DataFrame(counts, columns=sample_names)
counts_df.insert(0, "gene_id", gene_ids)
counts_df.to_csv(outdir / "demo_counts.csv", index=False)

metadata = pd.DataFrame({"sample": sample_names, "group": groups})
metadata.to_csv(outdir / "demo_metadata.csv", index=False)

# Format-only upstream sample sheet. The FASTQ files themselves are not shipped.
samplesheet = pd.DataFrame(
    {
        "sample": ["ctrl_1", "ctrl_2", "trt_1", "trt_2"],
        "group": ["control", "control", "treated", "treated"],
        "fastq_1": [
            "raw/ctrl_1_1.fastq.gz",
            "raw/ctrl_2_1.fastq.gz",
            "raw/trt_1_1.fastq.gz",
            "raw/trt_2_1.fastq.gz",
        ],
        "fastq_2": [
            "raw/ctrl_1_2.fastq.gz",
            "raw/ctrl_2_2.fastq.gz",
            "raw/trt_1_2.fastq.gz",
            "raw/trt_2_2.fastq.gz",
        ],
    }
)
samplesheet.to_csv(outdir / "samplesheet.csv", index=False)

# Synthetic gene sets for the custom ORA and GSEA demos.
all_genes = gene_ids.copy()
up_genes = gene_ids[:N_DE_UP]
down_genes = gene_ids[N_DE_UP:N_DE_UP + N_DE_DOWN]

terms = []
for i in range(1, 21):
    term = f"SYNTH_PATHWAY_{i:02d}"
    if i == 1:
        genes = up_genes[:25] + rng.choice(all_genes, 5, replace=False).tolist()
    elif i == 2:
        genes = down_genes[:25] + rng.choice(all_genes, 5, replace=False).tolist()
    elif i == 3:
        genes = (
            up_genes[25:35]
            + down_genes[25:35]
            + rng.choice(all_genes, 10, replace=False).tolist()
        )
    else:
        genes = rng.choice(all_genes, 30, replace=False).tolist()
    terms.append((term, sorted(set(genes))))

term_rows = []
gmt_lines = []
for term, genes in terms:
    term_rows.extend({"term": term, "gene": gene} for gene in genes)
    gmt_lines.append("\t".join([term, f"Synthetic gene set {term[-2:]}", *genes]))

pd.DataFrame(term_rows).to_csv(
    outdir / "demo_term2gene.tsv", sep="\t", index=False
)
pd.DataFrame(
    {
        "term": [t for t, _ in terms],
        "name": [
            "Synthetic pathway 01 (up-enriched)",
            "Synthetic pathway 02 (down-enriched)",
            *[f"Synthetic pathway {i:02d}" for i in range(3, 21)],
        ],
    }
).to_csv(outdir / "demo_term2name.tsv", sep="\t", index=False)
(outdir / "demo_genesets.gmt").write_text("\n".join(gmt_lines) + "\n", encoding="utf-8")
(outdir / "demo_deg_genes.txt").write_text(
    "\n".join(up_genes + down_genes) + "\n", encoding="utf-8"
)
(outdir / "demo_background_genes.txt").write_text(
    "\n".join(all_genes) + "\n", encoding="utf-8"
)

# Synthetic ranking metric for the GSEA demo. This is not a DESeq2 result.
stat = rng.normal(0.0, 1.0, N_GENES)
stat[:N_DE_UP] = rng.uniform(2.0, 5.0, N_DE_UP)
stat[N_DE_UP:N_DE_UP + N_DE_DOWN] = -rng.uniform(2.0, 5.0, N_DE_DOWN)
pd.DataFrame({"gene_id": gene_ids, "stat": stat}).to_csv(
    outdir / "demo_ranked.csv", index=False
)

print(f"Wrote demo data to {outdir}")
print(f"genes={N_GENES}, samples={len(sample_names)}, DE genes={N_DE_UP + N_DE_DOWN}")
