# INTAGLIO v0.4.0

[![Paper (v0.1.0 preprint)](https://img.shields.io/badge/Paper-v0.1.0_PDF-b31b1b.svg)](paper/INTAGLIO.pdf)

https://github.com/user-attachments/assets/49beee65-f606-451d-a81a-c7f1ca1f0741

*Explainer film (4:30, 1080p60) — recorded on v0.4.0. Full 1080p60 master MP4 is attached to the [v0.4.0 release](https://github.com/openevidence/intaglio/releases/tag/v0.4.0).*

**Zero-tuning, peak-free single-cell ATAC-seq and Multiome chromatin accessibility, Tn5-deconvolved transcription factor footprinting, and cis-regulatory linking.**

INTAGLIO (`intaglio-atac`) replaces peak calling (MACS2/3), depth-confounded TF-IDF + LSI embeddings (Signac, ArchR, SnapATAC2) and background-peak motif scoring (chromVAR) with one inhomogeneous Poisson point-process model.

It works directly on raw Tn5 fragment files, `.h5ad`, paired-end BAMs or sparse tile matrices, with zero tuning knobs.

![INTAGLIO embedding and 10x depth invariance](figures/fig1_embedding_depth_invariance.png)

## What's new in v0.4.0

- **Tighter accessible elements:** PBMC 10k coverage of hg38 falls from 30.82% to 12.21% (median width 512 bp), lifting F1 against 10x Cell Ranger ARC peaks from 0.217 to 0.397.
- **9-bp Tn5 parity and decoy-calibrated footprints:** standalone `p_bind` AUROC on 19 immune TFs rises from 0.4958 to 0.5383.
- **More enhancer–gene links at controlled FDR:** significant PBMC 3k links rise from 4 to 27, at 0.0433 mean realized FDR across 30 planted-link seeds.
- **Cleaner noise floor:** spurious heavy-tailed noise dimensions fall from 12/66 and 48/66 to 0/66 and 0/66.

Full release notes are in [CHANGELOG.md](CHANGELOG.md).

## Installation

INTAGLIO installs on CPU with no GPU dependency. It compiles its C++20/OpenMP core on first import when `g++`/`clang++` and `zlib` are available, and falls back to serial C++20 or pure NumPy otherwise.

```bash
pip install intaglio-atac
# Optional GPU acceleration:
pip install "intaglio-atac[gpu]"
# Optional FASTA / AnnData / CPU ANN / BAM / GRN extras:
pip install "intaglio-atac[fasta,anndata,ann,grn]"
```

## Quick start

```python
import intaglio

# 1. Stream raw 10x fragments (or use ingest_samples / from_anndata / from_bam)
model = intaglio.Intaglio(device="auto")
ds = model.ingest(
    frag_path="atac_fragments.tsv.gz",
    barcodes=barcodes,
    chrom_sizes="hg38.chrom.sizes",
    fasta_path="hg38.fa",
    store_dir="pbmc_store",  # optional: disk-backed lossless CompactChromatinStore
)

# 2. Depth- and GC-invariant embedding with automatic rank, plus zero-drift projection
emb = model.fit_embedding()             # pass batch_labels=... for opt-in batch centering
Z = emb.embedding                       # (n_cells, K*)
Z_new = emb.transform(X_unseen_leaves)  # zero-drift online projection
emb.save("pbmc_intaglio_model")

# 3. Gene activity, one-sample accessible elements, and multi-scale DA
gene_act, gene_names = model.gene_activity(tss_df)
elements_df = model.call_elements(alpha=0.05)
da = model.differential_accessibility(
    group_a=(cell_types == "pDC"),
    donor_labels=donors,   # optional: paired within-donor and case-control designs
    alpha=0.05,
)

# 4. Tn5-deconvolved footprinting, differential footprinting, and motif deviations
tn5 = model.fit_tn5_bias()
motifs = intaglio.parse_meme_motifs("JASPAR2024_CORE_vertebrates.meme")
sites_df, tf_summary = model.footprint(motifs)
diff_sites, diff_tfs = model.differential_footprinting(motifs, group_a=(cell_types == "B_Naive"))

A_real, A_dec, motif_names = intaglio.build_leaf_motif_matrices(ds, motifs, fasta_path="hg38.fa")
motif_z = intaglio.compute_motif_deviations(ds, A_real, motif_names, leaf_decoy_affinity=A_dec)

# 5. Enhancer-to-gene links and Noisy-OR prior export for nomos
links_df = model.link_genes(tss_df, rna_counts=X_rna, rna_gene_names=gene_names)
prior_df = model.to_nomos_prior(links_df, sites_df)
```

## Benchmarks

### Chromatin embedding and 10× depth invariance

All five public 10x Genomics Multiome atlases were run on 100% of nuclei against labels derived only from paired RNA. Three human atlases were held out untouched during development. Purity is 15-NN label purity.

| Atlas (nuclei) | Split | INTAGLIO K\* | INTAGLIO | SnapATAC2 | SnapATAC2 (drop 1) | TF-IDF + LSI (drop 1) | INTAGLIO rare | SnapATAC2 rare | LSI rare |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Human PBMC 10k (11,898) | Benchmark | 29 / 32 | **0.889** | 0.883 | 0.884 | 0.861 | **0.362** | 0.354 | 0.291 |
| Human PBMC 10k, 10× depth stress | Benchmark | 10 | **0.849** | 0.837 | 0.837 | 0.832 | **0.313** | 0.275 | 0.253 |
| Mouse Brain E18 (4,878) | Benchmark | 31 | **0.841** | 0.829 | 0.839 | 0.789 | **0.695** | 0.653 | 0.528 |
| Human PBMC 3k (2,711) | Held-out | 12 | 0.885 | 0.883 | **0.888** | 0.841 | 0.971 | **0.987** | 0.838 |
| Adult Human Brain 3k (3,233) | Held-out | 14 | **0.687** | 0.664 | 0.665 | 0.614 | **0.704** | 0.631 | 0.349 |
| Human Lymph Node 14k (14,645) | Held-out | 21 | 0.563 | **0.568** | 0.562 | 0.541 | **0.738** | 0.571 | 0.216 |

K\* for PBMC 10k is shown for v0.2.0 / v0.3.0. When half of the PBMC 10k nuclei are thinned to 10% of their fragments, INTAGLIO keeps a shallow-to-deep mixing ratio of 1.06 (ideal 1.00), against 0.14 for SnapATAC2 and 0.12 for TF-IDF + LSI.

### Motifs, rare-cell DA and footprinting

![INTAGLIO peak-free DA, motif deviations, footprinting and null calibration](figures/fig2_peakfree_da_footprinting_motifs.png)

| Task (PBMC 10k) | INTAGLIO | Comparator |
|---|---|---|
| Motif deviations, 13 immune TFs (mean AUROC) | **0.880–0.882**, ahead on 10 of 13, 1 tie | chromVAR-style on 10x peaks: 0.839 |
| Rare pDCs (0.46%, 55 cells) | 3,676 gained elements, 35.5% outside MACS3 peaks | Shuffled-label null: 0 false discoveries |
| Rare plasma cells (0.78%, 93 cells) | 5,305 gained elements, 36.0% outside MACS3 peaks | Shuffled-label null: 0 false discoveries |
| ENCODE3 ChIP-seq binding, 19 TFs genome-wide (v0.3.0 AUROC) | `p_bind` + accessibility + PWM: 0.695 | Accessibility + PWM: 0.713; accessibility: 0.677; PWM: 0.584 |

Rare-cell hits land on canonical markers (`LILRA4`, `CLEC4C`, `IL3RA`, `MZB1`, `XBP1`, `JCHAIN`, `TNFRSF17`). On footprinting, accessibility + PWM alone still beats adding `p_bind`; see Limitations.

<details><summary>Per-TF motif AUROC (INTAGLIO vs chromVAR-style)</summary>

| TF | INTAGLIO | chromVAR-style |
|---|---:|---:|
| SPI1 | **0.970** | 0.962 |
| TCF4 | **0.942** | 0.908 |
| TBX21 | **0.975** | 0.933 |
| EOMES | **0.973** | 0.931 |
| TCF7 | **0.948** | 0.891 |
| LEF1 | **0.898** | 0.821 |
| IRF4 | **0.875** | 0.862 |
| EBF1 | **0.870** | 0.743 |
| RUNX3 | **0.846** | 0.716 |
| GATA3 | **0.794** | 0.745 |
| CEBPB | 0.981–0.982 | 0.982 |
| IRF8 | 0.859 | **0.860** |
| PAX5 | 0.515 | **0.547** |

The comparator is a textbook Python chromVAR-style implementation (`n_bg = 50` GC- and accessibility-matched background peaks on 10x Cell Ranger ARC peaks), not the Bioconductor package.

</details>

### Null calibration

- **Embedding:** 0/444 spurious dimensions on pure noise (N = 200 to 20,000 cells, P = 3,000 to 60,000 tiles), and 0/10 on pure-batch nulls.
- **Element calling:** 0 false calls on uniform Poisson nulls (λ = 0.5 to 100 counts per leaf), with 10/10 exact-width recovery of planted 768-bp peaks.
- **Differential footprinting:** 0/13 false TFs across 3 random 50/50 null splits of PBMC 10k.
- **Differential accessibility:** 17/240 (7.1%) shuffled-label global nulls at α = 0.05, or 10/240 (4.2%) with `n_mirrors = 99`.
- **Enhancer–gene links:** 0/16 Multiome and 0/10 cell-permuted PBMC 3k pure nulls.
- **Footprints:** 0.0% false footprints on naked-DNA 30× Tn5-bias nulls.

### Scale

![INTAGLIO 1,000,000-cell scaling and architecture](figures/fig3_million_cell_scaling_architecture.png)

| Workload | Problem size | Wall time | Peak memory |
|---|---|---:|---:|
| `CompactChromatinStore` C++20 CSR+CSC build | 500,000 cells × 50,000 leaves (100M nnz) | 3.02 s | 5.00 B/nnz (500 MB CSR) |
| Chunked BLAS `compute_motif_deviations` | 500,000 cells × 800 motifs | 116.9 s | 9.89 GB RSS |
| Sparse `compute_gene_activity` | 100,000 cells × 20,000 genes | 0.53 s | 7.35M sparse nnz |
| Shared-track `footprint_tfs` (PBMC 10k chr22) | 200 JASPAR motifs (733,166 sites) | 5.96 s | 1 bias track per chromosome |
| 1M-cell streaming embedding (v0.2.0, synthetic, H100) | 1,000,000 cells × 200,000 tiles (566M nnz) | 199.1 s | 2.40 GB VRAM / 27.6 GB RSS |
| Zero-drift `transform()` (v0.2.0) | 1,000,000-cell frozen model | 31.8 µs/cell | 0.0 reference drift |

## How it works

1. **Tn5 and GC physics:** detects the cut-site convention, fits a leave-one-chromosome-out 9-bp k-mer and dinucleotide Tn5 bias model with Empirical-Bayes shrinkage, and fits per-cell fragment-GC tilts.
2. **Depth- and GC-invariant embedding:** estimates biological covariance on enhancer tiles with hollow U-statistics, picks the rank against a mirror-null spectral edge, and projects new cells with zero drift.
3. **Peak-free DA and element calling:** a continuous multi-scale Binomial likelihood-ratio scan with donor-aware dispersion, permutation FDR, and a one-sample mode against a trimmed Poisson background.
4. **Footprints and regulatory links:** Tn5-deconvolved footprints, two-condition differential footprinting, peak-free motif deviations, and cis-links exported as TF × gene priors for [`nomos-grn`](https://pypi.org/project/nomos-grn/).

## Limitations

- Element calls are broader than MACS3 or 10x narrow peaks (12.21% vs 3.94% of hg38), and narrowest-first claiming can fragment uniform broad domains.
- Standalone `p_bind` is weak on sparse scATAC: on chr19–22, accessibility + PWM (0.6473) still beats adding `p_bind` (0.6354).
- `batch_labels` removes additive batch offsets only; don't enable it across compositionally distinct conditions such as tumor vs normal.
- `transform(X_new)` on tile matrices expects columns in the exact leaf order of `dataset.X_leaf`.
- The 1M-cell timing used a synthetic replicated matrix; real 1M-cell atlases need the disk-backed store (~48 GB on disk).

<details><summary>Full limitations</summary>

- **One-sample element calling:** coverage of PBMC 10k fell from 30.82% to 12.21% of hg38 in v0.4.0 (451,538 calls, median 512 bp, 1.0% in ≥ 10 kb regions; recall 0.812, precision 0.262, F1 0.397 vs 10x Cell Ranger ARC peaks covering 3.94%). It reports every marginally significant accessible region without a fold-enrichment post-filter. Narrowest-first claiming can fragment or suppress uniform broad domains, and Pass-2 intervals can overlap Pass-1 calls; use two-sample `differential_accessibility()` for broad marks.
- **Tile-matrix and AnnData column order:** `from_tile_matrix()` and `from_anndata()` drop low-count tiles (`min_leaf_count`) and sort columns into genomic `(chrom, start)` order; pass `X_new` in the exact leaf order of `dataset.X_leaf`.
- **Standalone `p_bind` on sparse scATAC:** on controlled 12× enhancer domes the steric filter separates bound from unbound motifs (AUROC ≥ 0.95) with 0.0% false footprints on naked-DNA 30× Tn5 nulls and 0–0.7% on unbound dome summits. On PBMC 10k chr19–22 (19 TFs), v0.4.0 lifts `p_bind` AUROC from 0.4958 to 0.5383 and the `acc + PWM + p_bind` composite from 0.6116 to 0.6354, with held-out decoy `p_bind ≥ 0.5` at ≤ 0.9% across openness quantiles. Equal-weight `acc + PWM` alone still reaches 0.6473 (0.713 genome-wide in v0.3.0); true per-base footprinting needs deeper pseudobulk (~100M+ fragments per cell type).
- **Batch centering scope:** `batch_labels` centers each batch's marginal accessibility and GC tilt for additive offsets, but does not remove multiplicative per-locus distortions and can over-correct real composition differences, so it is opt-in. Dense `B_gc` scales as `(n_features × n_batches × 16)`, so it suits tens of batches rather than hundreds of donors.
- **Heavy-tailed noise:** the diploid-censored saturation null gives 0/66 spurious axes at σ = 1.0, 1.5 and 2.0 (v0.3.0: 12/66 at σ = 1.5, 48/66 at σ = 2.0). Extreme overdispersion beyond the diploid repeat cap can still produce spurious axes.
- **Motif comparator and GC skew:** the comparator is a Python chromVAR-style implementation, not the R package. Under extreme 16× GC skew, residual motif-group shifts fall from >1.1 (v0.1.0) to ~0.3 z; on a two-group ×3 promoter-class contrast, z std is 1.43 (3.3–4.5 in v0.1.0).
- **Enhancer–gene links on multi-lineage atlases:** whole PBMC 3k (12,561 expressed genes) gives 27 links in 18 genes at q ≤ 0.05, with 0.0433 realized FDR (1.000 recall) over 30 planted seeds and 0.0518 over 20 6-lineage seeds. Passing `embedding=...` keeps only within-state links (8 links in 5 genes) and discards lineage-only enhancers.
- **1M-cell benchmark:** 199.1 s and 2.40 GB VRAM were measured on a synthetic replicated 8-type matrix (566.25M nonzeros, `compute_knn=False`); real 1M-cell atlases with ~10B fragments (~9.5B nonzeros) need the disk-backed `CompactChromatinStore` (~48 GB) and proportional time.

</details>

<details><summary>Fixed internal constants</summary>

INTAGLIO has no dataset-specific tuning knobs (no `n_features`, `n_comps`, drop-dim-1, MACS bandwidth or q-value, `n_bg`, or ±250 kb cis cutoff). The remaining fixed constants:

| Constant | Value | Role |
|---|---|---|
| Tn5 steric kernel and shift guard | 4.5 bp; chi-square(27) 5σ KL guard | Half-width of the 9-bp Tn5 homodimer; unbiased cuts keep `(0, 0)` |
| Tn5 Gamma–Poisson EB bounds | `alpha in [0.25, 1000]` | Marginal-likelihood bounds for k-mer and dinucleotide shrinkage |
| Diploid repeat ceiling and saturation null | `max(2, ceil(20 * mean_per_bin))`; 64 × 64 log-quantile Sinkhorn (`max_iter = 32`, `tol = 1e-6`, step clip `[0.2, 5]`); rank ≤ 4 SVD (`s > 1e-4 * s_0`; active when `lam_ub >= 0.05 * c`, `1 - m_c/lam >= 1e-3`, `c < 50`) | Diploid ploidy plus a low-rank censored-Poisson residual null |
| Embedding GC partition | 16 quantiles, degree 3 | Orthonormal cubic basis over empirical GC bins |
| Motif-deviation quadrature | 8 log-accessibility strata × 16 GC bins, degree 3 | Per-cell conditioning (`lam_eb = 0.25`, logits ±12, step ±1.5, decoy target ≥ 16, chunk 16,384 cells) |
| Mirror-null draws, TW margin and solver tolerances | 4 draws; `1 + 3.5 * tw_rel(N, P)`; `tol_lanczos = clip(0.5*tw_rel, 5e-5, 3e-4)` (`max_steps = 50`); `tol_sub = clip(0.75*tw_rel, 1e-4, 1e-3)` (14 iterations) | Tolerances tied to the hollow Tracy–Widom edge width; rank is uncapped (`max_rank = None`) |
| DA permutation mirrors and widths | `n_mirrors = max(20, ceil(1 / alpha) - 1)`; `max_width_bp = None`; Westfall–Young floor when `1 / (M + 1) <= alpha` | Mirror count scales with α; scan reaches full chromosome length |
| One-sample element background | Iterative `mu + 4*sqrt(max(mu, 1))` trim; 10-kb non-outlier window; `C_pois = 1000`; `max_width_bp = None` | Width-ascending scan, adjacent merge and residual rescan |
| Differential footprinting variance | Paired-end factor 2.0; `d0 = 10`; `df = max(2, 0.5*(TA+TB) - 2)` | Two-cuts-per-fragment bound, dispersion floor and fragment-df Student-t |
| Footprinting KDE and decoy null | 512 points on `[q0.1%, q99.9%]`; `s_scale >= 0.5`; `bw >= 0.30`; `n_strata = min(10, max(1, n_dec // 200))` (≥ 50 decoys per stratum, MAD floor 0.5) | KDE calibrated on openness-stratified shuffled decoys; falls back to `N(0, 1 + bw^2)` below 50 decoys |
| Nucleosome periodicity | > 1.15× both valleys; z ≥ 5.0 | Two-sided Poisson prominence test |
| Linking null, sandwich and lfdr | `n_trans_per_gene = 5000`; 12 distance bins; −2·SE excess shrink; `eps = 0.01`; 256-point KDE (`bw >= 0.25`, ≥ 100 candidates / ≥ 200 tested per bin); `to_nomos_prior(min_p_link = 0.50)` | Poisson sandwich variance with distance-weighted BH and empirical `p_link = 1 - f_0(z) / f_d(z)` |
| Genome-GC PWM thresholds | 0.01-bit DP ceiling; `p = 1e-4` (`footprint_tfs`); `motif_pvalue = 5e-4` (`build_leaf_motif_matrices`) | `5e-4` was chosen empirically on PBMC 10k (`1e-4`: 0.866, `2.5e-4`: 0.874, `5e-4`: 0.880) |
| Gene-activity decay | 2000 bp upstream; 500 bp downstream; 5000 bp decay | Promoter plus distance-weighted gene body |

</details>

## Citation

```bibtex
@software{tarashansky2026intaglio,
  author  = {Tarashansky, Alexander},
  title   = {INTAGLIO: Zero-tuning, peak-free single-cell ATAC-seq chromatin accessibility, Tn5-deconvolved TF footprinting, and cis-regulatory linking},
  year    = {2026},
  version = {0.4.0},
  url     = {https://github.com/openevidence/intaglio},
  license = {MIT}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
