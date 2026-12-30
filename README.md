# CPTracer pipeline

Code for extracting and clustering CPTracer barcode sequences, removing cross-sample contamination, calling scratchpad mutations, and reconstructing per-clone phylogenetic trees with bootstrap support. The pipeline accompanies the CPTracer study; the sequencing data are deposited under NCBI BioProject [PRJNA1228300](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1228300).

The workflow is driven by five scripts (place them all in one folder). Each step can be stopped and re-run: finished work is detected and skipped.

| Script | Stage | What it does |
|---|---|---|
| `download_code.sh` | 0. Data | Downloads the FASTQ files of one mouse (CP1 … CP7) from ENA and checks their md5 |
| `run_CPtracer_all.sh` | 1. Barcodes | Read trimming and filtering, Bartender clustering, clone counting, contamination removal, k-means clustering of clones |
| `run_allele_tree_all.py` | 2. Trees | Allele filters, mutation calling, per-clone trees, parent–child parameter tables |
| `run_allele_tree_bootstrap.py` | 3. Support | Bootstrap support for every clade of every clone tree |
| `run_mutation_simulation.py` | 4. Simulation | Simulates mutation accumulation with the observed mutations, records the ground-truth lineage, rebuilds the trees and scores inter-site depletion and reconstruction accuracy |

---

## 1. System requirements

### Software

Versions used for the analyses in the study (not an exhaustive compatibility test):

| Used for | Software | Version |
|---|---|---|
| Barcode extraction | FASTX-Toolkit | 0.0.13 |
| Barcode extraction | SeqKit | 2.13.0 |
| Barcode extraction | Cutadapt | 5.2 |
| Barcode clustering | Bartender | 1.1 |
| Clone clustering (k-means heatmap) | R / ComplexHeatmap / circlize | 4.5.1 / 2.24.1 / – |
| Merging, clone counts, contamination removal | Python (standard library only) | 3.13.5 |
| Allele analysis, trees, bootstrap | Python (treeenv) | 3.10.18 |
| | NumPy | 2.2.6 |
| | pandas | 2.3.1 |
| | Biopython | 1.85 |
| | ETE3 (+ PyQt5 for SVG tree images) | 3.1.3 |
| | XlsxWriter, openpyxl | 3.2.5, – |
| | matplotlib, SciPy (allele-level heatmap; optional) | – |
| Download | curl, md5sum (macOS: `md5`) | – |
| Scripts | GNU Bash | 3.2.57 |

### Operating system

Tested on macOS Sonoma 14.6.1 (Apple silicon, Anaconda, GNU Bash 3.2.57). No other operating system has been tested; the scripts use only POSIX shell tools and should also run on Linux.

### Hardware

No special hardware is required. Disk space is needed for the FASTQ files (about 1.9 GB per mouse) and for intermediate files; these can be reduced with `CLEAN=1` (see below). Memory, CPU and disk requirements have not been benchmarked.

---

## 2. Installation

No installation is needed for the scripts themselves; they run as they are. Install the third-party tools, for example with conda (channels `conda-forge` and `bioconda`):

```bash
# barcode extraction and clustering
conda create -n cptracer -c conda-forge -c bioconda fastx_toolkit seqkit cutadapt python r-base bioconductor-complexheatmap r-circlize
# allele analysis and trees
conda create -n treeenv -c conda-forge -c bioconda python=3.10 numpy pandas biopython ete3 "pyqt=5" xlsxwriter openpyxl matplotlib scipy
```

Bartender 1.1 is not on bioconda; build it from <https://github.com/LaoZZZZZ/bartender-1.1> (`make all`, then put `bartender_single_com` and `bartender_combiner_com` on your `PATH`).

On Apple silicon, FASTX-Toolkit may only be available as an Intel (osx-64) build; create its environment with `CONDA_SUBDIR=osx-64` (runs through Rosetta 2). Do not mix osx-64 and osx-arm64 packages in one environment.

`run_CPtracer_all.sh` expects every tool on `PATH` (activate the environment first). If the tools live in separate conda environments, use the conda variant of the script, `run_CPtracer_all_conda.sh`, and name the environments with `FASTX_ENV`, `SEQKIT_ENV`, `CUTADAPT_ENV`, `BARTENDER_ENV` and `R_ENV`.

---

## 3. Quick start

```bash
# 0. download (one folder per mouse: CP1_fastq/, CP2_fastq/, ...)
for p in CP1 CP2 CP3 CP4 CP5 CP6 CP7; do PREFIX=$p bash download_code.sh; done

# 1. barcodes -> clones -> contamination removal -> k-means clusters   (output: ./cptracer/)
bash run_CPtracer_all.sh P4 P8 P12 P16 P20 R4 R8 R12 R16 R20 G4 G8 G12 G16 G20 \
                         B4 B8 B12 B16 B20 T8 T12 T16 T20 HSC MPP2 MPP3 MPP4

# 2. mutations and trees for the chosen clusters                       (output: ./allele_tree/)
python3 run_allele_tree_all.py cptracer/ALL_CP_combined_wide_log10freq.csv --kmeans c1 c2 c3 c7 c4 c6

# 3. bootstrap support of the trees
python3 run_allele_tree_bootstrap.py allele_tree --n-boot 100 --jobs 4

# 4. simulation with the observed mutations: ground truth, inter-site depletion, tree similarity
python3 run_mutation_simulation.py --n-sim 100
```

---

## 4. Step 0 — Download (`download_code.sh`)

Fetches the run list of PRJNA1228300 from the ENA portal API, keeps the runs whose `sample_alias` starts with `PREFIX-`, downloads each `fastq.gz` and checks its md5. Files are saved as `<sample_alias>_<run>.fastq.gz` (e.g. `CP1-B12_SRR32492742.fastq.gz`).

```bash
bash download_code.sh                  # CP1 -> ./CP1_fastq/
PREFIX=CP3 bash download_code.sh       # CP3 -> ./CP3_fastq/
PREFIX=CP3 bash download_code.sh dir   # CP3 -> ./dir/
```

Files whose md5 already matches are skipped, so an interrupted download continues where it stopped.

---

## 5. Step 1 — Barcode extraction, clustering and clone calling (`run_CPtracer_all.sh`)

Run in the folder that holds the FASTQ files (subfolders are searched). Every `*.fastq` or `*.fastq.gz` whose name contains `CP` is processed. The file name sets the sample:

```
<Experiment>-<Lineage>[_...].fastq(.gz)      e.g. CP1-B12_SRR32492742.fastq.gz -> Experiment CP1, Lineage B12
```

The Lineages given on the command line set the column order of all merged tables (Lineages not listed are placed after them).

### What it does

| Step | Details |
|---|---|
| Extraction 1 | `fastx_trimmer -Q33 -f 31 -l 300` → `seqkit grep -sidp GAGTC -R 22:26` → `cutadapt -a ATCCTAGGGCCTAGAGGGCCCctagctagt -e 0.2 -m 26 --overlap 16` |
| Extraction 2 | keep reads ending in `AGG` and ≤ 269 nt → Bartender input (`sequence,index`) |
| Extraction 3 | `bartender_single_com -z -1 -d 27` per sample; `bartender_combiner_com` per Experiment |
| Count filter | after the combiner, counts < 10 are set to 0 and barcodes that are 0 in every Lineage are removed |
| Clones | within an Experiment, barcodes sharing the first 21 nt form one clone if at least 2 barcodes share it; counts are summed per Lineage |
| Frequencies | `log10((count / column total + 1e-6) × 100)` per Experiment and Lineage |
| k-means 1 | all clones, ComplexHeatmap k-means (km 9, seed 0) |
| Contamination removal | a clone whose 21-nt barcode also occurs in another Experiment is a *lower copy* unless it has the highest mean frequency among them. In k-means-1 clusters where ≥ 25 % of clones are lower copies, every shared clone is removed; frequencies of the kept clones are recomputed |
| k-means 2 | kept clones, k-means (km 7, seed 0); clusters are labelled c1…cN from the top of the heatmap |
| Annotation | `pass1_cluster`, `contamination` (kept / removed / not shared) and `kmeans_cluster` are added to the merged tables |

### Main outputs (`./cptracer/`)

| File | Content |
|---|---|
| `<CPx>/<CPx>_total_cluster_lineage.csv` | combiner output with Lineage names as column headers |
| `ALL_CP_combined_wide(_log10freq).csv` | every barcode (allele) of every Experiment, counts or log10 frequencies |
| `ALL_CP_clone_counts(_log10freq).csv` | one row per clone |
| `ALL_CP_clone_members.tsv` | clone ↔ barcode membership |
| `contamination_cluster_scores.tsv`, `contamination_removed_clones.csv` | contamination removal |
| `ALL_CP_clone_counts_decontam(_log10freq).csv` | clones kept after contamination removal |
| `heatmap_pass1.pdf`, `heatmap_kmeans.pdf`, `ordered_data_with_cluster.txt` | k-means heatmaps and cluster of each clone |

### Options (environment variables, written before `bash`)

```bash
THREADS=16 bash run_CPtracer_all.sh ...            # Bartender threads (default 8)
EXPERIMENTS="CP1 CP2" bash run_CPtracer_all.sh ...  # only these Experiments
MIN_COUNT=10 CLONE_BP=21 MIN_CLONE_BARCODES=2 ...   # count filter and clone definition (defaults)
KM1=9 SEED1=0 CONTAM_MIN_PCT=25 KM=7 SEED=0 ...     # clustering and contamination settings (defaults)
CONTAM_CLUSTERS="c4 c5 c6 c8" ...                   # name the k-means-1 clusters to clean instead
DECONTAM=0 ...                                      # no contamination removal: one k-means on all clones
CLUSTER_ONLY=1 bash run_CPtracer_all.sh             # redo only the clustering on the merged tables
CLEAN=1 ...                                         # delete intermediate FASTQ files
FORCE=1 ...                                         # redo every step
```

Every step leaves a `.done` mark; a re-run skips finished steps and redoes a step only when its inputs are newer or its settings changed.

---

## 6. Step 2 — Mutation calling and tree reconstruction (`run_allele_tree_all.py`)

Input: `cptracer/ALL_CP_combined_wide_log10freq.csv`. One row is one barcode cluster (= one allele); the first 21 nt of `Center` are the clone barcode, and the sequence from position 22 is the scratchpad allele.

```bash
python3 run_allele_tree_all.py cptracer/ALL_CP_combined_wide_log10freq.csv --kmeans c1 c2 c3 c7 c4 c6
```

### What it does

| Step | Details |
|---|---|
| 0a Cluster filter | keep the k-means clusters given with `--kmeans` (also the row order of the heatmap); clones without a cluster are dropped |
| 0b Overlap filter | remove alleles whose scratchpad sequence also occurs under a different 21-nt barcode |
| 0b′ Small clones | remove clones left with fewer than 2 alleles |
| 0c Heatmap | clone × Lineage heatmap of the remaining clones (`--heatmap-only` stops here) |
| 1 Allele analysis | global alignment to the 210-nt scratchpad reference (match 2, mismatch −1, gap open −2, gap extend −0.5) and mutation calling (`Mut1`, `Mut2`, …) |
| 2 Count | alleles carrying each mutation per clone; FM = alleles carrying the mutation in all clones |
| 3 Tree | per clone, UPGMA on weighted Jaccard distances. Mutation weight = within-clone frequency − (FM − 1) / D, floored at 1/n; D = total number of alleles (computed automatically; set with `--fm-denominator`) |
| 4 Poly | internal nodes sharing their parent's mutations are collapsed; node × Lineage parameter table with depth; SVG tree |
| 5 Report | all alleles and clones left after the filters, with all parameters |
| 6 Combine | parent–child tables of all clones in one file, with the mutations of each parent and child |

### Main outputs (`./allele_tree/`)

| File | Content |
|---|---|
| `filtered_alleles.csv` | every allele left after the filters: all input columns, mutations and Lineage parameters |
| `filtered_clones.csv` | every clone left: cluster, barcode, alleles before / after the filters, Lineage values |
| `mutation.txt` | mutation ID, position, reference and alternative sequence, type, FM |
| `Alldata.txt`, `AlleleInfo.txt` | mutations, parameters and sequence of each allele |
| `All_ParentChild_28param_with_depth_combined.txt` | parent–child rows of every clone: CloneID, cluster, ParentID, ChildID, ParentDepth, ParentMutations, ChildMutations, ChildNewMutations, and the parent and child Lineage parameters |
| `Output/<cluster>/<CloneID>/` | per clone: `Clone.dnd`, `Poly.dnd`, `Poly_withNodeID.dnd`, `Node_28param_with_depth.txt`, `allele_visualization.xlsx`, `Poly_correct_parent_branches.svg` |
| `clone_summary.txt` | per clone: cluster, folder, number of alleles, status |
| `heatmap_clones.png/.tsv`, `removed_overlap_alleles.tsv`, `removed_small_clones.tsv` | filter results |

`ParentMutations` / `ChildMutations` are the mutations shared by every allele under the node (for a leaf, the allele's own mutations); `ChildNewMutations` are the mutations gained on that branch.

Useful options: `--outdir`, `--min-alleles`, `--clones`, `--overlap-scope experiment`, `--no-overlap-filter`, `--no-svg`, `--no-xlsx`, `--no-cluster-folders`, `--force`. Re-running the same command skips finished steps (alignment is reused when the filtered alleles are unchanged; finished clones are skipped).

---

## 7. Step 3 — Bootstrap support (`run_allele_tree_bootstrap.py`)

Reads the output folder of step 2 and rebuilds every clone tree on resampled reference positions.

```bash
python3 run_allele_tree_bootstrap.py allele_tree --n-boot 100 --jobs 4
python3 run_allele_tree_bootstrap.py allele_tree --kmeans c1 c2 --jobs 6
python3 run_allele_tree_bootstrap.py allele_tree --support-only --jobs 4      # support from existing trees
python3 run_allele_tree_bootstrap.py allele_tree --check-original 20 --n-boot 0   # check the tree method
```

- **Bootstrap**: for replicate *i* (seed = `--seed` + *i*), the 210 reference positions are resampled with replacement (the same positions for every clone). A mutation is kept when at least one of its positions is drawn. Each clone tree is rebuilt with the same method as step 2. → `<clone>/bootstrap/Poly1.dnd … PolyN.dnd`
- **Support** (Jaccard): for each pair of sibling clades (A, B) in `Poly.dnd`, the best-matching sibling pair (A′, B′) of each bootstrap tree is found, score = max min(J(A, A′), J(B, B′)) with J the Jaccard index of the leaf sets. Support is the mean score over the bootstrap trees; the exact-match support is reported beside it.

| Output | Content |
|---|---|
| `<clone>/Clade_Support.txt` | CladeA, CladeB, Support (Jaccard), Exact_Support |
| `<clone>/Node_Support.txt` | per node of `Poly_withNodeID.dnd`: depth, number of children, mean / min support |
| `bootstrap_support_summary.txt` | one row per clone: mean / median support |
| `bootstrap/bootstrap_positions.tsv` | positions drawn in each replicate |

Interrupted runs continue with the same command; `--force` redoes everything.

---

## 8. Step 4 — Simulation and reconstruction accuracy (`run_mutation_simulation.py`)

Simulates scratchpad editing over cell divisions with the mutations observed in step 2, keeps the true lineage of every simulated cell, rebuilds each simulated clone's tree from its alleles alone, and measures how often editing erases earlier mutations (inter-site depletion) and how close the rebuilt tree is to the true one.

Run it in the folder that holds `allele_tree/` (it reads `allele_tree/mutation.txt`; `run_allele_tree_bootstrap.py` must be in the same folder for the reconstruction).

```bash
python3 run_mutation_simulation.py                                   # 100 clones, 4 daughters, 4 generations, seed 2
python3 run_mutation_simulation.py --n-sim 1000 --children 4 --generations 4 --seed 2
python3 run_mutation_simulation.py --sites 21-43 48-70 91-113 118-140 161-183 188-210   # target sites (= default)
python3 run_mutation_simulation.py --per-position                     # every reference position is one site
python3 run_mutation_simulation.py --input other_run/mutation.txt --outdir sim2
python3 run_mutation_simulation.py --no-reconstruct                   # simulation and ground truth only
```

### Model

- Each simulated clone starts from one unedited cell. In every generation each cell gives `--children` daughters.
- Sites are the six Cas9 target sites of the scratchpad (protospacer + PAM, 23 nt), numbered 5′→3′ in the 210-nt reference: three guides (C1, C6, C10) each target the scratchpad once on each strand.

  | Site | Reference positions | Strand |
  |---|---|---|
  | Site1 | 21–43 | − |
  | Site2 | 48–70 | + |
  | Site3 | 91–113 | − |
  | Site4 | 118–140 | + |
  | Site5 | 161–183 | − |
  | Site6 | 188–210 | + |

  Site1/Site4, Site2/Site5 and Site3/Site6 are the forward/reverse targets of the same guide (protospacers differ at 2 positions). A mutation is assigned to every site its `Alignment_Position` overlaps; mutations that touch no site are never drawn (other positions with `--sites`, or every position as a site with `--per-position`).
- Each daughter draws one new mutation, with probability proportional to its FM in `mutation.txt`, among the mutations whose two end sites are both still unedited in its parent (inner sites may overlap earlier mutations). Mutations with FM = 0 are never drawn.
- Earlier mutations that overlap the new one are erased (inter-site depletion).
- After `--generations` generations the leaves are the alleles of the clone.

### Reconstruction and scores

Each clone's tree is rebuilt from its simulated alleles with the method of step 2 (FM-based weights, weighted Jaccard, UPGMA, collapse of nodes that share their parent's mutations); FM and its denominator are counted on the simulated alleles of all clones.

| Score | Definition |
|---|---|
| `Pct_intersite_depletion` | % of editing events (cells that drew a new mutation) whose new mutation erased at least one earlier mutation |
| `Pct_alleles_with_depletion` | % of alleles with at least one erased mutation in their ancestry |
| `Similarity_minJaccard_pct` | for every pair of sibling clades (A, B) of the true tree, the best-matching sibling pair (A′, B′) of the rebuilt tree, score = max min(J(A, A′), J(B, B′)) with J the Jaccard index of the leaf sets; mean over the pairs × 100 (the Jaccard support of step 3, with the rebuilt tree as the only bootstrap tree) |
| `Similarity_exact_pct` | % of the true tree's sibling pairs found exactly in the rebuilt tree |

### Outputs (`./mutation_simulation/`)

| File | Content |
|---|---|
| `simulation_summary.txt` | one row per simulated clone: numbers of alleles and editing events, inter-site depletion, similarity |
| `All_Allele_Mutations.txt` | mutations of every simulated allele |
| `GroundTruth_lineage.txt` | ground truth, one row per cell (root, internal cells, leaves): ParentID, Generation, AlleleID, NewMutation, LostMutations, Mutations, n_leaves_below |
| `GroundTruth_parent_child.txt` | ground truth, one row per parent–daughter edge: parent and daughter mutations, gained and lost mutations |
| `trees/Tree_c*.dnd`, `trees/Tree_c*_withNodeID.dnd` | true trees (leaves only / with internal cells named) |
| `trees/Reconstructed_c*.dnd` | rebuilt trees |
| `Mut_used.txt` | mutation × site table used for the simulation |

---

## 9. Citation

If you use this code, please cite the CPTracer study: *[citation to be added]*.

Tools used by the pipeline:

- Shen W, Le S, Li Y, Hu F. SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLoS ONE* 2016;11:e0163962. https://doi.org/10.1371/journal.pone.0163962
- Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 2011;17:10–12. https://doi.org/10.14806/ej.17.1.200
- Zhao L, Liu Z, Levy SF, Wu S. Bartender: a fast and accurate clustering algorithm to count barcode reads. *Bioinformatics* 2018;34:739–747. https://doi.org/10.1093/bioinformatics/btx655
- Cock PJA et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 2009;25:1422–1423. https://doi.org/10.1093/bioinformatics/btp163
- Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics* 2016;32:2847–2849. https://doi.org/10.1093/bioinformatics/btw313
- Huerta-Cepas J, Serra F, Bork P. ETE 3: reconstruction, analysis, and visualization of phylogenomic data. *Mol Biol Evol* 2016;33:1635–1638. https://doi.org/10.1093/molbev/msw046

## License

This project is licensed under the MIT License. Copyright (c) 2026 David T Scadden and Tsuyoshi Fukushima. See [LICENSE](LICENSE) for the full text.
