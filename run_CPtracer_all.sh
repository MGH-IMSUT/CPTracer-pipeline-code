#!/usr/bin/env bash
# Run CPtracer barcode extraction on every *.fastq / *.fastq.gz whose name contains "CP"
# under the current directory (searched recursively)
#
#   extraction-1 : fastx_trimmer -> seqkit grep -> cutadapt
#   extraction-2 : keep reads ending in AGG with length <= 269 -> barcode.txt
#   extraction-3 : bartender_single_com (per sample; no -c, as in the original script)
#                  bartender_combiner_com (per Experiment: CP1_total, CP2_total, ...)
#   count filter : after the combiner, counts < MIN_COUNT (default 10) are set to 0 and barcodes
#                  (clusters) that are 0 in every Lineage are removed, before merging and clone counting
#   merge        : combine all Experiments into one file, keeping Experiment / Lineage as columns
#   clone count  : within each Experiment, barcodes (Center) that share the first CLONE_BP bases
#                  (default 21) are one clone, but only when at least MIN_CLONE_BARCODES (default 2)
#                  barcodes share them; their counts are summed per Lineage.
#                  Clone membership (clone_id <-> cluster_uid) is in ALL_CP_clone_members.tsv
#   log10 freq   : copies of the merged tables with counts converted to
#                  log10((frequency + 0.000001) * 100), frequency = count / column sum in the Experiment
#   k-means 1    : all clones -> R ComplexHeatmap k-means (km = KM1, default 9; seed SEED1, default 0)
#                  -> heatmap_pass1.pdf, ordered_data_with_cluster_pass1.txt
#   decontam     : a clone whose 21 bp barcode is also found in another Experiment is a "lower copy"
#                  unless it has the highest mean frequency among those Experiments. Clusters of
#                  k-means 1 in which lower copies make up >= CONTAM_MIN_PCT % (default 25) of the
#                  clones are contamination-prone; every shared clone in them is removed (rule A).
#                  Frequencies of the kept clones are recomputed among themselves.
#                  -> contamination_cluster_scores.tsv, contamination_removed_clones.csv,
#                     ALL_CP_clone_counts_decontam(_log10freq).csv
#   k-means 2    : kept clones -> k-means (km = KM, default 7; seed SEED, default 0)
#                  -> heatmap_kmeans.pdf, ordered_data_with_cluster.txt
#                     (+ copies named _km<KM>_seed<SEED> so that earlier runs are kept)
#                  Heatmap groups are labelled c1..cN from top to bottom, the same labels as the
#                  Cluster column and the annotation. DECONTAM=0 skips k-means 1 and decontam.
#   annotation   : pass1_cluster, contamination (kept / removed / not shared) and kmeans_cluster
#                  (k-means 2; NA for removed clones) added to ALL_CP_clone_counts(_log10freq).csv
#                  and ALL_CP_combined_wide(_log10freq).csv; kmeans_cluster to the decontam tables
#
# File naming: <Experiment>-<Lineage>[_...].fastq  or  .fastq.gz
#   Experiment = text before the first "-"
#   Lineage    = text after the first "-" up to the next "_" or "."
#   e.g. CP1-B12_SRR32492742.fastq.gz  -> Experiment CP1, Lineage B12, run SRR32492742
#        CP3-HSC.fastq                 -> Experiment CP3, Lineage HSC, run NA
#
# Lineage order: give the Lineages on the command line, or edit targets=(...) below.
# That order is used for the combiner (time_point_1, 2, ...) and for the columns of the
# merged files. Lineages not listed are put after them, in natural order
# (or dropped with ONLY_TARGETS=1).
#
# Usage (run in the directory that holds the fastq / fastq.gz files):
#   bash run_CPtracer_all.sh HSC MPP2 MPP3 MPP4 B4 B8 B12 B16 B20 T4 T8 T12 T16 T20
#   bash run_CPtracer_all.sh                         # use targets=(...) below, or natural order if empty
#   THREADS=16 bash run_CPtracer_all.sh HSC MPP2 ...
#   ONLY_TARGETS=1 bash run_CPtracer_all.sh HSC B4   # process / merge only these Lineages
#   INPUT_DIR=/data/fastq bash run_CPtracer_all.sh   # search another directory
#   MAXDEPTH=1 bash run_CPtracer_all.sh              # current directory only, no subfolders
#   EXPERIMENTS="CP1 CP2" bash run_CPtracer_all.sh   # only these Experiments among those found
#   CLEAN=1 bash run_CPtracer_all.sh                 # delete intermediate fastq files to save disk
#   MIN_COUNT=5 bash run_CPtracer_all.sh             # counts below this are set to 0 after the combiner
#   CLONE_BP=21 bash run_CPtracer_all.sh             # bases used to group barcodes into clones
#   MIN_CLONE_BARCODES=2 bash run_CPtracer_all.sh    # barcodes needed to make a clone (1 = every prefix)
#   KM=7 SEED=0 CLUSTER_ONLY=1 bash run_CPtracer_all.sh   # redo only the clustering steps
#                                                    # (k-means 1, decontam, k-means 2, annotation)
#   KM1=9 SEED1=0 CONTAM_MIN_PCT=25 bash run_CPtracer_all.sh   # settings of k-means 1 / decontam
#   CONTAM_CLUSTERS="c4 c5 c6 c8" bash run_CPtracer_all.sh     # name the k-means-1 clusters to clean
#   DECONTAM=0 bash run_CPtracer_all.sh              # no contamination removal: one k-means on all clones
#   FORCE=1 bash run_CPtracer_all.sh                 # ignore .done marks and redo every step
#
# Requires on PATH: fastx_trimmer, seqkit, cutadapt, bartender_single_com,
#                   bartender_combiner_com, python3 (>= 3.8), gzip,
#                   Rscript with ComplexHeatmap and circlize (or RUN_HEATMAP=0)
# (activate your environment yourself before running, if needed)
#
# Resume: every step leaves a ".done" mark, so a re-run skips what is already finished and
# starts from the first unfinished step (per sample: extraction-1 / extraction-2 / bartender;
# then combiner per Experiment, merge, k-means 1, decontam, k-means 2, annotation). A step is redone when its inputs
# are newer or its settings changed. FORCE=1 redoes everything.

# Lineage order (used when no Lineages are given on the command line)
targets=()
# targets=("HSC" "MPP2" "MPP3" "MPP4" "B4" "B8" "B12" "B16" "B20" "G4" "G8" "G12" "G16" "G20" "P4" "P8" "P12" "P16" "P20" "R4" "R8" "R12" "R16" "R20" "T4" "T8" "T12" "T16" "T20")

set -uo pipefail

INPUT_DIR="${INPUT_DIR:-.}"                     # where to look for *CP*.fastq(.gz)
MAXDEPTH="${MAXDEPTH:-}"                        # empty = search all subfolders
EXPERIMENTS="${EXPERIMENTS:-${MICE:-}}"         # empty = every Experiment found
ONLY_TARGETS="${ONLY_TARGETS:-0}"               # 1 = keep only Lineages in targets
WORK="${WORK:-./cptracer}"                      # output directory
THREADS="${THREADS:-8}"                         # bartender -t
MIN_COUNT="${MIN_COUNT:-10}"                    # after the combiner: counts < MIN_COUNT -> 0, all-zero barcodes removed
CLONE_BP="${CLONE_BP:-21}"                      # barcodes sharing this many leading bases = one clone
MIN_CLONE_BARCODES="${MIN_CLONE_BARCODES:-2}"   # a clone needs at least this many barcodes
FORCE="${FORCE:-0}"                             # 1 = redo every step
RUN_HEATMAP="${RUN_HEATMAP:-1}"                 # 0 = skip the R heatmap / k-means step
KM="${KM:-7}"                                   # k-means 2 (final heatmap): number of clusters
SEED="${SEED:-0}"                               # k-means 2: set.seed()
DECONTAM="${DECONTAM:-1}"                       # 1 = k-means 1 + contamination removal before k-means 2
KM1="${KM1:-9}"                                 # k-means 1 (used only to find contamination-prone clusters)
SEED1="${SEED1:-0}"                             # k-means 1: set.seed()
CONTAM_MIN_PCT="${CONTAM_MIN_PCT:-25}"          # cluster is contamination-prone if >= this % of its clones are lower copies
CONTAM_CLUSTERS="${CONTAM_CLUSTERS:-}"          # or name them, e.g. "c4 c5 c6 c8" (k-means 1 labels)
CLUSTER_ONLY="${CLUSTER_ONLY:-0}"               # 1 = only the clustering step, on existing merged files
FASTX_Q="${FASTX_Q:--Q33}"                      # for Phred+33; set FASTX_Q="" to match the original
CLEAN="${CLEAN:-0}"

# command-line arguments override targets=(...)
[ "$#" -gt 0 ] && targets=("$@")
TARGETS="${targets[*]:-}"
if [ "$ONLY_TARGETS" = "1" ] && [ -z "$TARGETS" ]; then
  echo "ONLY_TARGETS=1 needs Lineages on the command line or in targets=(...)" >&2; exit 1
fi

INPUT_DIR="$(cd "$INPUT_DIR" && pwd)" || { echo "INPUT_DIR not found: $INPUT_DIR" >&2; exit 1; }
mkdir -p "$WORK/scripts"
WORK="$(cd "$WORK" && pwd)"
LOG="$WORK/run.log"

# ---- resume helpers ----
# stage_done <mark file> <settings key> [input files...]
#   true when the mark exists, was written with the same settings, and no input is newer
stage_done() {
  local mark="$1" key="$2"; shift 2
  [ "$FORCE" = "1" ] && return 1
  [ -f "$mark" ] && [ "$(cat "$mark")" = "$key" ] || return 1
  local f
  for f in "$@"; do [ -e "$f" ] && [ "$f" -nt "$mark" ] && return 1; done
  return 0
}
mark_done() { echo "$2" > "$1"; }   # mark_done <mark file> <settings key>

# ---- check required commands ----
missing=0
cmds="fastx_trimmer seqkit cutadapt bartender_single_com bartender_combiner_com python3 gzip"
[ "$CLUSTER_ONLY" = "1" ] && cmds="python3"
[ "$RUN_HEATMAP" = "1" ] && cmds="$cmds Rscript"
for c in $cmds; do
  command -v "$c" >/dev/null 2>&1 || { echo "command not found: $c" >&2; missing=1; }
done
[ "$missing" -eq 0 ] || exit 1

# =====================================================================
# Python part of extraction-2 (same logic as the original; streams line by line to save memory)
# =====================================================================
cat > "$WORK/scripts/step2_filter.py" <<'PY'
import sys
c_fq, d_fq, e_fq, txt, barcode = sys.argv[1:6]
MAX_LEN = 269

def records(path):
    with open(path) as f:
        while True:
            rec = [f.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec

n_in = n_d = n_e = 0
with open(d_fq, "w") as fd, open(e_fq, "w") as fe, \
     open(txt, "w") as ft, open(barcode, "w") as fb:
    for rec in records(c_fq):
        n_in += 1
        seq = rec[1].strip()
        if not seq.endswith("AGG"):          # ends with AGG
            continue
        fd.writelines(rec); n_d += 1
        if len(seq) > MAX_LEN:               # length <= 269
            continue
        fe.writelines(rec); n_e += 1
        ft.write(seq + "\n")
        fb.write(f"{seq},{n_e}\n")           # same as original: "sequence,index"
print(f"step2: in={n_in} AGG={n_d} len<={MAX_LEN}={n_e}")
PY

# =====================================================================
# One sample (extraction-1 -> 2 -> bartender_single)
# =====================================================================
process_sample() {
  local exp="$1" sample="$2" run="$3" gz="$4"
  local dir="$WORK/$exp/$sample"
  mkdir -p "$dir"

  local bt_params="-z -1 -d 27 -t $THREADS"
  local bt_params_key="-z -1 -d 27"                 # threads do not change the result
  local m1="$dir/.step1.done" m2="$dir/.step2.done" m3="$dir/.bartender.done"
  local key1="fastx $FASTX_Q -f 31 -l 300 | seqkit GAGTC 22:26 | cutadapt -e 0.2 -m 26 --overlap 16"
  local key2="AGG <=269"

  # runs from before .done marks existed: finished bartender output means steps 1-2 were done
  if [ ! -f "$m3" ] && [ -s "$dir/${sample}_cluster.csv" ] && [ -s "$dir/${sample}_quality.csv" ] \
     && [ -s "$dir/${sample}_barcode.txt" ]; then
    [ -f "$m1" ] || mark_done "$m1" "$key1"
    [ -f "$m2" ] || mark_done "$m2" "$key2"
    [ -f "$dir/bartender_params.txt" ] && cp "$dir/bartender_params.txt" "$m3"
    touch -r "$dir/${sample}_cluster.csv" "$m1" "$m2" 2>/dev/null
    [ -f "$m3" ] && touch -r "$dir/${sample}_cluster.csv" "$m3"
  fi

  local do1=1 do2=1 do3=1
  stage_done "$m1" "$key1" "$gz" && [ -s "$dir/${sample}c.fastq" ] && do1=0
  [ "$do1" = 0 ] && stage_done "$m2" "$key2" "$dir/${sample}c.fastq" && [ -s "$dir/${sample}_barcode.txt" ] && do2=0
  [ "$do2" = 0 ] && stage_done "$m3" "$bt_params_key" "$dir/${sample}_barcode.txt" \
     && [ -s "$dir/${sample}_cluster.csv" ] && [ -s "$dir/${sample}_quality.csv" ] && do3=0
  [ "$do1" = 1 ] && { do2=1; do3=1; }
  [ "$do2" = 1 ] && do3=1

  if [ "$do3" = 0 ]; then echo "[skip] $sample"; return 0; fi
  local from="extraction-1"; [ "$do1" = 0 ] && from="extraction-2"; [ "$do2" = 0 ] && from="bartender"
  echo "[run ] $sample  from $from  ($(date '+%H:%M:%S'))"

  (
    set -e
    cd "$dir"
    prefix="$sample"
    echo "$run" > run_accession.txt
    echo "$gz" > source_file.txt

    # ---------- extraction-1 ----------
    if [ "$do1" = 1 ]; then
      rm -f "$m1" "$m2" "$m3"
      # .fastq.gz is decompressed into this folder; a plain .fastq is read where it is
      case "$gz" in
        *.gz) gzip -dc "$gz" > "${prefix}.fastq"; in_fq="${prefix}.fastq" ;;
        *)    in_fq="$gz" ;;
      esac
      fastx_trimmer $FASTX_Q -f 31 -l 300 -i "$in_fq" -o "${prefix}a.fastq"
      seqkit grep -sidp GAGTC -R 22:26 "${prefix}a.fastq" > "${prefix}b.fastq"
      cutadapt -a ATCCTAGGGCCTAGAGGGCCCctagctagt -e 0.2 -m 26 --overlap 16 \
        -o "${prefix}c.fastq" "${prefix}b.fastq" > cutadapt.log
      mark_done "$m1" "$key1"
    fi

    # ---------- extraction-2 ----------
    if [ "$do2" = 1 ]; then
      rm -f "$m2" "$m3"
      python3 "$WORK/scripts/step2_filter.py" \
        "${prefix}c.fastq" "${prefix}d.fastq" "${prefix}e.fastq" \
        "${prefix}.txt" "${prefix}_barcode.txt"
      mark_done "$m2" "$key2"
    fi

    # ---------- extraction-3 (single) ----------
    rm -f "$m3" "${prefix}_cluster.csv" "${prefix}_quality.csv"
    bartender_single_com -f "${prefix}_barcode.txt" -o "${prefix}" $bt_params
    echo "$bt_params_key" > bartender_params.txt
    mark_done "$m3" "$bt_params_key"

    if [ "$CLEAN" = "1" ]; then
      # removes only files in this output folder, never the original input
      # (c.fastq and _barcode.txt are kept so that a re-run can resume)
      rm -f "${prefix}.fastq" "${prefix}a.fastq" "${prefix}b.fastq" "${prefix}d.fastq" "${prefix}e.fastq"
    fi
  ) >> "$dir/${sample}.log" 2>&1 || { echo "[FAIL] $sample  ->  $dir/${sample}.log" | tee -a "$WORK/failed.txt" >&2; return 0; }

  grep '^step2:' "$dir/${sample}.log" | tail -1 | sed "s/^/       /"
}

# =====================================================================
# Main
# =====================================================================
MERGE_MARK="$WORK/.merge.done"
if [ "$CLUSTER_ONLY" = "1" ]; then
  # only the clustering step: needs the merged tables from an earlier full run
  if [ ! -f "$MERGE_MARK" ] || [ ! -s "$WORK/ALL_CP_clone_counts_log10freq.csv" ]; then
    echo "CLUSTER_ONLY=1: no finished merge in $WORK (run the full pipeline first)" >&2; exit 1
  fi
  RUN_HEATMAP=1
  echo "CLUSTER_ONLY=1: redo clustering (decontam=$DECONTAM, km1=$KM1 seed1=$SEED1, km=$KM seed=$SEED) on $WORK" | tee -a "$LOG"
else
rm -f "$WORK/failed.txt"

# ---- find input files and build a manifest: Experiment, sample, Lineage, run, path ----
MANIFEST="$WORK/input_manifest.tsv"
printf "Experiment\tsample\tLineage\trun\tpath\n" > "$MANIFEST"
find "$INPUT_DIR" ${MAXDEPTH:+-maxdepth "$MAXDEPTH"} -type f \( -name '*CP*.fastq' -o -name '*CP*.fastq.gz' \) \
     -not -path "$WORK/*" | sort -V | while read -r gz; do
  name="$(basename "$gz")"                    # CP1-B12_SRR32492742.fastq.gz  or  CP1-B12.fastq
  case "$name" in *-*) ;; *) echo "skip (no '-' in name): $gz" >&2; continue;; esac
  exp="${name%%-*}"                           # CP1
  rest="${name#*-}"                           # B12_SRR32492742.fastq.gz
  lineage="${rest%%[_.]*}"                    # B12
  sample="${exp}-${lineage}"                  # CP1-B12
  if [[ "$name" =~ (SRR[0-9]+) ]]; then run="${BASH_REMATCH[1]}"; else run="NA"; fi
  printf "%s\t%s\t%s\t%s\t%s\n" "$exp" "$sample" "$lineage" "$run" "$gz"
done >> "$MANIFEST"

# keep only selected Experiments / Lineages
filter_manifest() {  # $1 = column, $2 = space-separated values
  awk -F'\t' -v c="$1" -v m=" $2 " 'NR==1 || index(m, " " $c " ")' "$MANIFEST" > "$MANIFEST.tmp" \
    && mv "$MANIFEST.tmp" "$MANIFEST"
}
[ -n "$EXPERIMENTS" ] && filter_manifest 1 "$EXPERIMENTS"
[ "$ONLY_TARGETS" = "1" ] && filter_manifest 3 "$TARGETS"

# stop if the same Experiment-Lineage appears in more than one file
dups=$(awk -F'\t' 'NR>1{c[$2]++} END{for(k in c) if(c[k]>1) print k}' "$MANIFEST")
if [ -n "$dups" ]; then
  echo "Same Experiment-Lineage found in more than one file (see $MANIFEST):" >&2
  echo "$dups" | sed 's/^/  /' >&2
  exit 1
fi
n_files=$(($(wc -l < "$MANIFEST") - 1))
[ "$n_files" -gt 0 ] || { echo "No *CP*.fastq or *CP*.fastq.gz found under $INPUT_DIR" >&2; exit 1; }
EXPERIMENTS=$(awk -F'\t' 'NR>1{print $1}' "$MANIFEST" | sort -uV | tr '\n' ' ')

# samples of one Experiment, ordered by targets first, then the rest in natural order
ordered_samples() {
  awk -F'\t' -v e="$1" -v t="$TARGETS" '
    BEGIN{ n=split(t, a, " "); for(i=1;i<=n;i++) r[a[i]]=i }
    NR>1 && $1==e { printf "%d\t%s\n", ($3 in r ? r[$3] : 100000), $2 }' "$MANIFEST" \
  | sort -t$'\t' -k1,1n -k2,2V | cut -f2
}

echo "Found $n_files files, Experiments: $EXPERIMENTS" | tee -a "$LOG"
echo "Lineage order: ${TARGETS:-(natural order)}" | tee -a "$LOG"
if [ -n "$TARGETS" ]; then
  extra=$(awk -F'\t' -v t=" $TARGETS " 'NR>1 && !index(t, " " $3 " ") {print $3}' "$MANIFEST" | sort -uV | tr '\n' ' ')
  [ -n "$extra" ] && echo "Lineages not in targets (placed at the end): $extra" | tee -a "$LOG"
fi

{
for exp in $EXPERIMENTS; do
  echo "===== $exp ====="
  while IFS=$'\t' read -r e sample lineage run gz; do
    process_sample "$e" "$sample" "$run" "$gz" < /dev/null
  done < <(awk -F'\t' -v e="$exp" 'NR>1 && $1==e' "$MANIFEST")

  # ---------- extraction-3 (combiner): per Experiment ----------
  # samples go in Lineage order; the order is saved (= time_point_1, 2, ... in the combined file)
  edir="$WORK/$exp"
  order="$edir/${exp}_sample_order.tsv"
  printf "time_point\tsample\tLineage\trun\n" > "$order.new"
  files=""; k=0; deps=()
  for s in $(ordered_samples "$exp"); do
    d="$edir/$s"
    if [ -s "$d/${s}_cluster.csv" ] && [ -s "$d/${s}_quality.csv" ]; then
      k=$((k+1))
      printf "time_point_%d\t%s\t%s\t%s\n" "$k" "$s" "${s#*-}" "$(cat "$d/run_accession.txt" 2>/dev/null)" >> "$order.new"
      files+="$d/${s}_cluster.csv,$d/${s}_quality.csv,"
      deps+=("$d/${s}_cluster.csv" "$d/${s}_quality.csv")
    fi
  done
  files="${files%,}"
  if [ "$k" -eq 0 ]; then echo "[$exp] no samples to pass to combiner"; rm -f "$order.new"; continue; fi

  # skip when the same samples, in the same order, were already combined and none changed since
  cmark="$edir/.combiner.done"
  ckey="$(cut -f1-3 "$order.new" | tr '\n' ' ')"
  if stage_done "$cmark" "$ckey" "${deps[@]}" \
     && { [ -s "$edir/${exp}_total_cluster.csv" ] || [ -s "$edir/${exp}_total_combined.csv" ]; }; then
    mv "$order.new" "$order"
    echo "[$exp] combiner: skip (done)"
    continue
  fi
  mv "$order.new" "$order"
  rm -f "$cmark"

  echo "[$exp] combiner: $k samples -> ${exp}_total"
  if ( cd "$edir" && bartender_combiner_com -f "$files" -o "${exp}_total" ) \
       > "$edir/${exp}_combiner.log" 2>&1; then
    mark_done "$cmark" "$ckey"
  else
    echo "[FAIL] $exp combiner -> $edir/${exp}_combiner.log" | tee -a "$WORK/failed.txt"
  fi
done
} 2>&1 | tee -a "$LOG"

# =====================================================================
# Merge: per-Experiment combined files into one file
# =====================================================================
cat > "$WORK/scripts/merge_combined.py" <<'PY'
import csv, glob, os, re, sys
from collections import Counter

work, exps = sys.argv[1], sys.argv[2].split()
targets = sys.argv[3].split() if len(sys.argv) > 3 else []
clone_bp = int(sys.argv[4]) if len(sys.argv) > 4 else 21
min_clone = int(sys.argv[5]) if len(sys.argv) > 5 else 2
min_count = float(sys.argv[6]) if len(sys.argv) > 6 else 10
n_removed = {}
tp_re = re.compile(r"time_point_?(\d+)", re.I)

def natkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]

def lineage_order(names):
    rank = {t: i for i, t in enumerate(targets)}
    return sorted(names, key=lambda x: (rank.get(x, len(rank)), natkey(x)))

def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return 0
    return int(x) if x.is_integer() else x

all_rows, all_lin, base_cols = [], set(), None   # all_rows: (exp, cluster_uid, base values, center, {Lineage: count})
for exp in exps:
    edir = os.path.join(work, exp)
    # combiner output: <exp>_total_cluster.csv (or _combined.csv); skip files this script wrote
    cands = [p for p in sorted(glob.glob(os.path.join(edir, f"{exp}_total*.csv")))
             if not p.endswith(("_named.csv", "_lineage.csv", "_clone.csv", "_log10freq.csv"))]
    pref = [p for suf in ("_cluster.csv", "_combined.csv") for p in cands if p.endswith(suf)]
    if not (pref or cands):
        print(f"[{exp}] no combiner output"); continue
    comb = (pref or cands)[0]

    order = {}   # time_point number -> (sample, Lineage, run)
    with open(os.path.join(edir, f"{exp}_sample_order.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            order[int(r["time_point"].split("_")[-1])] = (r["sample"], r["Lineage"], r["run"])

    with open(comb, newline="") as f:
        rd = csv.reader(f)
        header = [h.strip() for h in next(rd)]
        tp_idx = [(i, int(m.group(1))) for i, h in enumerate(header) if (m := tp_re.fullmatch(h))]
        if not tp_idx:  # if columns are not named time_point_*, treat the last N columns as samples
            n = len(order)
            tp_idx = [(len(header) - n + j, j + 1) for j in range(n)]
        tp_pos = dict(tp_idx)
        others = [(i, h) for i, h in enumerate(header) if i not in tp_pos]
        if base_cols is None:
            base_cols = [h for _, h in others]
        center_i = next((i for i, h in others if h.lower() == "center"), None)
        if center_i is None:
            sys.exit(f"[{exp}] no 'Center' column in {comb}: cannot group barcodes into clones")

        # per Experiment: copy of the combiner output with time_point_N renamed to Lineage names
        #   CP1_total_cluster.csv -> CP1_total_cluster_lineage.csv  (original is left as is)
        named = comb[:-4] + "_lineage.csv"
        with open(named, "w", newline="") as fn:
            wn = csv.writer(fn)
            wn.writerow([h if i not in tp_pos else order[tp_pos[i]][1] for i, h in enumerate(header)])
            k = 0
            for row in rd:
                if not row:
                    continue
                k += 1
                wn.writerow(row)
                counts = {}
                for i, t in tp_idx:
                    lin = order[t][1]
                    v = num(row[i].strip() if i < len(row) else 0)
                    counts[lin] = v if v >= min_count else 0      # counts < MIN_COUNT -> 0
                    all_lin.add(lin)
                if not any(v > 0 for v in counts.values()):       # 0 in every Lineage -> removed
                    n_removed[exp] = n_removed.get(exp, 0) + 1
                    continue
                # cluster_uid keeps the row number of the combiner output (gaps = removed barcodes)
                all_rows.append((exp, f"{exp}_{k}", [row[i] for i, _ in others],
                                 row[center_i].strip(), counts))
    print(f"[{exp}] {os.path.basename(comb)}: {k} clusters, {len(tp_idx)} samples; "
          f"counts < {min_count:g} set to 0 -> {n_removed.get(exp, 0)} all-zero barcodes removed, "
          f"{k - n_removed.get(exp, 0)} kept")

lins = lineage_order(all_lin)

# ---- 1) all clusters of all Experiments in one table ----
wide_path = os.path.join(work, "ALL_CP_combined_wide.csv")
with open(wide_path, "w", newline="") as fw:
    ww = csv.writer(fw)
    ww.writerow(["Experiment", "cluster_uid"] + (base_cols or []) + lins)
    for exp, uid, base, center, counts in all_rows:
        ww.writerow([exp, uid] + base + [counts.get(t, 0) for t in lins])
print(f"Lineage columns: {' '.join(lins)}")
print(f"merged: {wide_path}  ({len(all_rows)} clusters)")

# ---- 2) clone counts: within each Experiment, clusters whose barcode (Center) shares the
#         first clone_bp bases are one clone; their counts are summed per Lineage ----
clones = {}          # (exp, barcode prefix) -> {"uids": [...], "counts": {Lineage: sum}}
short = 0
for exp, uid, base, center, counts in all_rows:
    if len(center) < clone_bp:
        short += 1
    key = (exp, center[:clone_bp])
    c = clones.setdefault(key, {"uids": [], "counts": {}})
    c["uids"].append(uid)
    for lin, v in counts.items():
        c["counts"][lin] = c["counts"].get(lin, 0) + v

# only prefixes shared by at least min_clone barcodes become clones
n_prefix = Counter(k[0] for k in clones)
clones = {k: c for k, c in clones.items() if len(c["uids"]) >= min_clone}

exp_rank = {e: i for i, e in enumerate(exps)}
rows = sorted(clones.items(),
              key=lambda kv: (exp_rank.get(kv[0][0], len(exp_rank)),
                              -sum(kv[1]["counts"].values()), kv[0][1]))
clone_path = os.path.join(work, "ALL_CP_clone_counts.csv")
per_exp = {}
with open(clone_path, "w", newline="") as fc:
    wc = csv.writer(fc)
    # no list of member clusters in this table (a long list in one cell breaks the row in Excel);
    # membership goes to ALL_CP_clone_members.tsv instead, one line per cluster
    head = ["Experiment", "clone_id", f"barcode_{clone_bp}bp", "n_clusters"] + lins + ["total"]
    wc.writerow(head)
    n_in_exp = {}
    center_of = {uid: center for _, uid, _, center, _ in all_rows}
    with open(os.path.join(work, "ALL_CP_clone_members.tsv"), "w", newline="") as fm:
        wm = csv.writer(fm, delimiter="\t")
        wm.writerow(["Experiment", "clone_id", "cluster_uid", "Center"])
        for (exp, bc), c in rows:
            n_in_exp[exp] = n_in_exp.get(exp, 0) + 1
            cid = f"{exp}_C{n_in_exp[exp]}"
            vals = [c["counts"].get(t, 0) for t in lins]
            out = [exp, cid, bc, len(c["uids"])] + vals + [sum(vals)]
            wc.writerow(out)
            per_exp.setdefault(exp, []).append(out)
            for u in c["uids"]:
                wm.writerow([exp, cid, u, center_of[u]])

# same table split per Experiment: <exp>/<exp>_total_clone.csv
for exp, outs in per_exp.items():
    with open(os.path.join(work, exp, f"{exp}_total_clone.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        w.writerows(outs)

for exp in exps:
    nc = sum(1 for r in all_rows if r[0] == exp)
    outs = per_exp.get(exp, [])
    in_clones = sum(o[3] for o in outs)
    biggest = max((o[3] for o in outs), default=0)
    print(f"[{exp}] {nc} clusters, {n_prefix.get(exp, 0)} distinct {clone_bp} bp prefixes -> "
          f"{len(outs)} clones with >= {min_clone} barcodes ({in_clones} clusters in clones, "
          f"largest clone {biggest} clusters)")
if short:
    print(f"note: {short} barcodes were shorter than {clone_bp} bp and were grouped by their full sequence")
print(f"clones: {clone_path}  ({len(rows)} clones)")
print(f"clone members: {os.path.join(work, 'ALL_CP_clone_members.tsv')}")

# ---- 3) log10 frequency versions of both tables ----
#   frequency = count / (sum of that column within the same Experiment)
#   value     = log10((frequency + 0.000001) * 100)
import math
PSEUDO = 0.000001

def log_freq_table(src, dst, cols):
    with open(src, newline="") as f:
        rd = csv.reader(f)
        header = next(rd)
        data = list(rd)
    idx = [header.index(c) for c in cols if c in header]
    totals = {}   # (Experiment, column index) -> column sum
    for r in data:
        for i in idx:
            totals[(r[0], i)] = totals.get((r[0], i), 0) + num(r[i])
    with open(dst, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in data:
            r = list(r)
            for i in idx:
                tot = totals[(r[0], i)]
                freq = num(r[i]) / tot if tot > 0 else 0.0
                r[i] = f"{math.log10((freq + PSEUDO) * 100):.6f}"
            w.writerow(r)
    print(f"log10 freq: {dst}")

log_freq_table(wide_path, wide_path[:-4] + "_log10freq.csv", lins)
log_freq_table(clone_path, clone_path[:-4] + "_log10freq.csv", lins + ["total"])
for exp in per_exp:
    p = os.path.join(work, exp, f"{exp}_total_clone.csv")
    log_freq_table(p, p[:-4] + "_log10freq.csv", lins + ["total"])
PY

MERGE_KEY="exps=$EXPERIMENTS | targets=$TARGETS | clone_bp=$CLONE_BP | min_clone=$MIN_CLONE_BARCODES | min_count=$MIN_COUNT"
merge_deps=()
for exp in $EXPERIMENTS; do merge_deps+=("$WORK/$exp/.combiner.done"); done
if stage_done "$MERGE_MARK" "$MERGE_KEY" "${merge_deps[@]}" \
   && [ -s "$WORK/ALL_CP_clone_counts_log10freq.csv" ] && [ -s "$WORK/ALL_CP_combined_wide_log10freq.csv" ]; then
  echo "merge / clone count / log10 freq: skip (done)" | tee -a "$LOG"
else
  rm -f "$MERGE_MARK" "$WORK/.pass1.done" "$WORK/.decontam.done" "$WORK/.heatmap.done" "$WORK/.annotate.done"
  if python3 "$WORK/scripts/merge_combined.py" "$WORK" "$EXPERIMENTS" "$TARGETS" "$CLONE_BP" "$MIN_CLONE_BARCODES" "$MIN_COUNT" 2>&1 | tee -a "$LOG"; then
    mark_done "$MERGE_MARK" "$MERGE_KEY"
  else
    echo "[FAIL] merge (see $LOG)" | tee -a "$WORK/failed.txt"
  fi
fi
fi   # end of: not CLUSTER_ONLY


# =====================================================================
# Clustering: k-means 1 -> contamination removal -> k-means 2 -> annotation
# =====================================================================
# helper scripts ------------------------------------------------------
cat > "$WORK/scripts/make_c1.py" <<'PY'
# make_c1.py <clone log10freq csv> <out txt>: clone_id x Lineage matrix for R
import csv, sys
src, dst = sys.argv[1], sys.argv[2]
skip = {"Experiment", "clone_id", "kmeans_cluster", "pass1_cluster", "contamination",
        "n_clusters", "cluster_uids", "total"}
with open(src, newline="") as f:
    rd = csv.reader(f)
    header = next(rd)
    lin_idx = [i for i, h in enumerate(header) if h not in skip and not h.startswith("barcode_")]
    ci = header.index("clone_id")
    n = 0
    with open(dst, "w") as out:
        out.write("\t".join(header[i] for i in lin_idx) + "\n")   # R: header = T, row.names = 1
        for r in rd:
            out.write("\t".join([r[ci]] + [r[i] for i in lin_idx]) + "\n")
            n += 1
print(f"heatmap input: {dst}  ({n} clones x {len(lin_idx)} Lineages)")
PY

cat > "$WORK/scripts/heatmap_kmeans.R" <<'RS'
# env: INPUT, KM, SEED, PDF, ORDER, TITLE
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})
input <- Sys.getenv("INPUT", "C1.txt")
km_n  <- as.integer(Sys.getenv("KM", "7"))
seed  <- as.integer(Sys.getenv("SEED", "0"))
pdf_f <- Sys.getenv("PDF", "heatmap_kmeans.pdf")
ord_f <- Sys.getenv("ORDER", "ordered_data_with_cluster.txt")
title <- Sys.getenv("TITLE", "")

Data <- read.table(input, sep = "\t", header = T, row.names = 1, check.names = FALSE)
Data_mat1 <- as.matrix(Data[, 1:ncol(Data)])   # all Lineage columns (28 for the full data)
if (nrow(Data_mat1) < km_n) stop(sprintf("only %d clones: fewer than km = %d", nrow(Data_mat1), km_n))

# k-means as before (set.seed + Heatmap(km = ...)); its groups are then named c1..cN from top
# to bottom, so that the PDF, the Cluster column and the annotation use the same labels
set.seed(seed)
ht0 <- Heatmap(Data_mat1, km = km_n, cluster_columns = FALSE, show_row_names = FALSE)
pdf(NULL); hl0 <- draw(ht0); invisible(dev.off())
row_idx_list <- row_order(hl0)                 # row order within each group, groups top to bottom
cluster_numbers <- rep(NA, nrow(Data_mat1))
for (i in seq_along(row_idx_list)) cluster_numbers[row_idx_list[[i]]] <- i
split <- factor(paste0("c", cluster_numbers), levels = paste0("c", seq_along(row_idx_list)))

col_fun = colorRamp2(c(-4, -2, 0), c("blue", "white", "red"))   # log10((freq + 1e-6) * 100): -4 = 0, -2 = 0.01%, 0 = 1%
heatmap = Heatmap(Data_mat1, name = "log10(Frequency)", row_split = split, cluster_row_slices = FALSE,
                  col = col_fun, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = TRUE,
                  row_title_rot = 0, column_title = sprintf("%s%d clones, km = %d, seed = %d", title, nrow(Data_mat1), km_n, seed))
pdf(pdf_f, width = 8, height = 10)
draw(heatmap)
invisible(dev.off())

ordered_data <- Data_mat1[unlist(row_idx_list), ]
ordered_data <- cbind(Cluster = cluster_numbers[unlist(row_idx_list)], ordered_data)
write.table(ordered_data, ord_f, sep = "\t", quote = FALSE, row.names = TRUE)
# keep a copy of this run's results under its own name (earlier settings are not overwritten)
tag <- sprintf("_km%d_seed%d", km_n, seed)
invisible(file.copy(pdf_f, sub("\\.pdf$", paste0(tag, ".pdf"), pdf_f), overwrite = TRUE))
invisible(file.copy(ord_f, sub("\\.txt$", paste0(tag, ".txt"), ord_f), overwrite = TRUE))
cat(sprintf("k-means (km = %d, seed = %d): %s clones in c1..c%d\n", km_n, seed,
            paste(lengths(row_idx_list), collapse = " / "), km_n))
cat(sprintf("written: %s, %s (copies with %s)\n", pdf_f, ord_f, tag))
RS

cat > "$WORK/scripts/decontam.py" <<'PY'
# decontam.py <work> <pass1 order txt> <min_pct> "<cluster list or empty>"
import csv, math, sys
from collections import defaultdict
work, pass1, min_pct = sys.argv[1], sys.argv[2], float(sys.argv[3])
named = sys.argv[4].split() if len(sys.argv) > 4 else []
PSEUDO = 1e-6
NON_LIN = {"Experiment", "clone_id", "n_clusters", "total", "kmeans_cluster", "pass1_cluster", "contamination"}

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0

with open(f"{work}/ALL_CP_clone_counts.csv", newline="") as f:
    rd = csv.reader(f)
    header = next(rd)
    rows = [r for r in rd if r]
H = {h: i for i, h in enumerate(header)}
bc_col = next(h for h in header if h.startswith("barcode_"))
lins = [h for h in header if h not in NON_LIN and not h.startswith("barcode_")]
km1 = {}
with open(pass1) as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) > 1:
            km1[p[0]] = f"c{int(float(p[1]))}"

# frequency per Lineage within each Experiment, then the mean over Lineages
tot = defaultdict(float)
for r in rows:
    for l in lins:
        tot[(r[H["Experiment"]], l)] += num(r[H[l]])
mean_f = {}
for r in rows:
    e = r[H["Experiment"]]
    mean_f[r[H["clone_id"]]] = sum(num(r[H[l]]) / tot[(e, l)] for l in lins if tot[(e, l)] > 0) / len(lins)

by_bc = defaultdict(list)
for r in rows:
    by_bc[r[H[bc_col]]].append(r)
role, n_exp = {}, {}
for bc, rs in by_bc.items():
    exps = {r[H["Experiment"]] for r in rs}
    for r in rs:
        n_exp[r[H["clone_id"]]] = len(exps)
    if len(exps) < 2:
        for r in rs:
            role[r[H["clone_id"]]] = "not shared"
        continue
    top = max(rs, key=lambda r: mean_f[r[H["clone_id"]]])
    for r in rs:
        role[r[H["clone_id"]]] = "top copy" if r is top else "lower copy"

# score each k-means-1 cluster: % of its clones that are lower copies
n_cl, n_low = defaultdict(int), defaultdict(int)
for r in rows:
    k = km1.get(r[H["clone_id"]], "NA")
    n_cl[k] += 1
    n_low[k] += role[r[H["clone_id"]]] == "lower copy"
score = {k: 100.0 * n_low[k] / n_cl[k] for k in n_cl}
contam = set(named) if named else {k for k, v in score.items() if v >= min_pct and k != "NA"}
order = sorted(score, key=lambda k: (-score[k], k))
with open(f"{work}/contamination_cluster_scores.tsv", "w") as f:
    f.write("pass1_cluster\tclones\tlower_copies\tlower_copy_pct\tcontamination_prone\n")
    for k in order:
        f.write(f"{k}\t{n_cl[k]}\t{n_low[k]}\t{score[k]:.1f}\t{'yes' if k in contam else 'no'}\n")
print("k-means-1 clusters, % lower copies: " + ", ".join(f"{k} {score[k]:.1f}" for k in order))
print(f"contamination-prone clusters ({'named' if named else f'>= {min_pct:g} %'}): {' '.join(sorted(contam)) or '(none)'}")

# rule A: remove every shared clone (top or lower copy) that lies in a contamination-prone cluster
removed = {r[H["clone_id"]] for r in rows
           if km1.get(r[H["clone_id"]]) in contam and role[r[H["clone_id"]]] != "not shared"}
with open(f"{work}/contamination_removed_clones.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Experiment", "clone_id", bc_col, "pass1_cluster", "role", "n_experiments_with_barcode", "mean_frequency"])
    for r in rows:
        c = r[H["clone_id"]]
        if c in removed:
            w.writerow([r[H["Experiment"]], c, r[H[bc_col]], km1.get(c, "NA"), role[c], n_exp[c], f"{mean_f[c]:.3g}"])
with open(f"{work}/contamination_status.tsv", "w") as f:            # used by the annotation step
    f.write("clone_id\tpass1_cluster\tcontamination\n")
    for r in rows:
        c = r[H["clone_id"]]
        st = "removed" if c in removed else ("kept" if role[c] != "not shared" else "not shared")
        f.write(f"{c}\t{km1.get(c, 'NA')}\t{st}\n")

# kept clones: counts as they are, frequencies recomputed among the kept clones
keep_cols = ["Experiment", "clone_id", bc_col, "n_clusters"] + lins + ["total"]
kept = [r for r in rows if r[H["clone_id"]] not in removed]
with open(f"{work}/ALL_CP_clone_counts_decontam.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(keep_cols)
    for r in kept:
        w.writerow([r[H[c]] for c in keep_cols])
ktot = defaultdict(float)
for r in kept:
    for l in lins + ["total"]:
        ktot[(r[H["Experiment"]], l)] += num(r[H[l]])
with open(f"{work}/ALL_CP_clone_counts_decontam_log10freq.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(keep_cols)
    for r in kept:
        e = r[H["Experiment"]]
        vals = []
        for l in lins + ["total"]:
            t = ktot[(e, l)]
            vals.append(f"{math.log10(((num(r[H[l]]) / t) if t > 0 else 0.0) + PSEUDO) + 2:.6f}")   # log10((freq + 1e-6) * 100)
        w.writerow([r[H["Experiment"]], r[H["clone_id"]], r[H[bc_col]], r[H["n_clusters"]]] + vals)

def overlap(rs):
    d = defaultdict(set)
    for r in rs:
        d[r[H[bc_col]]].add(r[H["Experiment"]])
    return sum(1 for v in d.values() if len(v) > 1)
print(f"decontam: {len(rows)} clones -> {len(removed)} removed, {len(kept)} kept | "
      f"barcodes shared between Experiments: {overlap(rows)} -> {overlap(kept)}")
PY

run_kmeans() {   # run_kmeans <input txt> <km> <seed> <pdf> <order txt> <title>
  ( cd "$WORK" && INPUT="$1" KM="$2" SEED="$3" PDF="$4" ORDER="$5" TITLE="$6" Rscript scripts/heatmap_kmeans.R )
}

# ---------- k-means 1 (all clones) ----------
PASS1_MARK="$WORK/.pass1.done"
PASS1_KEY="km1=$KM1 | seed1=$SEED1 | colors=-4,-2,0"
DECON_MARK="$WORK/.decontam.done"
DECON_KEY="min_pct=$CONTAM_MIN_PCT | clusters=$CONTAM_CLUSTERS | rule=A"
if [ "$DECONTAM" = "1" ] && [ "$RUN_HEATMAP" = "1" ] && [ -f "$MERGE_MARK" ]; then
  if stage_done "$PASS1_MARK" "$PASS1_KEY" "$MERGE_MARK" && [ -s "$WORK/ordered_data_with_cluster_pass1.txt" ]; then
    echo "k-means 1: skip (done)" | tee -a "$LOG"
  else
    rm -f "$PASS1_MARK" "$DECON_MARK" "$WORK/.heatmap.done" "$WORK/.annotate.done"
    python3 "$WORK/scripts/make_c1.py" "$WORK/ALL_CP_clone_counts_log10freq.csv" "$WORK/C1_all.txt" 2>&1 | tee -a "$LOG"
    if run_kmeans C1_all.txt "$KM1" "$SEED1" heatmap_pass1.pdf ordered_data_with_cluster_pass1.txt "k-means 1, all clones: " \
         2>&1 | tee -a "$LOG" && [ -s "$WORK/ordered_data_with_cluster_pass1.txt" ]; then
      mark_done "$PASS1_MARK" "$PASS1_KEY"
    else
      echo "[FAIL] k-means 1 (see $LOG)" | tee -a "$WORK/failed.txt"
    fi
  fi
  # ---------- decontam ----------
  if [ -f "$PASS1_MARK" ]; then
    if stage_done "$DECON_MARK" "$DECON_KEY" "$PASS1_MARK" && [ -s "$WORK/ALL_CP_clone_counts_decontam_log10freq.csv" ]; then
      echo "decontam: skip (done)" | tee -a "$LOG"
    else
      rm -f "$DECON_MARK" "$WORK/.heatmap.done" "$WORK/.annotate.done"
      if python3 "$WORK/scripts/decontam.py" "$WORK" "$WORK/ordered_data_with_cluster_pass1.txt" \
           "$CONTAM_MIN_PCT" "$CONTAM_CLUSTERS" 2>&1 | tee -a "$LOG"; then
        mark_done "$DECON_MARK" "$DECON_KEY"
      else
        echo "[FAIL] decontam (see $LOG)" | tee -a "$WORK/failed.txt"
      fi
    fi
  fi
fi

# ---------- k-means 2 (final heatmap) ----------
if [ "$DECONTAM" = "1" ]; then
  FINAL_SRC="$WORK/ALL_CP_clone_counts_decontam_log10freq.csv"; FINAL_DEP="$DECON_MARK"; FINAL_TITLE="k-means 2, after decontam: "
else
  FINAL_SRC="$WORK/ALL_CP_clone_counts_log10freq.csv"; FINAL_DEP="$MERGE_MARK"; FINAL_TITLE=""
fi
HEAT_MARK="$WORK/.heatmap.done"
HEAT_KEY="km=$KM | seed=$SEED | colors=-4,-2,0 | decontam=$DECONTAM | labels=c1..cN"
if [ "$RUN_HEATMAP" = "1" ] && [ -f "$FINAL_DEP" ] \
   && stage_done "$HEAT_MARK" "$HEAT_KEY" "$FINAL_DEP" && [ -s "$WORK/ordered_data_with_cluster.txt" ]; then
  echo "k-means 2 / heatmap: skip (done)" | tee -a "$LOG"
elif [ "$RUN_HEATMAP" = "1" ] && [ -f "$FINAL_DEP" ]; then
  rm -f "$HEAT_MARK" "$WORK/.annotate.done" "$WORK/ordered_data_with_cluster.txt"
  python3 "$WORK/scripts/make_c1.py" "$FINAL_SRC" "$WORK/C1.txt" 2>&1 | tee -a "$LOG"
  if run_kmeans C1.txt "$KM" "$SEED" heatmap_kmeans.pdf ordered_data_with_cluster.txt "$FINAL_TITLE" \
       2>&1 | tee -a "$LOG" && [ -s "$WORK/ordered_data_with_cluster.txt" ]; then
    mark_done "$HEAT_MARK" "$HEAT_KEY"
  else
    echo "[FAIL] heatmap: no ordered_data_with_cluster.txt (see $LOG)" | tee -a "$WORK/failed.txt"
  fi
fi

# ---------- annotation ----------
#   clone tables   : pass1_cluster, contamination, kmeans_cluster next to clone_id
#   cluster tables : clone_id + the same three next to cluster_uid (via ALL_CP_clone_members.tsv;
#                    clusters that are not in a clone get NA)
ANN_MARK="$WORK/.annotate.done"
if [ "$RUN_HEATMAP" = "1" ] && [ -f "$HEAT_MARK" ] && stage_done "$ANN_MARK" "annotate | decontam=$DECONTAM" "$HEAT_MARK"; then
  echo "annotation: skip (done)" | tee -a "$LOG"
elif [ "$RUN_HEATMAP" = "1" ] && [ -f "$HEAT_MARK" ]; then
if python3 - "$WORK" "$DECONTAM" <<'PY' 2>&1 | tee -a "$LOG"
# annotate_clusters
import csv, os, sys
from collections import Counter
work, decontam = sys.argv[1], sys.argv[2] == "1"

def read_order(path):   # clone_id -> "c<k>"
    out = {}
    with open(path) as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 1:
                out[p[0]] = f"c{int(float(p[1]))}"
    return out
clone_km = read_order(f"{work}/ordered_data_with_cluster.txt")
status = {}
if decontam and os.path.exists(f"{work}/contamination_status.tsv"):
    with open(f"{work}/contamination_status.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            status[r["clone_id"]] = (r["pass1_cluster"], r["contamination"])

uid_clone = {}
with open(f"{work}/ALL_CP_clone_members.tsv", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        uid_clone[r["cluster_uid"]] = r["clone_id"]

NEW = ["pass1_cluster", "contamination", "kmeans_cluster"] if status else ["kmeans_cluster"]
def annotate(path, key_col, add_clone, cols):
    if not os.path.exists(path):
        return
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    header = rows[0]
    drop = {i for i, h in enumerate(header) if h in ("kmeans_cluster", "pass1_cluster", "contamination")
            or (add_clone and h == "clone_id")}
    keep = [i for i in range(len(header)) if i not in drop]          # re-run safe
    header = [header[i] for i in keep]
    k = header.index(key_col)
    out = [header[:k + 1] + (["clone_id"] if add_clone else []) + cols + header[k + 1:]]
    n = Counter()
    for r in rows[1:]:
        r = [r[i] for i in keep]
        clone = uid_clone.get(r[k], "NA") if add_clone else r[k]
        vals = {"kmeans_cluster": clone_km.get(clone, "NA")}
        if status:
            p1, st = status.get(clone, ("NA", "NA"))
            vals.update(pass1_cluster=p1, contamination=st)
        n[vals["kmeans_cluster"]] += 1
        out.append(r[:k + 1] + ([clone] if add_clone else []) + [vals[c] for c in cols] + r[k + 1:])
    with open(path, "w", newline="") as f:
        csv.writer(f).writerows(out)
    print(f"annotated: {path}  " + " ".join(f"{c}={n[c]}" for c in sorted(n, key=lambda x: (x == 'NA', len(x), x))))

annotate(f"{work}/ALL_CP_clone_counts.csv",                     "clone_id",    False, NEW)
annotate(f"{work}/ALL_CP_clone_counts_log10freq.csv",           "clone_id",    False, NEW)
annotate(f"{work}/ALL_CP_combined_wide.csv",                    "cluster_uid", True,  NEW)
annotate(f"{work}/ALL_CP_combined_wide_log10freq.csv",          "cluster_uid", True,  NEW)
if status:
    annotate(f"{work}/ALL_CP_clone_counts_decontam.csv",          "clone_id",    False, ["kmeans_cluster"])
    annotate(f"{work}/ALL_CP_clone_counts_decontam_log10freq.csv", "clone_id",   False, ["kmeans_cluster"])
PY
then
  mark_done "$ANN_MARK" "annotate | decontam=$DECONTAM"
else
  echo "[FAIL] annotation (see $LOG)" | tee -a "$WORK/failed.txt"
fi
fi

if [ -s "$WORK/failed.txt" ]; then
  echo "Some steps failed: see $WORK/failed.txt (re-run to retry only the failed ones)"
  exit 1
fi
echo "Done: $WORK"
