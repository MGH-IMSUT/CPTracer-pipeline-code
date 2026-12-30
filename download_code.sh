#!/usr/bin/env bash
# PRJNA1228300 から CP1 の全サンプル（28 run, 約1.9 GB）をダウンロードする
# ENA のミラーから fastq.gz を直接取得し、md5 を検証して sample_alias 名で保存する
#
# 使い方:
#   bash download_CP1.sh            # ./CP1_fastq に保存
#   bash download_CP1.sh outdir     # 保存先を指定
#   PREFIX=CP2 bash download_CP1.sh # 他のマウス（CP2..CP7, CPs6, CPs7 など）も同じスクリプトで取れる
#
# 必要なもの: curl, md5sum (macOS では md5 -q を自動で使用)

set -euo pipefail

PROJECT="PRJNA1228300"
PREFIX="${PREFIX:-CP1}"
OUTDIR="${1:-${PREFIX}_fastq}"
mkdir -p "$OUTDIR"
cd "$OUTDIR"

# md5 コマンド（Linux / macOS 両対応）
if command -v md5sum >/dev/null 2>&1; then
  md5() { md5sum "$1" | awk '{print $1}'; }
else
  md5() { command md5 -q "$1"; }
fi

# 1) ENA から run 一覧を取得し、sample_alias が "PREFIX-" で始まるものに絞る
API="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=run_accession,sample_alias,read_count,fastq_ftp,fastq_bytes,fastq_md5&format=tsv"
curl -sSf "$API" -o "${PROJECT}_all_runs.tsv"
awk -F'\t' -v p="^${PREFIX}-" 'NR==1 || $2 ~ p' "${PROJECT}_all_runs.tsv" > "${PREFIX}_runs.tsv"

n=$(($(wc -l < "${PREFIX}_runs.tsv") - 1))
echo "${PREFIX}: ${n} runs"
[ "$n" -gt 0 ] || { echo "該当なし"; exit 1; }

# 2) ダウンロード + md5 検証（途中で止まっても再実行で続きから）
tail -n +2 "${PREFIX}_runs.tsv" | while IFS=$'\t' read -r run alias reads ftp bytes md5exp; do
  name="${alias%.fastq}"                 # 例: CP1-B12
  out="${name}_${run}.fastq.gz"          # 例: CP1-B12_SRR32492742.fastq.gz

  if [ -s "$out" ] && [ "$(md5 "$out")" = "$md5exp" ]; then
    echo "[skip] $out (md5 OK)"
    continue
  fi

  echo "[get ] $out  (${bytes} bytes, ${reads} reads)"
  for try in 1 2 3; do
    if curl -sSfL -C - --retry 3 -o "$out" "https://${ftp}"; then
      [ "$(md5 "$out")" = "$md5exp" ] && { echo "       md5 OK"; break; }
      echo "       md5 不一致 -> 再取得 ($try)"; rm -f "$out"
    else
      echo "       失敗 -> 再試行 ($try)"
    fi
    [ "$try" -eq 3 ] && echo "[FAIL] $out" >&2
  done
done

echo "完了: $(pwd)"
