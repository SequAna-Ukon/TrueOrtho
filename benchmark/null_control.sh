#!/usr/bin/env bash
set -euo pipefail

# ---------------- paths (matched to your directory listing) ----------------
BASE="$HOME/TrueOrtho"
RUN="$BASE/orthoFind"
RESULTS="$RUN/results"
PROSTT5="$RESULTS/databases/prostt5_model"
SCRIPTS="$RUN/TrueOrtho/scripts"
THREADS=16
NULL_PER_PROTEOME=200
QUERIES=(GDH_new_q GOGAT_new_q GS_new_q NIR_new_q NRT_new_q NR_new_q)
declare -A PROTEOME=(
  [Smic]="$BASE/Smic.faa"
  [Bremi]="$BASE/Bremi.fasta"
  [Symgo]="$BASE/Symgo.fasta"
  [Symkaw]="$BASE/Symkaw.fasta"
  [Cther_GeneForge]="$BASE/Cther_GeneForge.fasta"
)
# ----------------------------------------------------------------------------

# Pre-flight checks
for tool in foldseek seqkit python; do
  command -v "$tool" >/dev/null || { echo "[ERROR] $tool not found in PATH"; exit 1; }
done
[ -f "$SCRIPTS/calculate_esm_embeddings.py" ] || { echo "[ERROR] missing $SCRIPTS/calculate_esm_embeddings.py"; exit 1; }
[ -d "$PROSTT5" ] || { echo "[ERROR] missing $PROSTT5"; exit 1; }
for q in "${QUERIES[@]}"; do
  [ -f "$RUN/${q}.fsa" ] || { echo "[ERROR] missing $RUN/${q}.fsa"; exit 1; }
done
for sp in "${!PROTEOME[@]}"; do
  [ -f "${PROTEOME[$sp]}" ] || { echo "[ERROR] missing ${PROTEOME[$sp]}"; exit 1; }
done

OUT="$RUN/null_control"
mkdir -p "$OUT/stage"
cd "$OUT"
export HF_HOME="$OUT/.hf_cache"      # needs internet on first run to fetch esm2_t6_8M_UR50D
mkdir -p "$HF_HOME"
export QUERIES_STR="${QUERIES[*]}"

# 0. Collect pipeline outputs from wherever they were published
find "$RESULTS" \( -name '*_hits.list' -o -name '*_orthologs.fa' -o -name '*_filtered_orthologs.fa' \) \
  -exec ln -sf {} stage/ \;
[ "$(ls stage | wc -l)" -gt 0 ] || { echo "[ERROR] no pipeline outputs found under $RESULTS"; exit 1; }
echo "[INFO] staged $(ls stage | wc -l) files"

# 1. Null set: random proteins that are not homology hits of any query
: > null_all.fa
for sp in "${!PROTEOME[@]}"; do
  cat stage/*_vs_"${sp}"_hits.list | awk '{print $1}' | sort -u > "hits_${sp}.ids"
  seqkit grep -v -f "hits_${sp}.ids" "${PROTEOME[$sp]}" \
    | seqkit sample -n "$NULL_PER_PROTEOME" -s 1 >> null_all.fa
done
seqkit rmdup -s null_all.fa > null.fa
echo "[INFO] null set: $(grep -c '^>' null.fa) sequences"

# 2. Negative control: eggNOG orthologs removed by the domain filter
for q in "${QUERIES[@]}"; do
  : > "rejected_${q}.fa"
  for sp in "${!PROTEOME[@]}"; do
    o="stage/${q}_${sp}_orthologs.fa"
    f="stage/${q}_${sp}_filtered_orthologs.fa"
    [ -s "$o" ] || continue
    if [ -s "$f" ]; then
      seqkit seq --name --only-id "$f" > keep.ids
      seqkit grep -v -f keep.ids "$o" >> "rejected_${q}.fa" || true
    else
      cat "$o" >> "rejected_${q}.fa"
    fi
  done
done
echo "[INFO] domain-rejected set: $(cat rejected_*.fa | grep -c '^>') sequences (expected 126)"

# 3. Foldseek (forward search, as in the pipeline) and ESM-2 for both sets
run_set () {   # $1=qid  $2=target fasta  $3=label  $4=target DB name
  local q="$1" fa="$2" label="$3" tdb="$4"
  [ -s "$fa" ] || return 0
  seqkit rmdup -s "$RUN/${q}.fsa" > "q_${q}.fa"
  [ -e "qdb_${q}" ] || foldseek createdb "q_${q}.fa" "qdb_${q}" --prostt5-model "$PROSTT5" --threads "$THREADS"
  [ -e "$tdb" ]     || foldseek createdb "$fa" "$tdb" --prostt5-model "$PROSTT5" --threads "$THREADS"
  rm -rf tmp_fs
  foldseek search "qdb_${q}" "$tdb" "aln_${q}_${label}" tmp_fs -a --threads "$THREADS"
  foldseek convertalis "qdb_${q}" "$tdb" "aln_${q}_${label}" "${q}_${label}.m8" \
    --format-output "query,target,pident,alnlen,bits,evalue"
  "${ESM_PY:-python}" "$SCRIPTS/calculate_esm_embeddings.py" --query "q_${q}.fa" --candidates "$fa" \
    --output "${q}_${label}_esm.csv"
}

for q in "${QUERIES[@]}"; do
  run_set "$q" null.fa "null" "tdb_null"
  run_set "$q" "rejected_${q}.fa" "rejected" "tdb_rejected_${q}"
done

# 4. Summary: X and p
python - <<'PY' | tee summary_null_control.txt
import glob, os
import pandas as pd

qids = os.environ["QUERIES_STR"].split()
M8 = ["query", "target", "pident", "alnlen", "bits", "evalue"]

def n_seqs(fa):
    return sum(1 for l in open(fa) if l.startswith(">")) if os.path.exists(fa) else 0

def n_hit(m8):
    if not os.path.exists(m8) or os.path.getsize(m8) == 0:
        return 0
    d = pd.read_csv(m8, sep="\t", names=M8)
    return d[d["evalue"] <= 1e-3]["target"].nunique()

rows = []
for q in qids:
    rows.append(("null", q, n_seqs("null.fa"), n_hit(f"{q}_null.m8")))
    rows.append(("rejected", q, n_seqs(f"rejected_{q}.fa"), n_hit(f"{q}_rejected.m8")))
df = pd.DataFrame(rows, columns=["set", "qid", "tested", "with_foldseek_hit"])
df["no_structural_support"] = df["tested"] - df["with_foldseek_hit"]
print(df.to_string(index=False))
print()
for s, g in df.groupby("set"):
    t, r = g["tested"].sum(), g["no_structural_support"].sum()
    if t:
        print(f"{s}: tested = {t}, without support = {r}, p = {100 * r / t:.1f}%")

print()
for s in ("null", "rejected"):
    files = [f for f in glob.glob(f"*_{s}_esm.csv") if os.path.getsize(f) > 0]
    if not files:
        continue
    e = pd.concat([pd.read_csv(f) for f in files])["esm2_cosine_sim"]
    print(f"ESM-2 {s}: n = {len(e)}, median = {e.median():.4f}, "
          f"99th percentile (X) = {e.quantile(0.99):.4f}, max = {e.max():.4f}")
PY
