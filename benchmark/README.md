# Benchmark and control scripts

Scripts and precomputed results for the accuracy benchmark on QfO reference families (manuscript Section 2.3), the comparison with OrthoFinder on the case study (Supplementary Section S1) and the control analyses (Section 2.2.3).

## Contents

| File | Purpose |
|---|---|
| `download_data.sh` | downloads the public reference trees, proteomes and baseline predictions |
| `build_truth.py` | builds the query-centred reference relations, the query FASTA files and the TrueOrtho input file from the SwissTree trees |
| `evaluate_benchmark.py` | scores TrueOrtho and the public OrthoFinder and OMA predictions against the reference |
| `compare_orthofinder.py` | compares TrueOrtho sets with OrthoFinder orthologs on the case-study proteomes |
| `null_control.sh` | ESM-2 and Foldseek control analyses on random proteins and on domain-rejected sequences (edit the paths at the top first) |
| `precomputed/` | the inputs and reference relations used in the manuscript |
| `results/` | the summary tables reported in the manuscript |

## Reproducing the QfO benchmark

Run from a working directory that also holds the TrueOrtho results; `REPO` is the path of this repository.

```bash
mkdir qfo_benchmark && cd qfo_benchmark
bash REPO/benchmark/download_data.sh
python REPO/benchmark/build_truth.py . 10 2 2     # ten queries, at least two target species with an ortholog, two queries per family
cd ..

nextflow run REPO/main.nf -resume \
  --input qfo_benchmark/benchmark/input_benchmark.csv \
  --outdir results_benchmark10 \
  --eggnog_db <eggNOG database> --domain_db <Pfam/SMART HMM database> --prostt5_db <ProstT5 model directory>

python REPO/benchmark/evaluate_benchmark.py \
  --input-csv qfo_benchmark/benchmark/input_benchmark.csv \
  --truth qfo_benchmark/benchmark/truth_pairs.tsv \
  --proteomes qfo_benchmark/proteomes/Eukaryota \
  --run results_benchmark10 \
  --baseline OrthoFinder=qfo_benchmark/baselines/OrthoFinder.txt \
  --baseline OMA=qfo_benchmark/baselines/OMA.2.5.0-VPairs.txt.gz \
  --out benchmark10_eval
```

Table B of `benchmark10_eval_summary.txt` (species other than the query's own) is the table reported in the manuscript. A predicted protein counts as a true positive if the reference trees define it as an ortholog of the query and as a false positive if they define it as a paralog; proteins outside the reference trees are ignored and reported as "unjudged".

## Comparison with OrthoFinder on the case study

```bash
orthofinder -f <directory with the nine proteomes> -t 32 -a 8
python REPO/benchmark/compare_orthofinder.py \
  --orthologues <OrthoFinder results>/Orthologues/Orthologues_Smic \
  --queries-dir <directory with the six *_new_q.fsa files> \
  --run results_root --run results_closecase --out comparison
```

The close-species input file is `precomputed/input_closecase.csv`. OrthoFinder is not a reference, so this comparison measures agreement, not accuracy.

## Notes

- The benchmark data are public: QfO reference proteomes (release 2022_02), SwissTree reference trees (Zenodo record 10517603) and the public QfO 2022 predictions. They are not redistributed here.
- Foldseek shortens UniProt-style FASTA identifiers (`sp|P12345|NAME` becomes `P12345`). `scripts/classify_and_report.py` maps them back; earlier versions of the script did not, which makes UniProt-format inputs give empty structural results.
- The precomputed query files and `truth_pairs.tsv` correspond to `build_truth.py . 10 2 2` with the QfO 2022_02 proteomes.
