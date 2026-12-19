# TrueOrtho 2.1
TrueOrtho 2.1 is a Nextflow pipeline for the targeted identification and multi-evidence assessment of candidate orthologs of predefined gene families across multiple species. In addition to sequence homology, eggNOG family assignment and domain screening, version 2.1 adds Foldseek structural similarity to the query, ESM-2 embedding similarity (reported as supporting evidence) and IQ-TREE gene trees (for visualisation) to a per-candidate evidence table. The pipeline is intended for targeted ortholog refinement and validation, not for genome-wide orthogroup inference.

## What's New in Version 2.1?
Compared with TrueOrtho 1.0, this version introduces:
- A configurable eggNOG orthologous-group level for family assignment (`--og_level`, default `root`)
- Structural similarity assessment using Foldseek (ProstT5 3Di predictions)
- Top-match status (the highest-scoring Foldseek candidate of each species) and evidence tiers
- A within-query confidence score
- Protein embedding similarity using ESM-2, reported as supporting evidence only
- IQ-TREE gene trees for visualisation and validation
- A four-stage filtering funnel with per-stage counts
- Interactive HTML reports with embedded figures, evidence tables, domain annotations and phylogenetic trees

## Workflow

![TrueOrtho 2.1 Workflow Overview](TruOrtho2_gitWF.png)

## Pipeline Stages

### 1. Homology Search
**Tool**
- HMMER (jackhmmer)

Identifies homologous proteins in the target proteome.

### 2. Family Assignment
**Tools**
- eggNOG-mapper
- DIAMOND

The query and all homology hits are annotated with eggNOG-mapper. A hit is retained if it carries the same orthologous group as the query at the taxonomic level set by `--og_level` (default `root`), or the group given in the `kog_id` column of the input file. If the query has several groups at that level, the first one listed is used. The group and level used are written to the `<query>_<species>_kog_info.txt` file.

This stage tests membership of a protein family and does **not** establish orthology. Groups at the root level are broad and can contain ancient paralogs. Finer levels give tighter groups, but they exist only if the query's closest eggNOG seed ortholog lies within the corresponding clade (see [Choosing the orthologous-group level](#choosing-the-orthologous-group-level)).

### 3. Domain Conservation
**Tool**
- HMMER (hmmscan)

Retains candidates that contain all Pfam/SMART domains of the query (or all domains listed in `target_domain`). Additional domains are permitted and domain order is not evaluated.

### 4. Structural Evaluation
**Tools**
- Foldseek (with ProstT5 3Di prediction)
- ESM-2 (esm2_t6_8M_UR50D)

Each domain-screened candidate is compared with the query using Foldseek. A candidate has **structural support** if it is recovered by the search at an E-value of at most 1e-3. Candidates without structural support are labelled `NO_STRUCTURAL_SUPPORT` and are not counted as final structural orthologs.

Candidates are compared with the query only. The stage therefore tests similarity of predicted fold. It does **not** test reciprocity and does not distinguish orthologs from close paralogs. The highest-scoring candidate of each species is flagged as the **top match**. A top match is not a reciprocal best hit.

ESM-2 cosine similarity between mean-pooled embeddings (sequences truncated at 1,024 residues) is calculated and reported for each candidate. It is **not** used as a filter or in the confidence score. In a null set of random proteins it overlapped the values of retained candidates, so it does not discriminate between orthologs and unrelated proteins.

### 5. Report Generation
Generates the final evidence report, including:
- Evidence tier, confidence score, top-match status and Foldseek and ESM-2 values for every candidate
- Filtering funnel statistics
- ESM-2 versus Foldseek plots
- IQ-TREE gene trees annotated with the evidence tier of each candidate
- An interactive HTML report

## Prerequisites

TrueOrtho 2.1 requires the following software:

- **Nextflow** (≥ 20.07.1)
- **Docker**, or **Singularity** for dependency management

## Basic Usage

````Bash
nextflow run main.nf \
    --input input.csv \
    --eggnog_db /path/to/eggnog_db \
    --domain_db /path/to/pfam_smart.hmm \
    --prostt5_db /path/to/prostt5_db \
    --threads 12
````

To use a finer orthologous-group level, add `--og_level Eukaryota` (see below).

## Input CSV Format

Create a CSV file defining one or more query–database pairs.

```csv
query,database,kog_id,target_domain
/path/to/query1.fasta,/path/to/species1_proteome.fasta,,
/path/to/query2.fasta,/path/to/species2_proteome.fasta,KOG1234,
/path/to/query3.fasta,/path/to/species3_proteome.fasta,,"Pkinase"
/path/to/query4.fasta,/path/to/species4_proteome.fasta,KOG5678,"Pkinase,WD40"

```

### Column Descriptions

| Column          | Required | Description                                                                                                                                                                         |
| --------------- | :------: | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `query`         |     ✓    | Path to the query protein FASTA file.                                                                                                                                               |
| `database`      |     ✓    | Path to the target species proteome FASTA file.                                                                                                                                     |
| `kog_id`        |    No    | Optional eggNOG orthologous-group identifier that overrides `--og_level`. Give it with its level (for example `KOG1234@2759\|Eukaryota`) to match that level only, or without a level (`KOG1234`) to retain hits carrying the group at any level. |
| `target_domain` |    No    | Optional comma-separated Pfam/SMART domain Short name used for domain conservation filtering. When specifying multiple domains, enclose them in quotes (e.g., `"Pkinase,WD40"`). |

---

## Pipeline Parameters

### Required Parameters

| Parameter | Description                                                 |
| --------- | ----------------------------------------------------------- |
| `--input` | Path to the input CSV file containing query–database pairs. |

### Analysis Parameters

| Parameter    | Default | Description                                                                                                                                                                                                                                                                                                  |
| ------------ | ------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `--og_level` | `root`  | eggNOG taxonomic level (name or taxon id, for example `Eukaryota` or `2759`) of the orthologous group used to retain hits. The first group listed at that level is used. A comma-separated list is tried in order. If the query has no group at the level, no hits are retained and a warning is written to the `_kog_info.txt` file. |

### Database & Resource Parameters

| Parameter      | Default                                      | Description                                                                                                          |
| -------------- | -------------------------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `--eggnog_db`  | Auto-download (eggNOG v5.0.2)                | Directory containing the pre-downloaded eggNOG database.                                                             |
| `--domain_db`  | Auto-download (combined Pfam/SMART database) | Path to the HMM database used for domain scanning.                                                                   |
| `--prostt5_db` | Auto-download                                | Directory containing the Foldseek ProstT5 database used for structure prediction and structural similarity searches. |
| `--threads`    | `10`                                         | Number of CPU threads allocated for parallel execution.                                                              |
| `--outdir`     | `./results`                                  | Directory where all pipeline outputs and summary reports are written.                                                |

### Choosing the orthologous-group level

The eggNOG annotation of a protein lists one orthologous group per taxonomic level, from broad to narrow (for example `COG0334@1|root`, `KOG2250@2759|Eukaryota`). The level you choose sets how tight the family criterion is.

* **`root` (default)** is the broadest level. It is available for every query, because it does not depend on the taxonomic origin of the query's closest eggNOG seed ortholog. It can include ancient paralogs.
* **Finer levels** (for example `Eukaryota`) give tighter groups and higher specificity, at a cost to recall. They exist only if the query's closest seed ortholog lies within that clade. A query whose seed is a bacterial protein has no Eukaryota-level group, and a run at that level returns no candidates for it.

Before choosing a finer level, look at the `eggNOG_OGs` column of the query's annotation, or run once and read the `_kog_info.txt` file in `ortholog_assign/`, which records the level used or a warning. Report the level used with your results.

---

# Output Interpretation

The workflow progressively narrows the candidate set and records the evidence for each candidate:

* **Homology Hits**: all proteins with significant sequence similarity identified by **jackhmmer** or **DIAMOND**.

* **EggNOG Family Members**: homology hits that carry the same eggNOG orthologous group as the query at the level set by `--og_level` (default `root`), or the group given in `kog_id`. This is family-level membership, not orthology. Root-level groups can contain ancient paralogs.

* **Domain-Screened Candidates**: family members that contain all expected **Pfam/SMART** domains after HMMER validation. Candidates may carry additional domains. If no domain is detected in the query and none is supplied, this stage does not remove candidates (observed for the GDH query in our case study).

* **Final Structural Orthologs** (candidate orthologs, not inferred orthologs): domain-screened candidates with Foldseek support (E ≤ 1e-3 against the query). The count includes the query sequence itself when its own proteome is among the targets (class `SELF_HIT_QUERY_SPECIES`) and paralogs of the query in that species (`CO_ORTHOLOG_PARALOG`). Counts are at the level of annotated protein sequences, so alternative transcripts of one locus are counted separately. Structural support confirms fold-level similarity to the query. It does not separate orthologs from close paralogs, and agreement with the domain filter should be read as concordance, not as independent validation.

* **Confidence Score**: `0.6 × Foldseek score + 0.4 × top match`, where the Foldseek score is the bit score divided by the highest bit score of the same query, and top match is 1 for the highest-scoring candidate of a species and 0 otherwise. Candidates without structural support score 0. Weights are fixed and missing evidence contributes zero. The score is a heuristic ranking, not a probability, and is comparable between candidates of **one query only** because of the per-query normalisation. ESM-2 similarity, domain evidence and phylogeny are not part of the score.

* **Classification**: each candidate receives one of five labels.

  * **`SELF_HIT_QUERY_SPECIES`**: the query sequence itself, found in its own proteome.
  * **`PRIMARY_TOP_MATCH`**: structural support and the highest Foldseek score among the candidates of a species other than the query's own.
  * **`SECONDARY_MATCH`**: structural support and a bit score of at least 0.5 of the top match for that query and species, but not the top match.
  * **`CO_ORTHOLOG_PARALOG`**: structural support but a lower relative bit score, or any non-self candidate in the query's own species, which is a paralog of the query by definition.
  * **`NO_STRUCTURAL_SUPPORT`**: no Foldseek hit to the query at E ≤ 1e-3. These candidates are excluded from the Final Structural Orthologs.

  These labels describe the strength of similarity to the query and are not inferences of evolutionary relationship. A top match is not a reciprocal best hit. The labels do not replace gene-tree/species-tree reconciliation or synteny analysis where stronger claims are needed.

* **Report columns**: `final_orthology_evidence_report.csv` contains, in order, `target`, `esm2_cosine_sim`, `struct_score`, `orthology_confidence_score`, `is_top_match`, `is_self_hit`, `classification`, followed by `qid`, `species`, `fwd_bits`, `fwd_evalue` and `rel_bits`. `summary_counts.tsv` contains the funnel counts per query–species combination: `Homology_Hits`, `EggNOG_Family_Members`, `Domain_Screened` and `Final_Structural_Orthologs`.

* **Phylogenetic Validation**: IQ-TREE gene trees are built from the pooled query and candidate sequences of each query and are included in the HTML report. They are for **visualisation and validation only** and are **not** used for ortholog inference, filtering or the confidence score.

### Interpretation notes

* The pipeline is tuned for specificity. A candidate that fails a filter should not be read as evidence that the gene is absent from a species (incomplete gene models, assembly gaps and database coverage all produce false negatives).
* The family criterion and the structural comparison are both made against the query only. Close paralogs that resemble the query can pass all filters, and resolving such cases requires gene-tree/species-tree reconciliation or synteny.
* The available orthologous-group levels depend on the taxonomic origin of the query's closest eggNOG seed ortholog. Check the level before relying on a finer setting.
* ESM-2 similarity from the 8M-parameter model, mean-pooled, was high for unrelated proteins in our controls (null 99th percentile 0.986) and should not be used for filtering.
* Report the software versions, database releases, `--og_level` and thresholds used with your results.

---

# Citation & License
## License

This pipeline is open-source and released under the MIT License. Third-party dependencies maintain their respective open-source licenses (located under /third_party_licenses/).

## Citation

If you use TrueOrtho in your research, please cite the manuscript [in preparation] and the software release you used: Sharaf, A., & Voolstra, C. R. ([2026]). SequAna-Ukon/TrueOrtho (Version 2.1). Zenodo. [DOI]

- Supported by the Sequencing Analysis (SequAna) Core Facility at the University of Konstanz (biologie.uni-konstanz.de/sequana).

For inquiries, issues, or feature requests, contact abdoallah.sharaf@uni-konstanz.de.
