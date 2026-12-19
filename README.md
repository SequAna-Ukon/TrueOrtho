# TrueOrtho 2.1
TrueOrtho 2.1 is a Nextflow pipeline for the targeted identification and multi-evidence assessment of candidate orthologs of predefined gene families across multiple species. In addition to sequence homology, eggNOG orthology assignment and domain screening, version 2.1 adds Foldseek structural similarity to the query, ESM-2 embedding similarity (reported as supporting evidence) and IQ-TREE gene trees (for visualisation) to a per-candidate evidence table. The pipeline is intended for targeted ortholog refinement and validation, not for genome-wide orthogroup inference.

## What's New in Version 2.1?
Compared with TrueOrtho 1.0, this version introduces:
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

### 2. Ortholog Assignment
**Tools**
- eggNOG-mapper
- DIAMOND

Assigns candidate orthologs based on eggNOG orthology annotations and, optionally, a user-supplied KOG/COG identifier.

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
| `kog_id`        |    No    | Optional KOG/COG identifier used for explicit ortholog assignment.                                                                                                                  |
| `target_domain` |    No    | Optional comma-separated Pfam/SMART domain Short name used for domain conservation filtering. When specifying multiple domains, enclose them in quotes (e.g., `"Pkinase,WD40"`). |

---

## Pipeline Parameters

### Required Parameters

| Parameter | Description                                                 |
| --------- | ----------------------------------------------------------- |
| `--input` | Path to the input CSV file containing query–database pairs. |

### Database & Resource Parameters

| Parameter      | Default                                      | Description                                                                                                          |
| -------------- | -------------------------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `--eggnog_db`  | Auto-download (eggNOG v5.0.2)                | Directory containing the pre-downloaded eggNOG database.                                                             |
| `--domain_db`  | Auto-download (combined Pfam/SMART database) | Path to the HMM database used for domain scanning.                                                                   |
| `--prostt5_db` | Auto-download                                | Directory containing the Foldseek ProstT5 database used for structure prediction and structural similarity searches. |
| `--threads`    | `10`                                         | Number of CPU threads allocated for parallel execution.                                                              |
| `--outdir`     | `./results`                                  | Directory where all pipeline outputs and summary reports are written.                                                |

---

# Output Interpretation

The workflow progressively narrows the candidate set and records the evidence for each candidate:

* **Homology Hits**: all proteins with significant sequence similarity identified by **jackhmmer** or **DIAMOND**.

* **EggNOG Orthologs**: candidates assigned by **eggNOG** annotations and **KOG/COG** information.

* **Domain-Screened Orthologs**: candidates that contain all expected **Pfam/SMART** domains after HMMER validation. Candidates may carry additional domains.

* **Final Structural Orthologs**: domain-screened candidates with Foldseek support (E ≤ 1e-3 against the query). The count includes the query sequence itself when its own proteome is among the targets (class `SELF_HIT_QUERY_SPECIES`) and paralogs of the query in that species (`CO_ORTHOLOG_PARALOG`). Counts are at the level of annotated protein sequences, so alternative transcripts of one locus are counted separately. Structural support confirms fold-level similarity to the query. It does not separate orthologs from close paralogs, and agreement with the domain filter should be read as concordance, not as independent validation.

* **Confidence Score**: `0.6 × Foldseek score + 0.4 × top match`, where the Foldseek score is the bit score divided by the highest bit score of the same query, and top match is 1 for the highest-scoring candidate of a species and 0 otherwise. Candidates without structural support score 0. Weights are fixed and missing evidence contributes zero. The score is a heuristic ranking, not a probability, and is comparable between candidates of **one query only** because of the per-query normalisation. ESM-2 similarity, domain evidence and phylogeny are not part of the score.

* **Classification**: each candidate receives one of five labels.

  * **`SELF_HIT_QUERY_SPECIES`**: the query sequence itself, found in its own proteome.
  * **`PRIMARY_TOP_MATCH`**: structural support and the highest Foldseek score among the candidates of a species other than the query's own.
  * **`SECONDARY_MATCH`**: structural support and a bit score of at least 0.5 of the top match for that query and species, but not the top match.
  * **`CO_ORTHOLOG_PARALOG`**: structural support but a lower relative bit score, or any non-self candidate in the query's own species, which is a paralog of the query by definition.
  * **`NO_STRUCTURAL_SUPPORT`**: no Foldseek hit to the query at E ≤ 1e-3. These candidates are excluded from the Final Structural Orthologs.

  These labels describe the strength of similarity to the query and are not inferences of evolutionary relationship. A top match is not a reciprocal best hit. The labels do not replace gene-tree/species-tree reconciliation or synteny analysis where stronger claims are needed.

* **Report columns**: `final_orthology_evidence_report.csv` contains, in order, `target`, `esm2_cosine_sim`, `struct_score`, `orthology_confidence_score`, `is_top_match`, `is_self_hit`, `classification`, followed by `qid`, `species`, `fwd_bits`, `fwd_evalue` and `rel_bits`.

* **Phylogenetic Validation**: IQ-TREE gene trees are built from the pooled query and candidate sequences of each query and are included in the HTML report. They are for **visualisation and validation only** and are **not** used for ortholog inference, filtering or the confidence score.

### Interpretation notes

* The pipeline is tuned for specificity. A candidate that fails a filter should not be read as evidence that the gene is absent from a species (incomplete gene models, assembly gaps and database coverage all produce false negatives).
* Structural comparison is made against the query only. Close paralogs that resemble the query can pass all filters, and resolving such cases requires gene-tree/species-tree reconciliation or synteny.
* ESM-2 similarity from the 8M-parameter model, mean-pooled, was high for unrelated proteins in our controls (null 99th percentile 0.986) and should not be used for filtering.
* Report the software versions, database releases and thresholds used with your results.

---

# Citation & License
## License

This pipeline is open-source and released under the MIT License. Third-party dependencies maintain their respective open-source licenses (located under /third_party_licenses/).

## Citation

If you use TrueOrtho in your research, please cite the manuscript [in preparation] and the software release you used: Sharaf, A., & Voolstra, C. R. ([2026]). SequAna-Ukon/TrueOrtho (Version 2.1). Zenodo. [DOI]

- Supported by the Sequencing Analysis (SequAna) Core Facility at the University of Konstanz (biologie.uni-konstanz.de/sequana).

For inquiries, issues, or feature requests, contact abdoallah.sharaf@uni-konstanz.de.
