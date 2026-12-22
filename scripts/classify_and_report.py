#!/usr/bin/env python3
import argparse
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

M8_COLS = ["query", "target", "pident", "alnlen", "bits", "evalue"]
SUFFIXES = ("_fwd.m8", "_recip.m8", "_esm_sim.csv")
KEY = ["qid", "species", "target"]
OUT_COLS = [
    "target", "esm2_cosine_sim", "struct_score", "orthology_confidence_score",
    "is_top_match", "is_self_hit", "classification",
    "qid", "species", "fwd_bits", "fwd_evalue", "rel_bits",
]
W_STRUCT = 0.60   # weight of the normalised Foldseek score
W_TOP = 0.40      # weight of top-match status (highest-scoring candidate of a species)


def extract_qid(filepath):
    """Query id from a filename of the form '<qid>_vs_<sp>_...'."""
    base = os.path.basename(filepath)
    return base.split("_vs_")[0] if "_vs_" in base else base


def extract_species(filepath):
    """Species from '<qid>_vs_<sp>_fwd.m8' / '_esm_sim.csv'."""
    base = os.path.basename(filepath)
    if "_vs_" not in base:
        return "NA"
    rest = base.split("_vs_", 1)[1]
    for suf in SUFFIXES:
        if rest.endswith(suf):
            return rest[: -len(suf)]
    return rest


def load_and_concat(file_list, sep=",", names=None):
    dfs = []
    for f in file_list:
        if os.path.exists(f) and os.path.getsize(f) > 0:
            try:
                df = pd.read_csv(f, sep=sep, names=names) if names else pd.read_csv(f, sep=sep)
            except Exception as e:
                print(f"[WARNING] Could not read {f}: {e}")
                continue
            if not df.empty:
                df["qid"] = extract_qid(f)
                df["species"] = extract_species(f)
                dfs.append(df)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def prep_m8(df, max_evalue):
    """Clean ids, coerce numerics, keep only hits with E-value <= max_evalue."""
    if df.empty:
        return pd.DataFrame(columns=M8_COLS + ["qid", "species"])
    for c in ("query", "target"):
        df[c] = df[c].astype(str).str.split().str[0].str.replace(".pdb", "", regex=False)
    df["bits"] = pd.to_numeric(df["bits"], errors="coerce").fillna(0.0)
    df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
    return df[df["evalue"] <= max_evalue].copy()


def build_id_lookup(ids):
    """CHANGED: Foldseek (MMseqs2) shortens UniProt-style FASTA ids, 'sp|P12345|NAME_HUMAN' -> 'P12345'.
    Map such short ids back to the full FASTA id so that all tables share one identifier."""
    lookup = {}
    for full in ids:
        full = str(full)
        lookup[full] = full
        parts = full.split("|")
        if len(parts) >= 3 and parts[0] in ("sp", "tr"):
            lookup.setdefault(parts[1], full)
    return lookup


def main():
    parser = argparse.ArgumentParser(description="Classify candidate orthologs by structural similarity to the query.")
    parser.add_argument("--forward-m8", nargs="+", required=True,
                        help="Foldseek m8 file(s): query vs the domain-screened candidates of each species")
    parser.add_argument("--recip-m8", nargs="*", default=[],
                        help="Accepted for workflow compatibility; not used (no reciprocal test is performed)")
    parser.add_argument("--esm-csv", nargs="+", required=True,
                        help="ESM-2 similarity CSV(s); one row per candidate, reported but not used as a filter")
    parser.add_argument("--treefile", nargs="*", default=[], help="IQ-TREE newick file(s), one per query")
    parser.add_argument("--out-report", default="final_orthology_evidence_report.csv")
    parser.add_argument("--out-plot-prefix", default="orthology_evidence_plot")
    parser.add_argument("--out-tree-prefix", default="annotated_tree")
    parser.add_argument("--max-evalue", type=float, default=1e-3,
                        help="Foldseek E-value cutoff defining structural support")
    parser.add_argument("--secondary-rel-bits", type=float, default=0.5,
                        help="Minimum bit score relative to the best candidate of the species for SECONDARY tier")
    args = parser.parse_args()

    # 1. ESM-2 table first (CHANGED): it carries the full FASTA ids of all candidates
    df_esm = load_and_concat(args.esm_csv, sep=",")
    if not df_esm.empty and "target" in df_esm.columns:
        df_esm["target"] = df_esm["target"].astype(str).str.split().str[0]
        df_esm = df_esm[KEY + ["esm2_cosine_sim"]]
        id_lookup = build_id_lookup(df_esm["target"].unique())
    else:
        df_esm = pd.DataFrame(columns=KEY + ["esm2_cosine_sim"])
        id_lookup = {}

    # 2. Foldseek hits of the query against the candidates (structural support = hit at E <= max_evalue)
    df_fs = prep_m8(load_and_concat(args.forward_m8, sep="\t", names=M8_COLS), args.max_evalue)
    if not df_fs.empty:
        # CHANGED: restore the full FASTA ids that Foldseek shortened
        df_fs["target"] = df_fs["target"].map(lambda t: id_lookup.get(t, t))
        df_fs["query"] = df_fs["query"].map(lambda t: id_lookup.get(t, t))
    for c in ("struct_score", "rel_bits"):
        if c not in df_fs.columns:
            df_fs[c] = pd.Series(dtype=float)

    best_fwd_map, self_keys = {}, set()
    if not df_fs.empty:
        qmax = df_fs.groupby("qid")["bits"].transform("max").replace(0, 1.0)
        df_fs["struct_score"] = (df_fs["bits"] / qmax).round(4)
        gmax = df_fs.groupby(["qid", "species", "query"])["bits"].transform("max").replace(0, 1.0)
        df_fs["rel_bits"] = (df_fs["bits"] / gmax).round(4)

        fs_sorted = df_fs.sort_values(["bits", "evalue"], ascending=[False, True])
        best_fwd = fs_sorted.drop_duplicates(["qid", "species", "query"])
        best_fwd_map = {(r.qid, r.species, r.query): r.target for r in best_fwd.itertuples(index=False)}

        selfm = df_fs["query"] == df_fs["target"]
        self_keys = set(zip(df_fs.loc[selfm, "qid"], df_fs.loc[selfm, "species"], df_fs.loc[selfm, "target"]))

        fs_per_target = (
            fs_sorted.drop_duplicates(KEY)[KEY + ["struct_score", "rel_bits", "bits", "evalue"]]
            .rename(columns={"bits": "fwd_bits", "evalue": "fwd_evalue"})
        )
    else:
        fs_per_target = pd.DataFrame(columns=KEY + ["struct_score", "rel_bits", "fwd_bits", "fwd_evalue"])

    # Species in which each query's own sequence was found: non-self candidates there are paralogs of the query
    self_species = {(qid, sp) for (qid, sp, _t) in self_keys}

    # Top match = highest-scoring Foldseek candidate of a species. This is NOT a reciprocal best hit.
    top_keys = {(qid, sp, cand) for (qid, sp, _qry), cand in best_fwd_map.items()}

    # 3. Merge and classify
    df_final = pd.merge(df_esm, fs_per_target, on=KEY, how="outer")

    if df_final.empty:
        candidates = pd.DataFrame(columns=OUT_COLS)
    else:
        df_final = df_final.drop_duplicates(subset=KEY).copy()
        df_final["has_struct_support"] = df_final["fwd_evalue"].notna()
        for c in ("struct_score", "esm2_cosine_sim", "rel_bits"):
            df_final[c] = pd.to_numeric(df_final[c], errors="coerce").fillna(0.0)

        triples = list(zip(df_final["qid"], df_final["species"], df_final["target"]))
        df_final["is_top_match"] = ["YES" if t in top_keys else "NO" for t in triples]
        df_final["is_self_hit"] = [t in self_keys for t in triples]

        df_final["orthology_confidence_score"] = (
            W_STRUCT * df_final["struct_score"]
            + W_TOP * (df_final["is_top_match"] == "YES").astype(float)
        ).round(4)

        def classify(row):
            if row["is_self_hit"]:
                return "SELF_HIT_QUERY_SPECIES"
            if not row["has_struct_support"]:
                return "NO_STRUCTURAL_SUPPORT"
            # Non-self candidates in the query's own species are paralogs of the query by definition
            if (row["qid"], row["species"]) in self_species:
                return "CO_ORTHOLOG_PARALOG"
            if row["is_top_match"] == "YES":
                return "PRIMARY_TOP_MATCH"
            if row["rel_bits"] >= args.secondary_rel_bits:
                return "SECONDARY_MATCH"
            return "CO_ORTHOLOG_PARALOG"

        df_final["classification"] = df_final.apply(classify, axis=1)
        candidates = df_final.sort_values("orthology_confidence_score", ascending=False)[OUT_COLS]

    # Columns 1-7 keep their original positions; extras are appended at the end.
    candidates.to_csv(args.out_report, index=False)

    # 4. Per-query scatter plots
    unique_qids = sorted(candidates["qid"].unique()) if not candidates.empty else []
    for qid in unique_qids:
        sub = candidates[candidates["qid"] == qid]
        out_path = f"{args.out_plot_prefix}_{qid}.png"

        plt.figure(figsize=(9, 6))
        scatter = plt.scatter(sub["esm2_cosine_sim"], sub["struct_score"],
                              c=sub["orthology_confidence_score"], cmap="viridis", s=140, edgecolors="k",
                              vmin=0.0, vmax=1.0)
        plt.colorbar(scatter, label="Confidence Score (within query)")
        for _, r in sub.iterrows():
            label = f"{r['target']} ({'Top match' if r['is_top_match'] == 'YES' else 'Lower'})"
            plt.annotate(label, (r["esm2_cosine_sim"], r["struct_score"]),
                         textcoords="offset points", xytext=(6, 6), fontsize=8)
        plt.xlabel("ESM-2 Cosine Similarity (reported, not used as a filter)")
        plt.ylabel("Foldseek ProstT5 Structure Score")
        plt.title(f"Structural Evidence Mapping — {qid}")
        plt.grid(True, linestyle="--", alpha=0.5)
        plt.tight_layout()
        plt.savefig(out_path, dpi=300)
        plt.close()

    # 5. Per-query tree plots (annotation restricted to the matching query)
    for tf in args.treefile:
        query_name = os.path.basename(tf)
        if query_name.endswith("_iqtree.treefile"):
            query_name = query_name[: -len("_iqtree.treefile")]
        out_path = f"{args.out_tree_prefix}_{query_name}.png"

        if not candidates.empty:
            df_idx = candidates[candidates["qid"] == query_name].drop_duplicates("target").set_index("target")
        else:
            df_idx = pd.DataFrame()

        tree_obj = None
        tree_ok = os.path.exists(tf) and os.path.getsize(tf) > 0
        if tree_ok:
            try:
                tree_obj = Phylo.read(tf, "newick")
            except Exception as e:
                print(f"[WARNING] Could not parse treefile {tf}: {e}")
                tree_ok = False

        if tree_ok and tree_obj is not None:
            for leaf in tree_obj.get_terminals():
                name = leaf.name.split()[0]
                if not df_idx.empty and name in df_idx.index:
                    class_type = df_idx.loc[name, "classification"]
                    score = df_idx.loc[name, "orthology_confidence_score"]
                    leaf.name = f"{name} [{class_type}|Score:{score}]"

            fig = plt.figure(figsize=(12, 7), dpi=300)
            axes = fig.add_subplot(1, 1, 1)
            Phylo.draw(tree_obj, axes=axes, do_show=False)
            plt.title(f"IQ-TREE Annotated Candidate Classification — {query_name}")
            plt.tight_layout()
            plt.savefig(out_path, dpi=300)
            plt.close()
        else:
            fig, ax = plt.subplots(figsize=(6, 2))
            ax.text(0.5, 0.5, f"Phylogenetic tree omitted for {query_name} (<3 sequences)",
                    ha="center", va="center")
            ax.axis("off")
            plt.savefig(out_path, dpi=300)
            plt.close()


if __name__ == "__main__":
    main()
