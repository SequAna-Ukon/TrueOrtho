#!/usr/bin/env python3
"""
Compares TrueOrtho candidate sets with OrthoFinder orthologs for the case-study queries.

Usage (from ~/TrueOrtho/orthoFind):
  python compare_orthofinder.py \
     --orthologues orthofinder_in/OrthoFinder/Results_Dec21_1/Orthologues/Orthologues_Smic \
     --queries-dir . \
     --run results_root --run results_closecase \
     --out comparison

Writes comparison_table.tsv, comparison_summary.txt and comparison_discordant.tsv.
Precision and recall are measured against OrthoFinder, which is NOT a truth set.
"""
import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

LEVELS = ["O", "F", "S", "PS", "P"]
LEVEL_NAMES = {
    "O": "eggNOG family members",
    "F": "domain-screened candidates",
    "S": "structurally supported",
    "PS": "PRIMARY + SECONDARY",
    "P": "PRIMARY only",
}


def canon(identifier):
    """Short comparable id: 'sp|P12345|NAME' / 'tr|P12345|NAME' -> 'P12345'; otherwise the first token."""
    tokens = identifier.strip().split()
    if not tokens:
        return ""
    parts = tokens[0].split("|")
    if len(parts) >= 3 and parts[0] in ("sp", "tr"):
        return parts[1]
    return tokens[0]


def read_query_ids(qdir):
    out = {}
    for path in sorted(glob.glob(os.path.join(qdir, "*_new_q.fsa"))):
        qid = os.path.basename(path)[:-len(".fsa")]
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    out[qid] = canon(line[1:])
                    break
    return out


def read_orthofinder(dirpath, qspecies, query_canon):
    of = defaultdict(set)
    species_seen, found = [], set()
    by_canon = {v: k for k, v in query_canon.items()}
    for path in sorted(glob.glob(os.path.join(dirpath, f"{qspecies}__v__*.tsv"))):
        sp = os.path.basename(path)[len(qspecies) + 5:-len(".tsv")]
        if sp == qspecies:
            continue
        species_seen.append(sp)
        for qid in query_canon:
            of[(qid, sp)] = set()
        with open(path) as fh:
            reader = csv.reader(fh, delimiter="\t")
            next(reader, None)
            for row in reader:
                if len(row) < 3:
                    continue
                left = {canon(x) for x in row[1].split(",") if x.strip()}
                right = {canon(x) for x in row[2].split(",") if x.strip()}
                for c in left & set(by_canon):
                    of[(by_canon[c], sp)] |= right
                    found.add(by_canon[c])
    return of, species_seen, found


def read_run(run_dir, qids, sets):
    rep = os.path.join(run_dir, "final_orthology_evidence_report.csv")
    if not os.path.exists(rep):
        print(f"[WARNING] no report in {run_dir}")
        return
    with open(rep) as fh:
        for r in csv.DictReader(fh):
            d = sets[(r["qid"], r["species"])]
            c = canon(r["target"])
            cls = r["classification"]
            d["F"].add(c)
            d["meta"][c] = (cls, r.get("orthology_confidence_score", ""))
            if cls not in ("NO_STRUCTURAL_SUPPORT", "SELF_HIT_QUERY_SPECIES"):
                d["S"].add(c)
            if "PRIMARY" in cls:
                d["P"].add(c)
            if "PRIMARY" in cls or "SECONDARY" in cls:
                d["PS"].add(c)
    n_hits = 0
    for hp in glob.glob(os.path.join(run_dir, "ortholog_assign", "*", "*_hits.txt")):
        sample = os.path.basename(hp)[:-len("_hits.txt")]
        for qid in qids:
            if sample.startswith(qid + "_"):
                sp = sample[len(qid) + 1:]
                with open(hp) as fh:
                    ids = {canon(line) for line in fh if line.strip()}
                sets[(qid, sp)]["O"] |= ids
                n_hits += 1
    print(f"  {run_dir}: report read, {n_hits} eggNOG hit files read")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orthologues", required=True, help="OrthoFinder Orthologues_<query species> directory")
    ap.add_argument("--queries-dir", default=".")
    ap.add_argument("--run", action="append", required=True, help="TrueOrtho results directory (repeatable)")
    ap.add_argument("--query-species", default="Smic")
    ap.add_argument("--out", default="comparison")
    args = ap.parse_args()

    query_canon = read_query_ids(args.queries_dir)
    if not query_canon:
        sys.exit("[ERROR] no *_new_q.fsa query files found in --queries-dir")
    print("Queries:", ", ".join(f"{q}={c}" for q, c in query_canon.items()))

    of, species, found = read_orthofinder(args.orthologues, args.query_species, query_canon)
    if not species:
        sys.exit(f"[ERROR] no {args.query_species}__v__*.tsv files in {args.orthologues}")
    print(f"OrthoFinder files for {len(species)} species; queries found in OrthoFinder rows: {len(found)} of {len(query_canon)}")
    missing = sorted(set(query_canon) - found)
    if missing:
        print("[WARNING] queries not found in any OrthoFinder row (ID format mismatch or no orthologs):", ", ".join(missing))

    sets = defaultdict(lambda: {"O": set(), "F": set(), "S": set(), "PS": set(), "P": set(), "meta": {}})
    print("TrueOrtho runs:")
    for run in args.run:
        read_run(run, list(query_canon), sets)

    rows, totals = [], {lv: [0, 0] for lv in LEVELS}
    total_of = 0
    stage_loss = defaultdict(int)
    discordant = []
    for qid in sorted(query_canon):
        for sp in species:
            d = sets[(qid, sp)]
            OF = of[(qid, sp)]
            total_of += len(OF)
            row = {"query": qid, "species": sp, "OrthoFinder": len(OF)}
            for lv in LEVELS:
                row[lv] = len(d[lv])
                row[lv + "_in_OF"] = len(d[lv] & OF)
                totals[lv][0] += len(d[lv])
                totals[lv][1] += len(d[lv] & OF)
            rows.append(row)
            for c in sorted(d["S"] - OF):
                cls, score = d["meta"].get(c, ("", ""))
                discordant.append([qid, sp, c, "TrueOrtho_only", "", cls, score])
            for c in sorted(OF - d["S"]):
                if c in d["F"]:
                    stage = "structural (no Foldseek support)"
                elif c in d["O"]:
                    stage = "domain filter"
                else:
                    stage = "before eggNOG family members (homology search or group criterion)"
                stage_loss[stage] += 1
                cls, score = d["meta"].get(c, ("", ""))
                discordant.append([qid, sp, c, "OrthoFinder_only", stage, cls, score])

    cols = ["query", "species", "OrthoFinder"] + LEVELS + [lv + "_in_OF" for lv in LEVELS]
    with open(args.out + "_table.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(args.out + "_discordant.tsv", "w") as fh:
        fh.write("query\tspecies\tprotein\tcalled_by\tlost_at\ttrueortho_class\ttrueortho_score\n")
        for r in discordant:
            fh.write("\t".join(r) + "\n")

    kept = sum(1 for r in discordant if r[3] == "OrthoFinder_only")
    lines = [f"OrthoFinder orthologs of the six queries in {len(species)} species: {total_of}",
             "Agreement with OrthoFinder (micro-average over all query-species pairs; OrthoFinder is not a truth set):",
             f"{'level':<30}{'called':>8}{'shared':>8}{'precision':>11}{'recall':>9}"]
    for lv in LEVELS:
        n, tp = totals[lv]
        prec = f"{tp / n:.2f}" if n else "NA"
        rec = f"{tp / total_of:.2f}" if total_of else "NA"
        lines.append(f"{LEVEL_NAMES[lv]:<30}{n:>8}{tp:>8}{prec:>11}{rec:>9}")
    lines.append("")
    lines.append(f"OrthoFinder orthologs not in the structurally supported set: {kept}")
    for stage, n in sorted(stage_loss.items(), key=lambda x: -x[1]):
        lines.append(f"   lost at {stage}: {n}")
    lines.append(f"TrueOrtho supported candidates not called by OrthoFinder: {sum(1 for r in discordant if r[3] == 'TrueOrtho_only')}")
    text = "\n".join(lines)
    print("\n" + text)
    with open(args.out + "_summary.txt", "w") as fh:
        fh.write(text + "\n")
    print(f"\nWrote {args.out}_table.tsv, {args.out}_summary.txt, {args.out}_discordant.tsv")


if __name__ == "__main__":
    main()