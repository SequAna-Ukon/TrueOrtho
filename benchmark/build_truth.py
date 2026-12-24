#!/usr/bin/env python3
"""
Builds the query-centred truth, the query FASTA files and the TrueOrtho input CSV for the QfO-derived benchmark.

Usage (from the qfo_benchmark directory):
    python build_truth.py . 8 2 1
      arg 1: qfo_benchmark directory
      arg 2: maximum number of queries in total (default 8)
      arg 3: minimum number of target species with a true ortholog of the query (default 2)
      arg 4: maximum number of queries per family (default 1)

Reading of the reference trees: each pair of proteins of a family carries the event at its last common ancestor,
S = speciation (orthologs), D = duplication (paralogs).
"""
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

BASE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.getcwd()
N_QUERIES = int(sys.argv[2]) if len(sys.argv) > 2 else 8
MIN_SPECIES = int(sys.argv[3]) if len(sys.argv) > 3 else 2
PER_FAMILY = int(sys.argv[4]) if len(sys.argv) > 4 else 1

QUERY_SPECIES = "UP000005640_9606"
PROTEOMES = {
    "UP000005640_9606": "human",
    "UP000000589_10090": "mouse",
    "UP000000803_7227": "fly",
    "UP000001940_6239": "worm",
    "UP000002311_559292": "yeast",
    "UP000006548_3702": "arabidopsis",
}
PROTEOME_DIR = os.path.join(BASE, "proteomes", "Eukaryota")
OUT_DIR = os.path.join(BASE, "benchmark")


def read_fasta(path):
    recs, hid, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if hid is not None:
                    recs.append((hid, "".join(seq)))
                hid, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if hid is not None:
        recs.append((hid, "".join(seq)))
    return recs


def make_qid(family, acc):
    clean = re.sub(r"[^A-Za-z0-9]", "", family)[:12] or "FAM"
    return f"{clean}_{acc}"


def main():
    os.makedirs(os.path.join(OUT_DIR, "queries"), exist_ok=True)

    # 1. Proteomes
    info = {}
    for label in PROTEOMES:
        path = os.path.join(PROTEOME_DIR, f"{label}.fasta")
        if not os.path.exists(path):
            sys.exit(f"[ERROR] missing {path}")
        for hid, seq in read_fasta(path):
            first = hid.split()[0]
            parts = first.split("|")
            acc = parts[1] if len(parts) >= 3 else first
            info[acc] = {"species": label, "header": hid, "id": first, "seq": seq}

    # 2. Mapping accession -> reference-tree protein id, with a version check per proteome
    with gzip.open(os.path.join(BASE, "reference", "mapping.json.gz"), "rt") as fh:
        mapping = json.load(fh)["mapping"]
    acc_to_int = {a: mapping[a] for a in info if a in mapping}
    int_to_acc = {}
    for a, i in acc_to_int.items():
        int_to_acc.setdefault(i, a)

    print("== Proteome check: accessions found in the reference mapping ==")
    for label, name in PROTEOMES.items():
        accs = [a for a, d in info.items() if d["species"] == label]
        found = sum(1 for a in accs if a in acc_to_int)
        print(f"  {name:<12} {label:<20} {found:>6} of {len(accs):>6}  ({100 * found / max(len(accs), 1):.1f}%)")

    # 3. Reference trees
    text = open(os.path.join(BASE, "reference", "ReconciledTrees_SwissTrees.drw")).read()
    chunks = re.split(r"(?=ReconciledTrees\['[^']+'\]\s*:=)", text)
    head_re = re.compile(r"ReconciledTrees\['([^']+)'\]\s*:=\s*RecTreeCase\('([^']*)',(.*?),\{([0-9,\s]*)\},\s*table", re.S)
    pair_re = re.compile(r"\[\{(\d+),(\d+)\},\['([A-Za-z]+)'\]\]")

    families, n_blocks, labels = {}, 0, Counter()
    for ch in chunks:
        if not ch.startswith("ReconciledTrees['"):
            continue
        n_blocks += 1
        m = head_re.match(ch)
        if not m:
            continue
        members = {int(x) for x in m.group(4).replace(" ", "").split(",") if x}
        rel = {}
        for a, b, lab in pair_re.findall(ch[m.end():]):
            a, b = int(a), int(b)
            rel[(min(a, b), max(a, b))] = lab
            labels[lab] += 1
        families[m.group(1)] = (m.group(3).strip().strip("'"), members, rel)

    print(f"\n== Reference trees: {len(families)} of {n_blocks} families parsed; pair labels: {dict(labels)}")

    # 4. Every human protein of every family: orthologs and paralogs in each species
    rows = []
    for fam, (desc, members, rel) in families.items():
        for h in members:
            if h not in int_to_acc or info[int_to_acc[h]]["species"] != QUERY_SPECIES:
                continue
            orth, para = defaultdict(set), defaultdict(set)
            for x in members:
                if x == h or x not in int_to_acc:
                    continue
                acc_x = int_to_acc[x]
                sp = info[acc_x]["species"]
                r = rel.get((min(h, x), max(h, x)))
                if r == "S":
                    orth[sp].add(acc_x)
                elif r == "D":
                    para[sp].add(acc_x)
            rows.append({
                "family": fam, "desc": desc, "acc": int_to_acc[h],
                "n_species": sum(1 for sp, v in orth.items() if sp != QUERY_SPECIES and v),
                "n_orthologs": sum(len(v) for v in orth.values()),
                "n_paralogs": sum(len(v) for v in para.values()),
                "orth": orth, "para": para,
            })

    eligible = [r for r in rows if r["n_species"] >= MIN_SPECIES and r["n_paralogs"] >= 1]
    by_family = defaultdict(list)
    for r in eligible:
        by_family[r["family"]].append(r)
    picked = []
    for fam, lst in by_family.items():
        lst.sort(key=lambda r: (-r["n_species"], -r["n_paralogs"], -r["n_orthologs"], r["acc"]))
        picked.extend(lst[:PER_FAMILY])
    picked.sort(key=lambda r: (-r["n_species"], -r["n_paralogs"], r["family"], r["acc"]))
    selected = picked[:N_QUERIES]
    sel_keys = {(r["family"], r["acc"]) for r in selected}

    with open(os.path.join(OUT_DIR, "family_summary.tsv"), "w") as fh:
        fh.write("family\tdescription\tquery_acc\tquery_entry\tn_target_species_with_ortholog\tn_orthologs\tn_paralogs\tselected\n")
        for r in sorted(rows, key=lambda r: (r["family"], r["acc"])):
            entry = info[r["acc"]]["id"].split("|")[-1]
            fh.write(f"{r['family']}\t{r['desc']}\t{r['acc']}\t{entry}\t{r['n_species']}\t{r['n_orthologs']}\t{r['n_paralogs']}\t{(r['family'], r['acc']) in sel_keys}\n")

    # 5. Truth pairs, query FASTA files and input CSV for the selected queries
    csv_rows = ["query,database,kog_id,target_domain"]
    with open(os.path.join(OUT_DIR, "truth_pairs.tsv"), "w") as fh:
        fh.write("family\tquery_acc\ttarget_species\ttarget_acc\trelation\n")
        for r in selected:
            for sp, accs in r["orth"].items():
                for a in sorted(accs):
                    fh.write(f"{r['family']}\t{r['acc']}\t{sp}\t{a}\tORTHOLOG\n")
            for sp, accs in r["para"].items():
                for a in sorted(accs):
                    fh.write(f"{r['family']}\t{r['acc']}\t{sp}\t{a}\tPARALOG\n")
            qid = make_qid(r["family"], r["acc"])
            qpath = os.path.join(OUT_DIR, "queries", f"{qid}.fsa")
            d = info[r["acc"]]
            with open(qpath, "w") as q:
                q.write(">" + d["header"] + "\n")
                for i in range(0, len(d["seq"]), 60):
                    q.write(d["seq"][i:i + 60] + "\n")
            for label in PROTEOMES:
                csv_rows.append(f"{qpath},{os.path.join(PROTEOME_DIR, label + '.fasta')},,")
    with open(os.path.join(OUT_DIR, "input_benchmark.csv"), "w") as fh:
        fh.write("\n".join(csv_rows) + "\n")

    n_fam = len({r["family"] for r in selected})
    print(f"\n== Human proteins in the reference trees: {len(rows)}; eligible (>= {MIN_SPECIES} target species with an ortholog and >= 1 paralog): {len(eligible)}")
    print(f"== Selected {len(selected)} queries from {n_fam} families ({len(selected) * len(PROTEOMES)} query-species combinations)")
    print(f"  {'family':<12}{'query':<14}{'species':>8}{'orthologs':>10}{'paralogs':>9}  description")
    for r in selected:
        print(f"  {r['family']:<12}{r['acc']:<14}{r['n_species']:>8}{r['n_orthologs']:>10}{r['n_paralogs']:>9}  {r['desc'][:50]}")
    n_orth = sum(r["n_orthologs"] for r in selected)
    print(f"\n== Truth size: {n_orth} true ortholog pairs and {sum(r['n_paralogs'] for r in selected)} paralog pairs for the selected queries")
    print(f"Files written to {OUT_DIR}: family_summary.tsv, truth_pairs.tsv, queries/, input_benchmark.csv")


if __name__ == "__main__":
    main()
