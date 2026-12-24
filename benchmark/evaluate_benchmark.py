#!/usr/bin/env python3
"""
Scores TrueOrtho and the public QfO 2022 predictions against the QfO reference relations (query-centred).

For each query and target species: predicted partners P, true orthologs O, true paralogs D (reference tree).
  TP = |P & O|   FP = |P & D|   unjudged = |P - O - D| (proteins outside the reference tree, ignored as in QfO)
  precision = TP / (TP + FP)   recall = TP / |O|

Two tables are printed: all species, and the species other than the query's own (the fair comparison,
because same-species paralogs of the query are not orthology predictions).

Usage (from ~/TrueOrtho/orthoFind):
  python evaluate_benchmark.py \
     --input-csv qfo_benchmark/benchmark/input_benchmark.csv \
     --truth qfo_benchmark/benchmark/truth_pairs.tsv \
     --proteomes qfo_benchmark/proteomes/Eukaryota \
     --run results_benchmark \
     --baseline OrthoFinder=qfo_benchmark/baselines/OrthoFinder.txt \
     --baseline OMA=qfo_benchmark/baselines/OMA.2.5.0-VPairs.txt.gz \
     --out benchmark_eval
"""
import argparse
import csv
import gzip
import os
import random
import re
import sys
from collections import defaultdict


def canon(identifier):
    tokens = identifier.strip().split()
    if not tokens:
        return ""
    parts = tokens[0].split("|")
    if len(parts) >= 3 and parts[0] in ("sp", "tr"):
        return parts[1]
    return tokens[0]


def make_qid(family, acc):
    clean = re.sub(r"[^A-Za-z0-9]", "", family)[:12] or "FAM"
    return f"{clean}_{acc}"


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_input_csv(path):
    qids, species = [], []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            q = os.path.basename(row["query"])
            q = q[:-len(".fsa")] if q.endswith(".fsa") else q
            sp = os.path.basename(row["database"])
            sp = sp[:-len(".fasta")] if sp.endswith(".fasta") else sp
            if q not in qids:
                qids.append(q)
            if sp not in species:
                species.append(sp)
    return qids, species


def read_truth(path):
    truth = defaultdict(lambda: {"O": set(), "D": set()})
    qacc = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            qid = make_qid(r["family"], r["query_acc"])
            qacc[qid] = r["query_acc"]
            key = "O" if r["relation"] == "ORTHOLOG" else "D"
            truth[(qid, r["target_species"])][key].add(r["target_acc"])
    return truth, qacc


def read_species_map(proteome_dir, species):
    acc2sp = {}
    for sp in species:
        path = os.path.join(proteome_dir, sp + ".fasta")
        if not os.path.exists(path):
            sys.exit(f"[ERROR] missing {path}")
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    acc2sp[canon(line[1:])] = sp
    return acc2sp


def read_trueortho(run_dir, qids, species):
    sets = defaultdict(lambda: {"O": set(), "F": set(), "S": set(), "PS": set(), "P": set()})
    rep = os.path.join(run_dir, "final_orthology_evidence_report.csv")
    if not os.path.exists(rep):
        sys.exit(f"[ERROR] missing {rep}")
    with open(rep) as fh:
        for r in csv.DictReader(fh):
            d = sets[(r["qid"], r["species"])]
            c = canon(r["target"])
            cls = r["classification"]
            d["F"].add(c)
            if cls not in ("NO_STRUCTURAL_SUPPORT", "SELF_HIT_QUERY_SPECIES"):
                d["S"].add(c)
            if "PRIMARY" in cls:
                d["P"].add(c)
            if "PRIMARY" in cls or "SECONDARY" in cls:
                d["PS"].add(c)
    for qid in qids:
        for sp in species:
            hp = os.path.join(run_dir, "ortholog_assign", f"{qid}_{sp}", f"{qid}_{sp}_hits.txt")
            if os.path.exists(hp):
                with open(hp) as fh:
                    sets[(qid, sp)]["O"] |= {canon(line) for line in fh if line.strip()}
    return sets


def read_baseline(path, qacc, acc2sp, species):
    acc2qid = {a: q for q, a in qacc.items()}
    pred = defaultdict(set)
    with opener(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:
                continue
            a, b = parts[0], parts[1]
            for x, y in ((a, b), (b, a)):
                if x in acc2qid and y in acc2sp and acc2sp[y] in species and y != x:
                    pred[(acc2qid[x], acc2sp[y])].add(y)
    return pred


def score_pairs(pred, truth, qacc, qids, species):
    rows = []
    for q in qids:
        for sp in species:
            P = set(pred.get((q, sp), set())) - {qacc.get(q, "")}
            T = truth.get((q, sp), {"O": set(), "D": set()})
            rows.append((q, sp, len(P & T["O"]), len(P & T["D"]), len(P - T["O"] - T["D"]), len(T["O"])))
    return rows


def metrics(rows):
    tp = sum(r[2] for r in rows)
    fp = sum(r[3] for r in rows)
    unj = sum(r[4] for r in rows)
    nt = sum(r[5] for r in rows)
    prec = tp / (tp + fp) if tp + fp else float("nan")
    rec = tp / nt if nt else float("nan")
    f1 = 2 * prec * rec / (prec + rec) if tp and prec == prec and rec == rec else 0.0
    return tp, fp, unj, nt, prec, rec, f1


def bootstrap(rows, n=2000, seed=1):
    rng = random.Random(seed)
    precs, recs = [], []
    for _ in range(n):
        sample = [rows[rng.randrange(len(rows))] for _ in rows]
        _, _, _, _, p, r, _ = metrics(sample)
        if p == p:
            precs.append(p)
        if r == r:
            recs.append(r)

    def ci(v):
        if len(v) < 20:
            return (float("nan"), float("nan"))
        v = sorted(v)
        return v[int(0.025 * len(v))], v[int(0.975 * len(v)) - 1]
    return ci(precs), ci(recs)


def table(title, methods):
    fmt = lambda x: "NA" if x != x else f"{x:.2f}"
    lines = [title,
             f"{'method':<44}{'TP':>4}{'FP':>4}{'unjudged':>9}{'precision':>11}{'recall':>8}{'F1':>6}   95% CI precision / recall (bootstrap over pairs)"]
    for label, rows in methods:
        tp, fp, unj, nt, p, r, f1 = metrics(rows)
        (pl, ph), (rl, rh) = bootstrap(rows)
        lines.append(f"{label:<44}{tp:>4}{fp:>4}{unj:>9}{fmt(p):>11}{fmt(r):>8}{f1:>6.2f}   [{fmt(pl)}-{fmt(ph)}] / [{fmt(rl)}-{fmt(rh)}]")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-csv", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--proteomes", required=True)
    ap.add_argument("--run", required=True, help="TrueOrtho results directory of the benchmark run")
    ap.add_argument("--baseline", action="append", default=[], help="NAME=path of a QfO pairs file (repeatable)")
    ap.add_argument("--out", default="benchmark_eval")
    args = ap.parse_args()

    qids, species = read_input_csv(args.input_csv)
    truth, qacc = read_truth(args.truth)
    qacc = {q: qacc.get(q, q.rsplit("_", 1)[-1]) for q in qids}
    acc2sp = read_species_map(args.proteomes, species)
    qsp = {q: acc2sp.get(qacc[q]) for q in qids}

    n_orth = sum(len(v["O"]) for k, v in truth.items() if k[0] in qids and k[1] != qsp.get(k[0]))
    n_para = sum(len(v["D"]) for k, v in truth.items() if k[0] in qids and k[1] != qsp.get(k[0]))
    print(f"{len(qids)} queries, {len(species)} species; reference (species other than the query's own): "
          f"{n_orth} true ortholog pairs and {n_para} paralog pairs")

    to = read_trueortho(args.run, qids, species)
    levels = [("TrueOrtho O: eggNOG family members", lambda d: d["O"]),
              ("TrueOrtho F: domain-screened", lambda d: d["F"]),
              ("TrueOrtho S: structurally supported", lambda d: d["S"]),
              ("TrueOrtho PRIMARY + SECONDARY", lambda d: d["PS"]),
              ("TrueOrtho PRIMARY only", lambda d: d["P"]),
              ("   tier SECONDARY only", lambda d: d["PS"] - d["P"]),
              ("   tier lowest (co-ortholog/paralog)", lambda d: d["S"] - d["PS"])]
    methods = []
    for label, fn in levels:
        pred = {k: fn(v) for k, v in to.items()}
        methods.append((label, score_pairs(pred, truth, qacc, qids, species)))
    for spec in args.baseline:
        name, path = spec.split("=", 1)
        pred = read_baseline(path, qacc, acc2sp, set(species))
        methods.append((f"{name} (public QfO 2022)", score_pairs(pred, truth, qacc, qids, species)))

    cross = [(label, [r for r in rows if r[1] != qsp.get(r[0])]) for label, rows in methods]

    text = table("A. All species (includes same-species paralogs of the query as false positives)", methods)
    text += "\n\n" + table("B. Species other than the query's own (use this table)", cross)
    print("\n" + text)
    with open(args.out + "_summary.txt", "w") as fh:
        fh.write(text + "\n")

    with open(args.out + "_per_pair.tsv", "w") as fh:
        fh.write("method\tquery\tspecies\ttp\tfp_paralog\tunjudged\ttruth_orthologs\n")
        for label, rows in methods:
            for r in rows:
                fh.write(f"{label.strip()}\t" + "\t".join(str(x) for x in r) + "\n")
    print(f"\nWrote {args.out}_summary.txt and {args.out}_per_pair.tsv")


if __name__ == "__main__":
    main()