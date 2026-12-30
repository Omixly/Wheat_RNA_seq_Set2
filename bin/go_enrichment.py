#!/usr/bin/env python3
"""GO enrichment of the DESeq2 gene lists.

    go_enrichment.py <deseq2 dir> <go table> <go-basic.obo> <out dir>

<go table>: tab-separated, one line per gene and GO term: gene_id, GO id, term name, namespace
            (the format Ensembl Plants BioMart exports; lines without a GO id are ignored).
Tests every up and every down list (de_<contrast>_significant.csv) and the core set (genes significant
in every contrast, in the same direction) against the genes DESeq2 tested, with a hypergeometric test
and Benjamini-Hochberg correction. Terms are propagated to their parents (is_a and part_of).
Writes go_<set>.csv per gene set, go_summary.csv and core_genes.csv.
"""
import csv, glob, math, os, sys
from collections import defaultdict

if len(sys.argv) != 5:
    sys.exit(__doc__)
de_dir, go_file, obo_file, out = sys.argv[1:]
os.makedirs(out, exist_ok=True)
ALPHA, MIN_SIZE, MAX_SIZE, MIN_HITS = 0.05, 5, 2000, 3

# ---- ontology ----
parents, name, ns, obsolete = defaultdict(set), {}, {}, set()
cur = None
for line in open(obo_file):
    line = line.strip()
    if line == "[Term]": cur = None
    elif line.startswith("id: GO:"): cur = line[4:]
    elif cur and line.startswith("name: "): name[cur] = line[6:]
    elif cur and line.startswith("namespace: "): ns[cur] = line[11:]
    elif cur and line.startswith("is_a: "): parents[cur].add(line[6:16])
    elif cur and line.startswith("relationship: part_of "): parents[cur].add(line[22:32])
    elif cur and line.startswith("is_obsolete: true"): obsolete.add(cur)
anc = {}
def ancestors(t):
    if t not in anc:
        s = set()
        for p in parents.get(t, ()):
            s.add(p); s |= ancestors(p)
        anc[t] = s
    return anc[t]

# ---- annotations, propagated ----
roots = {"GO:0008150", "GO:0003674", "GO:0005575"}
gene2go = defaultdict(set)
with open(go_file) as fh:
    for row in csv.reader(fh, delimiter="\t"):
        if len(row) < 2 or not row[1].startswith("GO:") or row[1] in obsolete: continue
        gene2go[row[0]].add(row[1]); gene2go[row[0]] |= ancestors(row[1])
for g in gene2go: gene2go[g] -= roots

# ---- background: the genes DESeq2 tested ----
def gid(s): return s.replace("gene:", "")
contrasts = sorted(os.path.basename(f)[3:-len("_significant.csv")] for f in glob.glob(os.path.join(de_dir, "de_*_significant.csv")))
if not contrasts:
    sys.exit("no de_*_significant.csv in " + de_dir)
with open(os.path.join(de_dir, "de_" + contrasts[0] + ".csv")) as fh:
    tested = [gid(r["gene"]) for r in csv.DictReader(fh)]
bg = [g for g in tested if g in gene2go]
N = len(bg)
print(f"genes tested: {len(tested)}, with a GO annotation: {N} ({100 * N / max(1, len(tested)):.0f}%)")
if N < 0.2 * len(tested) or N < 500:
    sys.exit("too few tested genes have a GO annotation: the GO table does not match this annotation's gene IDs")
term2bg = defaultdict(set)
for g in bg:
    for t in gene2go[g]: term2bg[t].add(g)

def hyper_sf(k, N, K, n):
    """P(X >= k) for X ~ hypergeometric(N, K, n), via log factorials."""
    def lchoose(a, b): return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)
    tot = lchoose(N, n)
    return min(1.0, sum(math.exp(lchoose(K, i) + lchoose(N - K, n - i) - tot) for i in range(k, min(K, n) + 1)))

def enrich(genes, label):
    gs = [g for g in genes if g in gene2go]
    n = len(gs)
    counts = defaultdict(int)
    for g in gs:
        for t in gene2go[g]: counts[t] += 1
    rows = []
    for t, k in counts.items():
        K = len(term2bg[t])
        if K < MIN_SIZE or K > MAX_SIZE or k < MIN_HITS: continue
        rows.append([t, ns.get(t, ""), name.get(t, ""), k, n, K, N, round(k / n / (K / N), 2), hyper_sf(k, N, K, n)])
    rows.sort(key=lambda r: r[-1])
    m = len(rows)
    padj = [min(1.0, r[-1] * m / (i + 1)) for i, r in enumerate(rows)]
    for i in range(m - 2, -1, -1): padj[i] = min(padj[i], padj[i + 1])
    with open(os.path.join(out, f"go_{label}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["go_id", "namespace", "term", "genes_in_set", "set_size", "genes_in_background", "background_size", "fold_enrichment", "pvalue", "padj"])
        for r, q in zip(rows, padj): w.writerow(r[:-1] + [f"{r[-1]:.3g}", f"{q:.3g}"])
    sig = [r for r, q in zip(rows, padj) if q < ALPHA]
    top = "; ".join(r[2] for r in sig if r[1] == "biological_process")[:300]
    print(f"{label}: {len(genes)} genes, {n} with GO, {len(sig)} enriched terms")
    return [label, len(genes), n, len(sig), top]

summary = []
sig_dir = {}
for c in contrasts:
    with open(os.path.join(de_dir, f"de_{c}_significant.csv")) as fh:
        rows = list(csv.DictReader(fh))
    sig_dir[c] = {gid(r["gene"]): (1 if float(r["log2FoldChange"]) > 0 else -1) for r in rows}
    summary.append(enrich([g for g, d in sig_dir[c].items() if d > 0], c + "_up"))
    summary.append(enrich([g for g, d in sig_dir[c].items() if d < 0], c + "_down"))

if len(contrasts) >= 2:
    core = [g for g in sig_dir[contrasts[0]] if all(g in sig_dir[c] and sig_dir[c][g] == sig_dir[contrasts[0]][g] for c in contrasts)]
    with open(os.path.join(out, "core_genes.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["gene", "direction"] + contrasts)
        for g in sorted(core): w.writerow([g, "up" if sig_dir[contrasts[0]][g] > 0 else "down"] + ["yes"] * len(contrasts))
    summary.append(enrich(core, "core_all_contrasts"))

with open(os.path.join(out, "go_summary.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["gene_set", "genes", "genes_with_go", "enriched_terms", "top_biological_processes"]); w.writerows(summary)
print("written to", out)
