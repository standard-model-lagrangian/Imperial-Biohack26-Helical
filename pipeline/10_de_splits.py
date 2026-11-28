"""Random half-splits of donors, stratified by condition, for the DE stability score. Usage: 10_de_splits.py <de_inputs> <out_dir> <n_splits>"""
import csv, random, sys

IN, OUT, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
random.seed(20261128)
for g in ("fibroblast", "macrophage", "mac_CD163lo", "mac_CD163hi", "mac_ITGA4"):
    md = list(csv.DictReader(open(f"{IN}/{g}__full_metadata.csv")))
    rows = list(csv.reader(open(f"{IN}/{g}__full_counts.csv")))
    col = {h: i for i, h in enumerate(rows[0])}
    for k in range(N):
        half = {}
        for cond in ("Healthy", "CDinfl"):
            ids = [m["sample_id"] for m in md if m["condition"] == cond]
            random.shuffle(ids)
            half.update({s: "AB"[j % 2] for j, s in enumerate(ids)})
        for h in "AB":
            keep = [m for m in md if half[m["sample_id"]] == h]
            idx = [0] + [col[m["sample_id"]] for m in keep]
            with open(f"{OUT}/{g}__split{k:02d}{h}_counts.csv", "w", newline="") as f:
                csv.writer(f).writerows([[r[i] for i in idx] for r in rows])
            with open(f"{OUT}/{g}__split{k:02d}{h}_metadata.csv", "w", newline="") as f:
                w = csv.DictWriter(f, md[0].keys())
                w.writeheader()
                w.writerows(keep)
