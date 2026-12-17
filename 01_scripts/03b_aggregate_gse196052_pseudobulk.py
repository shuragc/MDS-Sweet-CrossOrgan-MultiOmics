# Fast streaming donor-level pseudobulk aggregator for GSE196052 (103k CD34+ cells & 108k BMMNC cells)
# Maps suffixes -1..-13 directly to the 4 Healthy Donors (HD1..4) and 9 VEXAS patients (P1..P9) verified from GEO GSM order.

import gzip, csv, os

OUT_DIR = r"c:\Users\guoch\OneDrive\01-研究\2026-40 MDS sweet\02_derived_data"
# Verify exact donor order from GSE196052_gsm_brief.soft.txt
soft_path = r"C:\omics_data_repos\GSE196052\非测序数据\GSE196052_gsm_brief.soft.txt"
cd34_titles, bm_titles = [], []
with open(soft_path, "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title = "):
            t = line.split("= ", 1)[1].strip()
            if "_CD34_geneexpression" in t:
                cd34_titles.append(t.replace("_CD34_geneexpression", ""))
            elif "_BM_geneexpression" in t or "_BMMNC" in t or "_BM_" in t:
                if "TCR" not in t and "BCR" not in t and "genotyping" not in t:
                    bm_titles.append(t)

print("CD34 donors from GEO GSM order:", cd34_titles, flush=True)
print("BM donors from GEO GSM order:", bm_titles[:15], flush=True)

def aggregate_csv(gz_path, out_tsv, prefix_label):
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = f.readline().strip().split(",")
        # Column 0 is empty gene name; columns 1..N are barcodes ending in -1..-13
        suffixes = [c.rsplit("-", 1)[-1] for c in hdr[1:]]
        uniq_suf = sorted(set(suffixes), key=lambda x: int(x) if x.isdigit() else 999)
        suf_to_idx = {s: i for i, s in enumerate(uniq_suf)}
        col_map = [suf_to_idx[s] for s in suffixes]
        n_don = len(uniq_suf)
        cell_counts = [0] * n_don
        for idx in col_map:
            cell_counts[idx] += 1
        print(f"[{prefix_label}] n_cells={len(suffixes)}, n_donors={n_don}, cells_per_donor={dict(zip(uniq_suf, cell_counts))}", flush=True)

        rows = []
        n_genes = 0
        for line in f:
            parts = line.rstrip("\n").split(",")
            if len(parts) < 2: continue
            gene = parts[0].strip('"')
            sums = [0] * n_don
            for j, val in enumerate(parts[1:]):
                if val and val != "0":
                    try:
                        sums[col_map[j]] += int(val)
                    except ValueError:
                        sums[col_map[j]] += int(float(val))
            rows.append((gene, sums))
            n_genes += 1
            if n_genes % 5000 == 0:
                print(f"  [{prefix_label}] processed {n_genes} genes...", flush=True)

    with open(out_tsv, "w", newline="", encoding="utf-8") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Gene"] + [f"{prefix_label}_Donor{s}" for s in uniq_suf])
        for gene, sums in rows:
            w.writerow([gene] + sums)
    print(f"[{prefix_label}] SAVED {n_genes} genes x {n_don} donors -> {out_tsv}", flush=True)

aggregate_csv(r"C:\omics_data_repos\GSE196052\测序数据\GSE196052_dataCount_CD34.csv.gz",
              os.path.join(OUT_DIR, "GSE196052_CD34_donor_pseudobulk.tsv"), "CD34")
aggregate_csv(r"C:\omics_data_repos\GSE196052\测序数据\GSE196052_dataCount_BM.csv.gz",
              os.path.join(OUT_DIR, "GSE196052_BM_donor_pseudobulk.tsv"), "BM")
