# Fast streaming parser for GSE220518 KisSplice event tables (2.8 GB total)
# Computes patient-level splicing deviation, Intron Retention (IR), Exon Skipping (ES),
# Alternative 3'/5' SS (altA/altD), Novel/Cryptic events, and Frameshift-CDS burden.

import os, sys, csv, math
from collections import defaultdict

BASE = r"C:\omics_data_repos\GSE220518\测序数据\event"
OUT  = r"c:\Users\guoch\OneDrive\01-研究\2026-40 MDS sweet\02_derived_data\GSE220518_kissplice_burden.tsv"

def process_gene_file(gene_tag):
    ord_path = os.path.join(BASE, f"input_order_kissplice_{gene_tag}")
    evt_path = os.path.join(BASE, f"event_k2ref_{gene_tag}.tsv")

    samples = []
    wt_indices = []
    mut_indices = []
    with open(ord_path, "r", encoding="utf-8") as f:
        hdr = f.readline().strip().split("\t")
        for idx, line in enumerate(f):
            parts = line.strip().split("\t")
            if not parts: continue
            upn = parts[0]
            sf, sr, u2 = parts[1], parts[2], parts[3]
            samples.append((upn, sf, sr, u2))
            if sf == "WT" and sr == "WT" and u2 == "WT":
                wt_indices.append(idx)
            elif (gene_tag == "SF3B1" and sf == "MUT") or (gene_tag == "SRSF2" and sr == "MUT") or (gene_tag == "U2AF1" and u2 == "MUT"):
                mut_indices.append(idx)

    n_samp = len(samples)
    wt_set = set(wt_indices)
    print(f"[{gene_tag}] n_samples={n_samp}, n_MUT={len(mut_indices)}, n_WT={len(wt_indices)}", flush=True)

    # Accumulators per sample index
    acc = {
        "n_valid":          [0] * n_samp,
        "sum_abs_dpsi":     [0.0] * n_samp,
        "n_aberrant_015":   [0] * n_samp, # |PSI - median_WT| >= 0.15
        "n_IR_aberrant":    [0] * n_samp, # Intron retention aberrant
        "n_IR_high":        [0] * n_samp, # IR PSI >= 0.20 (above WT + 0.10)
        "n_alt35_aberrant": [0] * n_samp, # altA / altD / altAD aberrant
        "n_ES_aberrant":    [0] * n_samp, # Exon skipping aberrant
        "n_FS_CDS_aberr":   [0] * n_samp, # Frameshift in CDS aberrant (misfolded/NMD/neo-peptide)
        "n_novel_aberr":    [0] * n_samp, # Novel splice site aberrant
    }
    n_events_total = 0
    n_events_kept  = 0
    evt_types_seen = defaultdict(int)

    with open(evt_path, "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline()
        for line in f:
            n_events_total += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 20:
                continue
            gene_name = parts[1]
            if gene_name == "NA" or not gene_name:
                continue
            etype = parts[4]
            if etype in ("-", "NA", "SNP", "indel"):
                continue
            evt_types_seen[etype] += 1
            frameshift = (parts[6].lower() == "true")
            in_cds     = (parts[7].lower() == "true")
            # Known splice sites column (10): e.g. "1" or "0" or "2" -> novel if contains "0" or "novel" or "1" (<2 known)
            known_ss   = parts[9]
            is_novel   = (known_ss in ("0", "1", "novel", "False"))

            psi_str = parts[18]
            tokens = psi_str.split(",")
            if len(tokens) != n_samp:
                continue

            # Parse float PSI values cleanly
            vals = [None] * n_samp
            wt_vals = []
            valid_cnt = 0
            for i, tok in enumerate(tokens):
                cpos = tok.find(":")
                if cpos == -1: continue
                vs = tok[cpos+1:]
                if vs == "NaN" or vs == "NA" or vs == "":
                    continue
                try:
                    v = float(vs)
                    if not math.isnan(v):
                        vals[i] = v
                        valid_cnt += 1
                        if i in wt_set:
                            wt_vals.append(v)
                except ValueError:
                    pass

            # Require decent coverage across samples & WT controls
            if valid_cnt < max(10, int(0.4 * n_samp)) or len(wt_vals) < max(5, int(0.4 * len(wt_indices))):
                continue

            wt_vals.sort()
            m = len(wt_vals)
            wt_med = wt_vals[m // 2] if m % 2 == 1 else 0.5 * (wt_vals[m // 2 - 1] + wt_vals[m // 2])

            n_events_kept += 1
            is_ir    = (etype == "IR" or "IR" in etype)
            is_es    = (etype == "ES" or etype == "exon_skipping")
            is_alt35 = (etype in ("altA", "altD", "altAD", "alt_acceptor", "alt_donor"))
            is_fs_cds = (frameshift and in_cds)

            for i, v in enumerate(vals):
                if v is None: continue
                acc["n_valid"][i] += 1
                d = abs(v - wt_med)
                acc["sum_abs_dpsi"][i] += d
                if d >= 0.15:
                    acc["n_aberrant_015"][i] += 1
                    if is_ir: acc["n_IR_aberrant"][i] += 1
                    if is_es: acc["n_ES_aberrant"][i] += 1
                    if is_alt35: acc["n_alt35_aberrant"][i] += 1
                    if is_fs_cds: acc["n_FS_CDS_aberr"][i] += 1
                    if is_novel: acc["n_novel_aberr"][i] += 1
                if is_ir and (v - wt_med) >= 0.10 and v >= 0.20:
                    acc["n_IR_high"][i] += 1

    print(f"[{gene_tag}] total_rows={n_events_total}, kept_annotated_AS_events={n_events_kept}, types={dict(evt_types_seen)}", flush=True)

    rows = []
    for i, (upn, sf, sr, u2) in enumerate(samples):
        nv = acc["n_valid"][i]
        rows.append({
            "UPN": upn,
            "source_table": gene_tag,
            "SF3B1": sf, "SRSF2": sr, "U2AF1": u2,
            "n_events_eval": nv,
            "mean_abs_dPSI": (acc["sum_abs_dpsi"][i] / nv) if nv > 0 else float("nan"),
            "aberrant_rate_015": (acc["n_aberrant_015"][i] / nv) if nv > 0 else float("nan"),
            "n_aberrant_015": acc["n_aberrant_015"][i],
            "n_IR_aberrant": acc["n_IR_aberrant"][i],
            "n_IR_high": acc["n_IR_high"][i],
            "n_ES_aberrant": acc["n_ES_aberrant"][i],
            "n_alt35_aberrant": acc["n_alt35_aberrant"][i],
            "n_FS_CDS_aberr": acc["n_FS_CDS_aberr"][i],
            "n_novel_aberr": acc["n_novel_aberr"][i],
        })
    return rows

all_rows = []
for tag in ("SF3B1", "SRSF2", "U2AF1"):
    all_rows.extend(process_gene_file(tag))

# Aggregate per UPN (WT samples appear in all 3 tables -> average rates, keep MUT from its specific table)
by_upn = defaultdict(list)
for r in all_rows:
    by_upn[r["UPN"]].append(r)

final_rows = []
for upn, rlist in sorted(by_upn.items()):
    # If mutant in one gene, take its own table; if WT in all 3, average across the 3 tables
    r0 = rlist[0]
    if r0["SF3B1"] == "MUT":
        chosen = [r for r in rlist if r["source_table"] == "SF3B1"] or rlist
    elif r0["SRSF2"] == "MUT":
        chosen = [r for r in rlist if r["source_table"] == "SRSF2"] or rlist
    elif r0["U2AF1"] == "MUT":
        chosen = [r for r in rlist if r["source_table"] == "U2AF1"] or rlist
    else:
        chosen = rlist
    k = len(chosen)
    avg = lambda key: sum(x[key] for x in chosen) / k
    final_rows.append({
        "UPN": upn,
        "SF3B1": r0["SF3B1"], "SRSF2": r0["SRSF2"], "U2AF1": r0["U2AF1"],
        "n_tables": k,
        "n_events_eval": round(avg("n_events_eval"), 1),
        "mean_abs_dPSI": round(avg("mean_abs_dPSI"), 6),
        "aberrant_rate_015": round(avg("aberrant_rate_015"), 6),
        "IR_aberrant_rate": round(sum(x["n_IR_aberrant"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "IR_high_rate": round(sum(x["n_IR_high"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "FS_CDS_aberrant_rate": round(sum(x["n_FS_CDS_aberr"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "alt35_aberrant_rate": round(sum(x["n_alt35_aberrant"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "ES_aberrant_rate": round(sum(x["n_ES_aberrant"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "novel_aberrant_rate": round(sum(x["n_novel_aberr"] / max(1, x["n_events_eval"]) for x in chosen) / k, 6),
        "n_aberrant_015": round(avg("n_aberrant_015"), 1),
        "n_IR_aberrant": round(avg("n_IR_aberrant"), 1),
        "n_FS_CDS_aberr": round(avg("n_FS_CDS_aberr"), 1),
    })

fieldnames = list(final_rows[0].keys())
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
    w.writeheader()
    w.writerows(final_rows)

print(f"=== SAVED {len(final_rows)} unique UPN splicing burden profiles to {OUT} ===", flush=True)
