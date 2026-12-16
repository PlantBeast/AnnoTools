#!/usr/bin/env python3
import argparse
import csv
import re
from collections import defaultdict

def parse_attrs(attr_string):
    attrs = {}
    for field in attr_string.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        if "=" in field:
            k, v = field.split("=", 1)
            attrs[k] = v
    return attrs

def parse_gtf_attrs(attr_string):
    attrs = {}
    parts = [x.strip() for x in attr_string.strip().split(";") if x.strip()]
    for p in parts:
        if " " in p:
            k, v = p.split(" ", 1)
            attrs[k] = v.strip().strip('"')
    return attrs

def parse_gff3_genes(path, name_attr="Name"):
    genes = {}
    gene_order = defaultdict(list)
    mrna_to_gene = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs = cols
            ad = parse_attrs(attrs)
            if ftype == "gene":
                gid = ad.get("ID")
                if not gid:
                    continue
                genes[gid] = {
                    "seqid": seqid,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "id": gid,
                    "name": ad.get(name_attr, ""),
                    "attrs": ad,
                }
                gene_order[(seqid, strand)].append(gid)
            elif ftype in ("mRNA", "transcript"):
                tid = ad.get("ID")
                parent = ad.get("Parent")
                if tid and parent:
                    mrna_to_gene[tid] = parent

    for key in gene_order:
        gene_order[key].sort(key=lambda gid: (genes[gid]["start"], genes[gid]["end"], gid))
    return genes, gene_order, mrna_to_gene

def parse_gtf_transcript_to_gene(path):
    tx_to_gene = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            ftype = cols[2]
            if ftype != "transcript":
                continue
            attrs = parse_gtf_attrs(cols[8])
            tid = attrs.get("transcript_id")
            gid = attrs.get("gene_id")
            if tid and gid:
                tx_to_gene[tid] = gid
    return tx_to_gene

def parse_tracking(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            rows.append(cols)
    return rows

_name_re = re.compile(r"^(.*?)(\d+)$")

def split_name(name):
    m = _name_re.match(name)
    if not m:
        return None, None, None
    prefix, num = m.group(1), m.group(2)
    return prefix, int(num), len(num)

def choose_numbers(left_num, right_num, n):
    usable = list(range(left_num + 1, right_num))
    if len(usable) < n:
        return None
    if n == 1:
        mid = (left_num + right_num) // 2
        if mid in usable:
            return [mid]
        return [usable[len(usable)//2]]
    step = (right_num - left_num) / (n + 1)
    picks = []
    used = set()
    for i in range(1, n + 1):
        cand = int(round(left_num + i * step))
        while cand in used or cand <= left_num or cand >= right_num:
            cand += 1
            if cand >= right_num:
                break
        if cand <= left_num or cand >= right_num or cand in used:
            return None
        used.add(cand)
        picks.append(cand)
    return sorted(picks)

def build_match_map(tracking_rows, old_tx_to_gene, new_tx_to_gene, allowed_codes):
    matched = {}
    for cols in tracking_rows:
        # gffcompare tracking commonly includes:
        # ref_gene_id, ref_tx_id, class_code, q1:...
        # exact field details vary; parse conservatively.
        if len(cols) < 5:
            continue
        class_code = cols[2]
        if class_code not in allowed_codes:
            continue

        ref_field = cols[3]
        qry_fields = cols[4:]

        old_tx = None
        if "|" in ref_field:
            bits = ref_field.split("|")
            if len(bits) >= 2:
                old_tx = bits[1]
        elif ref_field != "-":
            old_tx = ref_field

        if not old_tx or old_tx == "-":
            continue
        old_gene = old_tx_to_gene.get(old_tx)
        if not old_gene:
            continue

        for qf in qry_fields:
            if qf == "-" or qf.strip() == "":
                continue
            qmain = qf.split("|")
            new_tx = None
            # usually sample_id|transcript_id|...
            if len(qmain) >= 2:
                new_tx = qmain[1]
            else:
                new_tx = qf
            new_gene = new_tx_to_gene.get(new_tx)
            if new_gene and new_gene not in matched:
                matched[new_gene] = {
                    "old_gene": old_gene,
                    "class_code": class_code,
                    "method": "matched"
                }
    return matched

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-gff3", required=True)
    ap.add_argument("--new-gff3", required=True)
    ap.add_argument("--tracking", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-map", required=True)
    ap.add_argument("--out-review", required=True)
    ap.add_argument("--name-attr", default="Name")
    ap.add_argument("--class-codes", nargs="+", default=["="])
    args = ap.parse_args()

    old_genes, old_order, old_mrna_to_gene = parse_gff3_genes(args.old_gff3, args.name_attr)
    new_genes, new_order, new_mrna_to_gene = parse_gff3_genes(args.new_gff3, args.name_attr)

    tracking_rows = parse_tracking(args.tracking)
    matched = build_match_map(tracking_rows, old_mrna_to_gene, new_mrna_to_gene, set(args.class_codes))

    assigned = {}
    mapping_rows = []
    review_rows = []

    # 1) direct transfer for matched genes
    for new_gid, hit in matched.items():
        old_gid = hit["old_gene"]
        old_name = old_genes.get(old_gid, {}).get("name", "")
        if old_name:
            assigned[new_gid] = {
                "Name": old_name,
                "old_gene_id": old_gid,
                "old_name_source": old_name,
                "naming_status": "matched",
                "class_code": hit["class_code"]
            }
            mapping_rows.append({
                "new_gene_id": new_gid,
                "new_seqid": new_genes[new_gid]["seqid"],
                "new_start": new_genes[new_gid]["start"],
                "new_end": new_genes[new_gid]["end"],
                "assigned_name": old_name,
                "method": "matched",
                "old_gene_id": old_gid,
                "left_anchor": "",
                "right_anchor": "",
                "class_code": hit["class_code"],
                "note": ""
            })

    # 2) interpolate names for unmatched genes
    old_by_seq_strand = defaultdict(list)
    for gid, g in old_genes.items():
        if g["name"]:
            old_by_seq_strand[(g["seqid"], g["strand"])].append(gid)
    for key in old_by_seq_strand:
        old_by_seq_strand[key].sort(key=lambda gid: (old_genes[gid]["start"], old_genes[gid]["end"], gid))

    new_unmatched_by_interval = defaultdict(list)

    for new_gid, ng in new_genes.items():
        if new_gid in assigned:
            continue
        key = (ng["seqid"], ng["strand"])
        anchors = old_by_seq_strand.get(key, [])
        left = None
        right = None
        for ogid in anchors:
            og = old_genes[ogid]
            if og["end"] <= ng["start"]:
                left = ogid
            elif og["start"] >= ng["end"] and right is None:
                right = ogid
                break

        if not left or not right:
            review_rows.append({
                "new_gene_id": new_gid,
                "seqid": ng["seqid"],
                "start": ng["start"],
                "end": ng["end"],
                "reason": "missing_flanking_named_genes"
            })
            continue

        lname = old_genes[left]["name"]
        rname = old_genes[right]["name"]
        lp, ln, lw = split_name(lname)
        rp, rn, rw = split_name(rname)

        if None in (lp, ln, lw, rp, rn, rw):
            review_rows.append({
                "new_gene_id": new_gid,
                "seqid": ng["seqid"],
                "start": ng["start"],
                "end": ng["end"],
                "reason": "flanking_names_not_parseable"
            })
            continue

        if lp != rp or lw != rw or ln >= rn:
            review_rows.append({
                "new_gene_id": new_gid,
                "seqid": ng["seqid"],
                "start": ng["start"],
                "end": ng["end"],
                "reason": "flanking_names_not_same_series"
            })
            continue

        new_unmatched_by_interval[(key, left, right, lp, ln, rn, lw)].append(new_gid)

    for interval, gids in new_unmatched_by_interval.items():
        (key, left, right, prefix, left_num, right_num, width) = interval
        gids = sorted(gids, key=lambda gid: (new_genes[gid]["start"], new_genes[gid]["end"], gid))
        nums = choose_numbers(left_num, right_num, len(gids))
        if nums is None:
            for gid in gids:
                ng = new_genes[gid]
                review_rows.append({
                    "new_gene_id": gid,
                    "seqid": ng["seqid"],
                    "start": ng["start"],
                    "end": ng["end"],
                    "reason": "insufficient_numeric_space_between_flanks"
                })
            continue

        for gid, num in zip(gids, nums):
            new_name = f"{prefix}{num:0{width}d}"
            assigned[gid] = {
                "Name": new_name,
                "old_gene_id": "",
                "old_name_source": "",
                "naming_status": "interpolated",
                "class_code": ""
            }
            mapping_rows.append({
                "new_gene_id": gid,
                "new_seqid": new_genes[gid]["seqid"],
                "new_start": new_genes[gid]["start"],
                "new_end": new_genes[gid]["end"],
                "assigned_name": new_name,
                "method": "interpolated",
                "old_gene_id": "",
                "left_anchor": old_genes[left]["name"],
                "right_anchor": old_genes[right]["name"],
                "class_code": "",
                "note": ""
            })

    # unresolved genes not otherwise recorded
    unresolved = set(new_genes) - set(assigned) - {r["new_gene_id"] for r in review_rows}
    for gid in sorted(unresolved):
        ng = new_genes[gid]
        review_rows.append({
            "new_gene_id": gid,
            "seqid": ng["seqid"],
            "start": ng["start"],
            "end": ng["end"],
            "reason": "unresolved"
        })

    # TSV for AGAT: first column must be the feature ID key
    with open(args.out_tsv, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["ID", "Name", "old_gene_id", "old_name_source", "naming_status", "class_code"])
        for gid in sorted(assigned):
            row = assigned[gid]
            w.writerow([gid, row["Name"], row["old_gene_id"], row["old_name_source"], row["naming_status"], row["class_code"]])

    with open(args.out_map, "w", newline="") as out:
        fields = ["new_gene_id","new_seqid","new_start","new_end","assigned_name","method","old_gene_id","left_anchor","right_anchor","class_code","note"]
        w = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for row in mapping_rows:
            w.writerow(row)

    with open(args.out_review, "w", newline="") as out:
        fields = ["new_gene_id","seqid","start","end","reason"]
        w = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for row in review_rows:
            w.writerow(row)

if __name__ == "__main__":
    main()
