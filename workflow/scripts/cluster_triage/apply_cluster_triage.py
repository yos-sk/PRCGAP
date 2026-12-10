#!/usr/bin/env python3
"""Cluster triage step 4: write the verdicts back into the SNV annotation.

Inserts, just before filter_pass (which they feed into),
  cluster_id      the triaged SNV cluster the call belongs to (C0001, ...), or `-`
  cluster_triage  that cluster's verdict from judge_cluster_sv.py, or `-`:
                    1_SV_NEAR       an SV event within reach of the cluster -> filter
                    2_NO_SV_NO_SNV  the local assembly reproduces none of its
                                    substitutions                          -> filter
                    3_NO_SV_SNV     substitutions reproduced  -> real-mutation candidate
                    0_UNCOVERED     no usable placement covers the cluster  -> filter
and sets filter_pass to False for calls in a cluster judged 1_, 2_ or 0_
(3_NO_SV_SNV is the only verdict that keeps a call). Without
--cluster-snv / --triage (triage not run) both columns are `-` and filter_pass
is left as it is, so the column set does not depend on whether triage ran.

Being the last step of the SNV/INDEL annotation, it also writes the rows
sorted by Contig (lexicographically) and Start (numerically); rows with the
same Contig and Start keep their input order.

usage: apply_cluster_triage.py -i annotated.txt -o out.txt
       [--cluster-snv <prefix>.cluster_snv.tsv --triage <prefix>.triage.tsv]
"""
import argparse
import csv

FILTERED = ("0_UNCOVERED", "1_SV_NEAR", "2_NO_SV_NO_SNV")
KEY = ("Contig", "Start", "End", "Ref", "Alt")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--cluster-snv", help="<prefix>.cluster_snv.tsv from find_snv_clusters.py")
    ap.add_argument("--triage", help="<prefix>.triage.tsv from judge_cluster_sv.py")
    a = ap.parse_args()
    if bool(a.cluster_snv) != bool(a.triage):
        ap.error("--cluster-snv and --triage go together")

    member, verdict = {}, {}
    if a.triage:
        with open(a.cluster_snv) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                member[tuple(r[k] for k in KEY)] = r["cluster_id"]
        with open(a.triage) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                verdict[r["cluster_id"]] = r["category"]

    n_member = n_failed = 0
    with open(a.input) as hin, open(a.output, "w") as hout:
        reader = csv.DictReader(hin, delimiter="\t")
        cols = list(reader.fieldnames)
        i = cols.index("filter_pass")
        cols[i:i] = ["cluster_id", "cluster_triage"]
        print("\t".join(cols), file=hout)
        rows = sorted(reader, key=lambda r: (r["Contig"], int(r["Start"])))
        for r in rows:
            cid = member.get(tuple(r[k] for k in KEY), "-")
            cat = verdict.get(cid, "-")
            if cid != "-":
                n_member += 1
            if cat in FILTERED and r["filter_pass"] == "True":
                r["filter_pass"] = "False"
                n_failed += 1
            r["cluster_id"], r["cluster_triage"] = cid, cat
            print("\t".join(r[c] for c in cols), file=hout)
    print(f"[apply_cluster_triage] {n_member} calls in triaged clusters; "
          f"{n_failed} set to filter_pass False")


if __name__ == "__main__":
    main()
