#!/usr/bin/env python3
"""Append `filter_pass` to the SV table: True when the call passes every
filter below, False otherwise (defaults in brackets).

  kmer_ratio >= --min-kmer-ratio                       [0.8]
  bp1_misassembly != True and bp2_misassembly != True  (--keep-misassembly to skip)

A non-numeric kmer_ratio fails. The input is nanomonsv's PASS calls
(annotate_sv.sh keeps only those), so its own filter is not repeated here.
Rows are written sorted by Chr_1 (as text) then Pos_1 (as a number), the order
of the SNV / INDEL tables (apply_cluster_triage.py).

usage: add_sv_filter.py -i reclassified.tmp -o reclassified.txt [--min-kmer-ratio 0.6]
"""
import argparse
import csv
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--min-kmer-ratio", type=float, default=0.8,
                    help="fail when kmer_ratio < this (default: 0.8; PRCGAP passes 0.6 for ONT)")
    ap.add_argument("--keep-misassembly", action="store_true",
                    help="do not fail calls with a breakpoint in a misassembly")
    a = ap.parse_args()

    def number(value):
        try:
            return float(value)
        except ValueError:
            return float("nan")

    n = n_pass = 0
    with open(a.input) as hin, open(a.output, "w") as hout:
        reader = csv.DictReader(hin, delimiter="\t")
        print("\t".join(reader.fieldnames + ["filter_pass"]), file=hout)
        for r in sorted(reader, key=lambda r: (r["Chr_1"], int(r["Pos_1"]))):
            passed = (number(r["kmer_ratio"]) >= a.min_kmer_ratio
                      and (a.keep_misassembly
                           or (r["bp1_misassembly"] != "True" and r["bp2_misassembly"] != "True")))
            n += 1
            n_pass += passed
            print("\t".join([r[c] for c in reader.fieldnames] + [str(passed)]), file=hout)
    print(f"[add_sv_filter] {n_pass} / {n} calls pass", file=sys.stderr)


if __name__ == "__main__":
    main()
