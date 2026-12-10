#!/usr/bin/env python3
"""Region mask from the density of common-polymorphism SNVs.

Where the normal has lost a haplotype (e.g. a V(D)J rearrangement in a T-cell
clone) or the assembly misrepresents a region, germline differences are called
as somatic in a run. Such a run shows up as many SNVs matching common
population variants packed together, and every call in it is suspect, whatever
its own population AF.

  build  From the SNV table: take the SNVs whose largest population_AF is
         >= --min-af, sort them per contig by Start, and mask every window of
         --min-snv consecutive such SNVs that spans <= --max-span bp (first
         Start to last End). Overlapping windows are merged; there is no
         minimum length. Writes a BED: contig, start, end, number of such SNVs.
         --min-snv 0 writes an empty BED (no mask).
  apply  Insert `population_mask` (True / False: the call overlaps a masked
         interval) just before filter_pass, and set filter_pass to False for
         masked calls. Used on the SNV and the INDEL table of the same
         tumour / caller / seqtype, both with the mask built from the SNVs.

usage: population_mask.py build -i snv.annotated_main.txt -o mask.bed
                                [--min-af 0.01 --min-snv 10 --max-span 1000000]
       population_mask.py apply -i annotated_main.txt -b mask.bed -o out.txt
"""
import argparse
import bisect
import csv
from collections import defaultdict


def max_af(column):
    values = []
    for v in column.split(","):
        try:
            values.append(float(v))
        except ValueError:
            pass
    return max(values) if values else None


def build(a):
    hits = defaultdict(list)
    if a.min_snv > 0:
        with open(a.input) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                af = max_af(r.get("population_AF", "-"))
                if af is not None and af >= a.min_af:
                    hits[r["Contig"]].append((int(r["Start"]), int(r["End"])))
    n_iv = n_bp = 0
    with open(a.output, "w") as out:
        for contig in sorted(hits):
            h = sorted(hits[contig])
            iv = []
            for i in range(len(h) - a.min_snv + 1):
                s, e = h[i][0], h[i + a.min_snv - 1][1]
                if e - s <= a.max_span:
                    if iv and s <= iv[-1][1]:
                        iv[-1][1] = max(iv[-1][1], e)
                    else:
                        iv.append([s, e])
            for s, e in iv:
                n = sum(1 for x, y in h if x >= s and y <= e)
                print(contig, s, e, n, sep="\t", file=out)
                n_iv += 1
                n_bp += e - s
    print(f"[population_mask build] {n_iv} intervals, {n_bp} bp")


def apply(a):
    mask = defaultdict(list)
    with open(a.bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            mask[f[0]].append((int(f[1]), int(f[2])))
    starts = {c: [s for s, _ in sorted(iv)] for c, iv in mask.items()}
    mask = {c: sorted(iv) for c, iv in mask.items()}

    def masked(r):
        iv = mask.get(r["Contig"])
        if not iv:
            return False
        s = int(r["Start"])
        e = max(int(r["End"]), s + 1)
        i = bisect.bisect_right(starts[r["Contig"]], s) - 1
        return any(0 <= j < len(iv) and s < iv[j][1] and e > iv[j][0] for j in (i, i + 1))

    n_masked = n_failed = 0
    with open(a.input) as hin, open(a.output, "w") as hout:
        reader = csv.DictReader(hin, delimiter="\t")
        cols = list(reader.fieldnames)
        cols.insert(cols.index("filter_pass"), "population_mask")
        print("\t".join(cols), file=hout)
        for r in reader:
            m = masked(r)
            r["population_mask"] = str(m)
            if m:
                n_masked += 1
                if r["filter_pass"] == "True":
                    r["filter_pass"] = "False"
                    n_failed += 1
            print("\t".join(r[c] for c in cols), file=hout)
    print(f"[population_mask apply] {n_masked} calls masked; {n_failed} set to filter_pass False")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    b = sub.add_parser("build", help="mask BED from the SNV table")
    b.add_argument("-i", "--input", required=True, help="SNV annotation table with population_AF")
    b.add_argument("-o", "--output", required=True, help="mask BED")
    b.add_argument("--min-af", type=float, default=0.01,
                   help="SNVs with max population_AF >= this count (default: 0.01)")
    b.add_argument("--min-snv", type=int, default=10,
                   help="consecutive such SNVs per window; 0 = no mask (default: 10)")
    b.add_argument("--max-span", type=int, default=1_000_000,
                   help="largest span of a window in bp (default: 1000000)")
    b.set_defaults(func=build)
    p = sub.add_parser("apply", help="population_mask column; filter_pass False when masked")
    p.add_argument("-i", "--input", required=True, help="annotation table with filter_pass")
    p.add_argument("-b", "--bed", required=True, help="mask BED from `build`")
    p.add_argument("-o", "--output", required=True)
    p.set_defaults(func=apply)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
