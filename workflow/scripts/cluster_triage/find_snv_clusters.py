#!/usr/bin/env python3
"""Cluster triage step 1: find SNV clusters inside the centromere / satellite
annotation.

A cluster of somatic SNVs in a satellite array is usually not one: reads forced
through an SV breakpoint accumulate mismatches over the stretch they should not
have covered. Steps 2-3 (local_assembly_paths.py, judge_cluster_sv.py) decide
each cluster on a local assembly of the locus.

Only calls with filter_pass == True (every call filter of
add_annotation_mut.py filter) and inside the centromere / satellite annotation
(centromere != "-") are clustered. Calls on the same contig are linked whenever
consecutive calls are no more than --max-gap apart, so the cluster extent is
set by the data. A cluster is reported when it holds at least --min-snv calls
at a density of at least --min-density calls per kb.

Outputs
  <prefix>.clusters.tsv     one row per cluster (cluster_id C0001, ... by size)
  <prefix>.clusters.bed     the same regions as an IGV track
  <prefix>.cluster_snv.tsv  the calls in a reported cluster, with cluster_id
"""

import argparse
import collections
import csv
import statistics


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("annotation", help="SNV annotation table with filter_pass and centromere")
    p.add_argument("prefix", help="output path prefix")
    p.add_argument("--max-gap", type=int, default=1000,
                   help="link two consecutive calls closer than this [1000]")
    p.add_argument("--min-snv", type=int, default=3, help="minimum calls per cluster [3]")
    p.add_argument("--min-density", type=float, default=1.0,
                   help="minimum calls per kb of cluster span [1.0]")
    args = p.parse_args()

    with open(args.annotation) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        base = reader.fieldnames
        rows = [r for r in reader if r["filter_pass"] == "True" and r["centromere"] != "-"]

    by_contig = collections.defaultdict(list)
    for r in rows:
        by_contig[r["Contig"]].append(r)

    clusters = []
    for contig, g in by_contig.items():
        g.sort(key=lambda r: int(r["Start"]))
        cur = [g[0]]
        for r in g[1:]:
            if int(r["Start"]) - int(cur[-1]["Start"]) <= args.max_gap:
                cur.append(r)
            else:
                clusters.append((contig, cur))
                cur = [r]
        clusters.append((contig, cur))

    kept = []
    for contig, g in clusters:
        start, end = int(g[0]["Start"]), int(g[-1]["End"])
        density = len(g) / (max(end - start, 1) / 1000)
        if len(g) >= args.min_snv and density >= args.min_density:
            kept.append((contig, start, end, g, density))
    kept.sort(key=lambda c: (-len(c[3]), c[0], c[1]))

    def top(g, col):
        return collections.Counter(r[col] for r in g).most_common(1)[0][0]

    with open(f"{args.prefix}.clusters.tsv", "w") as f:
        f.write("cluster_id\tcontig\tstart\tend\tspan\tn_SNV\tdensity_per_kb\t"
                "median_VAF\tmedian_depth\tcentromere\trmsk_class\trmsk_type\t"
                "chm13_chrom\n")
        for i, (contig, start, end, g, dens) in enumerate(kept, 1):
            f.write("\t".join([f"C{i:04d}",
                contig, str(start), str(end), str(end - start), str(len(g)), f"{dens:.2f}",
                f'{statistics.median(float(r["VAF"]) for r in g):.3f}',
                f'{statistics.median(float(r["Depth"]) for r in g):.0f}',
                top(g, "centromere"), top(g, "rmsk_class"), top(g, "rmsk_type"),
                top(g, "chm13_contig")]) + "\n")

    with open(f"{args.prefix}.clusters.bed", "w") as f:
        f.write('track name="SNV_clusters" description="satellite SNV clusters"\n')
        for contig, start, end, g, dens in kept:
            f.write(f"{contig}\t{start}\t{end}\t{len(g)}SNV_{dens:.1f}perkb\t"
                    f"{min(len(g) * 10, 1000)}\n")

    with open(f"{args.prefix}.cluster_snv.tsv", "w") as f:
        f.write("\t".join(base + ["cluster_id"]) + "\n")
        for i, (contig, start, end, g, dens) in enumerate(kept, 1):
            for r in g:
                f.write("\t".join([r[c] for c in base] + [f"C{i:04d}"]) + "\n")

    n_in = sum(len(g) for _, _, _, g, _ in kept)
    print(f"[find_snv_clusters] {len(rows)} filter-passing satellite calls -> "
          f"{len(kept)} clusters holding {n_in} calls")


if __name__ == "__main__":
    main()
