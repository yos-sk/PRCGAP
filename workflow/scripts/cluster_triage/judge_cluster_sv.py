#!/usr/bin/env python3
"""One verdict per SNV cluster, from local_assembly_paths.py output.

Reads <sample>.paths.tsv and the per-path PAFs, and writes one row per cluster saying
whether the cluster should be filtered and on what evidence. Only alignment records at
--min-mapq or above are used, for events, for coverage and for substitutions alike.

  1_SV_NEAR       an event within --max-dist of the cluster, or a deletion whose interval
                  swallows the cluster
  2_NO_SV_NO_SNV  no such event, the assembly covers the cluster, and no path reproduces
                  a substitution in it
  3_NO_SV_SNV     no such event, and a path does reproduce substitutions
  0_UNCOVERED     no usable record covers the cluster and no deletion explains why

Buckets 1 and 2 are both filter targets; bucket 3 is the real-mutation candidate. For
every cluster the path substitutions are matched position by position - and base by base,
from the cs string - against the calls in <sample>.cluster_snv.tsv, so the agreement
between the assembly and the read-level caller comes out as a number (`match_frac`).

Output
  <sample>.triage.tsv  one row per cluster: the verdict, the evidence, the match counts
"""
import argparse
import collections
import csv
import itertools
import os
import re
import sys

CS = re.compile(r":\d+|\*[a-z]{2}|[+-][A-Za-z]+|~[a-z]{2}\d+[a-z]{2}")
SPLIT_KINDS = ("SPLIT_DEL", "SPLIT_DUP", "INV", "TRA")


def path_subs(paf, contig, lo, hi, min_mapq=60):
    """Substitutions inside [lo, hi) from the cs tags of one path's PAF, as
    {target_pos: alt_base} in target coordinates. Records below min_mapq are skipped."""
    out = {}
    if not os.path.exists(paf):
        return out
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or f[5] != contig:
            continue
        try:
            if int(f[11]) < min_mapq:
                continue
        except ValueError:
            continue
        tag = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
        t = int(f[7])
        for op in CS.findall(tag):
            if op[0] == ":":
                t += int(op[1:])
            elif op[0] == "*":
                if lo <= t < hi:
                    out[t] = op[2]
                t += 1
            elif op[0] == "-":
                t += len(op) - 1
    return out


def q_overlap_frac(recs):
    """Summed pairwise query overlap of a path's records, over the path length. A path
    placed once has no pairs and scores 0."""
    iv = []
    for r in recs:
        try:
            a, b = (r.get("q_span") or "").split("-")
            iv.append((int(a), int(b)))
        except (ValueError, AttributeError):
            return 0.0
    try:
        length = int(recs[0].get("path_len") or 0)
    except (ValueError, IndexError):
        return 0.0
    if length <= 0 or len(iv) < 2:
        return 0.0
    ov = sum(max(0, min(b1, b2) - max(a1, a2))
             for (a1, b1), (a2, b2) in itertools.combinations(iv, 2))
    return ov / length


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paths-dir", required=True,
                    help="local_assembly_paths.py --outdir, holding "
                         "<sample>.paths.tsv and <sample>/<cluster>/")
    ap.add_argument("--clusters", required=True,
                    help="directory holding <sample>.clusters.tsv and "
                         "<sample>.cluster_snv.tsv from find_snv_clusters.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", nargs="+", required=True,
                    help="file prefixes: <paths-dir>/<sample>.paths.tsv, "
                         "<clusters>/<sample>.clusters.tsv, ...")
    ap.add_argument("--max-dist", type=int, default=2000,
                    help="an event this close to the cluster counts as near [2000]")
    ap.add_argument("--min-size", type=int, default=100,
                    help="smallest event that counts [100]")
    ap.add_argument("--min-mapq", type=int, default=60,
                    help="ignore alignment records below this, for events, coverage and "
                         "substitutions alike [60]")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    for s in a.samples:
        ci = {}
        for r in csv.DictReader(open(f"{a.clusters}/{s}.clusters.tsv"), delimiter="\t"):
            ci[r["cluster_id"]] = (r["contig"], int(r["start"]), int(r["end"]),
                                   int(r["n_SNV"]), r["median_VAF"], r["rmsk_type"])
        called = collections.defaultdict(dict)
        for r in csv.DictReader(open(f"{a.clusters}/{s}.cluster_snv.tsv"), delimiter="\t"):
            cid = r.get("cluster_id", "")
            if cid:
                called[cid][int(r["Start"])] = r["Alt"].lower()

        rows = list(csv.DictReader(open(f"{a.paths_dir}/{s}.paths.tsv"), delimiter="\t"))
        byc = collections.defaultdict(list)
        for r in rows:
            byc[r["cluster_id"]].append(r)

        res = []
        for cid in sorted(byc):
            rs = byc[cid]
            contig, lo, hi, n_snv, vaf, rmsk = ci.get(cid, ("-", 0, 0, 0, "-", "-"))

            # Everything is judged on records the aligner placed uniquely. MAPQ 60 is
            # minimap2's ceiling, not a number fitted here, so this costs no parameter.
            recs = collections.defaultdict(dict)
            for x in rs:
                recs[x["path"]][x["rec"]] = x
            frac = {p: q_overlap_frac(list(v.values())) for p, v in recs.items()}
            clean = [x for x in rs
                     if (x.get("mapq") or "").isdigit()
                     and int(x["mapq"]) >= a.min_mapq]
            cov = max((int(x["cov_cluster"]) for x in clean
                       if (x.get("cov_cluster") or "").isdigit()), default=0)
            low = [x for x in rs if x not in clean]
            multi_note = (f"MAPQ<{a.min_mapq} の record {len(low)}/{len(rs)}"
                          if low else "-")

            sv, split_note, nearest = [], [], None
            for x in clean:
                k = x["kind"]
                if k in ("NONE", "", "-"):
                    continue
                try:
                    d, sz = int(x["dist"]), abs(int(x["size"]))
                except ValueError:
                    continue
                if sz < a.min_size:
                    continue
                pos = int(x["pos"])
                tag = f"{k}:{sz}@{x['pos']}(d{d:+},rank{x['rank']})"
                # every event on a singly-placed path is trusted now; the multi-mapping
                # test happened at the path level
                trusted = True
                if nearest is None or abs(d) < abs(nearest[0]):
                    nearest = (d, k, sz)
                # a deletion whose own interval swallows the cluster needs no distance
                # test: that is why cov_cluster came back 0
                swallows = (k in ("DEL", "SPLIT_DEL")
                            and min(hi, pos + sz) - max(lo, pos) > 0)
                if swallows:
                    tag += "[cluster 内包]"
                elif abs(d) > a.max_dist:
                    continue
                if trusted:
                    sv.append(tag)
                else:
                    split_note.append(f"{tag}[q_gap={x['ev_q_gap']}]")

            # best path by agreement with the caller, then by raw substitution count.
            # Multi-mapped paths do not get a vote: their substitutions are whatever the
            # wrong repeat unit happened to differ by.
            best = (None, -1, -1, {}, 0)
            for x in clean:
                paf = f"{a.paths_dir}/{s}/{cid}/{x['path']}.paf"
                sub = path_subs(paf, contig, lo, hi, a.min_mapq)
                m = sum(1 for p in sub if p in called[cid])
                ma = sum(1 for p, b in sub.items() if called[cid].get(p) == b)
                key = (m, len(sub))
                if key > (best[1], best[2]):
                    best = (x, m, len(sub), sub, ma)
            bx, n_match, n_sub, _, n_alt = best

            if sv:
                cat = "1_SV_NEAR"
            elif not clean or cov == 0:
                cat = "0_UNCOVERED"
            elif n_sub == 0:
                cat = "2_NO_SV_NO_SNV"
            else:
                cat = "3_NO_SV_SNV"

            res.append(dict(
                cluster_id=cid, category=cat, contig=contig, start=lo, end=hi,
                span=hi - lo, n_SNV_called=n_snv, median_VAF=vaf, rmsk_type=rmsk,
                n_path=rs[0]["n_path"], cov_cluster_max=cov,
                best_path=bx["path"] if bx else "-",
                best_rank=bx["rank"] if bx else "-",
                best_is_hifiasm_ctg=bx["is_hifiasm_ctg"] if bx else "-",
                n_subs_path=n_sub, n_match_pos=n_match, n_match_alt=n_alt,
                match_frac=f"{n_match / n_snv:.3f}" if n_snv else "-",
                nearest_ev_dist=nearest[0] if nearest else "-",
                nearest_ev=f"{nearest[1]}:{nearest[2]}" if nearest else "-",
                sv=";".join(sv) or "-", split_note=";".join(split_note) or "-",
                low_mapq=multi_note,
                q_overlap_max=f"{max(frac.values()):.3f}" if frac else "-"))

        if not res:  # no cluster: a header-only table, so the next step still runs
            with open(f"{a.out}/{s}.triage.tsv", "w") as fh:
                fh.write("cluster_id\tcategory\n")
            sys.stderr.write(f"[{s}] 0 clusters\n")
            continue
        cols = list(res[0].keys())
        with open(f"{a.out}/{s}.triage.tsv", "w") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(res)

        c = collections.Counter(r["category"] for r in res)
        sys.stderr.write(f"[{s}] {len(res)} clusters\n")
        for k in sorted(c):
            sys.stderr.write(f"    {k:<16} {c[k]:>4}  ({100 * c[k] / len(res):.0f} %)\n")


if __name__ == "__main__":
    main()
