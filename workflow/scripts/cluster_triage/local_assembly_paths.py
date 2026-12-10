"""All reads over each SNV cluster -> hifiasm -> every candidate path -> place -> events.

For each cluster in the input table: collect the tumour reads within --pad of it, assemble
them with hifiasm, enumerate the maximal simple paths through `asm.bp.r_utg.gfa`, stitch
each into a sequence, and place them all on the reference contig in one minimap2 call.
Each placement is then read for indels in the CIGAR, for events that span two alignment
records (deletion, duplication, inversion, translocation), for soft-clipped ends, and for
substitutions inside the cluster interval.

Paths are folded against their own reverse complement, dropped when they are a contiguous
sub-path of a longer one, and deduplicated by sequence. They are ranked by the reads on
them (hifiasm's own bubble-popping criterion), so rank 1 is the contig hifiasm would have
returned - flagged as `is_hifiasm_ctg` - and rank 2 is the best-supported alternative.
--top limits how many are reported; --top-per-allele keeps the best path through each
distinct combination of the unitigs that actually cover the cluster.

Output
  <sample>.paths.tsv   one row per (cluster, path, alignment record, event)
  <sample>.events.tsv  one row per distinct event, with the paths that show it
  <outdir>/<cluster>/  paths.fa, paths.paf, per-path PAFs for the dot plots
"""

import argparse
import collections
import csv
import os
import re
import subprocess
import sys

import pysam

CIGAR = re.compile(r"(\d+)([MIDNSHPX=])")
CS = re.compile(r":[0-9]+|\*[acgtn][acgtn]|\+[acgtn]+|-[acgtn]+")
RCT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(RCT)[::-1]


def run(cmd, out=None):
    with open(out, "w") if out else open(os.devnull, "w") as fh:
        return subprocess.run(cmd, stdout=fh, stderr=subprocess.DEVNULL).returncode


def collect_reads(bam, contig, lo, hi, path):
    """Primaries, plus reads here only as a supplementary - their primary sits on the far
    side of whatever junction brought them here."""
    seen, pend = {}, {}
    for r in bam.fetch(contig, lo, hi):
        if r.is_unmapped or r.is_secondary or not r.query_sequence:
            continue
        if r.is_supplementary:
            pend.setdefault(r.query_name, r.query_sequence)
        elif r.query_name not in seen:
            seen[r.query_name] = r.query_sequence
    for n, q in pend.items():
        seen.setdefault(n, q)
    with open(path, "w") as fh:
        for n, q in seen.items():
            fh.write(f">{n}\n{q}\n")
    return len(seen)


def parse_gfa(path):
    seq, link, nread = {}, {}, collections.Counter()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            seq[f[1]] = f[2]
        elif f[0] == "L":
            link[(f[1], f[2], f[3], f[4])] = int(f[5].rstrip("M"))
        elif f[0] == "A":
            nread[f[1]] += 1
    return seq, link, nread


def enumerate_paths(seq, link, max_seg, cap):
    """Maximal simple oriented paths, folded and de-duplicated.

    Every walk that cannot be extended forward is kept, then anything that is a
    contiguous sub-path of a longer walk is dropped - that is what makes "maximal" true
    for paths that started in the middle of the graph. A path and its reverse complement
    describe the same sequence, so only one of the pair is kept.
    """
    nxt = collections.defaultdict(list)
    for a, sa, b, sb in link:
        nxt[(a, sa)].append((b, sb))
    starts = set(nxt) | {(b, sb) for _, _, b, sb in link}
    if not starts:
        starts = {(n, "+") for n in seq}
    out = []
    hit_cap = [False]

    def walk(path, used):
        if len(out) >= cap:
            hit_cap[0] = True
            return
        ext = [nb for nb in nxt.get(path[-1], []) if nb[0] not in used]
        if not ext or len(path) >= max_seg:
            out.append(tuple(path))
            return
        for nb in ext:
            path.append(nb)
            used.add(nb[0])
            walk(path, used)
            path.pop()
            used.discard(nb[0])

    for s in sorted(starts):
        walk([s], {s[0]})

    def flip(p):
        return tuple((n, "+" if t == "-" else "-") for n, t in reversed(p))

    canon = {min(p, flip(p)) for p in out}
    # canon is a set, so every sort below needs the path itself as the last key: without
    # it, ties come out in set-iteration order, which is not stable across processes
    def order(p):
        return (-len(p), p)

    # drop contiguous sub-paths of a longer path (in either orientation)
    keep = []
    for p in sorted(canon, key=order):
        s_ = " ".join(x + y for x, y in p)
        f_ = " ".join(x + y for x, y in flip(p))
        if any(s_ in q or f_ in q for q in keep):
            continue
        keep.append(s_)
    sel = []
    for p in sorted(canon, key=order):
        s_ = " ".join(x + y for x, y in p)
        if s_ in keep:
            sel.append(p)
    return sel, hit_cap[0]


def build(path, seq, link):
    out = seq[path[0][0]] if path[0][1] == "+" else rc(seq[path[0][0]])
    for i in range(1, len(path)):
        (a, sa), (b, sb) = path[i - 1], path[i]
        ov = link.get((a, sa, b, sb))
        if ov is None:
            return None
        s = seq[b] if sb == "+" else rc(seq[b])
        out += s[ov:]
    return out


def records(paf, contig, cs, ce, min_indel):
    """path -> [record], each with its query and target span and its CIGAR indels.

    Records on other contigs are kept too: a path placed partly elsewhere is a
    translocation, and dropping those rows would hide it.
    """
    out = collections.defaultdict(list)
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), "")
        t = int(f[7])
        ev = []
        for n, op in CIGAR.findall(cg):
            n = int(n)
            if op in "M=X":
                t += n
            elif op == "D":
                if n >= min_indel:
                    ev.append((t, "DEL", n))
                t += n
            elif op == "I" and n >= min_indel:
                ev.append((t, "INS", n))
        tag = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
        t = int(f[7])
        ns = cov = 0
        if f[5] != contig:
            tag = ""
        for op in CS.findall(tag):
            if op[0] == ":":
                l = int(op[1:])
                cov += max(0, min(t + l, ce) - max(t, cs))
                t += l
            elif op[0] == "*":
                if cs <= t < ce:
                    ns += 1
                    cov += 1
                t += 1
            elif op[0] == "-":
                t += len(op) - 1
        if f[5] != contig:
            ev = []
        out[f[0]].append(dict(qs=int(f[2]), qe=int(f[3]), qlen=int(f[1]), strand=f[4],
                              tname=f[5], ts=int(f[7]), te=int(f[8]), mapq=int(f[11]),
                              ev=ev, ns=ns, cov=cov))
    return out


def split_events(recs, contig, min_jump, min_clip):
    """Events a single CIGAR cannot hold, from a path placed in more than one record.

    Records are sorted by query start and each consecutive pair compared: a target jump
    forward of at least min_jump is a deletion, backward is a duplication, a strand change
    is an inversion, and a record on another contig is a translocation. A single-record
    path with an unaligned end of at least min_clip gives a clip.

    Both breakpoints of each event are returned, and so is the pair's query gap.
    """
    out = []
    v = sorted(recs, key=lambda r: (r["qs"], r["qe"]))
    for x, y in zip(v, v[1:]):
        qgap = y["qs"] - x["qe"]
        mq = min(x["mapq"], y["mapq"])
        if x["tname"] != contig or y["tname"] != contig:
            out.append((x["te"], "TRA", 0, qgap, mq, x, y["ts"]))
            continue
        if x["strand"] != y["strand"]:
            out.append((x["te"], "INV", abs(y["ts"] - x["te"]), qgap, mq, x, y["ts"]))
            continue
        gap = y["ts"] - x["te"]
        if gap >= min_jump:
            out.append((x["te"], "SPLIT_DEL", gap, qgap, mq, x, y["ts"]))
        elif gap <= -min_jump:
            out.append((y["ts"], "SPLIT_DUP", -gap, qgap, mq, x, x["te"]))
    if len(v) == 1:
        r = v[0]
        if r["tname"] == contig:
            if r["qs"] >= min_clip:
                out.append((r["ts"], "CLIP", r["qs"], 0, r["mapq"], r, r["ts"]))
            if r["qlen"] - r["qe"] >= min_clip:
                out.append((r["te"], "CLIP", r["qlen"] - r["qe"], 0, r["mapq"], r, r["te"]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("clusters")
    ap.add_argument("--tumour-bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--reference2", nargs="*", default=[])
    ap.add_argument("--reference-fai", default=None,
                    help="index of --reference, when it cannot sit next to the FASTA")
    ap.add_argument("--reference2-fai", nargs="*", default=[],
                    help="indexes of --reference2, in the same order")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--hifiasm", default="hifiasm")
    ap.add_argument("--hifiasm-opts", default="-l0 -f0")
    ap.add_argument("--reuse-asm", action="store_true",
                    help="reuse reads.fa and asm.bp.*.gfa already in <outdir>/<cluster> "
                         "instead of re-running hifiasm. For comparing placement options "
                         "on one assembly")
    ap.add_argument("--minimap2", default="mm2-ivh",
                    help="mm2-ivh (https://github.com/ocxtal/mm2-ivh); plain minimap2 "
                         "also runs, without the inverted-duplication handling")
    ap.add_argument("--place-opts", default="-k19 -w10 -U50,500 -g10k -A1 -B19 "
                                            "-O10,26 -E2,1 -s200 -z200 -N50 "
                                            "--min-occ-floor=100")
    ap.add_argument("--wing", type=int, default=5)
    ap.add_argument("--ivh-span", type=int, default=20000)
    ap.add_argument("--pad", type=int, default=50000)
    ap.add_argument("--min-indel", type=int, default=100)
    ap.add_argument("--min-jump", type=int, default=1000,
                    help="target jump between two records of one path that counts as a "
                         "split event [1000]")
    ap.add_argument("--min-clip", type=int, default=1000,
                    help="unaligned end of a single-record path that counts as a clip "
                         "[1000]")
    ap.add_argument("--max-seg", type=int, default=16, help="enumeration safety cap")
    ap.add_argument("--path-cap", type=int, default=20000)
    ap.add_argument("--pos-tol", type=int, default=500,
                    help="two events are one event if positions differ by less than this "
                         "and sizes by less than 20 %%")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--workdir",
                    help="scratch for the extracted reference contigs and the hifiasm "
                         "run; safe to delete afterwards. Not /tmp - the cached contigs "
                         "run to tens of GB [<outdir>/_work]")
    ap.add_argument("--top", type=int, default=0,
                    help="keep only the N best-supported paths; 0 keeps all [0]")
    ap.add_argument("--top-per-allele", action="store_true",
                    help="keep the best path through each distinct combination of the "
                         "unitigs that span the cluster, before --top")
    ap.add_argument("--events-out")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    bam = pysam.AlignmentFile(a.tumour_bam)
    fai2 = a.reference2_fai + [None] * (len(a.reference2) - len(a.reference2_fai))
    fas = ([pysam.FastaFile(a.reference, filepath_index=a.reference_fai)]
           + [pysam.FastaFile(x, filepath_index=i) for x, i in zip(a.reference2, fai2)])
    rows = list(csv.DictReader(open(a.clusters), delimiter="\t"))

    print("cluster_id\tn_read\tn_seg\tn_link\tn_path\trank\tpath\tis_hifiasm_ctg\t"
          "reads_on_path\tallele\tsegments\tpath_len\trec\tq_span\tstrand\tplaced\t"
          "mapq\tq_gap_prev\tt_gap_prev\tsubs_cluster\tcov_cluster\tkind\tpos\tsize\t"
          "dist\tev_q_gap")
    ev_all = collections.defaultdict(lambda: collections.defaultdict(set))
    tmp = a.workdir or os.path.join(a.outdir, "_work")
    refdir = os.path.join(tmp, "ref")
    os.makedirs(refdir, exist_ok=True)
    refcache = {}
    for c in rows:
        cid = c.get("cluster_id") or "-"
        if a.only and cid not in a.only:
            continue
        contig, cs, ce = c["contig"], int(c["start"]), int(c["end"])
        fa = next((f for f in fas if contig in f.references), None)
        if fa is None:
            continue
        lo = max(0, cs - a.pad)
        hi = min(fa.get_reference_length(contig), ce + a.pad)
        d = os.path.join(a.outdir, cid)
        os.makedirs(d, exist_ok=True)
        rf = os.path.join(d, "reads.fa")
        cached = os.path.join(d, "asm.bp.r_utg.gfa")
        if a.reuse_asm and os.path.exists(cached) and os.path.exists(rf):
            # Placement-only run: the reads and the graph are whatever the previous run
            # left in <outdir>/<cluster>, so a different aligner or preset can be compared
            # on the same assembly without paying for hifiasm again.
            nr = sum(1 for line in open(rf) if line.startswith(">"))
            rutg, pctg = cached, os.path.join(d, "asm.bp.p_ctg.gfa")
        else:
            nr = collect_reads(bam, contig, lo, hi, rf)
            if nr < 20:
                print(f"{cid}\t{nr}" + "\t-" * 19 + "\ttoo_few_reads\t-\t-\t-\t-")
                continue
            for f in os.listdir(tmp):
                if f.startswith("asm."):
                    os.remove(os.path.join(tmp, f))
            pre = os.path.join(tmp, "asm")
            if run([a.hifiasm, "-o", pre, "-t", str(a.threads)]
                   + a.hifiasm_opts.split() + [rf]) != 0:
                print(f"{cid}\t{nr}" + "\t-" * 19 + "\thifiasm_failed\t-\t-\t-\t-")
                continue
            rutg, pctg = pre + ".bp.r_utg.gfa", pre + ".bp.p_ctg.gfa"
            if not os.path.exists(rutg):
                continue
            for src in (rutg, pctg):
                if os.path.exists(src):
                    open(os.path.join(d, os.path.basename(src)), "w").write(
                        open(src).read())
        seq, link, nread = parse_gfa(rutg)
        pseq, _, _ = (parse_gfa(pctg) if os.path.exists(pctg)
                      else ({}, {}, collections.Counter()))
        ps, capped = enumerate_paths(seq, link, a.max_seg, a.path_cap)
        if capped:
            sys.stderr.write(f"[allpaths] {cid}: enumeration hit the cap\n")
        built, seen_seq = [], {}
        for p in ps:
            s = build(p, seq, link)
            if s is None or s in seen_seq:
                continue
            seen_seq[s] = 1
            built.append((p, s))
        if not built:                       # a graph with no link: each unitig is a path
            built = [(((n, "+"),), s) for n, s in seq.items()]
        n_enum = len(built)          # before --top / --top-per-allele trim
        # hifiasm's own ordering: reads on the path first, then length. The path itself
        # breaks the remaining ties so the same input always gives the same rank 2: at
        # C0040 two paths carry the same 2,244 bp insertion with identical read counts
        # and lengths, and they report it 940 bp apart.
        built.sort(key=lambda x: (-sum(nread[u] for u, _ in x[0]), -len(x[1]), x[0]))
        all_built = list(built)
        if contig not in refcache:
            rp = os.path.join(refdir, contig + ".fa")
            if not os.path.exists(rp) or os.path.getsize(rp) == 0:
                sq = fa.fetch(contig)
                with open(rp, "w") as fh:
                    fh.write(f">{contig}\n")
                    for i in range(0, len(sq), 80):
                        fh.write(sq[i:i + 80] + "\n")
                del sq
            refcache[contig] = rp
        place = [a.minimap2, "-t", str(a.threads), "-c", "--cs"] + a.place_opts.split()
        if "mm2-ivh" in os.path.basename(a.minimap2):
            place += [f"--wing={a.wing}", f"--max-ivh-span={a.ivh_span}",
                      "--rep-flt-span=1000", "--max-rep=24"]

        # which unitigs actually span the cluster - the ones the choice is between
        uf = os.path.join(d, "unitigs.fa")
        with open(uf, "w") as fh:
            for n, sq in seq.items():
                fh.write(f">{n}\n{sq}\n")
        upaf = os.path.join(d, "unitigs.paf")
        run(place + [refcache[contig], uf], out=upaf)
        covers = set()
        best_span = {}
        for line in open(upaf):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or f[5] != contig:
                continue
            ts, te = int(f[7]), int(f[8])
            cur = best_span.get(f[0])
            if cur is None or (te - ts) > (cur[1] - cur[0]):
                best_span[f[0]] = (ts, te)
        for u, (ts, te) in best_span.items():
            if ts <= cs and te >= ce:
                covers.add(u)

        # allele = the combination of cluster-spanning unitigs the path uses
        def allele_of(p):
            return tuple(u for u, _ in p if u in covers)

        # hifiasm's own contig always stays, whatever the trimming would do. At C0041
        # every path shares one allele, so --top-per-allele kept a single path and it was
        # not the contig hifiasm returns - which leaves nothing to compare the alternative
        # against, and rank 1 is not always hifiasm's choice (129 of 135 clusters).
        def is_ctg_of(sq):
            return any(sq == t for t in pseq.values())

        if a.top_per_allele:
            keep, seen_a = [], set()
            for p, sq in built:
                k = allele_of(p)
                if k in seen_a:
                    continue
                seen_a.add(k)
                keep.append((p, sq))
            built = keep
        if a.top:
            built = built[:a.top]
        if not any(is_ctg_of(sq) for _, sq in built):
            extra = next(((p, sq) for p, sq in all_built if is_ctg_of(sq)), None)
            if extra is not None:
                built.append(extra)

        pf = os.path.join(d, "paths.fa")
        with open(pf, "w") as fh:
            for i, (p, sq) in enumerate(built, 1):
                fh.write(f">path{i:02d}\n{sq}\n")
        paf = os.path.join(d, "paths.paf")
        run(place + [refcache[contig], pf], out=paf)
        recs = records(paf, contig, cs, ce, a.min_indel)
        # one PAF per path, so each can be drawn on its own
        lines = collections.defaultdict(list)
        for line in open(paf):
            lines[line.split("\t")[0]].append(line)
        for name, ls in lines.items():
            with open(os.path.join(d, f"{name}.paf"), "w") as fh:
                fh.writelines(ls)

        def dist_of(pos):
            return 0 if cs <= pos <= ce else (pos - ce if pos > ce else pos - cs)

        for i, (p, s) in enumerate(built, 1):
            name = f"path{i:02d}"
            is_ctg = any(s == t for t in pseq.values())
            segs = ">".join(x + y for x, y in p)
            base = (f"{cid}\t{nr}\t{len(seq)}\t{len(link)}\t{n_enum}\t{i}\t{name}\t"
                    f"{is_ctg}\t{sum(nread[u] for u, _ in p)}\t"
                    f"{'+'.join(allele_of(p)) or '-'}\t{segs}\t{len(s)}")
            if name not in recs:
                print(base + "\t-\t-\t-\tnot_placed\t-\t-\t-\t-\t-\t"
                              "not_placed\t-\t-\t-\t-")
                continue
            rs = sorted(recs[name], key=lambda r: (r["qs"], r["qe"]))
            splits = split_events(rs, contig, a.min_jump, a.min_clip)
            prev = None
            for k, r in enumerate(rs, 1):
                qgap = "-" if prev is None else f"{r['qs'] - prev['qe']:+d}"
                tgap = ("-" if prev is None or prev["tname"] != r["tname"]
                        else f"{r['ts'] - prev['te']:+d}")
                b2 = (f"{base}\t{k}/{len(rs)}\t{r['qs']}-{r['qe']}\t{r['strand']}\t"
                      f"{r['tname']}:{r['ts']}-{r['te']}\t{r['mapq']}\t{qgap}\t{tgap}\t"
                      f"{r['ns']}\t{r['cov']}")
                mine = [x for x in splits if x[5] is r]

                if not r["ev"] and not mine:
                    print(b2 + "\tNONE\t-\t-\t-\t-")
                for pos, kind, size in r["ev"]:
                    print(f"{b2}\t{kind}\t{pos}\t{size}\t{dist_of(pos)}\t-")
                    ev_all[cid][(kind, pos, size)].add(name)
                for pos, kind, size, ev_qgap, _mq, _r, pos2 in mine:
                    # the nearer of the two breakpoints is the one that matters
                    dd = min((dist_of(pos), dist_of(pos2)), key=abs)
                    print(f"{b2}\t{kind}\t{pos}\t{size}\t{dd}\t{ev_qgap:+d}")
                    ev_all[cid][(kind, pos, size)].add(name)
                prev = r
        sys.stdout.flush()

    if a.events_out:
        with open(a.events_out, "w") as fh:
            fh.write("cluster_id\tkind\tpos\tsize\tdist\tn_path\tpaths\n")
            for cid, evs in ev_all.items():
                c = next(x for x in rows if (x.get("cluster_id") or "-") == cid)
                cs, ce = int(c["start"]), int(c["end"])
                merged = []
                for (kind, pos, size), ps_ in sorted(evs.items(),
                                                     key=lambda x: (x[0][1], x[0][2])):
                    hit = None
                    for m in merged:
                        if (m["kind"] == kind and abs(m["pos"] - pos) <= a.pos_tol
                                and abs(m["size"] - size) <= 0.2 * max(m["size"], size)):
                            hit = m
                            break
                    if hit:
                        hit["paths"] |= ps_
                    else:
                        merged.append({"kind": kind, "pos": pos, "size": size,
                                       "paths": set(ps_)})
                for m in merged:
                    p = m["pos"]
                    dist = 0 if cs <= p <= ce else (p - ce if p > ce else p - cs)
                    fh.write(f"{cid}\t{m['kind']}\t{p}\t{m['size']}\t{dist}\t"
                             f"{len(m['paths'])}\t{','.join(sorted(m['paths']))}\n")


if __name__ == "__main__":
    main()
