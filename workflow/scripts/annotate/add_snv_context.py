#!/usr/bin/env python3
"""Add the flanking-base context of each SNV on the assembly, and its strand and
alleles on GRCh38 / T2T-CHM13.

Appended columns (in this order):

  context            5' base, Ref, 3' base on the assembly contig, read in the
                     contig's own orientation (e.g. `ACG` for a C>N at that site).
  <ref>_strand       `forward` / `reverse`: orientation of the assembly contig
                     relative to <ref> at the variant, taken from the chain
                     block that maps it (`reverse`: the contig is
                     reverse-complemented there). Spelled out rather than
                     `+`/`-` so that it cannot be read as the `-` placeholder.
  <ref>_ref          the <ref> genome's own base(s) at the lifted site, read
                     from the <ref> FASTA on its forward strand (as a VCF REF).
                     It equals Ref (reverse-complemented when <ref>_strand is
                     `reverse`) unless the normal carries a germline variant
                     there; `-` when the FASTA lacks the lifted contig.
  <ref>_alt          Alt on the <ref> forward strand (reverse-complemented when
                     <ref>_strand is `reverse`). <ref>_ref == <ref>_alt marks a
                     reversion: the tumour shows the reference base where the
                     normal carries a germline variant.

The trinucleotide for mutational signatures is `context` (the normal's own
sequence); on the <ref> forward strand it is `context`, reverse-complemented
when <ref>_strand is `reverse`.

<ref> is GRCh38 and chm13. Every column is `-` where it cannot be evaluated:
the reference was not configured, coordconv did not report a `Match` for the
site, or no chain block reproduces coordconv's lifted coordinate.

Strand is not in coordconv's output, so the chain is read here. coordconv lifts
the BED End column (the 1-based position of the variant's last base); the block
used is the one containing that position whose query contig and lifted position
both equal coordconv's, so the two never disagree on where the site is. A
multi-base substitution (prep_mut.sh sends every equal-length Ref/Alt pair to
the SNV table) is placed by that same anchor and assumed to lie within the one
block.
"""

import argparse
import bisect
import csv
import sys

import pysam

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def load_chain(path):
    """{t_contig: (sorted t_starts, blocks, longest block)}; block = (t_start, t_end,
    q_contig, q_size, q_strand, q_start), all 0-based half-open, with q_start
    on the q_strand strand (the chain format's convention)."""
    per_contig = {}
    with open(path) as f:
        t_name = None
        for line in f:
            items = line.split()
            if not items:
                t_name = None
                continue
            if items[0] == "chain":
                t_name = items[2]
                t_pos = int(items[5])
                q_name, q_size, q_strand = items[7], int(items[8]), items[9]
                q_pos = int(items[10])
                blocks = per_contig.setdefault(t_name, [])
                continue
            size = int(items[0])
            blocks.append((t_pos, t_pos + size, q_name, q_size, q_strand, q_pos))
            if len(items) == 3:
                t_pos += size + int(items[1])
                q_pos += size + int(items[2])
    out = {}
    for contig, blocks in per_contig.items():
        blocks.sort()
        out[contig] = ([b[0] for b in blocks], blocks,
                       max(b[1] - b[0] for b in blocks))
    return out


def find_strand(chain, contig, pos1, ref_contig, ref_pos1):
    """Strand of the block that maps assembly `contig`:`pos1` to exactly
    `ref_contig`:`ref_pos1` (all 1-based), or None."""
    entry = chain.get(contig)
    if entry is None:
        return None
    starts, blocks, longest = entry
    p = pos1 - 1
    # Blocks of different chains can overlap, so every block starting at or
    # before p is a candidate; none that starts more than `longest` before p can
    # still reach it.
    i = bisect.bisect_right(starts, p) - 1
    while i >= 0 and p - starts[i] < longest:
        t_start, t_end, q_name, q_size, q_strand, q_start = blocks[i]
        if p < t_end and q_name == ref_contig:
            q = q_start + (p - t_start)
            fwd1 = q + 1 if q_strand == "+" else q_size - q
            if fwd1 == ref_pos1:
                return q_strand
        i -= 1
    return None


def fetch(fasta, contig, start0, end0):
    """Uppercase sequence of [start0, end0), padded with N past either end."""
    length = fasta.get_reference_length(contig)
    left = "N" * max(0, -start0)
    right = "N" * max(0, end0 - length)
    seq = fasta.fetch(contig, max(0, start0), min(length, end0)) if start0 < length else ""
    return (left + seq + right).upper()


class Assembly:
    def __init__(self, fastas):
        self.handles = [pysam.FastaFile(fa, filepath_index=fai) for fa, fai in fastas]
        self.owner = {}
        for h in self.handles:
            for name in h.references:
                self.owner[name] = h

    def fetch(self, contig, start0, end0):
        return fetch(self.owner[contig], contig, start0, end0)


def lift_columns(row, ref, chain, fasta):
    """[strand, ref, alt] for one reference."""
    missing = ["-", "-", "-"]
    if chain is None or row.get(f"{ref}_status") != "Match":
        return missing
    ref_contig, ref_pos = row[f"{ref}_contig"], row[f"{ref}_pos"]
    try:
        ref_pos1 = int(ref_pos)
    except ValueError:
        return missing
    strand = find_strand(chain, row["Contig"], int(row["End"]), ref_contig, ref_pos1)
    if strand is None:
        return missing
    strand_label = "forward" if strand == "+" else "reverse"
    allele_alt = row["Alt"]
    n = len(allele_alt)
    if strand == "+":
        allele_start1 = ref_pos1 - (n - 1)
    else:
        allele_alt = revcomp(allele_alt)
        allele_start1 = ref_pos1
    # The chain may lift onto a contig the FASTA lacks (e.g. a subset
    # reference); strand and Alt stand without it.
    if ref_contig in fasta.references:
        genome_ref = fetch(fasta, ref_contig, allele_start1 - 1, allele_start1 - 1 + n)
    else:
        genome_ref = "-"
    return [strand_label, genome_ref, allele_alt]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", "-i", required=True)
    parser.add_argument("--output", "-o", required=True)
    parser.add_argument("--hap1", required=True, help="assembly hap1 FASTA")
    parser.add_argument("--hap1-fai", required=True, help="faidx index of --hap1")
    parser.add_argument("--hap2", required=True, help="assembly hap2 FASTA")
    parser.add_argument("--hap2-fai", required=True, help="faidx index of --hap2")
    parser.add_argument("--grch38-fasta", default="")
    parser.add_argument("--grch38-chain", default="", help="assembly -> GRCh38 chain")
    parser.add_argument("--chm13-fasta", default="")
    parser.add_argument("--chm13-chain", default="", help="assembly -> CHM13 chain")
    args = parser.parse_args()

    assembly = Assembly([(args.hap1, args.hap1_fai), (args.hap2, args.hap2_fai)])
    refs = []
    for ref, fa, chain in (("GRCh38", args.grch38_fasta, args.grch38_chain),
                           ("chm13", args.chm13_fasta, args.chm13_chain)):
        if fa and chain:
            refs.append((ref, load_chain(chain), pysam.FastaFile(fa)))
        else:
            refs.append((ref, None, None))

    new_cols = ["context"]
    for ref, _, _ in refs:
        new_cols += [f"{ref}_strand", f"{ref}_ref", f"{ref}_alt"]

    n_rows = 0
    ref_mismatch = 0
    unresolved = {ref: 0 for ref, _, _ in refs}
    with open(args.input) as hin, open(args.output, "w") as hout:
        reader = csv.DictReader(hin, delimiter="\t")
        print("\t".join(reader.fieldnames + new_cols), file=hout)
        for row in reader:
            n_rows += 1
            start0, end0 = int(row["Start"]), int(row["End"])
            context = assembly.fetch(row["Contig"], start0 - 1, end0 + 1)
            if context[1:-1] != row["Ref"].upper():
                ref_mismatch += 1
            out = [context]
            for ref, chain, fasta in refs:
                cols = lift_columns(row, ref, chain, fasta)
                if chain is not None and row.get(f"{ref}_status") == "Match" and cols[0] == "-":
                    unresolved[ref] += 1
                out += cols
            print("\t".join(list(row.values()) + out), file=hout)

    print(f"[add_snv_context] {n_rows} rows; assembly base != Ref: {ref_mismatch}; "
          + "; ".join(f"{ref} Match rows without a strand: {k}" for ref, k in unresolved.items()),
          file=sys.stderr)
    if ref_mismatch:
        sys.exit(f"{args.input}: {ref_mismatch} rows whose assembly base differs "
                 f"from Ref; the Start/End columns are not where this script "
                 f"expects them")


if __name__ == "__main__":
    main()
