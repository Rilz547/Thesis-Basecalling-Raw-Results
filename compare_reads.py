#!/usr/bin/env python3
"""Read-by-read comparison of each stage's FASTQ against upstream's.

Usage:  python3 compare_reads.py <kept-dir> [baseline-stage] > exactness.csv

<kept-dir> holds the campaign's mode-B FASTQs, named
    output_<fast|hac>_<size>-<dna|rna>-<stage>.fastq
Each file is matched to the baseline file of the same test (default
baseline: upstream). Reads are matched by read ID, and the sequence and
quality string are compared by hash, so memory use stays small.
Progress goes to stderr, the CSV to stdout.
"""
import glob
import hashlib
import os
import re
import sys

NAME = re.compile(r"output_(fast|hac)_([0-9]+k)-(dna|rna)-(.+)\.fastq$")


def digest(text):
    return hashlib.blake2b(text.encode(), digest_size=16).digest()


def read_fastq(path):
    """Return {read_id: (seq_hash, qual_hash)} and the number of duplicate IDs."""
    reads, dupes = {}, 0
    with open(path) as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().rstrip("\n")
            f.readline()
            qual = f.readline().rstrip("\n")
            rid = header[1:].split()[0]
            if rid in reads:
                dupes += 1
            reads[rid] = (digest(seq), digest(qual))
    return reads, dupes


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    kept, base_stage = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "upstream")

    tests = {}
    for path in sorted(glob.glob(os.path.join(os.path.expanduser(kept), "output_*.fastq"))):
        m = NAME.search(os.path.basename(path))
        if m:
            model, size, chem, stage = m.groups()
            tests.setdefault(f"{chem}_{model}_{size}", {})[stage] = path

    print("cell,stage,baseline,n_baseline,n_stage,n_common,seq_identical,seq_and_qual_identical,"
          "pct_seq_identical,pct_seq_and_qual_identical,dupe_ids")
    for cell in sorted(tests):
        stages = tests[cell]
        if base_stage not in stages:
            print(f"[skip] {cell}: no {base_stage} FASTQ", file=sys.stderr)
            continue
        print(f"[{cell}] reading {base_stage}", file=sys.stderr)
        base, base_dupes = read_fastq(stages[base_stage])
        for stage in sorted(s for s in stages if s != base_stage):
            print(f"[{cell}] comparing {stage}", file=sys.stderr)
            test, dupes = read_fastq(stages[stage])
            common = base.keys() & test.keys()
            seq_same = sum(base[r][0] == test[r][0] for r in common)
            both_same = sum(base[r] == test[r] for r in common)
            n = len(base)
            print(f"{cell},{stage},{base_stage},{n},{len(test)},{len(common)},{seq_same},{both_same},"
                  f"{100 * seq_same / n:.3f},{100 * both_same / n:.3f},{base_dupes + dupes}")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
