#!/usr/bin/env python3
"""
List test/control orthogroup pairs whose input FASTAs share sequences
(same sequence ID, first token of the FASTA header).

Usage: og_sequence_overlap.py <test_fasta_dir> <control_fasta_dir> <out.csv>
  *_fasta_dir  folders with one <OG>.fasta per orthogroup (named *_OG.fasta)

Output columns: Test_OG, Control_OG, Shared_sequences
"""
import glob
import os
import sys


def seq_ids(path):
    with open(path) as f:
        return {line[1:].split()[0] for line in f if line.startswith(">") and line[1:].strip()}


def read_dir(d):
    return {os.path.basename(p)[:-len(".fasta")]: seq_ids(p) for p in sorted(glob.glob(os.path.join(d, "*_OG.fasta")))}


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    test, control = read_dir(sys.argv[1]), read_dir(sys.argv[2])
    rows = []
    for t, t_ids in test.items():
        for c, c_ids in control.items():
            n = len(t_ids & c_ids)
            if n:
                rows.append((t, c, n))
    with open(sys.argv[3], "w") as out:
        out.write("Test_OG,Control_OG,Shared_sequences\n")
        for r in rows:
            out.write(",".join(map(str, r)) + "\n")
    print(f"{len(test)} test and {len(control)} control orthogroups; {len(rows)} pairs share sequences -> {sys.argv[3]}")


if __name__ == "__main__":
    main()
