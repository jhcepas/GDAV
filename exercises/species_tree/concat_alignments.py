#!/usr/bin/env python3
"""Concatenate several multiple sequence alignments (FASTA) into one supermatrix.

Usage:
    python3 concat_alignments.py gene1.faa.aln gene2.faa.aln ... > supermatrix.faa

Sequences are matched by name (the whole header line), so every alignment must use the same species names.
A species missing from one alignment gets gaps ('-') for that gene. The gene boundaries are written to
stderr (useful for partitioned analyses). Python 3 standard library only.
"""
import sys


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].strip()
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {n: ''.join(s) for n, s in seqs.items()}


def main(paths):
    if not paths:
        sys.exit(__doc__)
    alignments = [read_fasta(p) for p in paths]
    species = sorted(set().union(*alignments))
    matrix = {sp: [] for sp in species}
    start = 1
    for path, aln in zip(paths, alignments):
        lengths = {len(s) for s in aln.values()}
        if len(lengths) != 1:
            sys.exit('ERROR: %s is not an alignment (sequences of different lengths)' % path)
        length = lengths.pop()
        for sp in species:
            matrix[sp].append(aln.get(sp, '-' * length))
        sys.stderr.write('%s = %d-%d\n' % (path, start, start + length - 1))
        start += length
    for sp in species:
        print('>' + sp)
        print(''.join(matrix[sp]))


if __name__ == '__main__':
    main(sys.argv[1:])
