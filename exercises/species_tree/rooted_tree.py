#!/usr/bin/env python3
"""Root a tree on an outgroup with ete4 and draw it as text (support values at the internal nodes).

Usage:
    python3 rooted_tree.py gene1.faa.aln.treefile                      # outgroup: Species_E_Outgroup
    python3 rooted_tree.py astral_tree.nw --outgroup Species_E_Outgroup
    python3 rooted_tree.py supermatrix.faa.treefile --dist             # also branch lengths
"""
import argparse
import os
import sys

from ete4 import Tree

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orthology_trees'))
from view_tree import show  # noqa: E402  (ASCII drawing of Exercise 2)

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('tree', help='Newick file')
ap.add_argument('--outgroup', default='Species_E_Outgroup', help='leaf name used as outgroup')
ap.add_argument('--dist', action='store_true', help='show branch lengths')
args = ap.parse_args()

t = Tree(open(args.tree))
leaves = {leaf.name: leaf for leaf in t.leaves()}
if args.outgroup not in leaves:
    sys.exit('ERROR: no leaf called %s (leaves: %s)' % (args.outgroup, ', '.join(sorted(leaves))))
t.set_outgroup(leaves[args.outgroup])
show(t, dist=args.dist)
