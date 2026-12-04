#!/usr/bin/env python3
"""Compare the ligand pocket of a PDB hit with the equivalent residues of the query.

Uses the residue-to-residue alignment of TM-align. For every ligand of the hit it lists
the residues that touch it (contact shell) and the residues around it (pocket shell),
the query residue aligned to each one, and whether they are identical or similar. With
the superposed query it also checks whether the ligand, placed in the query, clashes
with query atoms.

  TMalign query_LBD.pdb hit.pdb -m tm_matrix.txt > tmalign.txt
  python3 apply_matrix.py tm_matrix.txt query_LBD.pdb > query_LBD_superposed.pdb
  python3 pocket_compare.py tmalign.txt query_LBD_superposed.pdb hit.pdb
  python3 pocket_compare.py tmalign.txt query_LBD_superposed.pdb hit.pdb --ligand FAD

The query must be structure 1 and the hit structure 2 in the TMalign command.
Python 3 standard library only (Python >= 3.6).
"""
import argparse
import math
import sys
from collections import OrderedDict

THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
             "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
             "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
# Clustal "strong" groups: substitutions between residues of one group are conservative
SIMILAR = ["STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW"]
SKIP_HET = {"HOH", "WAT", "DOD"}


def similar(a, b):
    return a != b and any(a in g and b in g for g in SIMILAR)


def read_pdb(path):
    """Protein residues (OrderedDict key -> (name, [atom coords])) and ligands."""
    residues, ligands = OrderedDict(), OrderedDict()
    with open(path) as fh:
        for l in fh:
            if l.startswith("ENDMDL"):
                break
            if not l.startswith(("ATOM", "HETATM")) or l[16] not in " A":
                continue
            resn, chain, key = l[17:20].strip(), l[21], (l[21], int(l[22:26]), l[26].strip())
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            heavy = l[76:78].strip() != "H" and not l[12:16].strip().startswith("H")
            if l.startswith("ATOM"):
                residues.setdefault(key, [resn, [], False])
                if heavy:
                    residues[key][1].append(xyz)
                if l[12:16] == " CA ":
                    residues[key][2] = True
            elif resn not in SKIP_HET and heavy:
                ligands.setdefault((resn,) + key, []).append(xyz)
    # TM-align reads the residues that have a CA atom, in file order
    return OrderedDict((k, (v[0], v[1])) for k, v in residues.items() if v[2]), ligands


def read_tmalign(path):
    """Aligned sequences of TM-align (structure 1, structure 2) and the score lines."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    scores = [l for l in lines if l.startswith(("Aligned length", "TM-score="))]
    for i, l in enumerate(lines):
        if l.startswith('(":" denotes'):
            return lines[i + 1], lines[i + 3], scores
    sys.exit(f"no alignment found in {path}: is it the output of TMalign?")


def dist(a, b):  # math.dist only exists from Python 3.8
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def min_dist(atoms1, atoms2):
    return min(dist(a, b) for a in atoms1 for b in atoms2)


def label(key, resn):
    chain, num, icode = key
    return f"{THREE2ONE.get(resn, 'X')}{num}{icode}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tmalign", help="output of: TMalign query.pdb hit.pdb")
    p.add_argument("query", help="query PDB, superposed on the hit (apply_matrix.py)")
    p.add_argument("hit", help="hit PDB, with its ligands (HETATM)")
    p.add_argument("--ligand", help="three-letter code of the ligand to analyse (default: all)")
    p.add_argument("--contact", type=float, default=4.0, help="contact shell in A (default 4.0)")
    p.add_argument("--pocket", type=float, default=6.0, help="pocket shell in A (default 6.0)")
    p.add_argument("--clash", type=float, default=2.5, help="query-ligand clash distance in A (default 2.5)")
    a = p.parse_args()

    q_res, _ = read_pdb(a.query)
    h_res, ligands = read_pdb(a.hit)
    aln_q, aln_h, scores = read_tmalign(a.tmalign)

    # check that TM-align read the same residues as we did
    for name, aln, res in (("query", aln_q, q_res), ("hit", aln_h, h_res)):
        seq = "".join(THREE2ONE.get(v[0], "X") for v in res.values())
        if aln.replace("-", "") != seq:
            sys.exit(f"the {name} residues in the PDB file do not match the TM-align alignment: "
                     "use the same files as in the TMalign command (query first, hit second)")

    # hit residue -> query residue, from the alignment columns
    q_keys, h_keys = list(q_res), list(h_res)
    h2q, iq, ih = {}, 0, 0
    for cq, ch in zip(aln_q, aln_h):
        if cq != "-" and ch != "-":
            h2q[h_keys[ih]] = q_keys[iq]
        iq += cq != "-"
        ih += ch != "-"

    print("TM-align:", *scores, sep="\n  ")
    print()
    if not ligands:
        sys.exit("the hit has no ligand (HETATM other than water)")
    print("Ligands in the hit:", ", ".join(f"{k[0]} {k[1]}{k[2]}" for k in ligands))
    if a.ligand:
        ligands = OrderedDict((k, v) for k, v in ligands.items() if k[0] == a.ligand.upper())
        if not ligands:
            sys.exit(f"ligand {a.ligand} not found in {a.hit}")
    q_atoms = [xyz for _, atoms in q_res.values() for xyz in atoms]

    for (lname, chain, num, icode), latoms in ligands.items():
        print(f"\n=== {lname} {chain}{num}{icode}: {len(latoms)} heavy atoms")
        rows = []
        for hk, (hresn, hatoms) in h_res.items():
            d = min_dist(hatoms, latoms)
            if d > a.pocket:
                continue
            qk = h2q.get(hk)
            if qk is None:
                rows.append((d, label(hk, hresn), "-", None, " "))
                continue
            qresn, qatoms = q_res[qk]
            h1, q1 = THREE2ONE.get(hresn, "X"), THREE2ONE.get(qresn, "X")
            sym = "|" if h1 == q1 else ":" if similar(h1, q1) else " "
            rows.append((d, label(hk, hresn), label(qk, qresn), min_dist(qatoms, latoms), sym))
        if not rows:
            print("  no protein residue of the hit within the pocket shell")
            continue
        print(f"  hit residue  d(hit-lig)  query residue  d(query-lig)   (| identical, : similar)")
        for d, hl, ql, dq, sym in sorted(rows):
            shell = "contact" if d <= a.contact else "pocket"
            dqs = f"{dq:6.1f}" if dq is not None else "     -"
            print(f"  {hl:<10} {d:6.1f} A     {sym} {ql:<12} {dqs} A    {shell}")

        for shell, cut in (("contact", a.contact), ("pocket", a.pocket)):
            sel = [r for r in rows if r[0] <= cut]
            n, aligned = len(sel), [r for r in sel if r[2] != "-"]
            ident = sum(r[4] == "|" for r in aligned)
            simil = sum(r[4] in "|:" for r in aligned)
            pct = (lambda k: f"{100 * k / len(aligned):5.1f} %") if aligned else (lambda k: "    -  ")
            print(f"  {shell:<8} residues (<= {cut} A): {n:3d}, aligned {len(aligned):3d}, "
                  f"identical {ident:3d} ({pct(ident)}), identical+similar {simil:3d} ({pct(simil)})")

        clashes = sorted({label(k, v[0]) for k, v in q_res.items()
                          if any(dist(x, y) < a.clash for x in v[1] for y in latoms)},
                         key=lambda s: int("".join(c for c in s[1:] if c.isdigit())))
        print(f"  query residues with atoms < {a.clash} A from the ligand (clashes): "
              f"{len(clashes)}{': ' + ' '.join(clashes) if clashes else ''}")


if __name__ == "__main__":
    main()
