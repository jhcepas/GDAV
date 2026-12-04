#!/usr/bin/env python3
"""Apply the rotation matrix written by TMalign (-m) to a PDB file.

TMalign gives the matrix that moves structure 1 onto structure 2. Apply it to
structure 1 and open both files together (Mol*, PyMOL, ChimeraX): they are superposed,
and structure 2 keeps its ligands.

  TMalign query_LBD.pdb hit.pdb -m tm_matrix.txt
  python3 apply_matrix.py tm_matrix.txt query_LBD.pdb > query_LBD_superposed.pdb

Python 3 standard library only (Python >= 3.6).
"""
import sys


def read_matrix(path):
    """Rows 'm t u1 u2 u3'; m is 0-2 (current TM-align) or 1-3 (older versions)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) == 5 and f[0] in ("0", "1", "2", "3"):
                try:
                    rows.append([float(x) for x in f[1:]])
                except ValueError:
                    pass
    if len(rows) != 3:
        sys.exit(f"could not read a 3x4 matrix from {path}")
    return [r[0] for r in rows], [r[1:] for r in rows]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    t, u = read_matrix(sys.argv[1])
    with open(sys.argv[2]) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                new = [t[i] + u[i][0] * x + u[i][1] * y + u[i][2] * z for i in range(3)]
                line = f"{line[:30]}{new[0]:8.3f}{new[1]:8.3f}{new[2]:8.3f}{line[54:]}"
            sys.stdout.write(line)


if __name__ == "__main__":
    main()
