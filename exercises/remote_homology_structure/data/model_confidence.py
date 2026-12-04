#!/usr/bin/env python3
"""Read the confidence of a predicted structure (AlphaFold, ColabFold, Boltz, ESMFold) as text.

The model can be PDB or mmCIF. pLDDT is read from the B-factor column of the C-alpha
atoms. PAE is read from a JSON file (AlphaFold DB, ColabFold, AlphaFold3), optional.

  python3 model_confidence.py model.cif                       # pLDDT per window
  python3 model_confidence.py model.cif --pae model_pae.json  # + PAE as a text heat map
  python3 model_confidence.py model.pdb --msa model.a3m --msa-region 190-255   # + MSA depth per residue
  python3 model_confidence.py model.pdb --detail 10-40        # pLDDT residue by residue
  python3 model_confidence.py model.cif --pae model_pae.json --domains 1-228,229-684
  python3 model_confidence.py model.cif --trim 10-205 -o query_LBD.pdb   # always writes PDB
  python3 model_confidence.py esmfold.cif --compare alphafold.cif         # pLDDT of two models side by side

Python 3 standard library only (Python >= 3.6).
"""
import argparse
import json
import math
import shlex
import sys


def read_atoms(path):
    """List of atoms (dicts) of the first model, from a PDB or an mmCIF file."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    if any(l.startswith("_atom_site.") for l in lines):
        return _atoms_cif(lines)
    atoms = []
    for l in lines:
        if l.startswith("ENDMDL"):
            break
        if l.startswith(("ATOM", "HETATM")):
            atoms.append(dict(rec=l[:6].strip(), name=l[12:16].strip(), resn=l[17:20].strip(),
                              chain=l[21], resi=int(l[22:26]), x=float(l[30:38]), y=float(l[38:46]),
                              z=float(l[46:54]), b=float(l[60:66]), elem=l[76:78].strip()))
    return atoms


def _atoms_cif(lines):
    cols, atoms, i = [], [], 0
    while not lines[i].startswith("_atom_site."):
        i += 1
    while lines[i].startswith("_atom_site."):
        cols.append(lines[i].split(".", 1)[1].strip())
        i += 1
    c = {name: k for k, name in enumerate(cols)}

    def get(f, *names):
        for n in names:
            if n in c and f[c[n]] not in ("?", "."):
                return f[c[n]]
        return ""

    for l in lines[i:]:
        if not l.startswith(("ATOM", "HETATM")):
            if l.startswith(("#", "loop_", "_")):
                break
            continue
        f = shlex.split(l) if ('"' in l or "'" in l) else l.split()
        if "pdbx_PDB_model_num" in c and f[c["pdbx_PDB_model_num"]] != "1":
            continue
        atoms.append(dict(rec=f[c["group_PDB"]], name=get(f, "auth_atom_id", "label_atom_id"),
                          resn=get(f, "auth_comp_id", "label_comp_id"),
                          chain=get(f, "auth_asym_id", "label_asym_id")[:1],
                          resi=int(get(f, "auth_seq_id", "label_seq_id")),
                          x=float(f[c["Cartn_x"]]), y=float(f[c["Cartn_y"]]), z=float(f[c["Cartn_z"]]),
                          b=float(get(f, "B_iso_or_equiv") or 0), elem=get(f, "type_symbol")))
    return atoms


def read_plddt(atoms):
    """{residue number: pLDDT} from the CA atoms of the first chain."""
    chain = atoms[0]["chain"] if atoms else None
    plddt = {a["resi"]: a["b"] for a in atoms if a["rec"] == "ATOM" and a["name"] == "CA" and a["chain"] == chain}
    if not plddt:
        sys.exit("no CA atoms found")
    if max(plddt.values()) <= 1.0:  # some ESMFold versions write 0-1
        plddt = {r: v * 100 for r, v in plddt.items()}
    return plddt


def read_pae(path):
    with open(path) as fh:
        data = json.load(fh)
    if isinstance(data, list):  # AlphaFold DB
        data = data[0]
    for key in ("predicted_aligned_error", "pae"):
        if key in data:
            return data[key]
    sys.exit(f"no PAE matrix found in {path} (keys: {', '.join(data)})")


def parse_range(text):
    try:
        a, b = text.split("-")
        a, b = int(a), int(b)
    except ValueError:
        sys.exit(f"'{text}' is not a residue range: write two residue numbers, e.g. --trim 30-150")
    if a > b:
        sys.exit(f"'{text}': the first residue must be smaller than the second")
    return a, b


def confidence_class(v):
    if v > 90:
        return "very high (>90)"
    if v > 70:
        return "high (70-90)"
    if v > 50:
        return "low (50-70)"
    return "very low (<50)"


def window_means(plddt, window):
    """[(start, end, mean pLDDT)] for consecutive windows of residues."""
    res = sorted(plddt)
    out = []
    for start in range(res[0], res[-1] + 1, window):
        vals = [plddt[r] for r in range(start, start + window) if r in plddt]
        if vals:
            out.append((start, min(start + window - 1, res[-1]), sum(vals) / len(vals)))
    return out


BLOCKS = " ▁▂▃▄▅▆▇█"   # 0/8 to 8/8 of a character cell
ASCII = False             # set by --ascii, or when the terminal is not UTF-8


PLDDT_ROWS = list(range(30, 101, 5))                       # row boundaries, 5 pLDDT units
PLDDT_MARKS = {90: "very high", 70: "high", 50: "low"}      # dotted rows (thresholds)
MSA_ROWS = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]   # log scale


def short(v):
    """1000 -> 1k, 10000 -> 10k, 50 -> 50"""
    return f"{v // 1000}k" if v >= 1000 and v % 1000 == 0 else str(v)


def vertical_chart(means, title, rows=PLDDT_ROWS, marks=PLDDT_MARKS, log=False, note=""):
    """Histogram of a value per window: one bar (2 characters wide) per window.

    rows are the boundaries of the rows (ascending); the top cell of a bar is partly filled
    (1/8 steps). Rows whose lower boundary is in marks are dotted where the bar does not reach.
    """
    f = math.log10 if log else (lambda v: v)
    print(title)
    for lo, hi in reversed(list(zip(rows[:-1], rows[1:]))):
        row = ""
        for _, _, m in means:
            fill = min(max((f(max(m, 1e-9)) - f(lo)) / (f(hi) - f(lo)), 0), 1)
            if ASCII:
                cell = "##" if fill >= 0.5 else ("--" if lo in marks else "  ")
            else:
                k = round(fill * 8)
                cell = BLOCKS[k] * 2 if k else ("┄┄" if lo in marks else "  ")
            row += cell
        mark = f"  {marks[lo]}" if lo in marks else ""
        label = f"{short(lo)}-{short(hi)}"           # the range of values this row covers
        print(f"  {label:>9s} {'|' if ASCII else '┤'}{row}{mark}")
    print("            " + ("+" if ASCII else "└") + ("-" if ASCII else "─") * (2 * len(means)))
    labels = ""
    for k, (start, _, _) in enumerate(means):
        if k % 5 == 0:
            labels += f"{start:<10d}"
    print("             " + labels)
    print(f"             residue (each bar = {means[0][1] - means[0][0] + 1} residues; "
          f"left: range of values of each row{note})\n")


def read_msa_depth(path, length):
    """{residue: number of MSA sequences with an amino acid (not a gap) at that position} from an a3m."""
    depth, n, seq = [0] * length, 0, None

    def add(s):
        nonlocal n
        cols = [c for c in s if not c.islower()]       # lowercase = insertions relative to the query
        if len(cols) != length:
            return
        n += 1
        for i, c in enumerate(cols):
            if c != "-":
                depth[i] += 1

    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    add(seq)
                seq = ""
            elif line and not line.startswith("#") and seq is not None:
                seq += line
    if seq:
        add(seq)
    if n == 0:
        sys.exit(f"no sequence of length {length} in {path}: is it the MSA of this protein?")
    return {i + 1: d for i, d in enumerate(depth)}, n


def read_a3m_query(path):
    """First sequence of an a3m file (the query), without insertions."""
    seq, started = "", False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if started:
                    break
                started = True
            elif started and not line.startswith("#"):
                seq += line.strip()
    return "".join(c for c in seq if not c.islower())


def show_msa(path, plddt, region=None, width=66):
    """MSA depth per residue in a region (one bar per residue, log scale, whole blocks).

    A bar reaches the row of the highest number it is equal to or above. If the region has more
    residues than fit in `width` columns, residues are grouped and each bar is their mean.
    """
    length = max(plddt)
    depth, n = read_msa_depth(path, length)
    a, b = region if region else (1, length)
    a, b = max(a, 1), min(b, length)
    step = max(1, -(-(b - a + 1) // width))              # residues per bar (ceil)
    bars = []
    for start in range(a, b + 1, step):
        vals = [depth[r] for r in range(start, min(start + step, b + 1))]
        bars.append((start, sum(vals) / len(vals)))
    fine = [m * 10 ** e for e in range(0, 5) for m in (1, 1.5, 2, 3, 5, 7)]   # 1, 1.5, 2, 3, 5, 7, 10 ...
    lo_v, hi_v = min(m for _, m in bars), max(m for _, m in bars)
    levels = [v for v in fine if lo_v / 2 <= v <= hi_v * 1.2]
    per = "residue" if step == 1 else f"{step} residues"
    print(f"MSA depth, residues {a}-{b} ({n} sequences in the MSA)")
    print(f"  number of sequences with an amino acid at each position; one bar = {per}")
    full, empty = ("#", " ") if ASCII else ("█", " ")
    for lv in reversed(levels):
        row = "".join(full if m >= lv else empty for _, m in bars)
        print(f"  {lv:6g} {'|' if ASCII else '┤'}{row}")
    print("         " + ("+" if ASCII else "└") + ("-" if ASCII else "─") * len(bars))
    labels = ""
    for k, (start, _) in enumerate(bars):
        if k % 10 == 0:
            labels += f"{start:<10d}"
    print("          " + labels)
    if step == 1:
        query = read_a3m_query(path)
        print("          " + query[a - 1:b] + "   <- sequence")
    print("          residue (log scale: a bar reaches the highest value it is >= to)")
    vals = [m for _, m in bars]
    print(f"  in this region: min {min(vals):.0f}, max {max(vals):.0f} sequences\n")


def show_plddt(plddt, window):
    res = sorted(plddt)
    print(f"pLDDT: {len(res)} residues ({res[0]}-{res[-1]}), mean {sum(plddt.values()) / len(res):.1f}\n")
    vertical_chart(window_means(plddt, window), f"Mean pLDDT per window of {window} residues",
                   note="; dotted rows = thresholds 90 / 70 / 50")

    # segments on a 5-residue running mean, cut where it crosses 70 or 50 (confident / low / very
    # low); segments shorter than 5 residues are joined to the previous one; each segment is then
    # labelled by the mean pLDDT of its own residues
    def band(v):
        return 2 if v >= 70 else 1 if v >= 50 else 0

    half = 2
    smooth = {}
    for r in res:
        vals = [plddt[k] for k in range(r - half, r + half + 1) if k in plddt]
        smooth[r] = sum(vals) / len(vals)
    segs = []
    for r in res:
        b = band(smooth[r])
        if segs and segs[-1][2] == b:
            segs[-1][1] = r
        else:
            segs.append([r, r, b])
    merged = []
    for seg in segs:
        if merged and (seg[1] - seg[0] + 1 < 5 or merged[-1][2] == seg[2]):
            merged[-1][1] = seg[1]
        else:
            merged.append(seg)
    print("\nSegments (cut where the 5-residue mean crosses 70 or 50; edges are approximate,")
    print("use --detail START-END to see every residue)")
    for a, b, _ in merged:
        vals = [plddt[r] for r in range(a, b + 1) if r in plddt]
        m = sum(vals) / len(vals)
        print(f"  {a:5d}-{b:<5d} mean {m:5.1f}  {confidence_class(m)}")
    print()


def show_detail(plddt, rng):
    """pLDDT residue by residue in a range, with a small bar."""
    a, b = rng
    print(f"pLDDT residue by residue, {a}-{b} (each # = 5 pLDDT units)")
    for r in range(a, b + 1):
        if r in plddt:
            v = plddt[r]
            print(f"  {r:5d} {v:5.1f} {'#' * round(v / 5):<20s} {confidence_class(v)}")
    print()


PAE_LEVELS = [(5, "██", "##"), (10, "▓▓", "%%"), (15, "▒▒", "++"), (20, "░░", ".."), (999, "  ", "  ")]


def show_pae(pae, window, domains):
    """PAE as a shaded square map: darker = lower expected error. 2 characters per block (square)."""
    n = len(pae)
    blocks = list(range(0, n, window))
    rngs = [parse_range(d) for d in domains.split(",")] if domains else []
    letters = "ABCDEFGH"

    def covers(k, b0):
        """Mark the block (residues b0+1 .. b0+window) for range k if at least half of the block is in
        the range, or if the whole range lies inside this block (so short ranges stay visible)."""
        a, b = rngs[k]
        lo, hi = b0 + 1, min(b0 + window, n)
        inside = max(0, min(b, hi) - max(a, lo) + 1)
        return inside >= (hi - lo + 1) / 2 or (lo <= a and b <= hi)

    def side(b0):  # one character per range for the left margin: its letter, or blank
        return "".join(letters[k] if covers(k, b0) else " " for k in range(len(rngs)))

    def cell(v):
        for limit, uni, asc in PAE_LEVELS:
            if v < limit:
                return asc if ASCII else uni

    print(f"PAE: {n} x {n} residues, mean per block of {window} x {window} residues")
    print("  rows = residue the model is aligned on, columns = residue whose error is measured")
    legend = "   ".join(f"{(asc if ASCII else uni)} {lo}-{hi} A" if hi < 999 else f"{'[ ]' if ASCII else '  '} >= {lo} A"
                       for (lo, (hi, uni, asc)) in zip([0, 5, 10, 15, 20], PAE_LEVELS))
    print("  " + legend.replace(" 0-5 A", " < 5 A") + "\n")
    lead = " " * (9 + len(rngs))           # width of the left margin: "  " + 5-digit label + " " + letters + "|"
    print(lead + "".join(f"{b + 1:<10d}" if k % 5 == 0 else "" for k, b in enumerate(blocks)))
    for k in range(len(rngs)):            # one line per range, so overlapping ranges stay visible
        print(lead + "".join(letters[k] * 2 if covers(k, b) else "  " for b in blocks))
    for bi in blocks:
        row = ""
        for bj in blocks:
            vals = [pae[x][y] for x in range(bi, min(bi + window, n)) for y in range(bj, min(bj + window, n))]
            row += cell(sum(vals) / len(vals))
        label = f"{bi + 1:5d}" if (bi // window) % 5 == 0 else "     "
        print(f"  {label} {side(bi)}{'|' if ASCII else '│'}{row}{'|' if ASCII else '│'}")
    if rngs:
        print("  letters = your --domains: " + ", ".join(f"{letters[k]} {a}-{b}" for k, (a, b) in enumerate(rngs)))
    print()
    if domains:
        rngs = [parse_range(d) for d in domains.split(",")]
        print("Mean PAE (A) between regions (row = aligned on, column = scored)")
        print("  " + " " * 12 + "".join(f"{a}-{b}".rjust(12) for a, b in rngs))
        for a1, b1 in rngs:
            line = f"  {f'{a1}-{b1}':<12}"
            for a2, b2 in rngs:
                vals = [pae[i - 1][j - 1] for i in range(a1, b1 + 1) for j in range(a2, b2 + 1)
                        if i <= n and j <= n]
                line += f"{sum(vals) / len(vals):12.1f}"
            print(line)
        print()


def compare_plddt(p1, p2, name1, name2, window):
    """pLDDT of two models of the same protein, window by window."""
    common = set(p1) & set(p2)
    if not common:
        sys.exit("the two models share no residue numbers")
    p1 = {r: v for r, v in p1.items() if r in common}
    p2 = {r: v for r, v in p2.items() if r in common}
    name1, name2 = (n.rsplit(".", 1)[0] for n in (name1, name2))
    m1, m2 = window_means(p1, window), window_means(p2, window)
    note = "; dotted rows = thresholds 90 / 70 / 50"
    vertical_chart(m1, f"{name1}: mean pLDDT {sum(p1.values()) / len(p1):.1f}", note=note)
    vertical_chart(m2, f"{name2}: mean pLDDT {sum(p2.values()) / len(p2):.1f}", note=note)
    w = max(len(name1), len(name2), 8)
    print(f"Mean pLDDT per window of {window} residues")
    print(f"  {'residues':<11} {name1:>{w}} {name2:>{w}}   difference ({name2} - {name1})")
    for (a, b, v1), (_, _, v2) in zip(m1, m2):
        d = v2 - v1
        bar = ("+" * round(d / 2)) if d > 0 else ("-" * round(-d / 2))
        print(f"  {a:5d}-{b:<5d} {v1:{w}.1f} {v2:{w}.1f}   {d:+6.1f} {bar}")
    print("  (each + or - = 2 pLDDT units)\n")


def trim(atoms, start, end, out):
    """Write residues start-end (protein atoms only) as a PDB file."""
    kept = 0
    with open(out, "w") as fo:
        for k, a in enumerate(a for a in atoms if a["rec"] == "ATOM" and start <= a["resi"] <= end):
            name = a["name"] if len(a["name"]) == 4 else " " + a["name"]
            fo.write(f"ATOM  {(k + 1) % 100000:5d} {name:<4s} {a['resn']:>3s} {a['chain']}{a['resi']:4d}    "
                     f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}{1.0:6.2f}{a['b']:6.2f}          {a['elem']:>2s}\n")
            kept += a["name"] == "CA"
        fo.write("END\n")
    print(f"wrote {out}: residues {start}-{end}, {kept} CA atoms")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("model", help="PDB or mmCIF file with pLDDT in the B-factor column")
    p.add_argument("--pae", help="PAE JSON file (AlphaFold DB, ColabFold or AlphaFold3)")
    p.add_argument("--window", type=int, default=20, help="residues per window/block (default 20)")
    p.add_argument("--domains", help="regions to compare by mean PAE, e.g. 1-228,229-684")
    p.add_argument("--trim", help="write only residues START-END, as PDB, to the file given with -o")
    p.add_argument("-o", "--out", help="output PDB for --trim")
    p.add_argument("--compare", help="second model of the same protein: compare pLDDT window by window")
    p.add_argument("--detail", help="print pLDDT residue by residue in START-END, e.g. --detail 10-40")
    p.add_argument("--msa", help="MSA of the prediction (a3m, e.g. from ColabFold): draws its depth per window")
    p.add_argument("--msa-region", help="with --msa: only residues START-END, one bar per residue")
    p.add_argument("--ascii", action="store_true", help="draw with # instead of block characters")
    a = p.parse_args()

    global ASCII
    ASCII = a.ascii or "utf" not in (sys.stdout.encoding or "").lower()

    atoms = read_atoms(a.model)
    if a.trim:
        if not a.out:
            p.error("--trim needs -o")
        trim(atoms, *parse_range(a.trim), a.out)
        return
    if a.compare:
        compare_plddt(read_plddt(atoms), read_plddt(read_atoms(a.compare)),
                      a.model.rsplit("/", 1)[-1], a.compare.rsplit("/", 1)[-1], a.window)
        return
    plddt = read_plddt(atoms)
    if a.detail:
        show_detail(plddt, parse_range(a.detail))
        return
    show_plddt(plddt, a.window)
    if a.msa:
        show_msa(a.msa, plddt, parse_range(a.msa_region) if a.msa_region else None)
    if a.pae:
        show_pae(read_pae(a.pae), a.window, a.domains)


if __name__ == "__main__":
    main()
