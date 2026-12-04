# Remote homology by structure (Comparative Genomics, exercise after session 7)

Material for the wiki page
[Comparative Genomics Exercise 8: Remote homology by structure](https://github.com/jhcepas/GDAV/wiki/Comparative-Genomics-Exercise-8:-Remote-homology-by-structure).
Exercise prepared by Catalina.

On the course server everything is ready: `micromamba activate structures`, the files of `data/` are in
`/opt/gdav/data/structures` and the databases in `/opt/gdav/data/structures/db` (commands on the wiki page).

| File | Content |
|---|---|
| `data/query_MCP.faa` | methyl-accepting chemotaxis protein, RefSeq WP_086479194, *Oceanospirillum sanctuarii* (GCA_002150805, gene 00425), 684 aa; no UniProtKB entry, so not in AlphaFold DB |
| `data/query_model_colabfold.pdb` | model of the full protein, ColabFold 1.6.3 (AlphaFold2-ptm, MSA mmseqs2_uniref_env, 3 recycles, rank 1 of 5); pLDDT in the B-factor column |
| `data/query_model_colabfold_pae.json` | PAE of that model |
| `data/query_model_colabfold.a3m` | MSA used by ColabFold (13,632 sequences) |
| `data/query_model_esmfold2.cif` | model of the full protein, ESMFold2 (protein language model, no MSA) |
| `data/8dik_A.pdb` | PDB 8DIK chain A: PAS domain of *E. coli* Aer with FAD (Maschmann *et al.* 2022, *J Biol Chem*, [doi:10.1016/j.jbc.2022.102598](https://doi.org/10.1016/j.jbc.2022.102598)) |
| `data/model_confidence.py` | pLDDT histogram and segments, `--compare` two models, `--msa` MSA depth, `--pae` PAE map, `--domains` mean PAE inside/between ranges, `--detail` pLDDT per residue, `--trim` cuts a domain (writes PDB) |
| `data/apply_matrix.py` | applies the rotation matrix of `TMalign -m` to a PDB file |
| `data/pocket_compare.py` | compares the ligand pocket of a hit with the aligned residues of the query (TM-align alignment) and checks clashes |
| `MD5SUMS` | checksums |

The scripts use only the Python 3 standard library (Python ≥ 3.6).

## Outside the course server

```bash
conda install -c conda-forge -c bioconda python hmmer=3.4 blast=2.17.0 foldseek=10.941cd33 tmalign
# Pfam-A (hmmpress) and Swiss-Prot (BLAST): see exercises/functional_annotation/README.md
foldseek databases PDB pdb tmp         # Foldseek PDB database (~ 1 GB); the server copy is PDB100 of 2025-01-01
```

Results on the wiki page were obtained with Pfam-A 39.0, UniProtKB/Swiss-Prot 2026_04, the Foldseek PDB100 database
of 2025-01-01, HMMER 3.4, BLAST+ 2.17.0, Foldseek 10.941cd33 and TM-align 20170708. A newer PDB database can change
the order of the Foldseek hits slightly.
