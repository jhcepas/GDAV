# Species tree reconstruction (Comparative Genomics, Exercise 4, after session 5)

Material for the wiki page
[Comparative Genomics Exercise 4: Species tree reconstruction](https://github.com/jhcepas/GDAV/wiki/Comparative-Genomics-Exercise-4:-Species-tree-reconstruction).

| File | Content |
|---|---|
| `data/gene1.faa` ... `data/gene5.faa` | five single-copy ortholog families of the fictional genus *Thermophilus*: species A-D and the outgroup E (unaligned proteins) |
| `concat_alignments.py` | joins alignments into a supermatrix, matching sequences by name (missing species → gaps); prints gene boundaries to stderr. Standard library only |
| `rooted_tree.py` | roots a Newick tree on `Species_E_Outgroup` with ete4 and draws it as text using `../orthology_trees/view_tree.py` |
| `MD5SUMS` | checksums |

## Use

```bash
conda install -c conda-forge -c bioconda mafft "iqtree>=3" aster ete4 brotli-python   # or, on the course server: micromamba activate gdav
for i in 1 2 3 4 5; do mafft --auto data/gene$i.faa > gene$i.faa.aln; iqtree3 -s gene$i.faa.aln -m LG -B 1000 --seed 12345 -T 1; done
python3 concat_alignments.py gene*.faa.aln > supermatrix.faa && iqtree3 -s supermatrix.faa -m LG -B 1000 --seed 12345 -T 1
cat gene*.faa.aln.treefile > all_newicks.txt && astral --input all_newicks.txt --output astral_tree.nw
python3 rooted_tree.py astral_tree.nw
```

Checked 2026-12-01 with MAFFT 7.526, IQ-TREE 3.1.4, ASTRAL-IV (ASTER 1.25.4.8, bioconda `aster`) and ete4 4.4.0
(the original data of the 2025 exercise lived on the old course server and were lost; these are new).
