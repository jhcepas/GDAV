# Functional annotation of unknown sequences (Comparative Genomics, Exercise 3, after session 6)

Material for the wiki page
[Comparative Genomics Exercise 3: Functional annotation resources](https://github.com/jhcepas/GDAV/wiki/Comparative-Genomics-Exercise-3:-Functional-annotation-resources).

| File | Content |
|---|---|
| `sequences.faa` | the four proteins of the exercise (Seq1, Seq2, OM-RGC.v2.025549130, the *Talaromyces* protein) |
| `MD5SUMS` | checksums |

The exercise is meant to be solved with online resources (UniProt, NCBI BLAST, InterPro, HMMER web, KEGG). On the
course server there is a command-line fallback (`micromamba activate gdav`): HMMER with Pfam-A and BLAST against
UniProtKB/Swiss-Prot in `/opt/gdav/data/annotation` (commands on the wiki page). To reproduce it on a laptop:

```bash
conda install -c conda-forge -c bioconda hmmer blast
curl -O https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz && gunzip Pfam-A.hmm.gz && hmmpress Pfam-A.hmm   # ~1.5 GB
curl -O https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
gunzip uniprot_sprot.fasta.gz && makeblastdb -dbtype prot -in uniprot_sprot.fasta -out swissprot -parse_seqids
```
