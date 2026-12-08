# PRJEB72454 rrn operon truth set (#21, #418)

PRJEB72454 (Srinivas et al. 2025, *Sci. Rep.*) sequences the rrn operon
(16S–ITS–23S, about 4.4 kb) of the Zymo and ATCC mocks and an in-house mock
prepared two ways (MCAP, MCGD), with four primer pairs, on PacBio Sequel IIe
and ONT. Only the Zymo samples have a truth set so far; ATCC and the in-house
mock are #418.

## Build

```bash
# Zymo genomes: ZymoBIOMICS.STD.refseq.v2.zip from Zymo Research
build_truth.sh truth/zymo ZymoBIOMICS.STD.refseq.v2/Genomes/*complete_genome.fasta
```

This runs `../insilico_pcr.py` for 27F and 519F against 2241R and 2428R,
exact primer matches only (`--max-mismatch 0`), products of 2.5–7 kb, and
writes `<fwd>-<rev>.fa` and `.tsv` per pair. Each pair yields 49 copies in
39–42 alleles across the 8 bacteria; no allele is shared between species.

Use 2241R as `ACCRCCCCAGTHAAACT`, the full-sequence column of the paper's
Supp. Table 8. Its primer column, `ACCRCCCCAGATHAACT`, matches none of the
genomes.

## Audits

All scripts read `dada2-rs` seqtab JSON and import `truth.py` from this folder.
Sample names carry the primer pair (`Zymo_27F_2428R_...`). `zymo_audit.py`
needs `minimap2`.

| Script | Purpose |
| --- | --- |
| `zymo_audit.py asvs <truth> <seqtab> <nochim>` | Per Zymo sample: each ASV exact, one substitution from an allele, a two-allele chimera, or other (with its edits against the nearest allele); implied copy numbers per species; what `remove-bimera-denovo` kept |
| `zymo_audit.py missed <truth> <seqtab>` | Alleles with no exact or one-substitution ASV: nearest ASV, the edits between them, and whether that ASV's abundance implies it absorbed the allele |
| `compare_runs.py <A> <B> [prefix]` | ASVs in run B but not run A, each with its parent among ASVs both runs call, whether it differs by indels only, and the parent's reads in A and B (absorption) |
| `truth.py` | Shared loaders (truth set, seqtab) and minimap2 edit classes |

`compare_runs.py` is the default-vs-`--indel-rates` comparison behind the
absorbed indel-only alleles reported in #291.
