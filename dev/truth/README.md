# Truth sets for mock communities

Tools and notes for building amplicon truth sets from a mock's genomes. A truth
set is specific to the mock, the region and the primers (#166), so each dataset
gets its own subfolder. Nothing here is installed or part of the CLI.

| Path | Purpose |
| --- | --- |
| `insilico_pcr.py` | Cut a primer pair's amplicons from genome FASTAs: IUPAC-aware primer matching, primers excluded, identical copies merged per organism (`copies=N`), every copy listed in a TSV |
| `msa1003_metagenome/` | HiFi metagenome assembly of ATCC MSA-1003 for a genome-side truth set (#166) |
| `rrn_operon/` | PRJEB72454 rrn operon (~4.4 kb) truth set for the Zymo mock, plus audits of `dada` output against it (#21, #418) |

`insilico_pcr.py` is also the truth source for the indel spike-in tools in
`dev/indels/`.
