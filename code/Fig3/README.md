# README for code and input data for Figure 4

The script and data files included in this folder generates the decorated species tree found in Figure 4 of Tarnopol et al. (2026) "Horizontal gene transfer rivals gene duplication as a source of anti-parasitoid immune innovation in the Drosophilidae."

Claude Sonnet 5.5 was used to aid in scripting for the nucleotide composition analyses.

**Input files for Fig4_NTComposition.R**: 
- hgt_cds.fasta: Nucleotide sequences for high-quality _cdtB_ sequences
- hosts.tsv: contains age data for each HGT event
- See the Dryad repository for alignment files for host BUSCOs.

FigS6.pdf is a high resolution version of the heatmap and forest plots resulting from these analyses.

**Input files for Fig4_cdtBgenetree.R**:
- cdtB_tiplabels.csv: encodes tip states for the gene phylogeny
- 261120_kpiccdtb.nexus: rooted gene phylogeny
