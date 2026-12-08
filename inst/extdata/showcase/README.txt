Showcase data for openPrimeR

Homo_sapiens_TRAV, Homo_sapiens_TRBV, Mus_musculus_IGHV
  *_templates.fasta: coding sequences (start codon to the end of the annotated coding sequence) of the human T cell
  receptor alpha and beta V genes and the mouse immunoglobulin heavy chain V genes, without duplicate sequences.
  *_leader.fasta: the leader (first coding exon, L-PART1) of every template, the part to bind with forward primers. The
  leader is a sequence of the same names as the templates; assign_binding_regions(templates, leader_file, NULL) locates
  it in each template. The leader is replaced by the signal peptide of an expression vector in the main use case, so
  declare the region as not expressed (expressed.fw = FALSE).
  Source: Ensembl (BioMart, www.ensembl.org, biotypes TR_V_gene and IG_V_gene, human and mouse gene sets), retrieved on
  2026-12-08. Please cite Ensembl.
  Only sequences that start with ATG, with unambiguous bases and an annotated first coding exon are included.
