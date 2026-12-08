Showcase data for openPrimeR

Homo_sapiens_TRBV, Mus_musculus_IGHV
  *_templates.fasta: coding sequences (start codon to the end of the annotated coding sequence) of the human T cell
  receptor beta V genes and the mouse immunoglobulin heavy chain V genes, without duplicate sequences.
  *_leader.fasta: the leader (first coding exon, L-PART1) of every template, the part to bind with forward primers. The
  leader is a sequence of the same names as the templates; assign_binding_regions(templates, leader_file, NULL) locates
  it in each template. The leader is replaced by the signal peptide of an expression vector in the main use case, so
  declare the region as not expressed (expressed.fw = FALSE).
  Source: Ensembl (BioMart, www.ensembl.org, biotypes TR_V_gene and IG_V_gene, human and mouse gene sets), retrieved on
  2026-12-08. Please cite Ensembl.
  Only sequences that start with ATG, with unambiguous bases and an annotated first coding exon are included.

  *_regions.gff3: the same leaders as an annotation (GFF3, one signal_peptide feature per template, seqid = template ID,
  Direction=fw, Expressed=false). It is the reference for the annotation format of assign_binding_regions: whatever reads
  an annotation file has to give the regions of this file (see tests/testthat/test_showcase_leaders.R).

Coxsackievirus_A10_VP1, Enterovirus_A71_VP1, HIV1_subtype_B_pol (templates only)
  Complete coding sequences of the VP1 capsid protein of coxsackievirus A10 (106 unique sequences, 894 nt) and
  of enterovirus A71 (144 unique sequences, 888-894 nt), and of the pol gene of HIV-1 subtype B (901 unique
  sequences, 2991-3039 nt, with the stop codon). IDs are the GenBank accessions.
  They have no leader to bind in and no region file: the whole gene is expressed, so the binding regions are anchored
  (assign_binding_regions(templates)), forward primers at the first and reverse primers at the last base, and the
  design of both directions needs an amplicon limit above the length of the gene (amplicon_max).
  Source: NCBI Nucleotide (GenBank, complete genomes, annotated CDS), retrieved on 2026-12-08.
