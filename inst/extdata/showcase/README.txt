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

Lassa_virus (data set Lassa_virus; the genes as Lassa_virus_genes.gff3)
  1,436 sequences of the S (768, about 3.4 kb) and L (668, about 7.3 kb) segments of the Lassa virus genome, for the
  design of primers that detect any of them. One sequence is one template. All sequences of Mammarenavirus lassaense
  of NCBI Virus (NCBI Nucleotide, file of 2026-12-12) with at least 90% of the RefSeq length of their segment, brought
  to the orientation of the RefSeq (NC_004296, NC_004297), N at the ends trimmed, without more than 5% N, without
  identical sequences. IDs are the GenBank accessions with the version. The FASTA file is not shipped (the data set
  holds the sequences); data-raw/ of the source package has the scripts that make it from the NCBI download.
  Lassa_virus_genes.gff3: the CDS of GPC and NP (S) and Z and L (L) of each template, as open reading frames of the
  size of the gene (Z is the open reading frame of its size nearest to the 5' end and approximate). It is for
  interpreting where primers bind and is not a table of binding regions. Source: NCBI Nucleotide (GenBank).

Lassa_virus_primers.fasta, Lassa_virus_settings.xml, Lassa_virus_design.txt
  The primer set that design_primers() made for Lassa_virus (16 forward and 20 reverse primers, design of
  2026-12-14 on the 1,436 sequences of the data set, rule at the annealing temperature), the settings of that design
  (the preset A_Taq_PCR_design with amplicon_max 1000 and the limits of self and cross dimers at -9 kcal/mol, boundary
  -11) and a record of the call and the summary of the design. Used by the vignette on Lassa virus, which does not
  run the design (about 3 minutes). data-raw/lassa/write_showcase_files.R writes them.

OAS_human_IGHV (data set OAS_human_IGHV), OAS_human_IGHV_primers.fasta, OAS_human_IGHV_partners.fasta, OAS_human_IGHV_design.txt
  19,464 V segments of human immunoglobulin heavy chains (258-318 nt, framework regions 1 to 3, no leader) from the
  Observed Antibody Space (OAS, unpaired human heavy chain data, retrieved 2026-12-12), for forward primers in FR1 that
  detect rearrangements of the heavy chain locus. Only data units of studies whose libraries were made by 5' RACE or
  template switching are used (17 units of 16 studies; the decisions are in data-raw/oas_ighv/study_decisions.tsv), so
  the 5' ends of the V segments do not depend on V gene primers. IDs are OAS_<study>_<donor or sample>_<number>; the
  header has the IGHV family, the gene and the end of FR1 (fr1_end, OAS annotation). The binding region of a template is
  FR1 (position 1 to fr1_end), not expressed; the Group is the IGHV family. The FASTA file is not shipped (the data set
  holds the sequences); data-raw/oas_ighv/ has the scripts that make it from OAS.
  OAS_human_IGHV_primers.fasta is the set of 49 forward primers of the design of 2026-12-16 on all templates (all are
  covered; 84 minutes on 4 cores, rule at the annealing temperature), OAS_human_IGHV_design.txt records the call and the summary of that design.
  OAS_human_IGHV_partners.fasta holds the three JH primers IGH-J-A-1, IGH-J-B-1 and IGH-J-C-1 of the EuroClonality-NGS
  assay for the heavy chain (Scheijen et al. 2019, Leukemia, doi 10.1038/s41375-019-0508-7, supplementary table of the
  primers). They are the reverse primers of the design, in the joining region outside the templates, and were designed
  as partner primers: read_primers(file, direction = "rev", partner = TRUE).
  The set has one cross dimer at -12.9 kcal/mol (cutoff -11) that the repair of the design did not remove, and
  three primers with off-target sites that the repair could not move (both are listed in the record).
  Source: OAS (Kovaltsuk et al. 2018, J Immunol 201:2502; Olsen et al. 2022, Protein Sci 31:141) and the studies of the
  sequences (the study is part of the ID). Please cite OAS and the studies when you use the data.
