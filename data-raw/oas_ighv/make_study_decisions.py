#!/usr/bin/env python3
"""Writes study_decisions.tsv from the reading notes below (one entry per OAS study with human heavy-chain data).
Texts were read from open-access full texts (Europe PMC / NCBI PMC E-utilities XML) on 2026-12-12; quotes are verbatim from
the paper unless marked 'secondary'. Papers behind a paywall with no PMC copy were not read: decision 'reject' (unclear)."""
import csv, os
here = os.path.dirname(os.path.abspath(__file__))
titles = {}
for l in open(os.path.join(here, 'study_titles.tsv')):
    s, doi, title = l.rstrip('\n').split('\t')[:3]
    titles[s] = (doi, title)
A, R = 'accept', 'reject'
# study: (group, library method, primer location, decision, evidence)
D = {
'Bashford_2013': ('', 'multiplex RT-PCR, 454', 'FR1/FR2 V-family primers', R, 'Results: "using the consensus IGHJ primer and FR1 or FR2 IGHV family primers"'),
'Bernardes_2020': ('', 'multiplex V primers, MiSeq', 'multiplex V-region primer set', R, 'Methods: "Product was then amplified via PCR using a multiplex primer set for the variable (V) regions"; location not stated'),
'Bernat_2019_1': ('Bernat_2019', '5\'RACE (template switch) and 5\'MTPX leader-primer libraries from the same donors', 'template-switch adapter upstream of the 5\'UTR (RACE) or primers in the V gene leader (MTPX)', A, 'Intro: "The 5′ border of the library will be determined by the methodology used, either 5′MTPX primers positioned in the leader or 5′ untranslated region (UTR) of the respective target genes, or a template switch universal amplification sequence added upstream of the 5′UTR during cDNA synthesis (5′RACE)"; both library types start before FR1. Runs cannot be assigned to one method here; both pass'),
'Bernat_2019_2': ('Bernat_2019', 'same paper as Bernat_2019_1 (6 donors)', 'RACE adapter or leader primers', A, 'Same paper and quote as Bernat_2019_1: "Each of the forward primers targeted the leader sequence of one or more V genes"'),
'Bhiman_2015': ('', 'HIV V1V2 study; antibody library method not described in the main text', 'not stated', R, 'Methods describe the virus envelope libraries only (unclear for antibody sequences)'),
'Bonsignori_2016': ('', 'not described in the main text', 'not stated', R, 'No primer description found in the article text (unclear)'),
'Briney_2019': ('', 'RT with CH1 primers, 2nd strand synthesis with multiplexed V primers, UMI', 'FR1', R, 'Extended Data Fig. 1: "Primers in the 2nd strand synthesis step anneal to the framework 1 (FR1) region of the variable gene"'),
'Buchheim_2020': ('', 'UMI library, details not retrievable', 'unknown', R, 'Full text not accessible (no open copy found); abstract does not state the method (unclear)'),
'Chen_2020': ('', '5\'RACE with template switch oligo and UMI', 'TSO at the 5\' end; constant-region reverse primers', A, 'Methods: "5′ template switch oligo (TSO) adapter containing a Unique Molecular Identifier" and "universal forward primer extending off the TSO"'),
'Corcoran_2016': ('', '5\'RACE (SMARTer template switch)', 'TSO at the 5\' end', A, 'Methods: "followed by a template switching step using a 5′ template switch oligonucleotide RACE primer SM_RACE1"; IgM library'),
'Davis_2019': ('', 'BIOMED2 multiplex PCR', 'FR1', R, 'Methods: "rearranged IGH transcripts were amplified by PCR using BIOMED2 framework region 1 (FR1)" primers (checked with the PMC text)'),
'Doria-Rose_2015': ('', '454, oligo-dT cDNA, family-pool PCR', 'FR1 or leader primers, VH3 pools, depending on time point', R, 'Methods: "half of the cells were analyzed with FR1 primers while the other half were analyzed with leader peptide primers"; mixed, FR1 for most time points'),
'Eccles_2020': ('', '10x Genomics single-cell V(D)J', 'constant-region enrichment primers', R, 'Only 796 unique sequences in OAS; too small to use (5\' chemistry not described in the paper)'),
'Eliyahu_2018': ('', 'AccuScript cDNA, library details not in the main text', 'not stated', R, 'Methods give only "cDNA was produced from mRNA by reverse transcription using the AccuScript Hi-Fi cDNA Synthesis Kit"; primer location unclear'),
'Ellebedy_2016': ('', 'random hexamer cDNA, multiplex PCR', 'FR1', R, 'Methods: "Templates were amplified by PCR using Biomed IGHV primers in the framework 1 (FR1) region"'),
'Galson_2015': ('', 'random-hexamer cDNA, multiplex PCR', 'VH-family-specific forward primers, location not stated', R, 'Methods: "VH genes were amplified from cDNA using Multiplex PCR MasterMix containing 200 nM each VH-family specific forward primers"; unclear'),
'Galson_2015a': ('', 'multiplex PCR', 'VH-family-specific forward primers, location not stated', R, 'Methods: "200 nM VH-family specific forward primers, with IgM and IgG-specific reverse primers"; unclear'),
'Galson_2016': ('', 'multiplex PCR', 'VH-family-specific forward primers, location not stated', R, 'Methods: "Multiplex PCR kit (Qiagen) with VH-family specific forward primers and IgG-specific reverse primers"; unclear'),
'Galson_2016a': ('', 'multiplex PCR', 'V-family-specific forward primers, location not stated', R, 'Methods: "200 nM each of 6 V family specific forward primers"; unclear'),
'Galson_2020': ('', 'RT with UMI primer, FR1 PCR', 'FR1', R, 'Methods: "a set of 6 FR1-specific forward primers"'),
'Ghraichy_2020': ('', 'two-round multiplex PCR with UMI', 'FR1', R, 'Methods: "the first round using a mix of FR1 V family specific forward primers"'),
'Gidoni_2019': ('', 'oligo-dT RT with 5\' adapter (template switch, UMI)', 'universal adapter at the 5\' end; constant-region primers', A, 'Methods: "RNA was reverse-transcribed using an oligo dT primer. An adaptor sequence was added to the 3’ end [of the cDNA = 5’ end of the mRNA], which contains a universal priming site and a 17-nucleotide unique molecular identifier ... PCR using primers targeting the IgD, IgM regions, and the universal adaptor". No V-gene primers. Judgement: the paper does not use the word RACE'),
'Gupta_2017': ('', 'biotinylated oligo-dT RT with 5\' template-switch adapter and UMI', 'universal adapter; constant-region primers', A, 'Methods: "An adaptor sequence was added to the 3′ end of all cDNA ... primary PCR reaction using a pool of primers targeting the IGHA, IGHD, IGHE, IGHG, IGHM, IGKC and IGLC regions"; pRESTO step masks "template switch" sequences (Laserson/Vander Heiden protocol). Judgement: the paper does not use the word RACE'),
'Halliley_2015': ('', 'iScript cDNA, multiplex PCR', 'VH1-VH6 specific primers, location not stated', R, 'Methods: "50nM VH1-VH6 specific primers"; the same lab used FR1 primers elsewhere (Tipton_2015); unclear'),
'Huang_2016': ('', 'not described', '"5′ primer-adapters"', R, 'Methods: "NGS of donor Z258 PBMC memory B cells was performed with 5′ primer-adapters to avoid bias"; no details (unclear)'),
'Jaffe_2022': ('', '10x Genomics 5\' Immune Profiling (single cell V(D)J)', 'none on V genes (template switch at the 5\' end); constant-region primers (manufacturer chemistry)', A, 'Methods: "V(D)J sequences were obtained using the 10x Genomics Immune Profiling Platform ... standard manufacturer methods". Judgement: the paper does not describe the chemistry; template switching is from the manufacturer\'s 5\' protocol, not quoted here. 4 donors only'),
'Jiang_2013': ('', 'gene-specific RT, 11 forward-primer PCRs', 'leader', A, 'Methods: "The leader regions of these sequences were used to design the 11 forward primers"'),
'Johnson_2018': ('', 'gDNA PCR', 'FR1', R, 'Results: "amplify all VH antibody sequences extending from the framework region 1 (FR1)"'),
'Joyce_2016': ('', 'not described in the main text', 'not stated', R, 'No primer description found in the article text (unclear)'),
'Kim_2020': ('', 'CH1 RT, 2nd strand with V-gene primers', 'V gene specific, location not stated (same design as Briney_2019 with FR1)', R, 'Methods: "second-strand synthesis, using V gene–specific primers"; unclear/FR1-type'),
'King_2020_1': ('', 'not retrievable', 'unknown', R, 'Full text not accessible (no PMC copy found); abstract does not state the method (unclear)'),
'King_2020_2': ('', 'not retrievable', 'unknown', R, 'Same paper as King_2020_1 (unclear)'),
'Kuri-Cervantes_2020': ('', 'genomic DNA', 'not stated', R, 'Results: "antibody repertoire (variable (VH) gene sequence and entire third complementarity determining region (CDR3) from genomic DNA)"'),
'Levin_2016': ('', 'gDNA and cDNA HTS', 'not stated', R, 'Results: "IGH repertoires amplified from genomic DNA template"; primers not stated in the text (unclear)'),
'Levin_2017': ('', 'not retrievable', 'unknown', R, 'Full text not accessible (no PMC copy found) (unclear)'),
'Liao_2013': ('', '454', 'not stated', R, 'Only "454 pyrosequencing" mentioned in the text (unclear)'),
'Meng_2017': ('', 'genomic DNA PCR', 'VH family leader and FR1 primer mixes', R, 'Methods: "a cocktail of VH1 ... from framework region (FR)1 forward primers ... VH family leader primers were also used"; mixed, gDNA; libraries cannot be assigned'),
'Montague_2021': ('', 'random-hexamer cDNA, PCR', 'FR1', R, 'Methods: "six FR1-specific forward primers and one constant region-specific reversed primer"'),
'Mor_2021': ('', 'single-cell nested RT-PCR', 'V gene primers (nested)', R, 'Methods: nested PCR "as previously described"; 5’ V primers (unclear location)'),
'Mroczek_2014': ('', 'oligo-dT cDNA, PCR', '"VH-FWD" primers, location not stated', R, 'Methods: "an equimolar mix of eight optimized VH-FWD primers"; unclear'),
'Mukhamedova_2021': ('', 'not stated in the text found', 'not stated', R, 'No primer description found (unclear)'),
'Nielsen_2020': ('', 'preprint, not retrievable', 'unknown', R, 'Full text of the preprint not accessible (unclear)'),
'Ohm-Laursen_2018': ('', 'iRepertoire multiplex PCR', 'FWR1', R, 'Methods: "VH-gene family specific forward primers in the heavy chain FWR1 region"'),
'Palanichamy_2014': ('', '5\'RACE (SMARTer RACE), isotype-specific 3\' primers', 'template-switch at the 5\' end', A, 'Methods: "reverse transcribed (SMARTer RACE, Clontech) ... IgM-VH and IgG-VH amplification via PCR using SMARTer RACE 10X Universal primer mix"; Results: "For our studies we used 5’RACE of Ig-VH to eliminate potential biased introduced by IGHV specific-primers"'),
'Parameswaran_2014': ('', 'genomic DNA', 'not stated (Boyd 2009 / BIOMED-2 multiplex)', R, 'Methods: "amplified from 100 ng of PBMC DNA using barcoded primers"; primer location not stated (unclear)'),
'Rubelt_2016': ('', 'SMARTScribe template-switch RT with UMI oligo', 'template-switch oligo at the 5\' end; constant-region primers', A, 'Methods: "Purified RNA was then reverse transcribed using SMARTScribe Reverse Transcriptase (Clontech) with self-designed oligos (isoC-5′-GTCAGATG...nnnnnnnnnnCGATAGrGrGrG-3′...)"'),
'Schanz_2014': ('', 'multiplex PCR with leader primers, UMI-free', 'leader', A, 'Methods: "For the heavy chain, forward primers binding to the leader sequences and reverse primers in the constant region were used"'),
'Schultheiss_2020': ('', 'genomic DNA, BIOMED2 multiplex', 'FR1', R, 'Methods: "multiplex PCR using BIOMED2-FR1 (IGH) ... primer pools and 250-500 ng of genomic DNA"'),
'Setliff_2018': ('', 'RT-PCR with BIOMED2 primers', 'FR1', R, 'Methods: "a primer mix (BIOMED2 to framework 1 and framework 4)"'),
'Sevy_2019': ('', 'J-primed RT, V-gene specific PCR', 'V gene specific region primers, location not stated', R, 'Methods: "2.5 pmol of each V gene-specific region primer"; unclear'),
'Sheng_2017': ('', 'both 5\'RACE and "5′ multiplex" libraries from the same donors', 'RACE or V multiplex primers (location not stated)', R, 'Methods: "libraries ... using 5′ RACE, as well as an IgG library using 5′ multiplex primers ... IgM, IgK, and IgL ... using both 5′RACE or 5′multiplex methods"; runs cannot be assigned to one method here, multiplex primer location not stated'),
'Simonich_2020': ('', '5\'RACE (SMARTer RACE 5\'/3\' Kit)', 'template switch at the 5\' end', A, 'Methods: "RACE-ready cDNA synthesis was performed using the SMARTer RACE 5′/3′ Kit (Takara Bio USA)"; infant donor (one subject)'),
'Soto_2016': ('', '454, gene-specific PCR', 'gene-specific 5\' primer, location not stated', R, 'Methods: "gene-specific 5’-primer"; unclear'),
'Soto_2019': ('', 'several protocols per donor (multiplex PCR, leader, 5\'RACE TSO)', 'mixed', R, 'Methods: "Each profiling protocol varied in terms of reverse transcription and amplification strategy (multiplex PCR or 5′RACE)"; includes FR1 multiplex primers; libraries cannot be assigned to one method'),
'Stern_2014': ('', 'not in the main text (supplement)', 'not stated', R, 'Methods defer to the Supplementary Materials (unclear)'),
'Tipton_2015': ('', 'iScript cDNA, multiplex PCR', 'FR1', R, 'Methods: "VH1-VH7 FR1 specific primers and 250 nM Cα, Cμ, and Cγ specific primers"'),
'Turchaninova_2016': ('', '5\'RACE with template-switch adapter and UMI (Nature Protocols)', 'template switch adapter; constant-region primers', A, 'Full text is paywalled and was not read. Secondary evidence (a paper using the protocol, PMC6189279, and a review): "total RNA was converted to cDNA using a 5′ template switch adapter containing a UMI". Judgement: accepted on secondary evidence'),
'Turner_2021': ('', 'bulk BCR: NEBNext Immune Sequencing Kit (template switch + UMI)', 'template switch; constant-region primers (bulk part only)', A, 'Methods: "performed using the human NEBNext Immune Sequencing Kit" and "Reads were aligned against template switch sequences and constant region primers"; single-cell part uses nested V/J primers (not in the OAS bulk data)'),
'Vander_Heiden_2017': ('', 'biotinylated oligo-dT RT with 5\' template-switch adapter and UMI', 'universal adapter; constant-region primers', A, 'Methods: "An adaptor sequence was added to the 3′ end of all cDNA, which contains a universal priming site and a 17-nucleotide unique molecular identifier ... a pool of primers targeting the IGHA, IGHD, IGHE, IGHG, IGHM, IGKC and IGLC regions, as well as a primer against the universal adapter"; "Reads without valid constant region primer or template switch sequences were removed". Judgement: the paper does not use the word RACE'),
'Vergani_2017': ('', 'solid-phase RT, ds-cDNA synthesis with leader primers, UMI', 'leader (5\' of the leader sequence)', A, 'Results: "synthesis of double-strand (ds) cDNA of the IGHV-D-J rearrangements employing multiplex primers annealing to the 5’ of the leader sequence"'),
'Waltari_2018': ('', '5\'RACE (SMARTer oligo), universal primer', 'template switch at the 5\' end', A, 'Methods: "SMARTer Oligo ... universal 5′ RACE primer IIA (Clontech)"; title/aim: "state-of-art 5′ RACE PCR". Pooled subjects (name contains +) are not used'),
'Wu_2011': ('', '454', 'not stated', R, 'Only "454 pyrosequencing" of donor cDNA mentioned (unclear)'),
'Wu_2014': ('', 'seminested PCR, 454', 'FR1', R, 'Methods: "sense primers (framework region 1/IGHV gene families 1-7 for respective framework 1 regions)"'),
'Wu_2015': ('', '454, family-specific PCR', 'VH1/Vκ3 family-specific 5\' primers', R, 'Methods: "5’ gene family-specific primers were used to amplify VH1 genes"'),
'Woodruff_2020': ('', 'single-cell and bulk, "previously described primer sets"', 'not stated', R, 'Methods: "First-round amplification of IgG, IgA and IgM was performed with previously described primer sets" (unclear)'),
'Zhou_2013': ('', '454, "as previously described"', 'not stated', R, 'Methods: libraries "prepared ... as previously described" (unclear)'),
'Zhou_2015': ('', '454, "as previously described"', 'not stated', R, 'Methods defer to earlier papers (unclear)'),
'Zhu_2012': ('', '454, gene-family-specific PCR', 'family-specific primers', R, 'Results: "PGT135–137-gene family specific primers were used to amplify heavy-chain ... sequences"'),
'Zhu_2013': ('', '454', 'not stated', R, 'No primer description found in the article text (unclear)'),
}
rows = [r for r in csv.DictReader(open(os.path.join(here, 'oas_human_heavy_unpaired_table.tsv')), delimiter='\t')]
studies = sorted({r['study'] for r in rows})
missing = [s for s in studies if s not in D]
assert not missing, missing
with open(os.path.join(here, 'study_decisions.tsv'), 'w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['study', 'study_group', 'reference_doi', 'title', 'n_files', 'n_unique_sequences', 'library_method', 'primer_location', 'decision', 'evidence'])
    for s in studies:
        g, m, p, d, e = D[s]
        rr = [r for r in rows if r['study'] == s]
        w.writerow([s, g or s, titles[s][0], titles[s][1], len(rr), sum(int(r['n_unique'].replace(',', '')) for r in rr), m, p, d, e])
print(sum(1 for s in studies if D[s][3] == A), 'accepted of', len(studies))
