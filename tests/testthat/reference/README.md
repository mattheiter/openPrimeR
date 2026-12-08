# Reference values

Values to judge computations against without any external tool.

## Coverage

`v1_igl_basic_coverage.csv`: binding events of openPrimeR v1 for a published IGL set (ticket E3-07).

`v1_accessors.rds` (ticket E5-06): outputs of the plyr-based coverage statistics of the previous code
(`prepare_mm_plot`, `get_cvg_stats`, `get_cvg_stats_primer`, `update_primer_cvg`, `get_template_cvg_data`,
`get_cvg_ratio`) for Ippolito, the set `Cardona1995` of `data(Comparison)` and four synthetic sets of forward,
reverse, paired and mixed primers on 70 Ippolito templates, with the evaluated inputs of the synthetic sets. The
paired sets have no `get_cvg_stats_primer` output because the previous code failed on them.

## Thermodynamics

Computed on 2026-12-06 with openPrimeR 1.30.1 and its external tools (ticket E4-02); tools are listed in
`v1_thermo_tools.txt`, PCR conditions in `v1_thermo_conditions.csv` (those of `A_Taq_PCR_design.xml`,
concentrations in mol/l). Free energies are in kcal/mol at 37 °C, melting temperatures in °C. Where a sequence has
IUPAC codes, v1 takes the lowest free energy over the unambiguous variants.

| File | Rows | Columns and sources |
|---|---|---|
| `v1_thermo_oligos.csv` | 80 | published primers and leader windows: `melting` (MELTING, with the exact complement), `self_dimer` (OligoArrayAux `hybrid-min`), `hairpin` and its structure (ViennaRNA `RNAfold`) |
| `v1_thermo_dimers.csv` | 150 | pairs of published primers: `cross_dimer` (`hybrid-min`) |
| `v1_thermo_duplexes.csv` | 468 | primers on binding sites: `free_energy` (`hybrid-min`), `melting` (MELTING) |

Columns of the duplexes: `site` is the window of the template's forward strand; `strand` is the strand the primer
anneals to, written 5' to 3' (the reverse complement of the site for forward primers, the site itself for reverse
primers); `mismatch_from_3prime` lists the mismatched primer positions, 1 being the 3' end. The sources are the best
leader sites of the `openPrimeR2017` sets with 0 to 7 mismatches, and constructed sites with mismatches at chosen
positions, degenerate primers and ambiguous sites, in both directions.

Limits of the v1 values:

- Bug B5: for primer pairs, v1 reports the lowest reverse energy over all templates instead of the one of the
  template. The values here are single duplexes and not affected; pair values of v1 results are.
- MELTING does not take terminal mismatches, and v1 leaves such variants out; it also fails on some other
  duplexes. `melting` is `NA` then (155 duplexes).
- v1 calls `RNAfold` without a DNA parameter file, so the hairpin energies are those of RNA.

## Expected disagreement

Primer3's `thal` (vendored, `src/primer3`) against these values, with 50 mM monovalent cations, 1.5 mM magnesium, no
dNTPs and 200 nM oligonucleotide. Differences are `thal` minus v1.

Duplexes, as the package computes them (`native_duplex_energies`, ticket E4-05), all 468 rows:

| Cases | Number | Mean | Median size | 95 % below | Largest | Correlation | Same side of -9 |
|---|---|---|---|---|---|---|---|
| no mismatch | 67 | -0.28 | 0.30 | 0.44 | 0.51 | 0.999 | 67 |
| 1 mismatch | 157 | -0.37 | 0.42 | 0.73 | 1.22 | 0.999 | 157 |
| 2 or 3 mismatches | 102 | -0.30 | 0.50 | 1.09 | 2.68 | 0.987 | 101 |
| 4 to 7 mismatches | 110 | -0.19 | 0.36 | 1.18 | 2.71 | 0.981 | 101 |
| all | 468 | -0.30 | 0.36 | 0.92 | 2.71 | 0.998 | 458 |
| of these, degenerate primers | 16 | -0.30 | 0.30 | 0.46 | 0.46 | 1.000 | 16 |
| of these, ambiguous sites | 16 | -0.30 | 0.30 | 0.46 | 0.46 | 1.000 | 16 |

Forward and reverse cases differ alike (means -0.28 and -0.36).

The other quantities, for the sequences without IUPAC codes, measured on the vendored code before the package
computes them:

| Quantity | Cases | Mean | Median size | 95 % below | Largest | Correlation |
|---|---|---|---|---|---|---|
| Self dimer | 70 | -0.56 | 0.69 | 2.74 | 3.44 | 0.911 |
| Cross dimer | 78 | -0.04 | 0.24 | 0.87 | 1.13 | 0.963 |
| Hairpin (v1: RNA parameters) | 70 | 2.14 | 1.59 | 5.73 | 9.68 | 0.771 |
| Melting temperature, exact complement, °C | 70 | 6.06 | 6.09 | 7.69 | 9.08 | 0.987 |
| Melting temperature, with mismatches, °C | 156 | 6.11 | 6.33 | 11.02 | 12.81 | 0.879 |

- The values above are for no dNTPs. The default settings have 0.8 mM, which makes the free energy of a duplex about
  0.5 kcal/mol weaker (ticket E4-03).
- With v1's sodium equivalent (178 mM monovalent, no magnesium) the mean duplex difference of the unambiguous cases
  is -0.12 instead of -0.32; with 0.8 mM dNTPs it is 0.21. The salt formulas differ.
- Melting temperatures differ by far more than the energies: MELTING and `thal` treat concentrations and salt
  differently. This is for ticket E4-04.

## Published parameters

`tests/cpp/test_thermo.cpp` checks the worked example of SantaLucia and Hicks (2004) and fully paired duplexes
against sums of the published nearest-neighbor parameters.

## Experimental data

`data(RefCoverage)`: `ref.data` records, for 940 pairs of 20 individual forward primers (IGH sets of Tiller et al.
2008 and of openPrimeR) and 47 IGHV templates, whether the template was amplified. It covers one locus, one set of
conditions and primers of two sets, with one result per pair; it can show whether a cutoff is plausible, not
establish one. `feature.matrix` holds properties computed by v1.

`v1_accessors.rds` holds outputs of the code before E5-06. Two outputs changed on purpose after bug fixes
(2026-12-06): `N_primer*` of `get_cvg_stats` (counted from the first template of a group) and `update_primer_cvg`
for sets of both directions (removed only the first event of a template that one direction covers). The tests
compare the unchanged parts and test the fixed behaviour on its own.

`v1_settings/` holds the three settings files shipped with version 1 (from `master`), to test that old files load and
what `read_settings` says about them.

`v1_objects/` holds the bundled data sets as version 1 saved them, with their results (`Ippolito`, `Tiller`,
`Comparison`, `RefCoverage`), to test that saved objects of version 1 load and update (E9-06) and to compare the
accessors against the previous outputs. The bundled data of version 2 hold inputs only (E9-14, `data-raw/bundled.R`).
