# Reference values

Values to judge computations against without any external tool.

## Coverage

`v1_igl_basic_coverage.csv`: binding events of openPrimeR v1 for a published IGL set (ticket E3-07).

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

Primer3's `thal` (vendored, `src/primer3`) against these values, for the sequences without IUPAC codes, with 50 mM
monovalent cations, 1.5 mM magnesium, no dNTPs and 200 nM oligonucleotide. Differences are `thal` minus v1.

| Quantity | Cases | Mean | Median size | 95 % below | Largest | Correlation |
|---|---|---|---|---|---|---|
| Duplex, no mismatch | 46 | -0.30 | 0.32 | 0.44 | 0.51 | 0.999 |
| Duplex, 1 mismatch | 151 | -0.37 | 0.41 | 0.74 | 1.22 | 0.999 |
| Duplex, 2 or 3 mismatches | 67 | -0.36 | 0.43 | 1.00 | 1.36 | 0.996 |
| Duplex, 4 to 7 mismatches | 54 | -0.15 | 0.29 | 1.09 | 2.13 | 0.987 |
| Self dimer | 70 | -0.56 | 0.69 | 2.74 | 3.44 | 0.911 |
| Cross dimer | 78 | -0.04 | 0.24 | 0.87 | 1.13 | 0.963 |
| Hairpin (v1: RNA parameters) | 70 | 2.14 | 1.59 | 5.73 | 9.68 | 0.771 |
| Melting temperature, exact complement, °C | 70 | 6.06 | 6.09 | 7.69 | 9.08 | 0.987 |
| Melting temperature, with mismatches, °C | 156 | 6.11 | 6.33 | 11.02 | 12.81 | 0.879 |

- At a cutoff of -9 kcal/mol, 314 of 318 duplexes are on the same side with both.
- With v1's sodium equivalent (178 mM monovalent, no magnesium) the mean duplex difference is -0.12; with 0.8 mM
  dNTPs it is 0.21. The salt formulas differ.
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
