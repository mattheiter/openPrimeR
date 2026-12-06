# Primer3's thermodynamics code in `src/primer3`

openPrimeR computes duplex and hairpin free energies and melting temperatures with the code of
[Primer3](https://github.com/primer3-org/primer3) (`thal` and `oligotm`). A copy is part of the package; no
installed Primer3 is used.

- **Version:** commit `e23aa897caec630d62f2a270d0127ad34dd0644a`, directory `src/`.
- **License:** GNU General Public License, version 2 or later, as the file headers say; the text is in
  [`src/primer3/LICENSE`](../../src/primer3/LICENSE).
- **Copyright:** Whitehead Institute for Biomedical Research, Steve Rozen, Helen Skaletsky and Andreas Untergasser.
- **Not copied:** the rest of Primer3, among it the amplicon melting code with its own GPL 3 license.

## Parameters

The built-in tables are used, in `thal_default_params.h`. Their sources, from Primer3's manual:

| Parameters | Source |
|---|---|
| Watson-Crick stacks | SantaLucia (1998), PNAS 95:1460 |
| Internal single mismatches | Allawi and SantaLucia (1997, 1998), Peyret et al. (1999) |
| Dangling ends | Bommarito, Peyret and SantaLucia (2000), Nucleic Acids Res 28:1929 |
| Loops, triloops, tetraloops | SantaLucia and Hicks (2004), Annu Rev Biophys 33:415 |
| Terminal mismatches | SantaLucia and Peyret (2001), patent WO 01/94611 |
| Duplex initiation, terminal A-T penalty | SantaLucia (1998) |
| Salt | entropy correction of SantaLucia (1998); magnesium as sodium by the formula of von Ahsen et al. |

The manual lists where Primer3 deviates from the published values (some terminal mismatches are corrected or
estimated).

## Our changes

- `thal_trace.c` is replaced by [an empty version](thal_trace.c): the original writes static variables on every
  call, which is a data race between threads.
- [`patches/thal.c.patch`](patches/thal.c.patch) and [`patches/thal_draw.c.patch`](patches/thal_draw.c.patch)
  remove the output to the console, which R packages must not have. No computation is changed. With the modes
  that only printed (`THL_GENERAL`, `THL_DEBUG`) nothing is shown any more.

## Use

Do not edit `src/primer3`; change the files here and run

```sh
tools/primer3/vendor.sh          # write src/primer3 and SHA256SUMS
tools/primer3/vendor.sh check    # compare with the pinned commit (network access)
tools/primer3/vendor.sh verify   # compare with SHA256SUMS (offline)
```

To move to a newer Primer3, set `commit` in [`vendor.sh`](vendor.sh), run it, adapt patches that no longer apply,
update this file, and compare the values of the tests in `tests/cpp/test_thermo.cpp` with those of the new
`ntthal`. The parameter tables are shared by the whole process; the package only reads the built-in ones.
