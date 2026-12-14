# openPrimeR

## Synopsis
openPrimeR designs and checks a single multiplex PCR primer set that amplifies many divergent templates in one
reaction.

A multiplex PCR amplifies many targets at once, for example every V gene of an antibody repertoire. It needs a small
set of primers that together bind all templates and do not bind each other. openPrimeR takes your template sequences
and either checks an existing primer set or designs a new one. It scores how well each primer binds each template,
allows degenerate bases, keeps the amino acid sequence of the region you want to express, and repairs primer dimers
and unwanted products. For every template it does not cover, it tells you why.

* **Quality-checked sets.** Each primer is evaluated for melting temperature, GC content, dimerization, secondary
  structure and mismatch binding, and candidates that fail are not used.
* **Compact sets.** The design searches for a small set that covers your templates and shows what dropping each
  primer costs. How small the set gets depends on how variable your templates are.
* **Explains its results.** It reports coverage by set size, a lower bound on the set size, and the reason each
  uncovered template is missed.
* **One workflow.** Evaluation, design, report and export in one package, with no external programs to install.
* **Scales to thousands of templates.** v2 is a new implementation with a compiled core, built to run on a laptop.
  Run time and memory grow with the number and diversity of templates.
* **Tested in the lab (v1).** Antibody primer sets designed with openPrimeR v1 were tested on immunoglobulin variable
  gene libraries and found highly effective (Kreer et al. 2020). v2 has not been tested in the lab.

openPrimeR searches for binding only within the templates you provide, so it does not check off-target binding in a
genome or database. For that, use a tool built for it, such as Primer3 or Primer-BLAST. It designs primer sets for
defined regions, not for tiling a whole genome. Template sets above 5,000 are untested.

## Installation

openPrimeR is a Bioconductor package. It needs R 4.6 or later and a C++20 compiler (the computations run in a compiled
core that is part of the package; there are no external programs to install).

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("openPrimeR")                      # release
BiocManager::install("openPrimeR", version = "devel")   # development version
```

Optional: `rmarkdown`, `knitr` and Pandoc for HTML reports, and MAFFT (7.305 or later) to align templates. There is also a
[Conda package](https://anaconda.org/bioconda/bioconductor-openprimer).

## A first design

The package ships template sets with their binding regions. This designs forward primers for the 115 mouse IGHV genes,
which bind in the leader, and checks the result:

```r
library(openPrimeR)
data(Mus_musculus_IGHV)
settings <- read_settings(example_file("A_Taq_PCR_design"))
result <- design_primers(Mus_musculus_IGHV, "fw", settings)
result                      # the primers, the score and what to do next
check_constraints(result)   # coverage, the reasons for uncovered templates, constraints
create_report(result, "report.html")
```

### With your own sequences

Give your templates as a FASTA file and say where the primers may bind. This takes the first 60 bases of every template
as the region for forward primers (`expressed.fw = FALSE` says that this part is not translated, for example a leader
that your vector replaces); without a region, a design stops and tells you what to choose:

```r
templates <- read_templates("my_templates.fasta")
templates <- assign_binding_regions(templates, regions = list(fw = c(1, 60)),
    expressed.fw = FALSE)
result <- design_primers(templates, "fw")    # settings: the stored ones, else the shipped ones
write_primers(result, "order.csv", compact = TRUE)    # a table for the order form
```

To evaluate a primer set that you already have, read it with `read_primers("my_primers.fasta")` (the names end in `_fw`
or `_rev`, or give `direction = "fw"`) and call `check_constraints(primers, templates, settings)`.

## Guides

`browseVignettes("openPrimeR")` lists them. Start with "Designing and analyzing multiplex PCR primers with openPrimeR".

* [Where the primers bind](vignettes/binding_regions.Rmd): choose the binding region from annotation, a motif or a
  primer.
* [Evaluating and comparing primer sets](vignettes/evaluating_primers.Rmd): settings, coverage, constraints, subsets and
  the comparison of several sets
* [Migrating from openPrimeR 1 to openPrimeR 2](vignettes/migration_v1_to_v2.Rmd)
* Antibody genes: [IMGT to a designed set](vignettes/antibody_genes.Rmd), [the mouse IGHV genes](vignettes/mouse_ighv.Rmd),
  [the expressed human repertoire](vignettes/oas_ighv.Rmd) and [the T cell receptor beta V genes](vignettes/tcr_genes.Rmd)
* Viruses: [whole genes of enteroviruses and HIV-1](vignettes/viral_genes.Rmd) and
  [Lassa virus](vignettes/lassa_virus.Rmd)

## Citation

Kreer C, Doering M, Lehnen N, et al. openPrimeR for multiplex amplification of highly diverse templates. *Journal of
Immunological Methods* 2020;480:112752. doi:[10.1016/j.jim.2020.112752](https://doi.org/10.1016/j.jim.2020.112752).
`citation("openPrimeR")` gives the references in the package.

Moving from v1? See the vignette "Migrating from openPrimeR 1 to openPrimeR 2".

## Changelog

Take a look at the [CHANGELOG](inst/NEWS) to view recent changes to the project.

