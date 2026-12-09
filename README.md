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

Moving from v1? See the vignette "Migrating from openPrimeR 1 to openPrimeR 2".

## More information
There is a [Conda repository for openPrimeR available](https://anaconda.org/bioconda/bioconductor-openprimer/badges).

## Changelog

Take a look at the [CHANGELOG](inst/NEWS) to view recent changes to the project.

