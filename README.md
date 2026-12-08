[![Build Status](https://travis-ci.org/matdoering/openPrimeR.svg?branch=master)](https://travis-ci.org/matdoering/openPrimeR)[![codecov](https://codecov.io/gh/matdoering/openPrimeR/branch/master/graph/badge.svg)](https://codecov.io/gh/matdoering/openPrimeR) 

# openPrimeR

## Synopsis
openPrimeR designs and checks a single multiplex PCR primer set that amplifies many divergent templates in one
reaction.

A multiplex PCR amplifies many targets at once, for example every V gene of an antibody repertoire. It needs a small
set of primers that together bind all templates and do not bind each other. openPrimeR takes your template sequences
and either checks an existing primer set or designs a new one. It scores how well each primer binds each template,
allows degenerate bases, keeps the amino acid sequence of the region you want to express, and repairs primer dimers
and unwanted products. For every template it does not cover, it tells you why. Antibody primer sets designed with
openPrimeR v1 were tested experimentally (Kreer et al. 2020). v2 is a new implementation that handles thousands of
templates on a laptop.

* **Lab-tested.** The IGHV, IGKV and IGLV primer sets designed with openPrimeR v1 were tested on immunoglobulin
  variable gene libraries and found highly effective for isolating human antibodies.
* **Fast.** On a 4-core laptop, about 100 templates take a few seconds, 1,000 take under 10 seconds, and 5,000 take
  about 7 minutes.
* **Small sets where the templates allow.** The design minimizes the number of primers at full coverage and shows what
  dropping each primer costs. How small the set gets depends on how variable your templates are.
* **One workflow.** Evaluation, design, report and export in one package, with no external programs to install.
* **Explains its results.** It gives a lower bound on the set size, coverage by set size, and the reason each
  uncovered template is missed.

It searches for binding only within the templates you provide. Template sets above 5,000 are untested. It designs
primer sets for defined regions, not for tiling a whole genome.

Moving from v1? See the vignette "Migrating from openPrimeR 1 to openPrimeR 2".

## More information
There is a [Conda repository for openPrimeR available](https://anaconda.org/bioconda/bioconductor-openprimer/badges).

## Changelog

Take a look at the [CHANGELOG](inst/NEWS) to view recent changes to the project.

