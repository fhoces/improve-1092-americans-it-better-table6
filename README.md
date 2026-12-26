# Improvement of "Americans Do I.T. Better: US Multinationals and the Productivity Miracle" (Bloom, Sadun and Van Reenen)

American Economic Review 102(1), 167-201, February 2012 (https://doi.org/10.1257/aer.102.1.167). Earlier version: NBER Working Paper 13085, 2007.

**What was improved, and how it was checked: see the report, [IMPROVEMENT-REPORT.md](IMPROVEMENT-REPORT.md).**

This repository holds one improvement made by the census of quantitative analyses of AI and the US economy: a Python program that reads the
authors' Stata do-file and runs Table 6 of the article (the European firm panel: IT, people management and US ownership) on the authors'
processed data file, without Stata. All 76 printed numbers of Table 6 agree. The headline results of the paper (Tables 1 to 5, the UK
establishment panel) are not computed: they need confidential data held by the UK Office for National Statistics.
Everything is in `improved/`. It holds none of the authors' materials and no input data.

## Where to get the original materials

- **The paper**: https://doi.org/10.1257/aer.102.1.167 (journal page). A copy is linked from the first author's research page, https://nbloom.people.stanford.edu/research.
- **The authors' replication package** (openICPSR project 112490, version V1, free account needed): https://doi.org/10.3886/E112490V1. The four files used
  here are in its folder `ADIB_Posted_Dec2011/European-Results`: `replicate.dta`, `Table6_C2.do`, `Table6.csv` and `table6_c2.log`. Their sha256 are in
  `improved/inputs/SOURCES.tsv`.
- **The UK establishment data** behind Tables 1 to 5: private, on the ONS Virtual Micro Lab, by application to the ONS.

## Running

Python 3 with pandas, numpy and scipy. From `improved/`, with the four files in `inputs/`:

    python3 code/run_all.py inputs

It takes a few seconds and writes our Table 6 and the checks to `out/`. It stops with a clear message when an input is missing, and exits with an error when a check fails.
