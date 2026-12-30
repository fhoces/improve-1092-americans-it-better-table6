# Improvement report: IT, people management and US multinationals in the European firm panel

| | |
|---|---|
| Study | Americans Do IT Better: US Multinationals and the Productivity Miracle |
| Authors | Nicholas Bloom, Raffaella Sadun, John Van Reenen, 2012 |
| Version used | American Economic Review 102(1), 167-201, February 2012 (https://doi.org/10.1257/aer.102.1.167), read from the copy linked on the first author's research page. Earlier version: NBER Working Paper 13085, 2007. |
| Census score before | 3 of 6: the main data are private (UK establishment data on the ONS Virtual Micro Lab, by application), and the code needs licensed software (Stata) |
| Census score after | 5 of 6: Table 6 runs from the authors' processed file and matches; marks "our code", "the authors' processed data", "a secondary output" |
| Date | 26 December 2026 |
| Done by | Claude Opus 5.5, under the census project's improvement protocol |
| Cost | 4.10 dollars at API list prices: 2.39 for the searches, the code and its checks and 1.71 for the second check and this repository |

## 1. Summary
**The headline results of the paper (Tables 1 to 5, the UK establishment panel) are not computed here.** They need confidential UK microdata held by the Office for National Statistics.

The authors published a replication package with Stata code and, for the European firm panel, an already processed data file. This repository adds a Python program that reads the authors' Stata do-file and runs Table 6 of the article on that file, without Stata. All 76 printed numbers of Table 6 agree, including the key coefficient on people management times IT intensity in column 4, 0.1404 (standard error 0.0344). The new score means that a result about the study's own technology (IT) can be run again, with free software, from the authors' processed data.

## 2. What the authors published
- A replication package on openICPSR, project 112490, version V1 (https://doi.org/10.3886/E112490V1). It holds a readme, Stata do-files and logs for the UK tables, and a folder for the European results with three processed data files (replicate.dta among them), the do-file Table6_C2.do, its log and the result file Table6.csv.
- The readme says that the UK data are on the ONS Virtual Micro Lab and that researchers who want them should contact the ONS. The package holds no UK data.
- Searched on 26 December 2026: DataCite by title (only this package, with and without its version suffix), GitHub repositories by title (none), the article page of the Centre for Economic Performance (no file), and the first author's research page (a link to the published article, used here to read Table 6).

## 3. What was improved
`improved/code/run_all.py` reads the authors' do-file and takes from it the eight regressions of Table 6: the dependent variable, the regressors (with Stata's wildcards and ranges resolved against the data), the sample condition, the weights, the absorbed fixed effects and the clustering variable. No list of variables is typed in our code. The two lines that make the country by year dummies (`egen` and `tab`) are written out by hand from the do-file; the powers of the coverage ratio are read from its `gen` lines. It rebuilds the country by year dummies and the powers of the coverage ratio as the do-file does, then estimates each regression as Stata's `areg` does: fixed effects absorbed by a weighted within transformation, analytic weights, collinear regressors dropped, standard errors clustered by firm with Stata's small-sample factor, and Wald tests with G-1 degrees of freedom.

It then compares every result with three targets: the printed Table 6 of the article, the authors' own result file Table6.csv, and the authors' Stata log, which prints each coefficient to seven digits.

## 4. How it was checked
- Main number, fixed before any run: Table 6, column 4, people management times ln(computers per employee). Ours 0.140431 (standard error 0.034381); printed 0.1404 (0.0344). Gap 0.02 percent; the rule was within 4 percent and the same sign.
- Printed Table 6: 76 of 76 numbers as printed (coefficient, standard error and stars together for 50 cells; observations for 8 columns; 720 and 1,828 firms as in the table note; 10 test p-values).
- The authors' Table6.csv: 62 of 62 cells equal at its four decimals, including the variables that Stata omits in the firm fixed effects columns.
- The authors' log: 99 of 99 coefficients and standard errors within one part in 100,000 (worst 2.6 in a million, the rounding of the log); observations, clusters and test p-values of all 8 columns equal.
- Tests that must fail, and do: without the weights the key coefficient is 0.1157; with people management shuffled across firms it is -0.0114; without the industry fixed effects it is 0.1143. A printed target moved by 0.01 is reported as a failure.
- On the first run, columns 1 to 4, 7 and 8 and the main number matched. The standard errors of columns 5 and 6 (firm fixed effects) were about 0.09 percent too large, because variables constant within a firm were left with rounding noise instead of exact zeros and were not dropped. After they were dropped, as Stata does, all cells matched. The main number did not move.
- A run from a clean copy gives the same files.
- A diagnostic: computing the powers of the coverage ratio in double instead of single precision changes the key coefficient only in the eighth decimal.

## 5. What it does not do
- It does not compute Tables 1 to 5, the UK establishment results of the paper, which need confidential ONS data.
- It does not rebuild replicate.dta from its sources (the CEP management survey, Harte-Hanks IT data and company accounts); it starts from the authors' processed file.
- It does not compute Table C2 of the appendix or the further tests at the end of the do-file, though the same code would serve.

## 6. Choices the paper does not state
Each is listed with its place in the paper or the authors' code in `improved/out/choices.tsv`. The ones that matter: Stata's wildcard `cy*` also takes the group variable itself, which is collinear with the dummies and drops out; the powers of the coverage ratio are stored in single precision, as Stata's `gen` does; the small-sample factor of the clustered errors counts the absorbed fixed effects, as `areg` does; regressors constant within a firm are dropped in columns 5 and 6.

## 7. How to get the data
The data file replicate.dta, the do-file Table6_C2.do, the result file Table6.csv and the log table6_c2.log are in the authors' package on openICPSR, project 112490, version V1 (https://doi.org/10.3886/E112490V1), folder European-Results. Downloading it needs a free openICPSR account. This repository holds none of these files. Their checksums are in `improved/inputs/SOURCES.tsv`.

## 8. How to run it
From the folder `improved/`. Python 3 with pandas, numpy and scipy (run with Python 3.11, pandas 2.2, numpy 1.26, scipy 1.13). Put the four files named in section 7 in `inputs/` and run

`python3 code/run_all.py inputs`

It writes `out/table6_ours.csv` and `out/checks.txt`, and stops with a clear message if an input is missing. It runs in a few seconds. The folder of the authors' package that holds the four files (European-Results) can also be given in place of `inputs`.

## 9. Files
All in `improved/`.
- `code/run_all.py`: the program and all checks. `code/diagnostic_precision.py`: the single-precision diagnostic, run the same way.
- `test/printed_table6.tsv`: the printed Table 6, typed from page 196 of the article, with the authors' variable names. It is read only by the checks, never to compute a result.
- `inputs/SOURCES.tsv`: the address and checksum of each input.
- `out/`: our Table 6, the checks and the choices.
- `log/frozen.txt`: the main number, the match rule and the choices, written before any run, with one dated addition made after the first run. `log/diagnostic_precision.txt`: the output of the diagnostic.

## Note of 29 December 2026: the 10 percent match rule

On 29 December 2026 the project lead changed the census project's match rule: a re-run number matches when it is within 10 percent of the printed number and in the same direction. The condition that it also round to the printed digits was dropped, and a printed bound is compared as the printed number. The rules for a match stated in this file are those in force when it was written (within 4 percent, and in some cases rounding to the printed digits). Under the new rule the level of this study, 5 of 6, does not change.
