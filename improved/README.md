# Americans Do I.T. Better (Bloom, Sadun and Van Reenen, 2012): Table 6 in Python

The report is in [../IMPROVEMENT-REPORT.md](../IMPROVEMENT-REPORT.md).

- `code/run_all.py`: the one command. It parses the Table 6 regressions from the authors' do-file, runs them and checks every result.
- `code/diagnostic_precision.py`: a diagnostic, single against double precision for the powers of the coverage ratio.
- `inputs/SOURCES.tsv`: address and sha256 of the four input files. Put them in this folder.
- `test/printed_table6.tsv`: the 76 printed numbers of Table 6 (page 196 of the article), used only as targets.
- `out/`: our Table 6, the checks and the choices.
- `log/frozen.txt`: the main number, the rule and the choices, written before the first run, with one dated addition made after it.
