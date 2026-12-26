"""Diagnostic only (not a check): does storing cover^2..cover^5 in single precision, as Stata's gen does, change Table 6 column 4?"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_all as ra
inp = Path(sys.argv[1])
do = (inp / "Table6_C2.do").read_text(errors="replace")
df = ra.prepare(pd.read_stata(inp / "replicate.dta", convert_categoricals=False), do)
spec = ra.parse_areg(ra.table6_commands(do)[3]["line"])
a = ra.areg(df, spec, list(df.columns))
for name, src, p in ra.gen_powers(do):
    df[name] = df[src].astype(np.float64) ** p
b = ra.areg(df, spec, list(df.columns))
for k in ["lpcemp_peeps", "lpcemp_du_usa_mu"]:
    print(f"{k}: float c2-c5 {a['b'][k]:.8f} ({a['se'][k]:.8f}); double c2-c5 {b['b'][k]:.8f} ({b['se'][k]:.8f})")
