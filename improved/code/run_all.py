"""Table 6 of Bloom, Sadun and Van Reenen (2012), "Americans Do IT Better", run in Python.

The specification is read from the authors' do-file (Table6_C2.do): each `eststo:areg` line of its
Table 6 part is parsed and estimated as Stata's areg would (absorbed fixed effects, analytic weights,
standard errors clustered by firm). The data are the authors' processed file replicate.dta.

Usage:  python3 code/run_all.py <inputs folder> [<output folder>]
The inputs folder must hold replicate.dta, Table6_C2.do, Table6.csv and table6_c2.log (all from the
authors' package, openICPSR 112490 V1). The printed table is read from test/printed_table6.tsv.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
NEEDED = ["replicate.dta", "Table6_C2.do", "Table6.csv", "table6_c2.log"]


# ---------------------------------------------------------------- the do-file
def table6_commands(do_text):
    """The areg commands of the Table 6 part (before `esttab using Table6.csv`), each with its tests."""
    part = do_text.split("esttab  using Table6.csv")[0]
    cmds = []
    for line in part.splitlines():
        s = line.strip()
        if s.startswith("eststo:areg") or s.startswith("eststo: areg"):
            cmds.append({"line": s, "tests": []})
        elif s.startswith("test ") and cmds:
            a, b = s[5:].split("=")
            cmds[-1]["tests"].append((a.strip(), b.strip()))
    return cmds


def gen_powers(do_text):
    """`gen cK=cover^K` lines: (new name, source, power)."""
    return [(m.group(1), m.group(2), int(m.group(3)))
            for m in re.finditer(r"^gen (\w+)=(\w+)\^(\d+)\s*$", do_text, re.M)]


def parse_areg(line):
    s = re.sub(r"^eststo:\s*areg\s+", "", line)
    body, opts = s.split(",", 1)
    weight = None
    m = re.search(r"\[aw=(\w+)\]", body)
    if m:
        weight = m.group(1)
        body = body.replace(m.group(0), " ")
    cond = None
    m = re.search(r"\bif\s+(\w+)~=\.", body)
    if m:
        cond = m.group(1)
        body = body[:m.start()]
    toks = body.split()
    cluster = re.search(r"cluster\((\w+)\)", opts).group(1)
    absorb = re.search(r"ab\((\w+)\)", opts).group(1)
    return {"dep": toks[0], "rhs": toks[1:], "weight": weight, "if": cond, "cluster": cluster, "absorb": absorb}


def expand(tokens, order):
    """Stata varlist rules: a* wildcard and a-b range, against the order of variables in the data."""
    out = []
    for t in tokens:
        if t.endswith("*"):
            out += [v for v in order if v.startswith(t[:-1])]
        elif "-" in t:
            a, b = t.split("-")
            out += order[order.index(a): order.index(b) + 1]
        else:
            if t not in order:
                raise SystemExit(f"variable {t} not in the data")
            out.append(t)
    return out


# ---------------------------------------------------------------- the data
def prepare(df, do_text):
    """egen cyear=group(cty year); tab cyear, gen(cy); gen cK=cover^K stored as float (single precision)."""
    df = df.copy()
    ok = df["cty"].astype(str).str.len().gt(0) & df["year"].notna()
    keys = sorted(set(zip(df.loc[ok, "cty"], df.loc[ok, "year"])))
    code = {k: i + 1 for i, k in enumerate(keys)}
    df["cyear"] = [code[(c, y)] if o else np.nan for c, y, o in zip(df["cty"], df["year"], ok)]
    new = {}
    for k in range(1, len(keys) + 1):
        new[f"cy{k}"] = np.where(df["cyear"].isna(), np.nan, (df["cyear"] == k).astype(float))
    df = pd.concat([df, pd.DataFrame(new, index=df.index)], axis=1)
    for name, src, p in gen_powers(do_text):
        df[name] = (df[src].astype(np.float64) ** p).astype(np.float32)
    return df


# ---------------------------------------------------------------- areg
def areg(df, spec, order, noweight=False, noabsorb=False):
    rhs = expand(spec["rhs"], order)
    used = [spec["dep"]] + rhs + [spec["cluster"], spec["absorb"]] + ([spec["weight"]] if spec["weight"] else [])
    used = list(dict.fromkeys(used))                 # the weight can also be a regressor (cover)
    d = df[used].astype(np.float64)
    keep = d.notna().all(axis=1)
    if spec["if"]:
        keep &= df[spec["if"]].notna()
    d = d[keep]
    n = len(d)
    w = np.ones(n) if (spec["weight"] is None or noweight) else d[spec["weight"]].to_numpy()
    if (w <= 0).any():
        raise SystemExit("non-positive weight in the estimation sample")
    w = w * n / w.sum()                              # analytic weights sum to N
    grp = np.zeros(n, dtype=int) if noabsorb else pd.factorize(d[spec["absorb"]])[0]
    ngrp = grp.max() + 1

    def demean(a):
        a = np.asarray(a, dtype=np.float64)
        sw = np.bincount(grp, weights=w, minlength=ngrp)
        if a.ndim == 1:
            return a - (np.bincount(grp, weights=w * a, minlength=ngrp) / sw)[grp]
        out = np.empty_like(a)
        for j in range(a.shape[1]):
            out[:, j] = a[:, j] - (np.bincount(grp, weights=w * a[:, j], minlength=ngrp) / sw)[grp]
        return out

    y = demean(d[spec["dep"]].to_numpy())
    Xraw = d[rhs].to_numpy()
    X = demean(Xraw)
    # a regressor that is constant within the absorbed groups is left with rounding noise only: treat it as zero
    scale = np.sqrt((Xraw ** 2 * w[:, None]).sum(axis=0))
    X[:, np.sqrt((X ** 2 * w[:, None]).sum(axis=0)) <= 1e-9 * np.maximum(scale, 1e-300)] = 0.0
    # drop collinear regressors in order (later ones go), as Stata's _rmcoll does
    sq = np.sqrt(w)
    kept, basis = [], []
    for j in range(X.shape[1]):
        v = X[:, j] * sq
        nv = np.linalg.norm(v)
        if nv == 0:
            continue
        r = v.copy()
        for q in basis:
            r -= q * (q @ r)
        for q in basis:                              # second pass for stability
            r -= q * (q @ r)
        if np.linalg.norm(r) / nv > 1e-7:
            kept.append(j)
            basis.append(r / np.linalg.norm(r))
    Xk = X[:, kept]
    names = [rhs[j] for j in kept]
    XtWX = Xk.T @ (Xk * w[:, None])
    inv = np.linalg.inv(XtWX)
    b = inv @ (Xk.T @ (w * y))
    e = y - Xk @ b
    cl = pd.factorize(d[spec["cluster"]])[0]
    G = cl.max() + 1
    S = np.zeros((G, len(kept)))
    np.add.at(S, cl, Xk * (w * e)[:, None])
    K = len(kept) + ngrp                              # regressors + constant + (groups - 1)
    q = (n - 1) / (n - K) * G / (G - 1)
    V = q * inv @ (S.T @ S) @ inv
    res = {"b": dict(zip(names, b)), "se": dict(zip(names, np.sqrt(np.diag(V)))), "N": n, "G": G,
           "groups": ngrp, "omitted": [rhs[j] for j in range(len(rhs)) if j not in kept], "names": names, "V": V}
    res["p_t"] = {k: 2 * stats.t.sf(abs(res["b"][k] / res["se"][k]), G - 1) for k in names}
    return res


def ftest(res, a, b):
    i, j = res["names"].index(a), res["names"].index(b)
    diff = res["b"][a] - res["b"][b]
    var = res["V"][i, i] + res["V"][j, j] - 2 * res["V"][i, j]
    F = diff ** 2 / var
    return F, stats.f.sf(F, 1, res["G"] - 1)


def stars(p):
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.10 else ""


# ---------------------------------------------------------------- the authors' outputs
def read_esttab(path):
    rows = [[c.strip('="') for c in ln.strip().split(",")] for ln in Path(path).read_text().splitlines()]
    out, last = {}, None
    for r in rows[3:]:
        if r[0] == "N":
            for c, v in enumerate(r[1:], 1):
                out[("N", c)] = (v, None, "")
        elif r[0]:
            last = r[0]
            for c, v in enumerate(r[1:], 1):
                if v:
                    out[(last, c)] = [v.rstrip("*"), None, v[len(v.rstrip("*")):]]
        else:
            for c, v in enumerate(r[1:], 1):
                if v and (last, c) in out:
                    out[(last, c)][1] = v.strip("()")
    return out


def read_log(path, ncols):
    """Coefficient, standard error, N and clusters of the first ncols areg blocks; F-test p-values."""
    blocks = re.split(r"\n\. eststo:\s*areg", Path(path).read_text())[1:ncols + 1]
    out = []
    for blk in blocks:
        coef = {}
        for m in re.finditer(r"^\s*([\w~]+) \|\s+(-?[\d.]+(?:e[-+]\d+)?)\s+(-?[\d.]+)\s", blk, re.M):
            coef[m.group(1)] = (float(m.group(2)), float(m.group(3)))
        N = int(re.search(r"Number of obs =\s+(\d+)", blk).group(1))
        G = int(re.search(r"adjusted for (\d+) clusters", blk).group(1))
        ps = [float(x) for x in re.findall(r"Prob > F =\s+([\d.]+)", blk.split("stored)")[1])]
        out.append({"coef": coef, "N": N, "G": G, "p": ps})
    return out


def log_name(abbr, names):
    if "~" not in abbr:
        return abbr if abbr in names else None
    a, b = abbr.split("~")
    hit = [n for n in names if n.startswith(a) and n.endswith(b)]
    return hit[0] if len(hit) == 1 else None


def as_printed(x, s):
    dec = len(s.split(".")[1]) if "." in s else 0
    return abs(round(x, dec) - float(s)) < 0.5 * 10 ** (-dec) * 1e-6 + 1e-12


# ---------------------------------------------------------------- main
def run(inputs, outdir):
    inputs, outdir = Path(inputs), Path(outdir)
    for f in NEEDED:
        if not (inputs / f).exists():
            raise SystemExit(f"STOP: input missing: {inputs / f}")
    outdir.mkdir(parents=True, exist_ok=True)
    do_text = (inputs / "Table6_C2.do").read_text(errors="replace")
    raw = pd.read_stata(inputs / "replicate.dta", convert_categoricals=False)
    df = prepare(raw, do_text)
    order = list(df.columns)
    cmds = table6_commands(do_text)
    results = []
    for c in cmds:
        spec = parse_areg(c["line"])
        r = areg(df, spec, order)
        r["spec"], r["tests"] = spec, [(a, b, *ftest(r, a, b)) for a, b in c["tests"]]
        results.append(r)

    # our table
    rows = []
    for col, r in enumerate(results, 1):
        for k in r["names"]:
            rows.append({"column": col, "variable": k, "coef": r["b"][k], "se": r["se"][k], "stars": stars(r["p_t"][k])})
        rows.append({"column": col, "variable": "N", "coef": r["N"], "se": np.nan, "stars": ""})
        rows.append({"column": col, "variable": "clusters", "coef": r["G"], "se": np.nan, "stars": ""})
        for a, b, F, p in r["tests"]:
            rows.append({"column": col, "variable": f"test {a}={b}", "coef": F, "se": p, "stars": ""})
    pd.DataFrame(rows).to_csv(outdir / "table6_ours.csv", index=False, float_format="%.10g")

    lines, fails = [], 0

    def check(ok, text):
        nonlocal fails
        fails += (not ok)
        lines.append(("passed\t" if ok else "FAILED\t") + text)

    # 1. printed table (match rule)
    pr = pd.read_csv(ROOT / "test" / "printed_table6.tsv", sep="\t", comment="#", header=None, dtype=str,
                     names=["kind", "variable", "column", "value", "se", "stars", "label"]).fillna("")
    main = pr[(pr.kind == "coef") & (pr.variable == "lpcemp_peeps") & (pr.column == "4")].iloc[0]
    r4 = results[3]
    b4, s4 = r4["b"]["lpcemp_peeps"], r4["se"]["lpcemp_peeps"]
    gap = abs(b4 / float(main.value) - 1)
    check(gap <= 0.04 and np.sign(b4) == np.sign(float(main.value)),
          f"MAIN Table 6 col 4 People management x ln(C/L): ours {b4:.6f} (se {s4:.6f}), printed {main.value} ({main.se}); gap {100*gap:.3f}% (rule: within 4%, same sign)")
    n_ok = n_all = 0
    for p in pr.itertuples():
        r = results[int(p.column) - 1]
        if p.kind == "coef":
            if p.variable not in r["b"]:
                check(False, f"printed col {p.column} {p.variable}: not estimated (omitted)"); continue
            b, s = r["b"][p.variable], r["se"][p.variable]
            ok = as_printed(b, p.value) and as_printed(s, p.se) and stars(r["p_t"][p.variable]) == p.stars
            txt = f"printed col {p.column} {p.variable}: ours {b:.4f} ({s:.4f}) {stars(r['p_t'][p.variable])}, printed {p.value} ({p.se}) {p.stars}"
        elif p.kind == "nobs":
            ok, txt = r["N"] == int(p.value), f"printed col {p.column} N: ours {r['N']}, printed {p.value}"
        elif p.kind == "clusters":
            ok, txt = r["G"] == int(p.value), f"printed col {p.column} firms (clusters): ours {r['G']}, printed {p.value}"
        else:
            a, b = p.variable.split("=")
            hit = [t for t in r["tests"] if {t[0], t[1]} == {a, b}]
            pv = hit[0][3] if hit else np.nan
            ok, txt = bool(hit) and as_printed(pv, p.value), f"printed col {p.column} p-value test {p.variable}: ours {pv:.4f}, printed {p.value}"
        n_all += 1; n_ok += ok
        check(ok, txt)
    summary = [f"PRINTED TABLE 6: {n_ok} of {n_all} printed numbers (coefficient, standard error and stars together; N; firms; test p-values) as printed"]

    # 2. Table6.csv of the authors (every cell, 4 decimals)
    et = read_esttab(inputs / "Table6.csv")
    e_ok = e_all = 0
    for (var, col), (v, se, st) in et.items():
        r = results[col - 1]
        if var == "N":
            ok = str(r["N"]) == v
            txt = f"Table6.csv col {col} N: ours {r['N']}, authors {v}"
        elif var.startswith("o."):
            ok = var[2:] in r["omitted"]
            txt = f"Table6.csv col {col} {var}: omitted in ours: {ok}"
        else:
            b, s = r["b"].get(var, np.nan), r["se"].get(var, np.nan)
            ok = var in r["b"] and as_printed(b, v) and as_printed(s, se) and stars(r["p_t"][var]) == st
            txt = f"Table6.csv col {col} {var}: ours {b:.4f} ({s:.4f}), authors {v}{st} ({se})"
        e_all += 1; e_ok += ok
        check(ok, txt)
    summary.append(f"AUTHORS' Table6.csv: {e_ok} of {e_all} cells equal at the file's digits")

    # 3. the authors' log (full printed precision, intermediate target)
    lg = read_log(inputs / "table6_c2.log", len(results))
    worst, l_all, l_ok = 0.0, 0, 0
    for col, (r, L) in enumerate(zip(results, lg), 1):
        check(r["N"] == L["N"] and r["G"] == L["G"], f"log col {col}: N ours {r['N']} log {L['N']}; clusters ours {r['G']} log {L['G']}")
        for abbr, (lb, lse) in L["coef"].items():
            if abbr in ("_cons",) or abbr.startswith("cy"):
                continue                               # constant and country-year dummies: normalisation differs
            name = log_name(abbr, r["names"])
            if name is None:
                continue
            rel_b = abs(r["b"][name] - lb) / max(abs(lb), 1e-12)
            rel_s = abs(r["se"][name] - lse) / max(abs(lse), 1e-12)
            ok = rel_b < 1e-5 and rel_s < 1e-5
            worst = max(worst, rel_b, rel_s)
            l_all += 1; l_ok += ok
            check(ok, f"log col {col} {name}: ours {r['b'][name]:.7g} ({r['se'][name]:.7g}), log {lb:.7g} ({lse:.7g})")
        ps = [t[3] for t in r["tests"]]
        check(len(ps) == len(L["p"]) and all(abs(a - b) < 0.00005 for a, b in zip(ps, L["p"])),
              f"log col {col} test p-values: ours {[round(x, 4) for x in ps]}, log {L['p']}")
    summary.append(f"AUTHORS' LOG: {l_ok} of {l_all} coefficients and standard errors within 1e-5 relative (worst {worst:.2e}); constant and country-year dummies not compared")

    # 4. tests that must fail
    spec4 = results[3]["spec"]
    t1 = areg(df, spec4, order, noweight=True)["b"]["lpcemp_peeps"]
    rng = np.random.default_rng(20261226)
    dfs = df.copy()
    firms = dfs["company_code"].dropna().unique()
    perm = dict(zip(firms, rng.permutation(firms)))
    pe = dfs.groupby("company_code")["peeps"].first()
    dfs["peeps"] = dfs["company_code"].map(lambda c: pe.get(perm.get(c), np.nan)).astype(np.float32)
    dfs.loc[df["peeps"].isna(), "peeps"] = np.nan
    dfs["lpcemp_peeps"] = (dfs["lpcemp"].astype(np.float64) * dfs["peeps"].astype(np.float64)).astype(np.float32)
    t2 = areg(dfs, spec4, order)["b"]["lpcemp_peeps"]
    t3 = areg(df, spec4, order, noabsorb=True)["b"]["lpcemp_peeps"]
    target = float(main.value)
    for name, v in [("t1 no weights", t1), ("t2 people management shuffled across firms", t2), ("t3 no industry fixed effects", t3)]:
        g = abs(v / target - 1)
        check(not (g <= 0.04), f"must fail, {name}: col 4 People management x ln(C/L) {v:.4f}, gap {100*g:.1f}% from printed {main.value}")
    planted = as_printed(b4, f"{target + 0.01:.4f}")
    check(not planted, f"must fail, planted error: printed main number moved by 0.01 to {target + 0.01:.4f}; comparison says match: {planted}")

    head = [f"Table 6 of Bloom, Sadun and Van Reenen (2012), run in Python from the authors' processed file replicate.dta",
            f"Main number: column 4, People management x ln(C/L): ours {b4:.4f} (se {s4:.4f}); printed {main.value} ({main.se})"] + summary + \
           [f"ALL CHECKS: {len(lines) - fails} passed, {fails} failed", ""]
    (outdir / "checks.txt").write_text("\n".join(head + lines) + "\n")
    print("\n".join(head))
    return fails


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: python3 code/run_all.py <inputs folder> [<output folder>]")
    out = sys.argv[2] if len(sys.argv) > 2 else ROOT / "out"
    sys.exit(1 if run(sys.argv[1], out) else 0)
