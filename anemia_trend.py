"""Episode 6 (iron and anemia), part 2: 25 years of blood tests, and the puzzle.

CDC NHANES 1999-2023, US females aged 12-49, plus men aged 20-49 as a comparison.

Usage: python -I anemia_trend.py OUT_DIR RAW_DIR [RAW_DIR ...]     Writes OUT_DIR/anemia_trend.json

Parts
  A  Benchmark: anemia in non-pregnant women aged 20-45, against Xiao 2026
  B  Trends, 1999-2000 to 2021-23, with and without the ferritin test changes
  C  Change to 2021-23, from four different starting surveys
  D  Who changed most: 1999-2002 against 2021-23
  E  The puzzle: of the women low in iron, how many are also anemic?
  F  Is the last jump only in women? Hemoglobin in men, and a check of the survey weights

The analysis plan and its go/no-go rules were written and approved on 21 Dec 2026, before this first ran.
Parts C, E and F, and the subgroups in D, were chosen after seeing the main trend: treat them as exploratory.

CDC changed its ferritin test three times. Every year is put on today's test with CDC's own equations:
  BioRad (1999-2002) -> Hitachi (2003-08)    piecewise, from the L06TFR_C notes
  Hitachi            -> Roche E170 (2009-10) log-linear, from the FERTIN_F notes
  Roche E170         -> Roche e601 (2015 on) linear, from the FERTIN_I notes
2003-04 values (LBDFER) are already on the Hitachi scale. Ferritin wasn't measured in 2011-14.
The margins of error don't include the error in these conversions.

Definitions (low in iron, anemia) are the same as in iron_lines.py. Trends are standardised to the average age mix
of the 11 surveys, so a change in age can't make a trend. Each margin of error uses its own survey's design.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nhanes_lib import diff, estimate, fmt, read  # noqa: E402

if len(sys.argv) < 3:
    sys.exit(f"usage: python -I {Path(sys.argv[0]).name} OUT_DIR RAW_DIR [RAW_DIR ...]")
OUT, DIRS = Path(sys.argv[1]), sys.argv[2:]
OUT.mkdir(parents=True, exist_ok=True)

# survey, demographics, blood count, ferritin file, column, test, CRP file, column, factor to mg/L, weight
SURVEYS = [
    ("1999-2000", "DEMO", "LAB25", "LAB06", "LBXFER", "biorad", "LAB11", "LBXCRP", 10, "WTMEC2YR"),
    ("2001-2002", "DEMO_B", "L25_B", "L06_B", "LBXFER", "biorad", "L11_B", "LBXCRP", 10, "WTMEC2YR"),
    ("2003-2004", "DEMO_C", "L25_C", "L06TFR_C", "LBDFER", "hitachi", "L11_C", "LBXCRP", 10, "WTMEC2YR"),
    ("2005-2006", "DEMO_D", "CBC_D", "FERTIN_D", "LBXFER", "hitachi", "CRP_D", "LBXCRP", 10, "WTMEC2YR"),
    ("2007-2008", "DEMO_E", "CBC_E", "FERTIN_E", "LBXFER", "hitachi", "CRP_E", "LBXCRP", 10, "WTMEC2YR"),
    ("2009-2010", "DEMO_F", "CBC_F", "FERTIN_F", "LBXFER", "e170", "CRP_F", "LBXCRP", 10, "WTMEC2YR"),
    ("2011-2012", "DEMO_G", "CBC_G", None, None, None, None, None, None, "WTMEC2YR"),
    ("2013-2014", "DEMO_H", "CBC_H", None, None, None, None, None, None, "WTMEC2YR"),
    ("2015-2016", "DEMO_I", "CBC_I", "FERTIN_I", "LBXFER", "e601", "HSCRP_I", "LBXHSCRP", 1, "WTMEC2YR"),
    ("2017-Mar 2020", "P_DEMO", "P_CBC", "P_FERTIN", "LBXFER", "e601", "P_HSCRP", "LBXHSCRP", 1, "WTMECPRP"),
    ("2021-2023", "DEMO_L", "CBC_L", "FERTIN_L", "LBXFER", "e601", "HSCRP_L", "LBXHSCRP", 1, "WTPH2YR"),
]
NAMES, FIRST, LAST = [s[0] for s in SURVEYS], "1999-2000", "2021-2023"


def to_todays_test(x, test):
    x = np.asarray(x, dtype=float)
    if test == "biorad":
        x = np.where(x <= 25, 1.2534 * x + 1.4683, np.where(x <= 65, 1.2001 * x + 1.4693, 1.0791 * x + 4.8183))
        test = "hitachi"
    if test == "hitachi":
        x = 10 ** (0.989 * np.log10(x) + 0.049)
        test = "e170"
    if test == "e170":
        x = 0.2243 + 1.079 * x
    return x


def load():
    frames, used = [], {}
    for name, demo, cbc, ferritin, fcol, test, crp, ccol, factor, weight in SURVEYS:
        d = read(demo, DIRS)
        d = d[["SEQN", "RIAGENDR", "RIDAGEYR", "RIDEXPRG", "RIDRETH1", "SDMVSTRA", "SDMVPSU"]
              + [c for c in ("WTMEC2YR", "WTMECPRP") if c in d]]
        d = d.merge(read(cbc, DIRS)[["SEQN", "LBXHGB"] + ([weight] if weight == "WTPH2YR" else [])], on="SEQN", how="left")
        d["fer_raw"] = d["fer"] = d["crp"] = np.nan
        if ferritin:
            f = read(ferritin, DIRS).set_index("SEQN")[fcol]
            c = read(crp, DIRS).set_index("SEQN")[ccol] * factor
            d["fer_raw"], d["crp"] = d.SEQN.map(f), d.SEQN.map(c)
            d["fer"] = to_todays_test(d.fer_raw, test)
        d["w"], d["w_exam"], used[name] = d[weight], d.get("WTMEC2YR", np.nan), d[weight].name
        d["survey"] = name
        frames.append(d)
    return pd.concat(frames, ignore_index=True).rename(columns={"SDMVSTRA": "strata", "SDMVPSU": "psu", "RIDAGEYR": "age", "LBXHGB": "hgb"}), used


A, WEIGHTS = load()
preg, inflamed = A.RIDEXPRG == 1, A.crp > 5
women = (A.RIAGENDR == 2) & A.age.between(12, 49)
A["agegrp"] = pd.cut(A.age, [11.5, 19.5, 29.5, 39.5, 49.5], labels=["12-19", "20-29", "30-39", "40-49"]).astype(object)
A["anemia"] = np.where(A.hgb.isna(), np.nan, np.where(preg, A.hgb < 11, A.hgb < 12)).astype(float)
A["anemia_men"] = np.where(A.hgb.isna(), np.nan, A.hgb < 13).astype(float)
full = A.fer.notna() & A.crp.notna() & A.hgb.notna()
flag = lambda x: pd.Series(np.where(full, x, np.nan).astype(float), index=A.index)  # noqa: E731
A["low_old"] = flag(np.where(inflamed, A.fer < 70, A.fer < 15))
A["low_new"] = flag(np.where(inflamed, A.fer < 100, np.where(preg & (A.hgb < 11), A.fer <= 50, A.fer <= 30)))
A["low_and_anemic"] = flag((A.low_old == 1) & (A.anemia == 1))
A["under15"] = flag(A.fer < 15)
A["under15_unconverted"] = flag(A.fer_raw < 15)
A["inflamed"] = flag(inflamed)

share = A[women & (A.w > 0)].groupby(["survey", "agegrp"]).w.sum()
mix = (share / share.groupby(level="survey").transform("sum")).groupby(level="agegrp").mean()
STD = (mix / mix.sum()).to_dict()
STD_ADULTS = {k: v for k, v in STD.items() if k != "12-19"}


def est(col, dom, surveys, std=None, w="w", scale=1.0):
    """One estimate, using only the rows (and so the strata) of the surveys it is about."""
    m = A.survey.isin(surveys)
    a = A[m]
    return estimate(a, a[col], a[w] * scale, dom[m], by="agegrp" if std else None, std=std)


out = {"weights_used": WEIGHTS, "people_with_hemoglobin": int((women & A.hgb.notna() & (A.w > 0)).sum()),
       "age_mix": {k: round(v, 4) for k, v in STD.items()}}

# A. Benchmark
XIAO = {FIRST: (8.0, 5.8, 10.9), LAST: (14.2, 11.8, 17.1)}
bench = (A.RIAGENDR == 2) & A.age.between(20, 45) & ~preg
out["A_benchmark"] = {s: {"ours": fmt(est("anemia", bench, [s])), "xiao": x} for s, x in XIAO.items()}

# B. Trends
MEASURES = ["anemia", "low_old", "low_new", "low_and_anemic", "under15", "under15_unconverted", "inflamed"]
out["B_trend"] = {m: {s: fmt(est(m, women, [s], STD)) for s in NAMES} for m in MEASURES}

# C. Change to the latest survey
out["C_change"] = {f"{m}, from {s}": diff(est(m, women, [s], STD), est(m, women, [LAST], STD))
                   for s in (FIRST, "2003-2004", "2005-2006", "2009-2010") for m in ("anemia", "low_old", "low_new", "low_and_anemic")}

# D. Groups. The two early surveys are pooled, so their two-year weights are halved
GROUPS = {"ages 12-19": A.age.between(12, 19), "ages 20-49": A.age.between(20, 49),
          "Mexican American": A.RIDRETH1 == 1, "White": A.RIDRETH1 == 3, "Black": A.RIDRETH1 == 4}
out["D_groups"] = {}
for g, dom in GROUPS.items():
    for m in ("anemia", "low_and_anemic", "low_new"):
        row = {"1999-2002": fmt(est(m, women & dom, [FIRST, "2001-2002"], scale=.5)), LAST: fmt(est(m, women & dom, [LAST]))}
        if min(v["n"] for v in row.values()) >= 200:        # our own rule: at least 200 people behind each figure
            out["D_groups"][f"{g}, {m}"] = row

# E. The puzzle
IRON = [s[0] for s in SURVEYS if s[3]]
out["E_anemic_if_low_in_iron"] = {s: fmt(est("anemia", women & (A.low_old == 1), [s])) for s in IRON}
out["E_anemic_if_not_low_in_iron"] = {s: fmt(est("anemia", women & (A.low_new == 0), [s])) for s in IRON}

# F. Men, and the weights
f2049, m2049 = (A.RIAGENDR == 2) & A.age.between(20, 49) & ~preg, (A.RIAGENDR == 1) & A.age.between(20, 49)
out["F_hemoglobin"] = {s: {"women": fmt(est("hgb", f2049, [s], STD_ADULTS), False, 2), "men": fmt(est("hgb", m2049, [s], STD_ADULTS), False, 2),
                           "anemia in men": fmt(est("anemia_men", m2049, [s], STD_ADULTS))} for s in NAMES}
out["F_weight_check"] = {"blood-draw weight": fmt(est("anemia", women, [LAST], STD)), "exam weight": fmt(est("anemia", women, [LAST], STD, w="w_exam"))}

(OUT / "anemia_trend.json").write_text(json.dumps(out, indent=1))
show = lambda v: "      -" if v is None else f"{v['est']:5.1f} ({v['lo']}-{v['hi']})"  # noqa: E731
print("Percent of US females aged 12-49, age-standardised")
print(f"{'':14} {'anemia':18} {'low, old line':18} {'low, new line':18} under 15, not converted")
for s in NAMES:
    print(f"{s:14} " + " ".join(f"{show(out['B_trend'][m][s]):18}" for m in ("anemia", "low_old", "low_new", "under15_unconverted")))
print("Of those low in iron (old line), also anemic:", ", ".join(f"{s} {v['est']}%" for s, v in out["E_anemic_if_low_in_iron"].items()))
for s, v in out["A_benchmark"].items():
    assert v["xiao"][1] <= v["ours"]["est"] <= v["xiao"][2], (s, v)
print("Anemia matches Xiao 2026 at both ends.")
