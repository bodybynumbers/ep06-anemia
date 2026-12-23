"""Episode 6 (iron and anemia), part 1: the same blood tests against the old ferritin line and the new one.

CDC NHANES, August 2021 to August 2023, US females aged 12-49. This reproduces the counts in
Abohashem & Achebe, JAMA, 14 Dec 2026 (https://doi.org/10.1001/jama.2026.26764).

Usage: python -I iron_lines.py OUT_DIR RAW_DIR [RAW_DIR ...]     Writes OUT_DIR/iron_lines.json

Definitions, as in the paper's methods
  Old line (WHO)  ferritin under 15 ng/mL, or under 70 if hs-CRP is over 5 mg/L (a sign of inflammation)
  New line (ASH)  ferritin 30 or less, or 50 or less in pregnancy with anemia, or under 100 if hs-CRP is over 5
  Anemia          hemoglobin under 12 g/dL, or under 11 in pregnancy
  People          ferritin, hs-CRP and hemoglobin all measured
  Weight          WTPH2YR, the blood-draw weight for 2021-23
ASH also has a higher line for heavy menstrual bleeding. The survey doesn't ask about it, so it isn't applied.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nhanes_lib import estimate, fmt, read  # noqa: E402

if len(sys.argv) < 3:
    sys.exit(f"usage: python -I {Path(sys.argv[0]).name} OUT_DIR RAW_DIR [RAW_DIR ...]")
OUT, DIRS = Path(sys.argv[1]), sys.argv[2:]
OUT.mkdir(parents=True, exist_ok=True)
WEIGHT = "WTPH2YR"

d = read("DEMO_L", DIRS)[["SEQN", "RIAGENDR", "RIDAGEYR", "RIDEXPRG", "RIDRETH3", "SDMVSTRA", "SDMVPSU"]]
d = (d.merge(read("FERTIN_L", DIRS)[["SEQN", WEIGHT, "LBXFER"]], on="SEQN", how="inner")
      .merge(read("CBC_L", DIRS)[["SEQN", "LBXHGB"]], on="SEQN", how="left")
      .merge(read("HSCRP_L", DIRS)[["SEQN", "LBXHSCRP"]], on="SEQN", how="left")
      .rename(columns={"SDMVSTRA": "strata", "SDMVPSU": "psu", "RIDAGEYR": "age", "LBXFER": "fer", "LBXHGB": "hgb", "LBXHSCRP": "crp"}))
preg, inflamed = d.RIDEXPRG == 1, d.crp > 5
people = (d.RIAGENDR == 2) & d.age.between(12, 49) & d.fer.notna() & d.crp.notna() & d.hgb.notna()
teens, black = d.age.between(12, 19), d.RIDRETH3 == 4

flag = lambda x: pd.Series(np.asarray(x, dtype=float), index=d.index)  # noqa: E731
anemic = flag(np.where(preg, d.hgb < 11, d.hgb < 12))
old = flag(np.where(inflamed, d.fer < 70, d.fer < 15))
new = flag(np.where(inflamed, d.fer < 100, np.where(preg & (d.hgb < 11), d.fer <= 50, d.fer <= 30)))
added = people & (new == 1) & (old == 0)

ROWS = {
    "low in iron, old line": (old, people), "low in iron, new line": (new, people),
    "low in iron, old line, ages 12-19": (old, people & teens), "low in iron, new line, ages 12-19": (new, people & teens),
    "low in iron and anemic, old line": (old * anemic, people), "low in iron and anemic, new line": (new * anemic, people),
    "low in iron and anemic, old line, Black women": (old * anemic, people & black),
    "low in iron and anemic, new line, Black women": (new * anemic, people & black),
    "NOT anemic, among those only the new line counts": (1 - anemic, added),
}
res = {k: fmt(estimate(d, y, d[WEIGHT], dom)) for k, (y, dom) in ROWS.items()}
out = {"survey": "NHANES August 2021 - August 2023", "people": int(people.sum()), "weight": d[WEIGHT].name,
       "added_by_new_line_millions": round(d.loc[added, WEIGHT].sum() / 1e6, 1), "percent": res}
(OUT / "iron_lines.json").write_text(json.dumps(out, indent=1))

print(f"{out['people']} girls and women aged 12-49, weight {out['weight']}")
for k, v in res.items():
    print(f"  {v['est']:5.1f}%  ({v['lo']}-{v['hi']}, n={v['n']})  {k}")

# The published figures. The script stops if we no longer match them
JAMA = {"low in iron, old line": 26.4, "low in iron, new line": 47.0, "low in iron, new line, ages 12-19": 57.9,
        "low in iron and anemic, old line": 10.6, "low in iron and anemic, new line": 12.7}
assert out["people"] == 1676, out["people"]
for k, v in JAMA.items():
    assert abs(res[k]["est"] - v) <= 0.15, (k, res[k]["est"], v)
print("Matches the JAMA figures to within 0.1 points.")
