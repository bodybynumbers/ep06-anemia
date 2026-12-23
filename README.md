# Nearly Half of Women Under 50 Now Count as Iron Deficient. Did Their Blood Change, or Did the Line?

**Channel:** [Body by Numbers](https://youtube.com/@BodyByNumbersLab)
**Episode:** *Nearly Half of Women Under 50 Now Count as Iron Deficient*

The Python code and derived results behind the film. No raw CDC files are stored here.

**The question:** in 2026 the American Society of Hematology (ASH) [suggested a higher ferritin line](https://doi.org/10.1182/bloodadvances.2025015950) for low iron: 30 instead of 15. How much of the jump in "iron deficiency" is the new line, and is anything else going on?

Counting as low in iron is not the same as being ill, and nothing here is a reason to start iron pills. If you're worried, ask your doctor about both ferritin and hemoglobin.

## Key findings

US females aged 12–49, CDC NHANES, survey-weighted.

### Same blood, two lines (2021–23, 1,676 people)

| | Old line (WHO) | New line (ASH 2026) |
|---|---|---|
| Low in iron | 26.4% (24.1–28.8) | 47.0% (43.7–50.2) |
| Low in iron, ages 12–19 | 28.8% (24.5–33.1) | 58.0% (52.6–63.3) |
| Low in iron and anemic | 10.6% (9.1–12.0) | 12.6% (11.0–14.3) |

Old line: ferritin under 15 ng/mL, or under 70 with signs of inflammation. New line: 30 or less, or under 100 with signs of inflammation (50 or less in pregnancy with anemia). Anemia: hemoglobin under 12 g/dL, or under 11 in pregnancy.

Of the people only the new line counts, 90.0% (85.6–94.3) are not anemic.

### Something the line can't explain: anemia went up

Age-standardised, 1999–2023. 23,770 girls and women had a hemoglobin result.

| | 1999–2000 | 2009–10 | 2017–Mar 2020 | 2021–23 |
|---|---|---|---|---|
| Anemia | 5.9% (3.9–7.9) | 9.8% (8.5–11.0) | 10.8% (8.5–13.1) | 15.6% (13.8–17.5) |
| Low in iron, old line | 20.4% (18.6–22.1) | 26.0% (24.3–27.7) | 28.1% (25.9–30.4) | 26.4% (24.0–28.8) |
| Low in iron, new line | 39.3% (37.2–41.4) | 45.1% (42.8–47.4) | 49.3% (45.8–52.8) | 46.8% (43.7–50.0) |
| Anemic, among those low in iron (old line; not age-standardised) | 16.9% (10.7–23.2) | 23.4% (20.1–26.8) | 28.5% (22.9–34.2) | 40.0% (35.2–44.9) |

- **Anemia rose** by 9.7 points (7.3 to 12.2) from 1999–2000, and by 5.9 points (3.8 to 7.9) from 2009–10.
- **Low iron rose early, then held steady:** +6.0 points (3.3 to 8.7) from 1999–2000, but +0.3 (−2.4 to 3.1) from 2009–10.
- **So more of the women who are low in iron are now anemic. We don't know why,** and this survey can't tell us.

| Anemia, by group | 1999–2002 | 2021–23 |
|---|---|---|
| Ages 12–19 | 5.4% (3.9–6.9) | 17.6% (13.8–21.4) |
| Ages 20–49 | 7.3% (5.8–8.7) | 15.1% (12.6–17.6) |
| Black | 22.4% (20.1–24.7) | 38.2% (30.2–46.2) |
| White | 3.4% (2.3–4.6) | 7.8% (5.9–9.6) |
| Mexican American | 7.7% (6.0–9.4) | 20.2% (11.7–28.8) |

**Part of the last jump may not be about women or iron.** Average hemoglobin also fell in men aged 20–49, from 15.19 to 14.99 g/dL between 2017–20 and 2021–23.

### The trap: CDC changed its ferritin test three times

Taken at face value, ferritin under 15 "fell" from 21.3% to 13.2% when the test changed in 2003. That was the lab, not the women. We put every year on today's test with CDC's own equations.

## Checked against published numbers

| Benchmark | Published | Ours |
|---|---|---|
| [JAMA 2026](https://doi.org/10.1001/jama.2026.26764), people tested | 1,676 | 1,676 |
| JAMA, low in iron, old / new line | 26.4% / 47.0% | 26.4% / 47.0% |
| JAMA, low in iron, new line, ages 12–19 | 57.9% | 58.0% |
| JAMA, low in iron and anemic, old / new line | 10.6% / 12.7% | 10.6% / 12.6% |
| [Xiao 2026](https://doi.org/10.1097/AOG.0000000000006277), anemia, non-pregnant women 20–45, 1999–2000 | 8.0% (5.8–10.9) | 6.5% (4.3–8.7) |
| Xiao 2026, the same in 2021–23 | 14.2% (11.8–17.1) | 15.0% (12.4–17.5) |

**One mismatch we haven't solved:** Xiao 2026's ferritin figures don't match ours (ferritin under 15 in 2021–23: 18.8% against our 12.2%). We could only read the paper's abstract, so we use its anemia figures and not its ferritin ones.

## Limits

- One blood test per person, not how anyone feels. It can't show cause.
- The ferritin conversions aren't exact, and our margins don't include that error. The oldest years are the least certain.
- No ferritin was measured in 2011–14.
- ASH has a higher line, 50, for people with heavy periods. The survey doesn't ask about heavy bleeding, so it isn't applied and the new-line count may be too low.
- Fewer people took part in 2021–23.
- For pregnancy we use one anemia line, 11 g/dL. WHO's 2024 lines vary by trimester.
- We set the main analysis and its go/no-go rules before the first run. The later starting years, the groups, the "anemic among those low in iron" figures and the check in men were chosen afterwards, so treat those as exploratory.

## How to reproduce

1. Download the 40 public `.xpt` files listed in `filelist.txt` from [CDC NHANES](https://wwwn.cdc.gov/nchs/nhanes/) into `raw_xpt/`.
2. Python 3.10+ with `pandas`, `numpy` and `scipy`.
3. Run:
   ```bash
   python3 -I iron_lines.py out raw_xpt
   python3 -I anemia_trend.py out raw_xpt
   ```

Both take a few seconds, and stop with an error if they no longer match the published benchmarks.

| File | What it gives | Output |
|---|---|---|
| `iron_lines.py` | The same blood against both lines, 2021–23 | `out/iron_lines.json` |
| `anemia_trend.py` | 25 years, the test changes, groups, the puzzle, men | `out/anemia_trend.json` |
| `nhanes_lib.py` | Survey-weighted estimates and margins of error | |

## License and disclaimer

Code: MIT. NHANES data are US government public data; CDC does not endorse this project. Educational population data only, not individual medical advice.
