"""Write lean/PalomarNow/Numbers.lean from the numbers printed in paper/main.typ.

Every O, E, R triple of the paper's tables and every derived figure below becomes a theorem: the printed
value is the quotient (or root, or share) of the printed inputs to within its last digit.
Run from the repository root: python3 lean/gen_numbers.py
"""
import re
from pathlib import Path

s = Path("paper/main.typ").read_text(encoding="utf-8")
val = dict(re.findall(r'(\w+): "([^"]*)"', s[: s.index("#let to-str")]))
out, n = [], 0


def num(x):
    return x.replace(",", "").replace("−", "-").replace("+", "").replace("*", "").strip()


def tol(x, e=None):
    """Half a unit in the last digit of x, plus what the rounding of a printed E can add."""
    d = len(num(x).split(".")[1]) if "." in x else 0
    t = 0.5 * 10.0**-d
    if e is not None:
        de = len(num(e).split(".")[1]) if "." in e else 0
        t += float(num(x)) * 0.5 * 10.0**-de / float(num(e))
    return f"{t * 1.0001:.7f}"


def thm(name, expr, printed, t, note):
    global n
    n += 1
    out.append(f"/-- {note} -/\ntheorem {name} : |(({expr} : ℝ)) - {num(printed)}| ≤ {t} := by\n"
               f"  rw [abs_le]; constructor <;> norm_num\n")


def quotient(name, o, e, r, note):
    thm(name, f"{num(o)} / {num(e)}", r, tol(r, e), note)


for k in ("primary", "dfs", "gri", "i", "train_dfs", "satgeo_dfs"):
    quotient(f"R_{k}", val[f"O_{k}"], val[f"E_{k}"], val[f"R_{k}"], f"Q2, {k}: R = O / E")
star = re.findall(r"\[((?:Main|Tuning) nights, [^\]]+|(?:Main|Tuning) nights[^\]]*)\], \[[^\]]*\], \[([\d,]+)\], \[([\d,.]+)\], \[([\d.]+)\]", s)
assert len(star) == 9, len(star)
for i, (lab, o, e, r) in enumerate(star):
    quotient(f"R_starlike_{i}", o, e, r, f"Star-like table, {lab}")
halves = re.findall(r"\[((?:Quiet|Noisy) half, [^\]]+)\], \[([\d,]+)\], \[([\d,.]+)\], \[([\d.]+)\]", s)
assert len(halves) == 12, len(halves)
for i, (lab, o, e, r) in enumerate(halves):
    quotient(f"R_camera_{i}", o, e, r, f"Camera table, {lab}")
for k in (1, 2):  # star-like rows, main nights: the two halves add up to the whole sample
    a, b = halves[k][1], halves[k + 3][1]
    out.append(f"/-- Camera table, {halves[k][0]}: quiet and noisy half add up. -/\n"
               f"theorem camera_sum_{k} : ({num(a)} + {num(b)} : ℕ) = {num(star[1 if k == 1 else 5][1])} := by norm_num\n")
q4 = re.findall(r"\[((?:umbra|DFS) [\d,]+ km)\], \[([\d,]+)\], \[([\d,.]+)\], \[(\*?[\d.]+\*?)\]", s)
assert len(q4) == 5, len(q4)
for i, (lab, o, e, r) in enumerate(q4):
    quotient(f"R_plates_{i}", o, e, r, f"POSS-I table, {lab}")
for o, e, r, name in (("0", "66.2", "0.000", "train_dfs"), ("10", "112.5", "0.089", "train_umbra"), ("13", "29.9", "0.435", "geo_umbra"), ("3", "16.5", "0.182", "geo_dfs")):
    assert f"{r} ({o} / {e})" in s, name
    quotient(f"R_tuning_{name}", o, e, r, f"Tuning control {name}")

surv = val["n_surv_main"]
for k in ("train", "sat", "ast", "star", "unexpl"):
    p = val[f"f_{k}"].rstrip("%")
    thm(f"share_{k}", f"100 * {num(val['n_' + k])} / {num(surv)}", p, tol(p), f"Q1, main sample, share of {k} in percent")
total = " + ".join(num(val[f"n_{k}"]) for k in ("train", "sat", "ast", "star", "unexpl"))
out.append(f"/-- Q1: the five groups add up to all survivors. -/\ntheorem groups_sum : ({total} : ℕ) = {num(surv)} := by norm_num\n")
out.append("/-- Q1, tuning nights: the five groups add up. -/\n"
           "theorem groups_sum_tuning : (4185804 + 279201 + 30552 + 17919 + 15043 : ℕ) = 4528519 := by norm_num\n")
tiers = [num(val[f"n_tier{k}"]) for k in range(4)]
out.append(f"/-- Q3: the tiers add up to all dossiers. -/\ntheorem tiers_sum : ({' + '.join(tiers)} : ℕ) = {num(val['n_dossier'])} := by norm_num\n")
out.append("/-- Q3: 7,279 too sharp and 2,891 star-like flashes, 81 of the latter with a known cause. -/\n"
           f"theorem dossier_split : 7279 + 2891 = {num(val['n_dossier'])} ∧ 7279 + 81 = {tiers[0]} ∧ 2891 - 81 = 2810 := by norm_num\n")
out.append(f"/-- The two width groups add up to the primary sample, in O and in E. -/\n"
           f"theorem width_groups_sum : (10368 + 3912 : ℕ) = {num(val['O_primary'])} ∧ (9493.3 + 4619.7 : ℝ) = {num(val['E_primary'])} := by norm_num\n")
out.append(f"""/-- Eq. (4) for the primary test: R - 1 over the root of the summed variances is the printed z. -/
theorem z_primary : |(0.0118 : ℝ) / Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) - {num(val['z_primary'])}| ≤ 0.005 := by
  have h1 : (0.0917 : ℝ) ≤ Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) := Real.le_sqrt_of_sq_le (by norm_num)
  have h2 : Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) ≤ 0.0918 := Real.sqrt_le_iff.2 (by norm_num)
  have h0 : (0 : ℝ) < Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) := by linarith
  rw [abs_le]; constructor
  · rw [neg_le_sub_iff_le_add, ← sub_le_iff_le_add, le_div_iff₀ h0]; nlinarith
  · rw [sub_le_iff_le_add, div_le_iff₀ h0]; nlinarith

/-- The 3 sigma bar on R for the main sample: 27 to 28%. -/
theorem bar_main : (0.27 : ℝ) ≤ 3 * Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) ∧
    3 * Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) ≤ 0.28 := by
  constructor
  · have : (0.09 : ℝ) ≤ Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) := Real.le_sqrt_of_sq_le (by norm_num)
    linarith
  · have : Real.sqrt ({val['boot_sd_primary']} ^ 2 + {val['sigma_sys']} ^ 2) ≤ 0.0918 := Real.sqrt_le_iff.2 (by norm_num)
    linarith

/-- The 3 sigma bar on R for the tuning nights, about 35%. -/
theorem bar_tuning : (0.345 : ℝ) ≤ 3 * Real.sqrt (0.068 ^ 2 + 0.096 ^ 2) ∧ 3 * Real.sqrt (0.068 ^ 2 + 0.096 ^ 2) ≤ 0.355 := by
  constructor
  · have : (0.115 : ℝ) ≤ Real.sqrt (0.068 ^ 2 + 0.096 ^ 2) := Real.le_sqrt_of_sq_le (by norm_num)
    linarith
  · have : Real.sqrt (0.068 ^ 2 + 0.096 ^ 2) ≤ 0.118 := Real.sqrt_le_iff.2 (by norm_num)
    linarith

/-- The planned bootstrap error: 0.18 scaled by sqrt(195 / 3100) is 0.045. -/
theorem scaled_error : (0.0445 : ℝ) ≤ 0.18 * Real.sqrt (195 / 3100) ∧ 0.18 * Real.sqrt (195 / 3100) ≤ 0.0455 := by
  constructor
  · have : (0.2475 : ℝ) ≤ Real.sqrt (195 / 3100) := Real.le_sqrt_of_sq_le (by norm_num)
    linarith
  · have : Real.sqrt (195 / 3100) ≤ 0.2525 := Real.sqrt_le_iff.2 (by norm_num)
    linarith

/-- The bound on the distance of the 2025-07-22 object: at 4.75 arcsec per second a bound orbit lies
within about 115,000 km (geocentric speed, the observer's own motion left out). -/
theorem orbit_limit : 2 * 398600 / (4.75 / 206264.8 : ℝ) ^ 2 < 115000 ^ 3 ∧ (114000 : ℝ) ^ 3 < 2 * 398600 / (4.75 / 206264.8) ^ 2 := by
  constructor <;> norm_num
""")
# eq. (shrink) with f = 0.269: q -> R and back
F = "0.269"


def back(r):
    return f"{r} * (1 - {F}) / (1 - {r} * {F})"


thm("shrink_floor", f"100 * (1 - {back('0.725')})", "34", "0.5", "The 3 sigma bar R = 0.725 is a true deficit of 34 percent")
thm("shrink_two_sigma", f"100 * (1 - {back('0.82')})", "23", "0.5", "R = 0.82 is a true deficit of 23 percent")
thm("shrink_thirty", f"0.7 / (1 - 0.3 * {F})", "0.76", "0.005", "A true deficit of 30 percent gives R = 0.76")
thm("shrink_thirty_sigmas", f"(1 - 0.7 / (1 - 0.3 * {F})) / 0.0917", "2.6", "0.05", "which is 2.6 standard deviations of 0.0917 from 1")
thm("speed_line", "2.704 * 3600 / (34.1 * 60)", "4.76", "0.0051", "The speed of the 2025-07-22 object from 2.704 deg in 34.1 min")
thm("equal_plate", "1.018 * 119 / 169.9", "0.713", "0.0006", "POSS-I: within-plate ratio times 119 / 169.9 is the equal-plate ratio")
thm("moons_and_transients", "100 * 74 / 81", "91", "0.5", "Q3: moons and transients that pass the width rule, percent")
thm("starlike_share_dfs", "100 * 2891 / 10170", "28", "0.5", "Q3: star-like share of the candidates, percent")
# POSS-I with the shrinkage undone: from the plate-by-plate counts and area shares
plates = {}
for line in Path("results/q4_poss1_attenuation_plates.csv").read_text().splitlines()[1:]:
    region, _, f, N, O, _ = line.split(",")
    plates.setdefault(region, []).append((f"{float(f):.8f}", N, O))
for region, printed_q, printed_r in (("umbra_42164", 1.05, "0.88"), ("dfs_42164", 0.73, "0.89")):
    partly = [(f, N, O) for f, N, O in plates[region] if float(f) < 1]
    name = region.split("_")[0]

    def score(q):
        return " + ".join(f"({O} - {N} * ({q} * {f} / (1 - {f} + {q} * {f})))" for f, N, O in partly)

    out.append(f"/-- POSS-I, {name}: the equation for q changes sign within half a unit of the printed {printed_q}. -/\n"
               f"theorem plates_q_{name} : (0 : ℝ) < {score(f'{printed_q - 0.005:.3f}')} ∧\n"
               f"    {score(f'{printed_q + 0.005:.3f}')} < (0 : ℝ) := by\n  constructor <;> norm_num\n")
    inside = " + ".join(f"{N} * (0.7 * {f} / (1 - {f} + 0.7 * {f}))" for f, N, O in plates[region])
    expected = " + ".join(f"{N} * {f}" for f, N, O in plates[region])
    thm(f"plates_r_{name}", f"({inside}) / ({expected})", printed_r, "0.005", f"POSS-I, {name}: R if the true density ratio is 0.7")
    weighted = " + ".join(f"{N} * {f} * {f}" for f, N, O in plates[region])
    thm(f"plates_f_{name}", f"({weighted}) / ({expected})", {"umbra": "0.66", "dfs": "0.65"}[name], "0.005", f"POSS-I, {name}: mean area share")
Path("lean/PalomarNow/Numbers.lean").write_text(
    "import Mathlib\n\n/-!\n# The arithmetic of the paper's tables\n\nGenerated by `lean/gen_numbers.py` from `paper/main.typ`. Do not edit.\n-/\n\n"
    "namespace PalomarNow.Numbers\n\n" + "\n".join(out) + "\nend PalomarNow.Numbers\n", encoding="utf-8")
print(n, "quotients and shares,", sum(x.count("theorem ") for x in out), "theorems")
