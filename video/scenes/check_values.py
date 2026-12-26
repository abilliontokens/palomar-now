"""Gate: every number in the video matches its source.

Run: .venv/Scripts/python.exe video/scenes/check_values.py
Checks: (1) every {{token}} in script.md exists in values.json;
(2) no bare measurement digits in narration outside tokens (allow-list below);
(3) CSV/JSON-derived values recomputed from their source files;
(4) replaying every scene draw at several phases uses only values.json keys;
(5) geometry: cone edge recomputed here equals umb_edge_deg.
"""
import csv
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
VIDEO = HERE.parent
ROOT = VIDEO.parent
sys.path.insert(0, str(HERE))

fails = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)


vals = json.loads((VIDEO / "values.json").read_text(encoding="utf-8"))["values"]
script = (VIDEO / "script.md").read_text(encoding="utf-8")

# (1) tokens exist + status/source present
tokens = sorted(set(re.findall(r"\{\{(?:pending:)?([A-Za-z0-9_]+)\}\}", script)))
missing = [t for t in tokens if t not in vals]
check(not missing, f"script tokens all in values.json (missing: {missing})")
nosrc = [k for k, e in vals.items() if not e.get("source")]
check(not nosrc, f"every values.json key has a source (missing: {nosrc})")

# (2) bare digits outside tokens (narration paragraphs only)
ALLOW = [r"C[1-7]\b", r"Q[1-4]\b", r"XE422\b", r"\b19\d0s\b", r"values\.json"]
narr = " ".join(re.findall(r"Narration:\s*(.*?)(?=\n## |\Z)", script, re.S))
stripped = re.sub(r"\{\{[^}]+\}\}", " TOKEN ", narr)
for rx in ALLOW:
    stripped = re.sub(rx, " ", stripped)
bare = re.findall(r"\d+(?:\.\d+)?", stripped)
check(not bare, f"no bare digits in narration outside tokens (found: {bare[:12]})")

# (3) recompute CSV/JSON-derived display strings
def V(k):
    return vals[k]["value"]


def i(x):
    return f"{int(float(x)):,}"


def f(x, p=3):
    return f"{float(x):.{p}f}"


cf = list(csv.DictReader(open(ROOT / "paper/figures/cutflow_table.csv")))
check(V("n_loose_tuning") == i(cf[0]["n_out"]), "n_loose_tuning == cutflow start")
prev = int(cf[0]["n_out"])
for row in cf[1:]:
    k = row["cut"].lower()
    check(V(f"cf_{k}_out") == i(row["n_out"]), f"cf_{k}_out == cutflow {row['cut']} n_out")
    check(V(f"cf_{k}_removed") == i(row["n_removed"]), f"cf_{k}_removed == cutflow {row['cut']} n_removed")
    check(V(f"cf_{k}_removed_pct") == f"{100*int(row['n_removed'])/prev:.1f}%", f"cf_{k}_removed_pct == share removed")
    prev = int(row["n_out"])

sig = {(r["group"], r["band"], r["region"]): r for r in csv.DictReader(open(ROOT / "results/tuning_cal_significance.csv"))}


def scheck(key, group, region, field, fmt=f):
    check(V(key) == fmt(sig[(group, "gr", region)][field]), f"{key} == {group}/{region}/{field}")


for key, g in [("ctrl_train_umbra_R", "train"), ("ctrl_geo_umbra_R", "sat_GEO"),
               ("ctrl_star_umbra_R", "star"), ("ctrl_ast_umbra_R", "asteroid")]:
    scheck(key, g, "umbra_42164", "R")
    if key != "ctrl_train_umbra_R":
        scheck(key.replace("_R", "_lo"), g, "umbra_42164", "ci_lo")
        scheck(key.replace("_R", "_hi"), g, "umbra_42164", "ci_hi")
scheck("ctrl_train_dfs_R", "train", "dfs_42164", "R")
scheck("tuning_primary_R", "unexplained_now", "umbra_42164", "R")
scheck("tuning_primary_lo", "unexplained_now", "umbra_42164", "ci_lo")
scheck("tuning_primary_hi", "unexplained_now", "umbra_42164", "ci_hi")
scheck("tuning_primary_dfs_R", "unexplained_now", "dfs_42164", "R")
scheck("sigma_sys_umbra", "unexplained_now", "umbra_42164", "sigma_sys")
scheck("sigma_sys_dfs", "unexplained_now", "dfs_42164", "sigma_sys")
check(V("ctrl_train_dfs_OE") == f"{i(sig[('train','gr','dfs_42164')]['O'])} / {float(sig[('train','gr','dfs_42164')]['E']):.1f}", "ctrl_train_dfs_OE")

check(V("ctrl_train_umbra_lo") == "0.000" and V("ctrl_train_umbra_hi") == f"{float(sig[('train','gr','umbra_42164')]['ci_hi']):.3f}", "ctrl_train_umbra CI == train/gr/umbra ci_lo/hi")
check(abs(float(V("earth_radius_re").split()[0]) - 42164/6371) < 0.05, "earth_radius_re == 42164/6371")
q4 = list(csv.DictReader(open(ROOT / "results/q4_poss1_primary.csv")))
u = q4[0]
for key, col, fmt in [
    ("poss1_O", "O", i), ("poss1_E_primary", "E_primary", lambda x: f"{float(x):.1f}"),
    ("poss1_R_primary", "R_primary", lambda x: f"{float(x):.2f}"),
    ("poss1_R_primary_lo", "boot_primary_ci_lo", lambda x: f"{float(x):.2f}"),
    ("poss1_R_primary_hi", "boot_primary_ci_hi", lambda x: f"{float(x):.2f}"),
    ("poss1_R_equal", "R_equal_catalogue", lambda x: f"{float(x):.2f}"),
    ("poss1_E_equal", "E_equal_catalogue", lambda x: f"{float(x):.0f}"),
    ("poss1_R_hemi", "R_hemispheric", lambda x: f"{float(x):.2f}"),
    ("poss1_E_hemi", "E_hemispheric", lambda x: f"{float(x):.0f}"),
    ("poss1_R_area_all", "R_area_allplates", lambda x: f"{float(x):.2f}"),
    ("poss1_E_area_all", "E_area_allplates", lambda x: f"{float(x):.0f}"),
]:
    check(V(key) == fmt(u[col]), f"{key} == q4_poss1_primary umbra {col}")
d = [r for r in q4 if r["region"] == "dfs_42164"][0]
check(V("poss1_R_dfs") == f"{float(d['R_primary']):.2f}", "poss1_R_dfs")

qa = {r["region"]: r for r in csv.DictReader(open(ROOT / "results/q4_poss1_attenuation.csv"))}
for region, key in (("umbra_42164", "poss1_q"), ("dfs_42164", "poss1_q_dfs")):
    check([V(key), V(key + "_lo"), V(key + "_hi")] == [f(qa[region][c], 2) for c in ("q", "q_lo", "q_hi")], f"{key} == q4_poss1_attenuation")
check(V("poss1_R_if_30") == f(qa["umbra_42164"]["R_if_q_0p7"], 2), "poss1_R_if_30 == q4_poss1_attenuation")
fs = {(r["nights"], r["half"], r["sample"]): r for r in csv.DictReader(open(ROOT / "results/focal_plane_split.csv"))}
for half in ("quiet", "noisy"):
    check(V(f"fp_{half}_R") == f(fs[("main", half, "star-like 50th")]["R"], 2), f"fp_{half}_R == focal_plane_split")
fh = json.load(open(ROOT / "results/focal_plane.json"))["channels_20_23"]
check(V("fp_hot") == f"{fh['unexplained']:.1f} times" and V("fp_hot_ast") == f"{fh['asteroid']:.2f} times", "fp_hot == focal_plane.json")

summ = json.load(open(ROOT / "results/tuning_final_summary.json"))
tn = {r["night"] for r in csv.DictReader(open(ROOT / "results/tuning_final_cutflow.csv")) if int(r["night"]) <= 20261025 and r["truncated"] == "False"}
check(V("n_tuning_nights") == i(len(tn)), "n_tuning_nights == tuning nights with images")
gc = summ["group_counts_survivors_raw"]
tot = sum(gc.values())
for g in gc:
    check(V(f"grp_{g}_n") == i(gc[g]), f"grp_{g}_n == summary group_counts")
    exp = f"{100*gc[g]/tot:.2f}%" if g != "asteroid" else f"{100*gc[g]/tot:.1f}%"
    check(V(f"grp_{g}_pct") == exp, f"grp_{g}_pct == share")

# placebos
cal = list(csv.DictReader(open(ROOT / "results/tuning_cal_calibration.csv")))
pr = [float(r["R"]) for r in cal if r["group"] == "unexplained_now" and r["band"] == "gr"
      and r["kind"] == "umbra" and float(r["offset_deg"]) != 0]
import statistics
check(V("placebo_mean") == f"{statistics.mean(pr):.2f}", "placebo_mean from calibration csv")
check(V("placebo_sd") == f"{statistics.stdev(pr):.2f}", "placebo_sd from calibration csv")
check(V("placebo_max_R") == f"{max(pr):.2f}", "placebo_max_R from calibration csv")

# main sample
P = json.load(open(ROOT / "results/main_shadow_summary.json"))["primary"]
for key, exp in (("R_primary", f"{P['R']:.3f}"), ("R_primary_lo", f"{P['ci_lo']:.3f}"), ("R_primary_hi", f"{P['ci_hi']:.3f}"),
                 ("O_primary", f"{P['O']:,.0f}"), ("E_primary", f"{P['E']:,.0f}"), ("sigma_sys", f"{P['sigma_sys']:.3f}"),
                 ("floor_main", f"about {300 * (P['boot_sd'] ** 2 + P['sigma_sys'] ** 2) ** 0.5:.0f}%")):
    check(V(key) == exp, f"{key} == main_shadow_summary")
q1 = json.load(open(ROOT / "results/q1_main.json"))
check(V("n_nights_main") == i(q1["nights"]) and V("n_surv_main") == i(q1["survivors"]), "main nights and survivors == q1_main")
pm = [float(r["R"]) for r in csv.DictReader(open(ROOT / "results/main_shadow_calibration.csv")) if r["group"] == "unexplained_now"
      and r["band"] == "gr" and r["kind"] == "umbra" and float(r["offset_deg"]) != 0]
check(V("placebo_mean_main") == f"{statistics.mean(pm):.2f}" and V("placebo_sd_main") == f"{statistics.stdev(pm):.2f}", "main placebos")
hm = {r["variant"]: r for r in csv.DictReader(open(ROOT / "results/robustness_main.csv"))}
check(V("hemi_R_main") == f"{float(hm['hemispheric']['R']):.2f}", "hemi_R_main == robustness_main")
ib = {(r["band"], r["region"]): r for r in csv.DictReader(open(ROOT / "results/main_secondary.csv"))}
check(V("iband_R_main") == f"{float(ib[('i', 'umbra_42164')]['R']):.2f}", "iband_R_main == main_secondary")
tc = list(csv.DictReader(open(ROOT / "results/candidates/train_chance.csv")))
check(V("line_rule_n") == i(tc[0]["in_line_3plus"]), "line_rule_n == train_chance")

# (5) geometry recompute
from scene_geo import _cone_edge_deg
edge = _cone_edge_deg(42164.0)
check(abs(edge - 8.43) < 0.02, f"cone edge recomputed {edge:.3f} deg == umb_edge_deg 8.43")
check(V("umb_edge_deg") == "8.43°", "umb_edge_deg display")

# (4) replay draws
import lib
from build import REGISTRY
import importlib
import matplotlib.pyplot as plt

for sid, (mod_name, func_name) in sorted(REGISTRY.items()):
    mod = importlib.import_module(mod_name)
    for ph in (0.0, 0.5, 1.0):
        fig = lib.new_fig()
        getattr(mod, func_name)(fig, ph)
        plt.close(fig)
used_keys = set(lib.used)
check(all(k in vals for k in used_keys), f"scene draws use only values.json keys (bad: {[k for k in used_keys if k not in vals]})")
unused = sorted(set(vals) - used_keys - set(tokens))
print(f"INFO values.json keys neither drawn nor in script (will not appear on screen): {unused}")
pending_keys = sorted(k for k, e in vals.items() if e["value"] is None)
print(f"INFO pending (NUMBERS PENDING) keys: {pending_keys}")
shown = sorted(used_keys | set(tokens))
print(f"INFO {len(shown)} keys appear on screen/in narration")

print(f"\n{'ALL PASS' if not fails else str(len(fails)) + ' FAILURES'}")
sys.exit(1 if fails else 0)
