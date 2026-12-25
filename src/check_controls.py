"""Preregistered controls (Amendment 2, section F), checked before Q2 is stated.

Reads results/<tag>_significance.csv (g+r, within-night estimator). Prints the controls;
the primary result is printed only if train, star and GEO satellites all behave as frozen.
Exit status 1 if a gating control fails.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

P_3SIGMA = 0.0027

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--tag", default="main_shadow")
ap.add_argument("--results", default=str(Path(__file__).resolve().parent.parent / "results"))
args = ap.parse_args()

sig = pd.read_csv(Path(args.results) / f"{args.tag}_significance.csv").set_index(["group", "band", "region"])


def cell(group, region):
    return sig.loc[(group, "gr", f"{region}_42164")]


def line(name, r, rule, ok, gate=True):
    print(f"{'PASS' if ok else 'FAIL'}{'' if gate else ' (not a gate)'}  {name}: R = {r.R:.3f} "
          f"[{r.ci_lo:.3f}, {r.ci_hi:.3f}], O = {r.O:.0f}, E = {r.E:.1f}   rule: {rule}")
    return ok or not gate


# p_centred (test against the placebo mean) is absent from files written before Amendment 2.
def both_p(r):
    return [r[c] for c in ("p_calibrated", "p_centred") if c in r.index]


train_dfs, train_umbra = cell("train", "dfs"), cell("train", "umbra")
geo, star, ast = cell("sat_GEO", "dfs"), cell("star", "umbra"), cell("asteroid_now", "umbra")
ok = [
    line("train, DFS", train_dfs, "R < 0.25", train_dfs.R < 0.25),
    line("train, umbra", train_umbra, "bootstrap interval below 1", train_umbra.ci_hi < 1),
    line("GEO satellites, DFS", geo, "R < 0.5", geo.R < 0.5),
    line("star, umbra", star, f"both calibrated p > {P_3SIGMA}: " + ", ".join(f"{p:.3f}" for p in both_p(star)),
         all(p > P_3SIGMA for p in both_p(star))),
    line("known asteroids, umbra", ast, "R > 1", ast.R > 1, gate=False),
]
if not all(ok):
    print("\nA gating control failed: Q2 is not stated until the cause is found (Amendment 2 F).")
    sys.exit(1)

r = cell("unexplained_now", "umbra")
print(f"\nControls passed. Primary (unexplained, g+r, umbra 42,164 km): O = {r.O:.0f}, E = {r.E:.1f}, "
      f"R = {r.R:.3f} [{r.ci_lo:.3f}, {r.ci_hi:.3f}]")
print(f"sigma_sys = {r.sigma_sys:.3f}, z = {r.z_calibrated:.2f} (p = {r.p_calibrated:.4f})", end="")
if "p_centred" in r.index:
    detect = r.p_calibrated < P_3SIGMA and r.p_centred < P_3SIGMA and r.z_calibrated * r.z_centred > 0
    print(f"; placebo mean = {r.placebo_mean:.3f}, z_c = {r.z_centred:.2f} (p = {r.p_centred:.4f})")
    print(f"Frozen detection rule (both p < {P_3SIGMA}, same sign): {'MET' if detect else 'not met'}")
else:
    print()
