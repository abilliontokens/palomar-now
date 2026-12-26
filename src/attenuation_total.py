"""Total 95% intervals for the density ratio q: night bootstrap plus placebo scatter.

R +/- 1.96 sqrt(boot_sd^2 + sigma_sys^2), the calibrated error of the preregistered test, carried through
q = R (1 - f) / (1 - R f), which rises with R (inverse of the shrinkage law; f is the mean area share).
Adds sigma_tot, q_tot_lo and q_tot_hi to results/attenuation.csv. Run after src/attenuation.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SOURCES = ("main_shadow_significance", "shape_main_shadow", "shape_main_followup", "shape_tuning_confirm")

t = pd.read_csv(OUT / "attenuation.csv")
errors = pd.concat([pd.read_csv(OUT / f"{s}.csv") for s in SOURCES]).dropna(subset=["R", "boot_sd", "sigma_sys"])
for i, row in t.iterrows():
    hit = errors[np.isclose(errors["R"], row["R"], rtol=0, atol=1e-9)]
    if hit.empty or np.ptp(hit["sigma_sys"]) > 1e-6:
        raise SystemExit(f"{row[sample]}: no unique placebo scatter")
    sd = float(np.hypot(hit["boot_sd"].iloc[0], hit["sigma_sys"].iloc[0]))
    ends = row["R"] + 1.96 * sd * np.array([-1.0, 1.0])
    lo, hi = ends * (1 - row["f_mean"]) / (1 - ends * row["f_mean"])
    t.loc[i, ["sigma_tot", "q_tot_lo", "q_tot_hi"]] = sd, lo, hi
t.to_csv(OUT / "attenuation.csv", index=False)
print(t[["sample", "R", "sigma_tot", "q", "q_lo", "q_hi", "q_tot_lo", "q_tot_hi"]].round(3).to_string())
