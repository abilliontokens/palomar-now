"""Total 95% intervals for the density ratio q: night bootstrap plus placebo scatter.

Each side of the bootstrap interval of q is widened in quadrature by the shift that 1.96 sigma_sys in R
makes in q = R (1 - f) / (1 - R f), the inverse of the shrinkage law (f is the mean area share). Without
placebo scatter the bootstrap interval is returned unchanged.
Adds sigma_sys, q_tot_lo and q_tot_hi to results/attenuation.csv. Run after src/attenuation.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SOURCES = ("main_shadow_significance", "shape_main_shadow", "shape_main_followup", "shape_tuning_confirm")


def undo_shrinkage(r, f):
    return r * (1 - f) / (1 - r * f)


def total_interval(r, f, q, q_lo, q_hi, sigma_sys):
    mid = undo_shrinkage(r, f)
    down = mid - undo_shrinkage(r - 1.96 * sigma_sys, f)
    up = undo_shrinkage(r + 1.96 * sigma_sys, f) - mid
    return q - np.hypot(q - q_lo, down), q + np.hypot(q_hi - q, up)


def placebo_scatter(errors, r, o):
    """sigma_sys of the source row with this ratio and count; stops if there is none or they disagree."""
    hit = errors[np.isclose(errors["R"], r, rtol=0, atol=1e-9) & (errors["O"] == o)]
    if hit.empty or np.ptp(hit["sigma_sys"]) > 1e-6:
        raise ValueError(f"no unique placebo scatter for R = {r}, O = {o}")
    return float(hit["sigma_sys"].iloc[0])


def main():
    t = pd.read_csv(OUT / "attenuation.csv")
    t = t.drop(columns=[c for c in ("sigma_tot", "sigma_sys", "q_tot_lo", "q_tot_hi") if c in t])
    errors = pd.concat([pd.read_csv(OUT / f"{s}.csv") for s in SOURCES]).dropna(subset=["R", "sigma_sys"])
    t["sigma_sys"] = [placebo_scatter(errors, r, o) for r, o in zip(t["R"], t["O"])]
    t["q_tot_lo"], t["q_tot_hi"] = total_interval(*(t[c].to_numpy() for c in ("R", "f_mean", "q", "q_lo", "q_hi", "sigma_sys")))
    t.to_csv(OUT / "attenuation.csv", index=False)
    print(t.drop(columns=["O", "E"]).round(4).to_string())


if __name__ == "__main__":
    main()
