import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

import focal_plane as fp
import run_robustness as rr


def test_rate_is_per_area_and_one_on_average():
    area = pd.Series(np.where(np.arange(64) < 32, 1.0, 3.0))
    rcid = np.repeat(np.arange(64), np.where(np.arange(64) < 32, 10, 30))
    assert fp.relative_rate(rcid, area).to_numpy() == pytest.approx(np.ones(64))


def test_halves_split_by_rate():
    rate = pd.Series(np.arange(64)[::-1].astype(float))
    h = fp.halves(rate)
    assert h == {"quiet": list(range(32, 64)), "noisy": list(range(32))}


def test_restrict_keeps_only_the_channels(tmp_path):
    cols = {c: np.zeros(6) for c in rr.IMAGE_COLS + [f"frac_{r}" for r in rr.REGION_NAMES]}
    pd.DataFrame({**cols, "rcid": [0, 1, 2, 3, 1, 5]}).to_parquet(tmp_path / "a.parquet")
    fp.restrict(tmp_path / "a.parquet", [1, 5], tmp_path / "b.parquet")
    assert pq.read_table(tmp_path / "b.parquet")["rcid"].to_pylist() == [1, 1, 5]


def test_difference_uses_all_four_errors():
    rows = [{"half": "quiet", "sample": "s", "R": 0.6, "boot_sd": 0.03, "sigma_sys": 0.04},
            {"half": "noisy", "sample": "s", "R": 0.8, "boot_sd": 0.12, "sigma_sys": 0.0}]
    assert fp.difference(rows, "s") == pytest.approx((-0.2, -0.2 / 0.13))


def test_halves_add_up_to_the_published_sample():
    s = pd.read_csv(fp.OUT / "focal_plane_split.csv")
    whole = pd.read_csv(fp.OUT / "shape_main_followup.csv").set_index(["variant", "family"])["O"]
    m = s[s["nights"] == "main"].groupby("sample")["O"].sum()
    assert m["star-like 5th"] == whole["p0.05", "umbra_42164"]
    assert m["star-like 50th"] == whole["p0.50", "umbra_42164"]
    assert m["all"] == 14280
    t = s[s["nights"] == "tuning"].groupby("sample")["O"].sum()
    assert (t["all"], t["star-like 5th"], t["star-like 50th"]) == (1313, 340, 153)
