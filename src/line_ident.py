"""Identify the evenly spaced flash lines found in the fully dark shadow (Q3 follow-up).

For each line, every object of three orbit lists is propagated to the exposure and compared in
position, speed and direction: Space-Track (latest elements of any age up to a year), the Project
Pluto high-orbit list (github.com/Bill-Gray/tles) and the amateur classified list (mmccants.org).
Nothing is assigned here; the script prints the closest objects.
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from sgp4.api import Satrec, SatrecArray

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402
import satmatch  # noqa: E402
from tle_store import TLEStore, epoch_jd_from_line1  # noqa: E402

LINES = {  # exposure start JD, centre RA/Dec, position angle (deg, mod 180)
    "2020-09-26": (2459118.779433, 358.3029, -3.9700, 30.7),
    "2025-07-22a": (2460878.814838, 307.9557, -24.9649, 111.0),
    "2025-07-22b": (2460878.814838 + 34.1 / 1440, 310.768, -25.893, 108.8),
    "2026-01-12": (2461052.774803, 121.5381, 15.8768, 64.9),
}
EXT = Path("data/ext_tle")


def external():
    """(source, line1, line2) of every element set in the two external lists."""
    for f in sorted((EXT / "tles").rglob("*.tle")):
        prev = ""
        with open(f, errors="replace") as fh:
            for ln in fh:
                if ln.startswith("2 ") and prev.startswith("1 "):
                    yield f.name, prev, ln
                prev = ln
    for z in EXT.glob("*.zip"):
        with zipfile.ZipFile(z) as a:
            for m in a.namelist():
                L = a.read(m).decode("latin1").splitlines()
                for i in range(1, len(L)):
                    if L[i].startswith("2 ") and L[i - 1].startswith("1 "):
                        yield f"{m}:{L[i - 2].strip() if i > 1 else ''}", L[i - 1], L[i]


ext = []
for src, a, b in external():
    try:
        ep = epoch_jd_from_line1(a)
    except Exception:
        continue
    if any(abs(ep - v[0]) < 400 for v in LINES.values()):
        ext.append((src, a.rstrip(), b.rstrip(), ep))
ext = pd.DataFrame(ext, columns=["src", "l1", "l2", "ep"])
print("external element sets near the events:", len(ext), "from", ext.src.nunique(), "files/objects")
names = D._satcat_names(Path("."))
store = TLEStore(Path("data/tle_snapshots"))


def report(tag, recs, ids, labels, ep, jd, ra, dec, pa):
    if not len(recs):
        return
    tr = satmatch.propagate_tracks(SatrecArray(recs), np.asarray(ids), jd + np.array([0, 15.0, 30.0]) / 86400)
    u, r = np.asarray(tr.unit), np.linalg.norm(tr.geo_r_km, axis=-1)[:, 1]
    mid = satmatch.radec_to_unit(np.array([ra]), np.array([dec]))[0]
    sep = np.degrees(np.arccos(np.clip(u[:, 1] @ mid, -1, 1)))
    v = u[:, 2] - u[:, 0]
    east = np.cross([0, 0, 1.0], mid)
    east /= np.linalg.norm(east)
    d = pd.DataFrame({"object": labels, "sep_deg": sep, "r_km": r, "rate_as_s": np.degrees(np.linalg.norm(v, axis=1)) * 3600 / 30,
                      "pa": np.degrees(np.arctan2(v @ east, v @ np.cross(mid, east))) % 180, "age_d": jd - np.asarray(ep)})
    d = d[np.isfinite(d.sep_deg)].sort_values("sep_deg")
    high = d[(d.r_km > 50_000) & (d.sep_deg < 40)].drop_duplicates("object").head(8)
    print(f"-- {tag}: {len(d)} objects; beyond 50,000 km and within 40 deg (line PA {pa})")
    print(high.round(2).to_string(index=False) if len(high) else "   none")


for ev, (jd, ra, dec, pa) in LINES.items():
    print("=====", ev)
    m = satmatch.ExposureMatcher.from_store(store, jd)
    try:
        s = store.asof(jd, max_age_days=365.0)
        m = satmatch.ExposureMatcher(s) if not isinstance(s, dict) else satmatch.ExposureMatcher(**{k: v for k, v in s.items()})
    except Exception as exc:
        print("long-age lookup:", repr(exc)[:150])
    ids = np.asarray(m.norad_ids)
    recs = m.satrec_array
    ep = np.asarray(m.tle_epoch_jd)
    tr = satmatch.propagate_tracks(recs, ids, jd + np.array([0, 15.0, 30.0]) / 86400)
    r = np.linalg.norm(tr.geo_r_km, axis=-1)[:, 1]
    mid = satmatch.radec_to_unit(np.array([ra]), np.array([dec]))[0]
    u = np.asarray(tr.unit)
    v = u[:, 2] - u[:, 0]
    east = np.cross([0, 0, 1.0], mid)
    east /= np.linalg.norm(east)
    d = pd.DataFrame({"object": [f"{i} {names.get(int(i), '')}" for i in ids], "sep_deg": np.degrees(np.arccos(np.clip(u[:, 1] @ mid, -1, 1))),
                      "r_km": r, "rate_as_s": np.degrees(np.linalg.norm(v, axis=1)) * 3600 / 30,
                      "pa": np.degrees(np.arctan2(v @ east, v @ np.cross(mid, east))) % 180, "age_d": jd - ep})
    h = d[(d.r_km > 50_000) & (d.sep_deg < 40)].sort_values("sep_deg").head(8)
    print(f"-- Space-Track: {len(d)} objects, max age {d.age_d.max():.0f} d, {int((d.r_km > 50_000).sum())} beyond 50,000 km")
    print(h.round(2).to_string(index=False))
    for tag, lim, pick in (("Project Pluto", 5.0, ~ext.src.str.contains(":")), ("classified list", 400.0, ext.src.str.contains(":"))):
        e = ext[pick & ((ext.ep - jd).abs() < lim)].copy()
        e["gap"] = (e.ep - jd).abs()
        e = e.sort_values("gap").drop_duplicates("src")
        report(tag, [Satrec.twoline2rv(a, b) for a, b in zip(e.l1, e.l2)], range(len(e)), e.src.tolist(), e.ep.tolist(), jd, ra, dec, pa)
