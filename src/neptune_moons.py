"""Nereid and Triton at the seven candidates near Neptune for which SkyBoT has no satellite ephemeris.

JPL Horizons, astrometric position seen from Palomar (ZTF, code I41) at mid-exposure.
Output: results/candidates/neptune_moons.csv
"""
import numpy as np
import pandas as pd
from astroquery.jplhorizons import Horizons

q = pd.read_csv("results/candidates/q3_summary.csv")
near = pd.read_csv("results/candidates/near_planet.csv")
q = q[q["candid"].isin(near["candid"]) & (q["solar_system_catalogue"] == "not_checked")]
fl = pd.read_parquet("results/main_shadow_flashes.parquet", columns=["candid", "ra", "dec", "jd_mid"],
                     filters=[("candid", "in", q["candid"].tolist())])
rows = []
for r in q[["candid", "night", "magpsf"]].merge(fl, on="candid").itertuples():
    for name, ident in (("Nereid", "802"), ("Triton", "801")):
        e = Horizons(id=ident, location="I41", epochs=r.jd_mid).ephemerides()[0]
        dra = (e["RA"] - r.ra) * np.cos(np.radians(r.dec)) * 3600
        rows.append({"candid": r.candid, "night": r.night, "magpsf": round(r.magpsf, 2), "moon": name,
                     "sep_arcsec": round(float(np.hypot(dra, (e["DEC"] - r.dec) * 3600)), 2), "v_mag": float(e["V"])})
d = pd.DataFrame(rows)
d.to_csv("results/candidates/neptune_moons.csv", index=False)
print(d.to_string())
