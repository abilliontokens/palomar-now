"""Fill the Q3 counts of paper/main.typ from results/candidates/q3_summary.csv and print them.

Writes results/q3_counts.json; only the values of the keys below change in the paper.
"""
import json
import re
from pathlib import Path

import pandas as pd

d = pd.read_csv("results/candidates/q3_summary.csv")
flags = pd.read_parquet("results/shape_main_flags.parquet", columns=["candid", "starlike"])
d = d.merge(flags, on="candid", validate="1:1")
known = d["explained_by"].fillna("").str.replace("cosmic_ray_or_artifact", "").str.strip("+")
named = {}
for r in d[known.str.contains("solar_system_catalogue")].itertuples():
    j = json.loads(Path(f"results/candidates/{r.candid}/dossier.json").read_text())
    ev = next(i["evidence"] for i in j["checklist"] if i["key"] == "solar_system_catalogue")
    name = re.search(r"arcsec: ([^.]+)\.", ev).group(1)
    named.setdefault(name, []).append(bool(r.starlike))
moons = {k: v for k, v in named.items() if not re.match(r"\d", k)}
tns = d[known.str.contains("tns_match")]
gaia = d[known.str.contains("gaia_star")]
n_moon, s_moon = sum(map(len, moons.values())), sum(map(sum, moons.values()))
out = {"n": len(d), "tier": {str(k): int(v) for k, v in d["tier"].value_counts().items()},
       "starlike": int(d["starlike"].sum()), "starlike_tier": {str(k): int(v) for k, v in d[d.starlike].tier.value_counts().items()},
       "known_cause": int((known != "").sum()), "known_cause_starlike": int(((known != "") & d.starlike).sum()),
       "solar_system": {k: len(v) for k, v in named.items()}, "moon_flashes": n_moon, "moon_flashes_starlike": s_moon, "moons": len(moons),
       "tns": len(tns), "tns_starlike": int(tns.starlike.sum()), "gaia": len(gaia), "gaia_starlike": int(gaia.starlike.sum()),
       "satellite": int(known.str.contains("catalogue_satellite").sum()),
       "not_checked": {c: int((d[c] == "not_checked").sum()) for c in d if (d[c] == "not_checked").any()}}
Path("results/q3_counts.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
t = d["tier"].value_counts()
val = {"n_dossier": len(d), **{f"n_tier{k}": int(t.get(k, 0)) for k in range(4)}}
p = Path("paper/main.typ")
s = p.read_text()
for k, v in val.items():
    s, n = re.subn(rf'\b{k}: (none|"[^"]*")', f'{k}: "{v:,}"', s)
    assert n == 1, k
p.write_text(s)
