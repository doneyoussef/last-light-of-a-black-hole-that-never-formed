"""J0-12 — exposant critique de Choptuik (PLAN_STATUS § J0-12). python experiments/p12_j0.py --N 6000 → runs/p12/j0_N6000.json"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sims"))
import choptuik as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--N", type=int, required=True)
a = ap.parse_args()
OUT = ROOT / "runs" / "p12"
OUT.mkdir(parents=True, exist_ok=True)
e = C.Effondrement(N=a.N, R=20.0)
kw = dict(r0=8.0, sigma=1.5, tmax=25.0, seuil=0.95)
t0 = time.time()
lo, hi = 0.01, 0.2
for _ in range(36):
    mid = 0.5 * (lo + hi)
    col, M, mx = e.evolue(mid, **kw)
    lo, hi = (lo, mid) if col else (mid, hi)
ps = 0.5 * (lo + hi)
rows = []
for d in np.logspace(-1, -4, 13):
    col, M, mx = e.evolue(ps * (1 + d), **kw)
    rows.append({"delta_rel": float(d), "p": float(ps * (1 + d)), "effondre": bool(col), "M": M, "max_2m_r": mx})
ok = [r for r in rows if r["effondre"] and r["M"] >= 10 * e.dr]
fit = np.polyfit(np.log([r["p"] - ps for r in ok]), np.log([r["M"] for r in ok]), 1) if len(ok) >= 4 else [float("nan")]
res = {"N": a.N, "dr": e.dr, "p_star": ps, "bracket": [lo, hi], "masses": rows, "n_fit": len(ok), "gamma": float(fit[0]),
       "s": round(time.time() - t0, 1)}
(OUT / f"j0_N{a.N}.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps({k: v for k, v in res.items() if k != "masses"}, indent=1), flush=True)
