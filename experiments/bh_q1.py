"""BH-Q1 — rayonnement quantique d'un effondrement de Choptuik juste sous le seuil (PLAN_STATUS § BH-Q1).
1) p* repris de J0-12 à la même résolution (runs/p12/j0_N{N}.json : même code d'évolution, même donnée r0 = 8,
   σ = 1,5, R = 20 ; encadrement à 1e−13 près) ;
2) pour δ = (p* − p)/p* ∈ logspace(−1, −4, 13) : rayons nuls à 3 niveaux (2000 uniformes sur [0,5 ; 16] ; puis 1500 dans
   ±1, ±0,1, ±0,01 autour du rayon de plus fort |d ln p'/du|), énergie E = (1/48π)∫(p''/p')² du ;
3) contrôles : espace plat (p = 0) et champ faible (p = 0,0025 ; 0,005 ; 0,01 : loi E ∝ p⁴).
    python experiments/bh_q1.py --N 6000 --indices 0,4,8,12 [--controles]   → runs/bh/q1_N6000_i0-4-8-12.json"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sims"))
from rayons import EffondrementRayons, energie  # noqa: E402

KW = dict(r0=8.0, sigma=1.5)
TMAX = 40.0


def mesure(e, p):
    base = np.linspace(0.5, 16.0, 2000)
    res = e.evolue_rayons(p, base, tmax=TMAX, **KW)
    toutes = [res]
    for w in (1.0, 0.1, 0.01):
        R = toutes[-1] if len(toutes) > 1 else res
        # rayon de plus fort gradient de ln p' (sur l'ensemble déjà tracé)
        v = np.concatenate([x["v"] for x in toutes]); u = np.concatenate([x["u"] for x in toutes])
        d = np.concatenate([x["dvdu"] for x in toutes]); r0s = np.concatenate([x["r_init"] for x in toutes])
        ok = np.isfinite(u) & (d > 0)
        o = np.argsort(u[ok])
        uu, lp, rr = u[ok][o], np.log(d[ok][o]), r0s[ok][o]
        g = np.abs(np.diff(lp) / np.maximum(np.diff(uu), 1e-300))
        rc = rr[int(np.argmax(g))]
        sub = np.linspace(max(rc - w, 0.05), rc + w, 1500)
        toutes.append(e.evolue_rayons(p, sub, eps=1e-5, tmax=TMAX, **KW))
    fus = {k: np.concatenate([x[k] for x in toutes]) for k in ("v", "u", "dvdu", "up", "upp")}
    E, n = energie(fus)
    ok = np.isfinite(fus["u"]) & (fus["dvdu"] > 0)
    return {"E": E, "n_rayons": n, "max_abs_ln_dvdu": float(np.max(np.abs(np.log(fus["dvdu"][ok])))),
            "bh": bool(res["bh"]), "max_2m_r": res["max_2m_r"], "r_c": float(rc)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--indices", required=True)
    ap.add_argument("--controles", action="store_true")
    g = ap.parse_args()
    t0 = time.time()
    e = EffondrementRayons(N=g.N, R=20.0)
    controle = None
    if g.controles:
        controle = {"plat": energie(e.evolue_rayons(0.0, np.linspace(0.5, 16, 2000), tmax=TMAX, **KW))[0],
                    "faible": {str(p): energie(e.evolue_rayons(p, np.linspace(0.5, 16, 3000), tmax=TMAX, **KW))[0]
                               for p in (0.0025, 0.005, 0.01)}}
        print("contrôles", controle, flush=True)
    ps = json.loads((ROOT / "runs" / "p12" / f"j0_N{g.N}.json").read_text(encoding="utf-8"))["p_star"]
    print("p* =", ps, flush=True)
    idx = [int(i) for i in g.indices.split(",")]
    rows = []
    for d in np.logspace(-1, -4, 13)[idx]:
        m = mesure(e, ps * (1 - d))
        rows.append({"delta": float(d), **m})
        print(f"δ={d:.2e} E={m['E']:.5e} n={m['n_rayons']} bh={m['bh']} max2m/r={m['max_2m_r']:.3f} ({time.time() - t0:.0f} s)", flush=True)
    ok = [r for r in rows if not r["bh"] and r["E"] > 0]
    pente = float(np.polyfit(np.log([r["delta"] for r in ok]), np.log([r["E"] for r in ok]), 1)[0]) if len(ok) >= 5 else float("nan")
    out = ROOT / "runs" / "bh"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"q1_N{g.N}_i{'-'.join(map(str, idx))}.json").write_text(json.dumps({"N": g.N, "dr": e.dr, "p_star": ps, "controles": controle,
                                                    "mesures": rows, "pente_lnE_lndelta": pente,
                                                    "s": time.time() - t0}, indent=1), encoding="utf-8")
    print("FIN pente", pente, flush=True)
