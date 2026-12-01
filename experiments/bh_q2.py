"""BH-Q2 — second code indépendant (coordonnées nulles, Garfinkle 1995 ; sims/nul.py) : Hawking, γ, et énergie quantique
sous-critique (PLAN_STATUS § BH-Q2). Donnée sur le cône initial : φ = p r² exp(−(r − 8)²/1,5²)/64, R = 60.
    --phase pstar  --N 20000                → runs/bh/q2_pstar_N20000.json (dichotomie, 30 pas)
    --phase sous   --N 20000 --indices ...  → runs/bh/q2_sous_N20000_i....json  (δ = logspace(−1, −4, 13))
    --phase sur    --N 20000                → runs/bh/q2_sur_N20000.json (γ sur 9 masses, Hawking sur 3)"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sims"))
import null_coords as nul  # noqa: E402

R, UMAX, GBH = 60.0, 40.0, 1e6
OUT = ROOT / "runs" / "bh"
OUT.mkdir(parents=True, exist_ok=True)


def phi0(p):
    return lambda r: p * r ** 2 * np.exp(-((r - 8.0) / 1.5) ** 2) / 64


def bh(res):
    return (not np.isfinite(res["g_inf_fin"])) or res["g_inf_fin"] > GBH


def masse_ah(res):
    gs, rr = res["gb_sur_g_fin"], res["r_restants"]
    j = int(np.nanargmin(gs))
    return float(rr[j] / 2), float(gs[j])


def hawking(p, N):
    res = nul.evolue(phi0(p), np.linspace(0, R, N + 1), umax=UMAX, gmax=1e8)
    ok = np.isfinite(res["U"])
    v = res["v"][ok]
    dv = v[1] - v[0]
    V0 = np.concatenate([res["v"], v[-1] + dv * (1 - np.logspace(-0.01, -9, 400))])
    r2 = nul.evolue(phi0(p), np.linspace(0, R, N + 1), umax=UMAX, gmax=1e13, v=V0)
    ok = np.isfinite(r2["U"])
    V, U = r2["v"][ok], r2["U"][ok]
    M, x = masse_ah(r2)
    m = U > U.max() - 3 * 4 * M                              # trois temps 1/κ attendus
    if m.sum() < 8:                                          # au moins les 8 derniers rayons arrivés
        m = np.zeros_like(U, dtype=bool)
        m[np.argsort(U)[-8:]] = True
    f = lambda x_, A, vh, c: -A * np.log(np.maximum(vh - x_, 1e-300)) + c   # noqa: E731
    (A, vh, c), _ = curve_fit(f, V[m], U[m], p0=[4 * M, V.max() + 1e-12, 0.0], maxfev=50000)
    return {"p": p, "M_AH": M, "un_moins_2m_r": x, "inv_kappa": float(A), "rapport_kappa_4M": float(A / (4 * M)),
            "n_fit": int(m.sum()), "U_max": float(U.max())}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("pstar", "sous", "sur"), required=True)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--indices", default="")
    ap.add_argument("--hawking_seul", action="store_true")
    ap.add_argument("--grille", default="-1,-4,13", help="log10 δ début, fin, nombre")
    ap.add_argument("--etiquette", default="sous")
    ap.add_argument("--pstar_de", type=int, default=None, help="résolution dont on reprend p*")
    g = ap.parse_args()
    t0 = time.time()
    grille = np.linspace(0, R, g.N + 1)
    if g.phase == "pstar":
        lo, hi = 0.01, 0.2
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            col = bh(nul.evolue(phi0(mid), grille, umax=UMAX, gmax=GBH * 10))
            lo, hi = (lo, mid) if col else (mid, hi)
            print(f"[{lo:.10f}, {hi:.10f}] ({time.time() - t0:.0f} s)", flush=True)
        (OUT / f"q2_pstar_N{g.N}.json").write_text(json.dumps({"N": g.N, "p_star": 0.5 * (lo + hi), "bracket": [lo, hi]}),
                                                   encoding="utf-8")
        sys.exit()
    ps = json.loads((OUT / f"q2_pstar_N{g.pstar_de or g.N}.json").read_text(encoding="utf-8"))["p_star"]
    if g.phase == "sous":
        idx = [int(i) for i in g.indices.split(",")]
        rows = []
        g0, g1, gn = g.grille.split(",")
        for d in np.logspace(float(g0), float(g1), int(gn))[idx]:
            res = nul.evolue(phi0(ps * (1 - d)), grille, umax=UMAX, gmax=GBH * 10)
            E, n = nul.energie(res)
            rows.append({"delta": float(d), "E": E, "n_rayons": n, "bh": bool(bh(res)),
                         "min_1m2m_r": res["min_1m2m_r"]})
            print(f"δ={d:.2e} E={E:.6e} n={n} bh={rows[-1]['bh']} ({time.time() - t0:.0f} s)", flush=True)
        (OUT / f"q2_{g.etiquette}_N{g.N}_i{'-'.join(map(str, idx))}.json").write_text(
            json.dumps({"N": g.N, "p_star": ps, "mesures": rows}, indent=1), encoding="utf-8")
    else:
        rows = []
        for d in ([] if g.hawking_seul else np.logspace(-1, -3, 9)):
            res = nul.evolue(phi0(ps * (1 + d)), grille, umax=UMAX, gmax=1e8)
            M, x = masse_ah(res) if bh(res) else (float("nan"), float("nan"))
            rows.append({"delta": float(d), "bh": bool(bh(res)), "M_AH": M, "un_moins_2m_r": x})
            print(f"δ={d:.2e} M={M:.5f} ({time.time() - t0:.0f} s)", flush=True)
        ok = [r for r in rows if r["bh"] and np.isfinite(r["M_AH"])]
        gam = float(np.polyfit(np.log([r["delta"] for r in ok]), np.log([r["M_AH"] for r in ok]), 1)[0]) if len(ok) >= 5 else float("nan")
        hk = [hawking(ps * (1 + d), g.N) for d in (0.5, 1.0, 3.0)]
        for h in hk:
            print("Hawking", h, flush=True)
        (OUT / f"q2_sur{'_hawking' if g.hawking_seul else ''}_N{g.N}.json").write_text(json.dumps({"N": g.N, "p_star": ps, "masses": rows, "gamma": gam,
                                                             "hawking": hk}, indent=1), encoding="utf-8")
    print("FIN", round(time.time() - t0), "s", flush=True)
