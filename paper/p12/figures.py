"""Figure du papier 12 (énergie quantique de l'effondrement critique). Lit uniquement runs/bh/.
    python paper/p12/figures.py"""
import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import curve_fit  # noqa: E402
import sys  # noqa: E402

FR = "--fr" in sys.argv


def T(en, fr):
    return fr if FR else en


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
C = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666",
                     "lines.linewidth": 1.6})


def charge(motif):
    R = {}
    for f in glob.glob(str(ROOT / "runs" / "bh" / motif)):
        for m in json.loads(Path(f).read_text(encoding="utf-8"))["mesures"]:
            R[round(m["delta"], 12)] = m["E"]
    d = np.array(sorted(R)); return d, np.array([R[x] for x in d])


q1 = charge("q1_N9000_i*.json")
q2a = charge("q2_sous_N15000_i*.json")
q2b = charge("q2_sous_N30000_i*.json")
q3 = charge("q2_q3_N15000_i*.json")
nul = {**dict(zip(*q2a)), **dict(zip(*q3))}
dn = np.array(sorted(nul)); En = np.array([nul[x] for x in dn])

fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].loglog(q1[0], q1[1], "o", ms=4, color=C[0], label=T("polar-areal code, $N=9000$", "code polaire-aréal, $N=9000$"))
ax[0].loglog(q2b[0], q2b[1], "s", ms=6, mfc="none", color=C[1], label=T("null code, $N=30000$", "code nul, $N=30000$"))
ax[0].loglog(dn, En, ".", ms=5, color=C[2], label=T("null code, $N=15000$", "code nul, $N=15000$"))
g = np.logspace(-7, -1, 50)
ax[0].loglog(g, 0.0295 * (g / 1e-3) ** -0.374, "--", lw=0.9, color="#9c9c9c", label="$\\propto\\delta^{-0.374}$")
ax[0].set_xlabel("$\\delta=(p^*-p)/p^*$")
ax[0].set_ylabel(T("quantum energy at infinity $E$", "énergie quantique à l'infini $E$"))
ax[0].invert_xaxis()
ax[0].legend(frameon=False, fontsize=7)
ax[0].set_title(T("(a) two codes, two families", "(a) deux codes, deux familles"), fontsize=9, loc="left")

m = dn <= 1.0001e-3
x = np.log(dn[m]); y = np.log(En[m])


def mod(x, a, s, A, P, ph):
    return a + s * x + A * np.sin(2 * np.pi * x / P + ph)


p, _ = curve_fit(mod, x, y, p0=[-5, -0.37, 0.08, 4.6, 0])
xx = np.linspace(x.min(), x.max(), 300)
ax[1].plot(-dn[m] * 0 - x / np.log(10), y - p[1] * x, "o", ms=4, color=C[2], label="null code (compensated)")
ax[1].plot(-xx / np.log(10), mod(xx, *p) - p[1] * xx, "-", color=C[3], lw=1.2,
           label=f"fit: $s={p[1]:.4f}$, $P={abs(p[3]):.3f}$")
ax[1].set_xlabel("$\\log_{10}(1/\\delta)$")
ax[1].set_ylabel("$\\ln E - s\\,\\ln\\delta$")
ax[1].set_title(T(f"(b) echoes: $s={p[1]:.4f}$, period ${abs(p[3]):.2f}$ in $\\ln\\delta$",
                  f"(b) échos : $s={p[1]:.4f}$, période ${abs(p[3]):.2f}$ en $\\ln\\delta$"), fontsize=9, loc="left")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_echos{'_fr' if FR else ''}.{ext}", dpi=200)
print("fit", p)
