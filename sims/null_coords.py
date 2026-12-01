"""Papier 12 / BH — effondrement d'un champ scalaire sans masse en coordonnées nulles (Garfinkle 1995, PRD 51, 5558).
ds² = −g ḡ du² − 2 g du dr + r² dΩ², u = temps propre central (g(u, 0) = 1). h = ∂_r(r φ), h̄ = φ = (1/r)∫₀ʳ h.
    g = exp(4π ∫₀ʳ (h − h̄)²/r' dr'),   ḡ = (1/r) ∫₀ʳ g dr',   1 − 2m/r = ḡ/g
    le long des rayons entrants (chaque point de grille EST un rayon entrant) : dr/du = −ḡ/2,
    ∂_u h|_rayon = (g − ḡ)(h − h̄)/(2r).
Les rayons atteignent r = 0 (temps central u_c) puis repartent ; un rayon sortant émis en u_c arrive à l'infini au temps
de Bondi U(u_c) = ∫₀^{u_c} g_∞ du. Carte des rayons : v (étiquette du rayon entrant) → U ; flux quantique (onde s, 2D) :
E = (1/48π) ∫ (p''/p')² dU, p = U⁻¹, = (1/48π) ∫ U''(v)²/U'(v)³ dv. Formation d'un trou noir : g_∞ → ∞ (ḡ/g → 0
quelque part), U diverge en u_H ⇒ queue de Hawking U'(v) ∝ 1/(v_H − v), κ = 1/(4M).
"""
from __future__ import annotations

import numpy as np


def _cumtrap(f, x):
    return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])


def champs(r, h):
    """h̄, g, ḡ sur la grille (r croissant, r[0] ≥ 0)."""
    I = _cumtrap(h, r) + r[0] * h[0]
    hb = np.where(r > 0, I / np.where(r > 0, r, 1.0), h)
    if r[0] > 0:                                      # premier point hors de l'origine : extrapolation (h̄ ≈ h près de 0)
        hb[0] = h[0]
    q = np.where(r > 0, (h - hb) ** 2 / np.where(r > 0, r, 1.0), 0.0)
    g = np.exp(4 * np.pi * _cumtrap(q, r))
    Ig = _cumtrap(g, r) + r[0] * g[0]
    gb = np.where(r > 0, Ig / np.where(r > 0, r, 1.0), g)
    return hb, g, gb


def rhs(r, h):
    hb, g, gb = champs(r, h)
    dr = -gb / 2
    dh = np.where(r > 1e-12, (g - gb) * (h - hb) / (2 * np.where(r > 1e-12, r, 1.0)), 0.0)
    return dr, dh, g, gb


def evolue(phi0, r0grid, umax=60.0, du_fac=0.25, gmax=1e12, v=None):
    """phi0 : fonction φ(r) sur le cône initial u = 0 ; r0grid : rayons initiaux (croissants, r0grid[0] = 0).
    Renvoie dict : v (étiquettes), u_c (temps central d'arrivée en r = 0, NaN sinon), U (temps de Bondi d'arrivée à
    l'infini du rayon sortant), u_fin, g_inf_fin, m_ext (masse au bord à u = 0), min_gb_sur_g (min de 1 − 2m/r rencontré)."""
    # étiquettes entrantes uniformes : v = 2∫₀ʳ dr/ḡ(0, r) sur le cône initial (grille fine auxiliaire), rayons placés
    # aux r(v_i), v_i uniformes ; r0grid ne fixe que le nombre de rayons et l'étendue
    rf = np.linspace(0, r0grid[-1], 8 * len(r0grid) + 1)
    hf = np.gradient(rf * phi0(rf), rf)
    _, gf, gbf = champs(rf, hf)
    vf = 2 * _cumtrap(1 / gbf, rf)
    v = np.linspace(0, vf[-1], len(r0grid)) if v is None else np.unique(np.array(v, float))   # unique : pas de rayons confondus
    r = np.interp(v, vf, rf)
    rr = r * phi0(r)
    h = np.interp(r, rf, hf)
    idx = np.arange(len(r))                               # rayons encore présents
    u_c = np.full(len(r), np.nan)
    U_c = np.full(len(r), np.nan)
    u, U = 0.0, 0.0
    dr_min = float(np.median(np.diff(r)))                # pas typique (les rayons resserrés ne bornent pas du)
    _, g, gb = champs(r, h)
    m_ext = float(r[-1] / 2 * (1 - gb[-1] / g[-1]))
    min_ratio = 1.0
    u_c[0], U_c[0] = 0.0, 0.0
    r, h, idx = r[1:], h[1:], idx[1:]
    while u < umax and len(r) > 4:
        # pas : fraction du temps que met le rayon le plus intérieur à atteindre l'origine, borné
        _, g, gb = champs(r, h)
        ratio = gb / g
        min_ratio = min(min_ratio, float(ratio.min()))
        if not np.isfinite(g[-1]) or g[-1] > gmax:
            break
        # pas : arrivée du rayon le plus intérieur, CFL sur l'écart relatif des rayons voisins, borne du_fac·dr_min
        dgb = np.abs(np.diff(gb)) / 2 + 1e-300
        du_cfl = 0.2 * float(np.min(np.diff(r) / dgb)) if len(r) > 1 else np.inf
        du = min(du_fac * dr_min, du_cfl, max(2 * r[0] / gb[0], 1e-14))
        if not du > 0:
            break
        k1 = rhs(r, h)
        k2 = rhs(r + 0.5 * du * k1[0], h + 0.5 * du * k1[1])
        k3 = rhs(r + 0.5 * du * k2[0], h + 0.5 * du * k2[1])
        k4 = rhs(r + du * k3[0], h + du * k3[1])
        rn = r + du / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        hn = h + du / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        Un = U + du / 6 * (k1[2][-1] + 2 * k2[2][-1] + 2 * k3[2][-1] + k4[2][-1])   # dU/du = g_∞ (bord extérieur)
        arr = rn <= 1e-9 * dr_min
        if arr.any():
            # arrivée à l'origine : interpolation linéaire en u (le pas a été choisi pour que r[0] y arrive à la fin)
            j = np.flatnonzero(arr)
            th = np.clip(r[j] / np.maximum(r[j] - rn[j], 1e-300), 0, 1)
            u_c[idx[j]] = u + th * du
            U_c[idx[j]] = U + th * (Un - U)
            keep = ~arr
            rn, hn, idx = rn[keep], hn[keep], idx[keep]
        r, h, u, U = rn, hn, u + du, Un
    _, g, gb = champs(r, h) if len(r) > 1 else (None, np.array([np.nan]), np.array([np.nan]))
    return {"v": v, "u_c": u_c, "U": U_c, "u_fin": u, "U_fin": U, "g_inf_fin": float(g[-1]), "m_ext": m_ext,
            "min_1m2m_r": min_ratio, "r_restants": r, "gb_sur_g_fin": (gb / g) if len(r) > 1 else None}


def energie(res, imin=2):
    """E = (1/48π)∫U''²/U'³ dv sur les rayons arrivés (v uniforme supposé), différences centrées d'ordre 4."""
    ok = np.isfinite(res["U"])
    v, U = res["v"][ok], res["U"][ok]
    dv = np.diff(v)
    h = float(np.median(dv))
    if np.max(np.abs(dv - h)) > 1e-6 * h:
        raise ValueError("v non uniforme")
    U1 = (-U[4:] + 8 * U[3:-1] - 8 * U[1:-3] + U[:-4]) / (12 * h)
    U2 = (-U[4:] + 16 * U[3:-1] - 30 * U[2:-2] + 16 * U[1:-3] - U[:-4]) / (12 * h * h)
    f = U2 ** 2 / U1 ** 3
    return float(np.trapezoid(f, dx=h) / (48 * np.pi)), int(ok.sum())
