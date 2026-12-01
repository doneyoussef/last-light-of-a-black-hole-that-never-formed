"""Papier 12 / BH — rayonnement quantique d'un effondrement de Choptuik par tracé de rayons nuls.
Même évolution que sims/choptuik.py (copiée, non modifiée : jauge polaire-aréale, contrainte hamiltonienne résolue
exactement, RK4 + Kreiss–Oliger) ; on y ajoute, à chaque pas, le transport de rayons radiaux nuls :
    entrant  dr/dt = −α/a ;   réflexion en r = 0 (onde s) ;   sortant  dr/dt = +α/a,
intégrés en RK4 avec la métrique des étages (t, t + dt/2, t + dt). Chaque rayon i part à t = 0 de r_i (coordonnée
entrante v_i = ∫₀^{r_i} (a/α)(0, r) dr), avec un jumeau parti de r_i + ε : dv/du = (v_j − v_i)/(u_j − u_i) sans
dérivée numérique d'une courbe bruitée. Sortie : u = t à l'arrivée en r = R_ext.
Modèle quantique : champ sans masse à 2D (onde s, barrière de potentiel négligée = miroir mobile en r = 0), état « in »
défini par v. Flux à l'infini (Fulling–Davies) T_uu = (1/24π)[(3/2)(p''/p')² − p'''/p'], p(u) = v ; énergie émise
E = (1/48π)∫(p''/p')² du (intégration par parties, bords plats).
"""
from __future__ import annotations

import numpy as np

from choptuik import Effondrement


def interp_cubique(x, dr, c):
    """Interpolation de Catmull–Rom (C¹, ordre 3) d'un champ pair en r sur la grille uniforme r_j = j dr ; x ≥ 0."""
    n = len(c)
    ce = np.concatenate([[c[1]], c, [2 * c[-1] - c[-2]]])     # parité en 0, extrapolation linéaire au bord
    s = np.clip(x / dr, 0, n - 1 - 1e-12)
    j = s.astype(int)
    f = s - j
    p0, p1, p2, p3 = ce[j], ce[j + 1], ce[j + 2], ce[np.minimum(j + 3, n + 1)]
    return p1 + 0.5 * f * (p2 - p0 + f * (2 * p0 - 5 * p1 + 4 * p2 - p3 + f * (3 * (p1 - p2) + p3 - p0)))


class EffondrementRayons(Effondrement):
    def vitesse(self, Phi, Pi):
        a, al = self.metrique(Phi, Pi)
        return al / a

    def evolue_rayons(self, p, r_rayons, eps=1e-4, r0=8.0, sigma=1.5, tmax=40.0, R_ext=None, arret_bh=0.995):
        """eps : scalaire ou tableau (écart du jumeau, par rayon). Renvoie dict : v, u (NaN si non arrivé), dvdu, bh (bool), M_ah (r/2 au max de 2m/r si bh), t_bh, max_2m_r."""
        r = self.r
        R_ext = R_ext if R_ext is not None else 0.9 * r[-1]
        phi = p * np.exp(-((r - r0) / sigma) ** 2)
        Phi = np.gradient(phi, self.dr)
        Pi = Phi.copy()
        Pi[1:] += phi[1:] / r[1:]
        Pi[0] = Pi[1]
        # rayons et jumeaux
        ep = np.broadcast_to(eps, np.shape(r_rayons))
        x = np.concatenate([r_rayons, r_rayons + ep, r_rayons - ep]).astype(float)   # triplets (positions signées y)
        sens = -np.ones_like(x)                       # −1 entrant, +1 sortant
        u = np.full_like(x, np.nan)
        c0 = self.vitesse(Phi, Pi)
        inv = np.concatenate([[0.0], np.cumsum(0.5 * self.dr * (1 / c0[1:] + 1 / c0[:-1]))])
        v = interp_cubique(x, self.dr, inv)
        t, mx, bh, M_ah, t_bh = 0.0, 0.0, False, 0.0, None
        dt = self.dt
        actif = np.ones_like(x, dtype=bool)

        def avance(x, s, c_a, c_m, c_b):
            f = lambda xx, cc: s * interp_cubique(np.abs(xx), self.dr, cc)   # noqa: E731
            k1 = f(x, c_a)
            k2 = f(x + 0.5 * dt * k1, c_m)
            k3 = f(x + 0.5 * dt * k2, c_m)
            k4 = f(x + dt * k3, c_b)
            return x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

        while t < tmax and actif.any():
            k1 = self.rhs(Phi, Pi)
            a = k1[2]
            m2r = 1 - 1 / a ** 2
            i = int(np.argmax(m2r))
            mx = max(mx, float(m2r[i]))
            if not bh and m2r[i] > 0.95:
                bh, M_ah, t_bh = True, float(r[i] / 2), t
            if m2r[i] > arret_bh:
                break
            P2, Q2 = Phi + 0.5 * dt * k1[0], Pi + 0.5 * dt * k1[1]
            k2 = self.rhs(P2, Q2)
            k3 = self.rhs(Phi + 0.5 * dt * k2[0], Pi + 0.5 * dt * k2[1])
            P4, Q4 = Phi + dt * k3[0], Pi + dt * k3[1]
            k4 = self.rhs(P4, Q4)
            c_a, c_m, c_b = self.vitesse(Phi, Pi), self.vitesse(P2, Q2), self.vitesse(P4, Q4)
            # coordonnée signée y : dy/dt = −c(|y|) toujours (c paire ⇒ EDO lisse ; y < 0 : rayon sortant en r = |y|)
            y0 = x[actif]
            y1 = avance(y0, -1.0, c_a, c_m, c_b)
            x[actif] = y1
            sens[actif] = np.where(y1 < 0, 1.0, -1.0)
            arr_loc = y1 <= -R_ext
            if arr_loc.any():
                # instant de passage en y = −R_ext : Hermite cubique sur le pas (ordre 4), Newton
                ya, yb = y0[arr_loc], y1[arr_loc]
                fa = -interp_cubique(np.abs(ya), self.dr, c_a)
                fb = -interp_cubique(np.abs(yb), self.dr, c_b)
                th = np.clip((ya + R_ext) / (ya - yb), 0, 1)
                for _ in range(8):
                    h00, h10, h01, h11 = 2*th**3 - 3*th**2 + 1, th**3 - 2*th**2 + th, -2*th**3 + 3*th**2, th**3 - th**2
                    Y = h00 * ya + h10 * dt * fa + h01 * yb + h11 * dt * fb + R_ext
                    dY = (6*th**2 - 6*th) * ya + (3*th**2 - 4*th + 1) * dt * fa + (-6*th**2 + 6*th) * yb + (3*th**2 - 2*th) * dt * fb
                    th = np.clip(th - Y / dY, 0, 1)
                idx = np.flatnonzero(actif)[arr_loc]
                u[idx] = t + th * dt
                actif[idx] = False
            Phi = Phi + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            Pi = Pi + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            for X in (Phi, Pi):
                X[2:-2] -= 0.02 * (X[4:] - 4 * X[3:-1] + 6 * X[2:-2] - 4 * X[1:-3] + X[:-4])
            t += dt
        n = len(r_rayons)
        ui, uj, uk, vi, vj, vk = u[:n], u[n:2 * n], u[2 * n:], v[:n], v[n:2 * n], v[2 * n:]
        dvdu = (vj - vk) / (uj - uk)
        # u'(v), u''(v) par différences à 3 points non uniformes (vk < vi < vj)
        h1, h2 = vi - vk, vj - vi
        up = (h1 ** 2 * (uj - ui) + h2 ** 2 * (ui - uk)) / (h1 * h2 * (h1 + h2))
        upp = 2 * (h1 * (uj - ui) - h2 * (ui - uk)) / (h1 * h2 * (h1 + h2))
        a_fin = self.metrique(Phi, Pi)[0]
        m2r_fin = 1 - 1 / a_fin ** 2
        j = int(np.argmax(m2r_fin))
        M_fin = float(r[j] * m2r_fin[j] / 2)                 # m(r) au maximum de 2m/r (horizon si ≈ 1)
        return {"r_init": np.asarray(r_rayons, float), "v": vi, "u": ui, "dvdu": dvdu, "up": up, "upp": upp, "bh": bh, "M_ah": M_ah, "t_bh": t_bh, "max_2m_r": mx, "t_fin": t,
                "M_fin": M_fin, "max_2m_r_fin": float(m2r_fin[j]), "x_fin": x[:n], "sens_fin": sens[:n]}


def energie(res):
    """E = (1/48π) ∫ (p''/p')² du = (1/48π) ∫ u''(v)²/u'(v)³ dv (p = u⁻¹), intégrande calculée rayon par rayon (triplets),
    intégrée en v (trapèzes) sur la réunion des rayons arrivés — aucune différence entre rayons distincts."""
    ok = np.isfinite(res["up"]) & np.isfinite(res["upp"]) & (res["up"] > 0)
    v, f = res["v"][ok], res["upp"][ok] ** 2 / res["up"][ok] ** 3
    o = np.argsort(v)
    return float(np.trapezoid(f[o], v[o]) / (48 * np.pi)), int(ok.sum())


def energie_u(res):
    """Ancienne forme (différences entre rayons voisins en u) — conservée pour comparaison seulement."""
    ok = np.isfinite(res["u"]) & np.isfinite(res["dvdu"]) & (res["dvdu"] > 0)
    u, lp = res["u"][ok], np.log(res["dvdu"][ok])
    o = np.argsort(u)
    u, lp = u[o], lp[o]
    du = np.diff(u)
    g = np.diff(lp) / np.where(du > 0, du, np.nan)
    good = np.isfinite(g)
    return float(np.sum(g[good] ** 2 * du[good]) / (48 * np.pi)), int(ok.sum())
