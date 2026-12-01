"""Papier 12 — effondrement d'un champ scalaire sans masse en symétrie sphérique (Choptuik 1993), jauge polaire-aréale.
G = 1. ds² = −α² dt² + a² dr² + r² dΩ². Φ = ∂_r φ, Π = (a/α) ∂_t φ.
    ∂_t Φ = ∂_r(α Π / a),   ∂_t Π = r⁻² ∂_r(r² α Φ / a)
    contraintes résolues **exactement** à chaque évaluation (évolution « totalement contrainte ») :
    ∂_r a / a = (1 − a²)/(2r) + 2π r (Π² + Φ²),   ∂_r α / α = (a² − 1)/(2r) + 2π r (Π² + Φ²),   α(R) = 1/a(R).
Masse de Misner–Sharp m(r) = (r/2)(1 − a⁻²) ; trou noir si 2m/r → 1.
"""
from __future__ import annotations

import numpy as np


class Effondrement:
    def __init__(self, N=4000, R=30.0, cfl=0.25):
        self.r = np.linspace(0, R, N + 1)
        self.dr = self.r[1]
        self.dt = cfl * self.dr
        self.N = N

    def metrique(self, Phi, Pi):
        """Contrainte hamiltonienne résolue exactement par facteur intégrant : avec a² = (1 − 2m/r)⁻¹, elle équivaut à
        dm/dr + 4πr X m = 2πr² X, X = Φ² + Π² (linéaire en m) ⇒ m(r) = ∫₀ʳ e^{I(s) − I(r)} 2πs² X ds, I = ∫ 4πr X."""
        r, dr = self.r, self.dr
        X = Pi ** 2 + Phi ** 2
        S = 2 * np.pi * r * X
        I = np.concatenate([[0.0], np.cumsum(0.5 * dr * (4 * np.pi * (r[1:] * X[1:] + r[:-1] * X[:-1])))])
        w = np.exp(I - I[-1]) * 2 * np.pi * r ** 2 * X       # facteur normalisé (pas de dépassement)
        cw = np.concatenate([[0.0], np.cumsum(0.5 * dr * (w[1:] + w[:-1]))])
        m = cw * np.exp(I[-1] - I)
        u = np.zeros_like(r)
        u[1:] = np.minimum(2 * m[1:] / r[1:], 1 - 1e-12)
        a = 1 / np.sqrt(1 - u)
        src = np.zeros_like(r)
        src[1:] = (a[1:] ** 2 - 1) / (2 * r[1:]) + S[1:]
        lal = np.concatenate([[0.0], np.cumsum(0.5 * dr * (src[1:] + src[:-1]))])
        lal += -np.log(a[-1]) - lal[-1]                     # α(R) = 1/a(R)
        return a, np.exp(lal)

    def rhs(self, Phi, Pi):
        a, al = self.metrique(Phi, Pi)
        r, dr = self.r, self.dr
        F = al * Pi / a
        Gq = r ** 2 * al * Phi / a
        dPhi = np.zeros_like(r)
        dPi = np.zeros_like(r)
        dPhi[1:-1] = (F[2:] - F[:-2]) / (2 * dr)
        dPi[1:-1] = (Gq[2:] - Gq[:-2]) / (2 * dr) / r[1:-1] ** 2
        # origine : Φ impair (Φ(0) = 0), Π pair ; ∂_t Π(0) = 3 ∂_r(αΦ/a)(0)
        dPi[0] = 3 * (4 * (al[1] * Phi[1] / a[1]) - (al[2] * Phi[2] / a[2])) / (2 * dr)
        # bord extérieur : condition sortante (approximative) pour Φ, Π
        dPhi[-1] = -(3 * Phi[-1] - 4 * Phi[-2] + Phi[-3]) / (2 * dr) - Phi[-1] / r[-1]
        dPi[-1] = -(3 * Pi[-1] - 4 * Pi[-2] + Pi[-3]) / (2 * dr) - Pi[-1] / r[-1]
        return dPhi, dPi, a

    def evolue(self, p, r0=10.0, sigma=2.0, tmax=40.0, seuil=0.995):
        """Donnée initiale φ = p exp(−(r − r0)²/σ²), entrante (Π = Φ + φ/r : onde entrante en espace plat).
        Renvoie (effondré ?, masse du trou noir estimée = r_AH/2, max de 2m/r)."""
        r = self.r
        phi = p * np.exp(-((r - r0) / sigma) ** 2)
        Phi = np.gradient(phi, self.dr)
        Pi = Phi.copy()
        Pi[1:] += phi[1:] / r[1:]
        Pi[0] = Pi[1]
        t, mx = 0.0, 0.0
        while t < tmax:
            k1 = self.rhs(Phi, Pi)
            a = k1[2]
            m2r = 1 - 1 / a ** 2
            i = int(np.argmax(m2r))
            mx = max(mx, float(m2r[i]))
            if m2r[i] > seuil:
                return True, float(r[i] / 2), mx
            k2 = self.rhs(Phi + 0.5 * self.dt * k1[0], Pi + 0.5 * self.dt * k1[1])
            k3 = self.rhs(Phi + 0.5 * self.dt * k2[0], Pi + 0.5 * self.dt * k2[1])
            k4 = self.rhs(Phi + self.dt * k3[0], Pi + self.dt * k3[1])
            Phi = Phi + self.dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            Pi = Pi + self.dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            # dissipation de Kreiss–Oliger (ordre 4, faible) contre les modes de grille
            for X in (Phi, Pi):
                X[2:-2] -= 0.02 * (X[4:] - 4 * X[3:-1] + 6 * X[2:-2] - 4 * X[1:-3] + X[:-4])
            t += self.dt
        return False, 0.0, mx
