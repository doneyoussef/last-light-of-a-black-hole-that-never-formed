# Pre-registrations (extract of PLAN_STATUS.md, in French) — written before each run

## J0-12. Relativité générale numérique : exposant critique de Choptuik — pré-enregistré le 2026-11-30 15:37, avant tout run
Demande de l'auteur (papier 12). Littérature : γ ≈ 0,374 (champ scalaire sans masse, symétrie sphérique) ; problème
ouvert majeur : effondrement critique **dans le vide** (pas d'universalité observée, 2023 ; revue Gundlach et al. 2025),
calcul 3D/axisymétrique lourd, visé plus tard. J0 = contrôle positif de l'outil : `sims/choptuik.py`, jauge
polaire-aréale, **contrainte hamiltonienne résolue exactement à chaque évaluation** (facteur intégrant, forme linéaire
en m), RK4 + Kreiss–Oliger, donnée gaussienne entrante (r₀ = 8, σ = 1,5), trou noir si max 2m/r ≥ 0,95 (seuil fixé
après un test de plomberie à basse résolution : la jauge polaire gèle l'évolution sous 0,995), M = r(argmax)/2.
Dichotomie 36 pas sur p ∈ [0,01 ; 0,2], puis 13 amplitudes p*(1 + δ), δ ∈ [1e−4 ; 1e−1] ; ajustement de γ sur les
masses ≥ 10 dr. Trois résolutions N ∈ {3000 ; 6000 ; 9000}, R = 20, Kaggle CPU.
- **Prédiction** : γ ∈ [0,33 ; 0,42] à N = 9000, et |γ(9000) − γ(6000)| ≤ 0,03.
- Lecture fixée : sinon, l'outil n'est pas validé (résolution ou critère) ; aucune suite avant d'en trouver la cause.

## BH-Q1. Rayonnement quantique d'un effondrement de Choptuik juste sous le seuil — pré-enregistré le 2026-12-01 05:29, avant tout run Kaggle
Demande de l'auteur : « une simulation de trou noir avec nos standards, pour la première fois ». Littérature
(CADRAGE_12_trou_noir.md) : trous noirs numériques (2005 →), Hawking dans des effondrements numériques, effondrement
critique semi-classique (2111.11400 ; 2509.03587 ; 2606.17135 ; 2610.20705) existent. **Non trouvé** (arXiv, INSPIRE) :
l'énergie quantique rayonnée à l'infini par un effondrement **sous-critique** quasi critique de Choptuik (aucun trou noir
ne se forme : la région de courbure maximale ∝ δ^{−2γ} est visible de l'infini). Formulation : sims/rayons.py (code de
J0-12 inchangé + rayons nuls radiaux, coordonnée signée lisse à travers r = 0, triplets de rayons, arrivée par Hermite
cubique), champ sans masse 2D en onde s (barrière négligée : miroir mobile en r = 0), état « in » défini par v,
E = (1/48π)∫u''(v)²/u'(v)³ dv. δ = (p* − p)/p*, p* de J0-12 à la même résolution, δ ∈ logspace(−1, −4, 13).
Plomberie (N = 1500, avant ce texte) : plat E = 1e−14, u − v constant à 2e−12 ; champ faible pente 4,05 ; à δ = 1e−2,
E stable à 1e−4 près sous quatre raffinements des rayons. Kaggle : N = 6000 et 9000 (`experiments/bh_q1.py`).
Prédiction (dimensionnelle, dans l'esprit de Garfinkle–Duncan) : la région critique a une échelle L ∝ δ^γ ; chaque écho
contribue ~ ħ/L_n ; E ∝ δ^{−γ} (γ = 0,374).
- **BH-Q1-0** (contrôles, N = 9000) : E(plat) ≤ 1e−10 ; pente ln E / ln p entre p = 0,0025 et 0,005 dans [3,9 ; 4,2].
- **BH-Q1-1** : pente s de ln E contre ln δ sur δ ≤ 1e−2 (9 points), N = 9000 : s ∈ [−0,45 ; −0,30] (−γ ± 20 %).
- **BH-Q1-2** : |s(9000) − s(6000)| ≤ 0,03.
- Rapporté sans critère : résidus de l'ajustement (structure fine périodique attendue de période Δ/(2γ) ≈ 4,6 en ln δ,
  Δ = 3,44) ; max |ln u'| (décalage spectral total) contre δ.
Lecture fixée : BH-Q1-1 et BH-Q1-2 tenus ⇒ « l'énergie quantique émise par un effondrement de Choptuik qui ne forme
pas de trou noir diverge comme δ^{−γ} — l'exposant universel de la masse, inversé » ; avec M ∝ δ'^γ côté
supercritique, E_q · M ~ ħ : l'approche semi-classique cesse quand L ~ l_P. Non tenus ⇒ rapporté tel quel, cause cherchée.

## BH-Q2. Second code indépendant (coordonnées nulles) : Hawking, γ, énergie quantique — pré-enregistré le 2026-12-01 06:54, avant tout run Kaggle
Après BH-Q1 (N = 6000 vu : pente −0,443 ; N = 9000 en cours). Code `sims/nul.py` (schéma de Garfinkle 1995 :
coordonnées (u, r), u = temps propre central, chaque point de grille est un rayon entrant ; carte des rayons v → U
directe, U = ∫ g_∞ du ; la formation de l'horizon y est régulière). Donnée sur le cône initial φ = p r² e^{−(r−8)²/1,5²}/64
(autre jauge, autre famille de données que BH-Q1). Plomberie locale (avant ce texte) : plat E = 6e−24 ; champ faible
∝ p^{4,2} ; E convergée à 2e−4 entre N = 5000 et 10000 ; Hawking κ·4M = 1,018 / 0,9999 / 0,9998 (N = 3000, 3 masses).
Kaggle : N = 15000 et 30000 (`experiments/bh_q2.py`, dichotomie de p* propre à chaque résolution).
- **BH-Q2-0** (contrôle Hawking) : |κ·4M − 1| ≤ 0,02 pour les 3 amplitudes supercritiques, aux deux N.
- **BH-Q2-1** (contrôle Choptuik) : γ (9 masses, δ ∈ [1e−3 ; 1e−1]) ∈ [0,33 ; 0,42] à N = 30000.
- **BH-Q2-2** (universalité de la loi d'énergie) : pente s de ln E contre ln δ (δ ≤ 1e−2, 9 points) :
  |s(N = 30000) − s_BH-Q1(N = 9000)| ≤ 0,05 et |s(30000) − s(15000)| ≤ 0,03.
- Rapporté : s comparé à −γ ; structure fine.
Lecture fixée : BH-Q2-0 et -1 tenus ⇒ le second code est validé (il reproduit Hawking et Choptuik) ; BH-Q2-2 tenu ⇒
la loi E(δ) est universelle (indépendante de la jauge, du code et de la famille de données) : c'est une propriété de la
solution critique.

## BH-Q3. L'exposant de l'énergie quantique près du seuil — pré-enregistré le 2026-12-01 09:04, avant tout run
Après BH-Q1 (tenu : s = −0,443 sur δ ∈ [1e−4 ; 1e−2], 1,5 période d'écho, prédit −γ = −0,374) et BH-Q2 N = 15000
(−0,442). Question : l'exposant asymptotique est-il −γ (H1 : l'argument dimensionnel E ~ ħ/L_min) ou un exposant
propre (H2) ? Code nul (`experiments/bh_q2.py`, N = 15000, p* de N = 15000 : encadrement relatif 4e−9), δ = logspace(−3,
−7, 17) (4 décades, ≈ 2 périodes Δ/(2γ) attendues), réunies aux 13 points de BH-Q2 N = 15000 sur [1e−4 ; 1e−1].
Ajustement sur δ ∈ [1e−7 ; 1e−3] : ln E = a + s ln δ + A sin(2π ln δ / P + φ).
- **BH-Q3-1** : décision — H1 si |s + 0,374| ≤ 0,02 ; H2 si |s + 0,374| > 0,04 (exposant distinct de −γ) ; entre les
  deux : non tranché.
- **BH-Q3-2** : période P : |P − Δ/(2γ)| ≤ 0,5 avec Δ = 3,445, γ = 0,374 (P = 4,61) — structure fine en échos.
- Contrôle : à δ = 1e−3 et 1e−4, E de BH-Q3 = E de BH-Q2 (même code, même N) à 1e−6 près (déterminisme).
Lecture fixée : H2 avec BH-Q3-2 tenu ⇒ « exposant quantique nouveau de l'effondrement critique » (à confronter à N = 30000
avant toute annonce) ; H1 ⇒ l'énergie quantique suit l'échelle de longueur classique de Garfinkle–Duncan.

