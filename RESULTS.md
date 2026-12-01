# Verdicts (extract of RESULTS.md, in French) — each criterion as pre-registered

## J0-12 — exposant critique de Choptuik (PLAN_STATUS § J0-12, 15:37) — clos 2026-11-30 17:42
Source `runs/p12/j0_N{3000,6000,9000}.json` (kernel a10-p12-j0, kaggle-account-6). p* = 0,021116 (identique aux trois
résolutions). γ = 0,4023 (N = 3000, 7 masses ajustées), 0,3982 (6000, 10), **0,3819 (9000, 12)**.
**Tenu** : γ(9000) ∈ [0,33 ; 0,42] et |γ(9000) − γ(6000)| = 0,016 ≤ 0,03. Valeur de la littérature 0,374 : écart 2 %,
tendance vers elle quand la résolution augmente. L'outil (contrainte hamiltonienne exacte à chaque évaluation) est validé.

## BH-Q1 — rayonnement quantique d'un effondrement de Choptuik sous-critique (PLAN_STATUS § BH-Q1) — clos 2026-12-01 08:39
Source `runs/bh/q1_N{6000,9000}_i*.json` (kernels a10-bh-q1-n6000, a10-bh-q1-n9000). Énergie quantique émise à
l'infini (onde s, 2D, champ test) contre δ = (p* − p)/p*, 13 valeurs de 1e−1 à 1e−4 ; aucun trou noir (max 2m/r ≤ 0,514).

| δ | 1e−1 | 1e−2 | 1e−3 | 1e−4 |
| --- | --- | --- | --- | --- |
| E (N = 9000) | 3,556e−3 | 2,174e−2 | 5,929e−2 | 1,588e−1 |
| E (N = 6000) | 3,555e−3 | 2,174e−2 | 5,912e−2 | 1,592e−1 |

- **BH-Q1-0 tenu** : E(plat) = 1,4e−14 ; pente en champ faible 4,047 ∈ [3,9 ; 4,2].
- **BH-Q1-1 tenu** : pente s = −0,4432 sur δ ≤ 1e−2 (N = 9000), dans [−0,45 ; −0,30] — **près du bord** : le centre
  prédit était −γ = −0,374 ; écart de 18 %.
- **BH-Q1-2 tenu** : |s(9000) − s(6000)| = 0,0002.
- **Lecture fixée : tenue** — l'énergie quantique émise par un effondrement de Choptuik qui ne forme pas de trou noir
  diverge en loi de puissance à l'approche du seuil, E ∝ δ^{−0,44}, convergée en résolution.
- Observations (après coup) : (i) pentes locales oscillantes −0,40 / −0,50 / −0,32 (structure fine, période ≈ 3 en ln δ
  sur 1,5 période seulement ; Δ/(2γ) = 4,6 attendu pour la masse — à établir) ; (ii) la pente moyenne (−0,443) est plus
  raide que −γ : l'argument dimensionnel E ~ ħ/L_min ne fixe pas l'exposant à mieux que ces 18 % — un effet de décalage
  spectral cumulé d'écho en écho (max |ln u'| croît de ≈ 0,25 par unité de ln(1/δ)) est une piste ; (iii) le second code
  (BH-Q2, autre jauge, autre famille) donne −0,4416 à N = 15000 avec la même suite de pentes locales.

## BH-Q3 — exposant de l'énergie quantique près du seuil (PLAN_STATUS § BH-Q3) — clos 2026-12-01 09:32
Source `runs/bh/q2_q3_N15000_i*.json` (kernel a10-bh-q3). Code nul, N = 15000, δ de 1e−3 à 1e−7 (17 points).
Contrôle de déterminisme : E(1e−3) et E(1e−4) identiques à BH-Q2 au dernier chiffre.

| δ | 1e−3 | 1e−4 | 1e−5 | 1e−6 | 1e−7 |
| --- | --- | --- | --- | --- | --- |
| E | 0,02951 | 0,07880 | 0,1633 | 0,4236 | 0,8925 |

Ajustement ln E = a + s ln δ + A sin(2π ln δ/P + φ) : **s = −0,3672 ± 0,0005**, **P = 4,536 ± 0,029**, A = 0,083,
résidu rms 4,8e−3. Pentes locales : −0,50 → −0,26 → −0,47 → −0,27 → −0,43 (deux périodes complètes).
- **BH-Q3-1 : H1** — |s + 0,374| = 0,007 ≤ 0,02 : l'exposant asymptotique est **−γ**.
- **BH-Q3-2 tenu** : P = 4,54 contre Δ/(2γ) = 4,61 (écart 0,07 ≤ 0,5) : structure fine en échos de la solution critique.
- **Lecture fixée** : l'énergie quantique émise par un effondrement de Choptuik sous-critique suit l'échelle de longueur
  classique : **E ∝ δ^{−γ} × (fonction périodique de ln δ, période Δ/(2γ))**, amplitude ±8 %. Le −0,443 de BH-Q1/BH-Q2
  était un biais de moyenne sur 1,5 période d'oscillation (risque relevé dès BH-Q1). L'hypothèse H2 (exposant nouveau)
  est **réfutée**.
- Conséquence : avec M ∝ δ'^γ du côté supercritique, E_quantique · M_classique tend vers une fonction périodique de
  ln δ : l'énergie quantique émise vaut ħ/L_min à un facteur périodique près ; l'approche semi-classique cède quand
  L_min ~ l_P, i.e. δ ~ (l_P/L₀)^{1/γ}. γ mesuré ici par l'énergie quantique (0,367) et par les masses du même code
  (0,380) concordent avec la littérature (0,374).

## BH-Q2 — second code indépendant (coordonnées nulles) (PLAN_STATUS § BH-Q2) — 2026-12-01 13:00 — **BH-Q2-1 TENU ; BH-Q2-2 TENU ; BH-Q2-0 tenu à N = 15000, N = 30000 en cours**
Sources `runs/bh/q2_verdict_N30000.json`, `runs/bh/q2_sous_N{15000,30000}_i*.json`, `runs/bh/q2_sur_hawking_N15000.json`
(kernels a10-bh-q2-n15000, a10-bh-q2-n30000, a10-bh-q2-hk15000 ; a10-bh-q2-hk30000 poussé 12:58).
- **BH-Q2-1 (Choptuik) tenu** : γ = 0,3799 à N = 30000 (9 masses δ ∈ [1e−3 ; 1e−1], relevées dans `logs/cmd3.log` : la
  phase « sur » a planté **après** les masses, sur l'ajustement de Hawking — cas prévu par l'addendum 08:22) ;
  critère [0,33 ; 0,42] ; valeur de la littérature 0,374.
- **BH-Q2-2 (universalité) tenu** : s(30000) = −0,44160 ; s(15000) = −0,44159 (écart 7e−6 ≤ 0,03) ; s_BH-Q1(9000) =
  −0,4432 (écart 0,0016 ≤ 0,05). Énergies N = 15000 / 30000 : écart relatif ≤ 6,4e−5 sur les 13 δ (nombre de rayons
  doublé : calculs distincts).
- **BH-Q2-0 (Hawking)** : N = 15000 : κ·4M = 1,00015 / 1,00067 / 1,00000 (M = 1,25 / 1,99 / 4,23) ⇒ tenu. N = 30000 :
  relance « Hawking seul » en cours (code corrigé, critère inchangé).
- **Lecture fixée (partielle)** : BH-Q2-2 tenu ⇒ la loi E ∝ δ^{−0,442} est **indépendante de la jauge, du code et de la
  famille de données** : c'est une propriété de la solution critique. Validation complète du second code à confirmer
  par BH-Q2-0 à N = 30000. Avec BH-Q3 : l'exposant est −γ asymptotiquement, modulé par les échos (période Δ/2γ) ; −0,442
  est la pente moyenne sur [1e−4 ; 1e−2].

## BH-Q2-0 à N = 30000 (complète BH-Q2, 13:00) — 2026-12-01 13:20 — **TENU ⇒ BH-Q2 entièrement tenu**
Source `runs/bh/q2_sur_hawking_N30000.json` (kernel a10-bh-q2-hk30000, Hawking seul, 971 s). κ·4M = 0,99994 / 1,00075 /
0,99994 (M = 1,25 / 1,99 / 4,23 ; ≤ 0,02). Avec N = 15000 (1,00015 / 1,00067 / 1,00000) : BH-Q2-0 tenu aux deux N.
**Lecture fixée, complète** : le second code est validé (Hawking et Choptuik) et la loi E ∝ δ^{−0,442} est universelle
(indépendante de la jauge, du code et de la famille de données).

