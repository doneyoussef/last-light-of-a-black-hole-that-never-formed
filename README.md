# The last light of a black hole that never formed: quantum radiation from near-critical gravitational collapse carries the echoes of the Choptuik solution

Code and data for the preprint by Youssef Mouhtada (independent researcher), https://doi.org/10.5281/zenodo.24721491

## Contents
- `sims/`, `models/`, `experiments/` — simulation codes and the scripts of every test in the paper.
- `sims/null_coords.py` is the null-coordinate code called `sims/nul.py` in the pre-registrations (renamed because `nul` is a reserved file name on Windows).
- `runs/` — the logged outputs (JSON) from which every number of the paper is read.
- `PREREGISTRATIONS.md` — the dated plans, written before each run (French).
- `RESULTS.md` — the verdicts, criterion by criterion, including failures (French).
- `paper/` — LaTeX sources (English `paper.tex`, French `papier_fr.tex`), PDFs and the figure script.

## Running
Python 3.11+ with `pip install -r requirements.txt`. Examples (from this folder):
```
python experiments/p12_j0.py --N 9000                         # code 1 : exposant de Choptuik
python experiments/bh_q1.py --N 9000 --phase sous             # code 1 : énergie quantique sous le seuil
python experiments/bh_q2.py --phase pstar --N 15000           # code 2 (coordonnées nulles) : seuil p*
python experiments/bh_q2.py --phase sous --N 15000            # code 2 : énergie quantique
python experiments/bh_q2.py --phase sur --hawking_seul --N 15000   # code 2 : contrôle de Hawking
python paper/p12/figures.py [--fr]
```
The original runs were executed on cloud CPU sessions; the largest take one to a few hours.

## Statement on the use of LLMs
The theory and research direction are the author's. The code was written by LLMs (Claude) under the author's direction; experiments, pre-registrations and analyses were carried out in collaboration.

## License
Code: MIT. Text and data: CC BY 4.0.
