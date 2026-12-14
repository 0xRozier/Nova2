# Nova2 — préparation du minage NOVA (nanobodies, Bittensor SN68)

**État au 2026-12-14.** Pipeline de test hors-ligne reconstruit, suite 46/46 au vert ; aucune inscription, aucun wallet, aucun coût. Ce dépôt suit l'avancement.

## Où nous en sommes

- **Objectif** : miner la compétition nanobodies sur NOVA. On teste des stratégies hors-ligne (miroir fidèle du validateur) et on ne s'inscrit qu'une fois un miner compétitif en main.
- **2026-12-08** : dépôt passé en public par Romain, jeton d'accès mis à jour avec le droit d'écriture sur Nova2, et contenu publié sur `main` (STATUS, pipeline survivant, ledger 0001-0011, référence cAbLys3).
- **2026-12-14** : après le 3e effacement de la machine de travail, les 4 fichiers perdus (`runner.py`, `strategies.py`, `test_checks.py`, `sample_input.txt`) ont été reconstruits depuis la spec publiée et la suite repasse 46/46 ; `checks.py` et `thresholds.py` retrouvent leurs versions complètes d'avant la panne. Les commits locaux de la veille (branche `rebuild-pass-2`) étant perdus avec la machine, la mise à jour repart de `main` (`b7eb881`) via une branche du même nom, puis fusion.
- **Ce qui tient** : le ledger 0001-0013 (baseline, sweep epochs 0-999, boucle stratégique seeds 0/1/42, renaissance du pipeline), la vérité repo `metanova-labs/nova` @ `888e7e4` re-confirmée le 2026-12-07, et les licences clarifiées (miroir de comportement uniquement, jamais de copie de code NOVA ; IgFold écarté, substitut BSD).

## Contenu du dépôt

| Chemin | Quoi |
| --- | --- |
| `pipeline/checks.py` | Miroir hors-ligne des 10 checks du validateur (ordre identique), version complète (14 849 o). |
| `pipeline/thresholds.py` | Tous les seuils, épinglés ligne par ligne sur `config.yaml` @ `888e7e4` (2 612 o). |
| `pipeline/runner.py` | Lanceur d'un epoch : seed → gène V et CDR3 → candidats des stratégies → score par les checks. |
| `pipeline/strategies.py` | Les 4 bras : baseline, rescue H49→Q, panneau CDR3, rescue+panneau. |
| `pipeline/test_checks.py` | Suite de 46 tests (checks validateur, stratégies, seuils). |
| `pipeline/sample_input.txt` | Exemple d'entrée pour `runner.py`. |
| `reference/cablys3_pdb_sequences.fasta` | Séquences PDB cAbLys3 (1JTO, 1JTP, 1JTT, 1MEL, 1XFP chaîne A), vérifiées RCSB le 2026-12-07 ; 1ZMY exclu (cAbBCII-10). |
| `ledger/experiment-ledger.csv` | Ledger 0001-0018 : chaque run scoré avec seeds, checks, score, décision. |
| `ledger/README.md` | Schéma du ledger et règle d'append-only. |

## Résultats déjà acquis (ledger)

- Sweep epochs seeds 0-999 : catégories V quasi uniformes, les trois gènes IGHV3 chauds couvrent 75,5 % des epochs, CDR3 5-23 tous entre 4,2 et 6,5 %.
- Boucle stratégique seeds 0/1/42 : taux clean 0,06 pour le bras rescue+panneau CDR3 ; le meilleur bras est le panneau CDR3 seul ou combiné (2/36 candidats), baseline et rescue seuls ne passent pas.
- Seed de preuve clean-pass identifié : seed 10 (premier CDR3 autorisé 18).

## Résultats au 2026-12-14 (preuves runner)

- Run1 tirage 12345 : epoch IGHV3-64/CDR3 5 ; seq1 (148 aa) PASS* (5 PASS, 10 SKIP hors-ligne), seq2 (149 aa) FAIL alphabet (résidu B) ; exit 1 conforme au contrat.
- Preuves tirages 7 et 10 : mêmes commande et convention ; epochs confirmés IGHV3-74/CDR3 9 et IGHV3-23/CDR3 18 ; seq1 PASS*, seq2 FAIL alphabet ; exit 1 partout. Preuves JSON dans `runs/` (empreintes sha256 conservées dans le snapshot Archie, non publiées).
- Ledger 0014-0016 ajoutés (append-only) ; `pipeline/` non modifié (code figé pour la preuve).

## Prochaines étapes

1. Sweep cinq seeds (dix JSON) ; les preuves tirages 12345 / 7 / 10 sont faites (ledger 0014-0016).
2. Reconstruire l'artifact `epoch_sweep.json` (seeds 0-999).
3. Commit ici + snapshot Archie immédiat après chaque passe.
4. Quand le miner est compétitif : création du wallet frais et inscription (étape bloquante volontaire, validée par Romain).
