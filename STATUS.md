# Nova2 — préparation du minage NOVA (nanobodies, Bittensor SN68)

**État au 2026-12-08.** Pipeline de test hors-ligne prêt à reconstruire ; aucune inscription, aucun wallet, aucun coût. Ce dépôt suit l'avancement.

## Où nous en sommes

- **Objectif** : miner la compétition nanobodies sur NOVA. On teste des stratégies hors-ligne (miroir fidèle du validateur) et on ne s'inscrit qu'une fois un miner compétitif en main.
- **2026-12-08** : dépôt passé en public par Romain, jeton d'accès mis à jour avec le droit d'écriture sur Nova2, et contenu publicé sur `main` (STATUS, pipeline, ledger 0001-0010, référence cAbLys3@). La branche GitHub part du contenu actuel ; l'historique git complete reste sur la machine de travail.
- **Ce qui tient** : le ledger d'expériences 0001-0008 (baseline, sweep epochs 0-999, trois runs de boucle stratégique seeds 0/1/42), la vérité repo `metanova-labs/nova` @ `888e7e4` re-confirmée le 2026-12-07, et les licences clarifiées (miroir de comportement uniquement, jamais de copie de code NOVA ; IgFold écarté, substitut BSD).
- **Ce qui est perdu** : la machine de travail a été effacée trois fois. `runner.py`, `strategies.py`, `test_checks.py`, `sample_input.txt` et l'artifact du sweep epochs sont à reconstruire. Le plan d'exécution complet est publié (page « NOVA sweep: état après la 3e panne, rebuild prêt ») : plus rien à dériver, tout est spécifié.

## Contenu du dépôt

| Chemin | Quoi |
| --- | --- |
| `pipeline/checks.py` | Miroir hors-ligne des 10 checks du validateur (ordre identique), survivant de la 3e panne (commit 144f693). |
| `pipeline/thresholds.py` | Tous les seuils, épinglés ligne par ligne sur `config.yaml` @ `888e7e4`. |
| `reference/cablys3_pdb_sequences.fasta` | Séquences PDB cAbLys3 (1JTO, 1JTP, 1JTT, 1MEL, 1XFP chaîne A), vérifiées RCSB le 2026-12-07 ; 1ZMY exclu (cAbBCII-10). |
| `ledger/experiment-ledger.csv` | Ledger 0001-0010 : chique run scoré avec seeds, checks, score, décision. |
| `ledger/README.md` | Schéma du ledger et règle d'append-only. |

## Résultats déjà acquis (ledger)

- Sweep epochs seeds 0-999 : catégories V quasi uniformes, les trois gènes IGHV3 chauds couvrent 75,5 % des epochs, CDR3 5-23 tous entre 4,2 et 6,5 %.
- Boucle stratégique seeds 0/1/42 : taux clean 0,06 pour le bras rescue+panneau CDR3 ; le meilleur bras est le panneau CDR3 seul ou combiné (2/36 candidats), baseline et rescue seuls ne passent pas.
- Seed de preuve clean-pass identifié : seed 10 (premier CDR3 autorisé 18).

## Prochaines étapes

1. Reconstruire les 4 fichiers manquants depuis la spec publiée, suite de tests 46/46 au vert.
2. Preuves seeds 12345 / 7 / 10, puis sweep cinq seeds (dix JSON).
3. Commit ici + snapshot Archie immédiat après chaque passe.
4. Quand le miner est compétitif : création du wallet frais et inscription (étape bloquante volontaire, validée par Romain).
