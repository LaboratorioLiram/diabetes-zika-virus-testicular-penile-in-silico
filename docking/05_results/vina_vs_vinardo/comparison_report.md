# Vina vs Vinardo - comparative tables (produced by 09_compare_vina_vinardo.py)

Same receptors, ligands (after the protonation fix), boxes, exhaustiveness 16, 9 modes and seeds 260805/191002/420042; Vina v1.2.7 binary with `--scoring vina` or `--scoring vinardo`.
**Absolute affinities of the two functions are on different scales and are not comparable (no differences or tests on kcal/mol values are made); only ranks and heavy-atom RMSD to the crystal pose are compared.**

## 1. Summary

| Group | Metric | Vina | Vinardo | Note |
|---|---|---|---|---|
| Redocking (6 targets) | top-1 pose <= 2 A, seed-mean RMSD (n/6) | 2/6 | 3/6 | criterion of the manuscript |
| Redocking (6 targets) | top-1 pose <= 2 A, per seed run (n/18) | 6/18 | 11/18 |  |
| Redocking (6 targets) | pose <= 2 A among the 9 modes, seed-mean (n/6) | 5/6 | 4/6 |  |
| Redocking (6 targets) | pose <= 2 A among the 9 modes, per seed run (n/18) | 15/18 | 13/18 |  |
| Redocking (6 targets) | mean top-1 RMSD (A) | 3.17 | 2.58 |  |
| Redocking (6 targets) | median top-1 RMSD (A) | 3.26 | 1.79 |  |
| Redocking (6 targets) | mean best-of-9 RMSD (A) | 1.30 | 1.64 |  |
| Redocking (6 targets) | median best-of-9 RMSD (A) | 1.24 | 1.09 |  |
| Redocking, threshold sweep | top-1 <= 1.5 A, seed-mean (n/6) | 2/6 | 3/6 |  |
| Redocking, threshold sweep | top-1 <= 2.0 A, seed-mean (n/6) | 2/6 | 3/6 |  |
| Redocking, threshold sweep | top-1 <= 2.5 A, seed-mean (n/6) | 2/6 | 3/6 |  |
| Redocking, threshold sweep | top-1 <= 3.0 A, seed-mean (n/6) | 2/6 | 4/6 |  |
| Redocking, threshold sweep | best-of-9 <= 1.5 A, seed-mean (n/6) | 4/6 | 4/6 |  |
| Redocking, threshold sweep | best-of-9 <= 2.0 A, seed-mean (n/6) | 5/6 | 4/6 |  |
| Redocking, threshold sweep | best-of-9 <= 2.5 A, seed-mean (n/6) | 6/6 | 5/6 |  |
| Redocking, threshold sweep | best-of-9 <= 3.0 A, seed-mean (n/6) | 6/6 | 5/6 |  |
| Redocking (6 targets) | mean rank of the first near-native pose (seed runs where one exists) | 2.00 | 1.77 |  |
| Redocking (6 targets) | mean score gap, first near-native vs top pose (own scale) | 0.12 | 0.10 | different scales; not comparable |
| Redocking (6 targets) | paired top-1 RMSD: targets with lower RMSD (Vina/Vinardo/p sign test) | 2 | 4 | exact sign p = 0.69 |
| Redocking (6 targets) | paired best-of-9 RMSD: targets with lower RMSD (Vina/Vinardo/p sign test) | 2 | 4 | exact sign p = 0.69 |
| Known-target recovery (12 compounds) | known target ranked 1st of 6, raw | 8/12 | 7/12 | binomial/permutation p = 0.0001 / 0.0013 |
| Known-target recovery (12 compounds) | known target ranked 1st of 6, size-corrected | 9/12 | 10/12 | p = 0.0000 / 0.0000 |
| Known-target recovery (12 compounds) | known target in top 2 of 6, raw | 9/12 | 11/12 |  |
| Known-target recovery (12 compounds) | known target in top 2 of 6, size-corrected | 10/12 | 11/12 |  |
| Known-target recovery (12 compounds) | mean rank of the known target, raw (1 = best, chance 3.5) | 1.83 | 1.58 |  |
| Known-target recovery (12 compounds) | mean rank of the known target, size-corrected | 1.67 | 1.50 |  |
| Known-target recovery (12 compounds) | top-1 raw, each single seed (3 runs) | 8/8/8 | 7/7/8 | seeds 260805/191002/420042 |
| Known-target recovery (12 compounds) | top-1 corrected, each single seed (3 runs) | 10/9/9 | 10/9/10 |  |
| Sildenafil | rank among 16 ligands at PDE5A1 (mean affinity) | 6/16 | 8/16 |  |
| Sildenafil | rank among 16 ligands at PDE5A1, each seed run | 6/7/6 | 8/8/8 |  |
| Sildenafil | rank among 16 ligands at PDE5A1, size-corrected | 4/16 | 4/16 |  |
| Sildenafil | rank of PDE5A1 among the 6 targets (raw / corrected) | 1 / 1 | 1 / 1 |  |
| Sildenafil | top 3 ligands at PDE5A1 | Abiraterone, Tadalafil, Progesterone | Abiraterone, Progesterone, Tadalafil |  |
| Sildenafil | mean affinity at PDE5A1 (kcal/mol, scale of each function) | -10.31 | -7.35 | NOT comparable between functions |
| Panel behaviour | pooled r, affinity vs ligand heavy atoms (scale-free) | -0.66 | -0.27 |  |
| Panel behaviour | seed SD of affinity, mean / max (kcal/mol, own scale) | 0.049 / 0.385 | 0.082 / 0.661 | own scales |
| Panel behaviour | mean affinity over the 96 cells (kcal/mol, own scale) | -7.90 | -5.70 | NOT comparable between functions |
| Post hoc: ligand ranking within target | mean AUC of the known ligands over 5 targets, raw (0.5 = chance) | 0.61 | 0.83 | exploratory, not in the original pipeline |
| Post hoc: ligand ranking within target | mean AUC of the known ligands over 5 targets, size-corrected | 0.85 | 0.88 | exploratory, not in the original pipeline |
| Agreement Vina vs Vinardo | Spearman rho over the 96 cells, raw / corrected | 0.84 | 0.90 | (columns: raw / corrected) |
| Agreement Vina vs Vinardo | mean per-target Spearman over the 16 ligands, raw / corrected | 0.78 | 0.89 | (columns: raw / corrected) |
| Agreement Vina vs Vinardo | mean per-ligand Spearman over the 6 targets, raw / corrected | 0.74 | 0.73 | (columns: raw / corrected) |

## 2. Redocking per target (RMSD in A; per-seed values in brackets)

| Target | Ref. ligand | Vina top-1 | Vinardo top-1 | Vina best-of-9 | Vinardo best-of-9 |
|---|---|---|---|---|---|
| PDE5A1 | VIA | 3.49 [3.50/3.50/3.47] | 0.97 [0.97/0.97/0.97] | 1.35 [1.34/1.44/1.27] | 0.97 [0.97/0.97/0.97] |
| eNOS | HAR | 6.15 [6.14/6.19/6.13] | 2.61 [1.07/1.03/5.74] | 1.12 [1.23/0.89/1.23] | 1.22 [1.07/1.03/1.55] |
| CYP11A1 | CLR | 0.69 [0.69/0.69/0.69] | 0.59 [0.59/0.59/0.58] | 0.69 [0.69/0.69/0.69] | 0.59 [0.59/0.59/0.58] |
| CYP17A1 | AER | 0.58 [0.59/0.58/0.58] | 0.47 [0.47/0.47/0.47] | 0.58 [0.59/0.58/0.58] | 0.47 [0.47/0.47/0.47] |
| NS2B-NS3pro | 7HS | 3.03 [2.39/3.79/2.91] | 4.11 [2.98/6.51/2.84] | 2.11 [2.14/2.21/1.97] | 2.08 [1.93/2.09/2.23] |
| NS5-MTase | SAM | 5.06 [4.99/5.20/5.00] | 6.76 [10.41/5.21/4.64] | 1.97 [1.16/3.40/1.36] | 4.51 [4.51/4.39/4.64] |

Paired over the six targets (Vina minus Vinardo): mean top-1 RMSD difference +0.58 A (bootstrap 95% CI -0.89 to +2.12); mean best-of-9 difference -0.34 A (CI -1.25 to +0.20). With six targets neither difference is distinguishable from zero.

## 3. Known-target recovery (12 compounds): rank of the known target among the 6 targets

| Compound | Known target | Vina raw | Vinardo raw | Vina corrected | Vinardo corrected |
|---|---|---|---|---|---|
| Sildenafil | PDE5A1 | 1 | 1 | 1 | 1 |
| Tadalafil | PDE5A1 | 1 | 1 | 2 | 1 |
| cGMP | PDE5A1 | 2 | 2 | 6 | 6 |
| L-Arginine | eNOS | 1 | 1 | 1 | 1 |
| NOHA | eNOS | 1 | 1 | 1 | 1 |
| L-NAME | eNOS | 1 | 1 | 1 | 1 |
| Cholesterol | CYP11A1 | 1 | 1 | 1 | 1 |
| Pregnenolone | CYP17A1 | 1 | 1 | 1 | 1 |
| Progesterone | CYP17A1 | 1 | 2 | 1 | 1 |
| Abiraterone | CYP17A1 | 3 | 2 | 1 | 1 |
| SAM | NS5-MTase | 4 | 2 | 1 | 1 |
| Sinefungin | NS5-MTase | 5 | 4 | 3 | 2 |

Discordant top-1 compounds, raw: only Vina ['Progesterone'], only Vinardo [] (exact sign p = 1.00); corrected: only Vina [], only Vinardo ['Tadalafil'] (p = 1.00).

## 4. Sildenafil at PDE5A1

| scoring | sildenafil_PDE5A1_mean_affinity | rank_in_PDE5A1_of_16 | rank_in_PDE5A1_by_seed | rank_in_PDE5A1_corrected_of_16 | tadalafil_rank_PDE5A1 | top3_ligands_PDE5A1 | sildenafil_target_rank_raw | sildenafil_target_rank_corrected | sildenafil_best_target_raw |
|---|---|---|---|---|---|---|---|---|---|
| Vina | -10.307 | 6 | 6/7/6 | 4 | 2 | Abiraterone, Tadalafil, Progesterone | 1 | 1 | PDE5A1 |
| Vinardo | -7.348 | 8 | 8/8/8 | 4 | 3 | Abiraterone, Progesterone, Tadalafil | 1 | 1 | PDE5A1 |

## 4b. Post hoc (exploratory): do the known ligands of a target outrank the known ligands of other targets at that target?

| Target | Scoring | Known ligands | Rank of each known ligand (raw, of 16) | AUC raw | AUC corrected |
|---|---|---|---|---|---|
| PDE5A1 | Vina | Sildenafil, Tadalafil, cGMP | Sildenafil:6, Tadalafil:2, cGMP:10 | 0.67 | 0.70 |
| PDE5A1 | Vinardo | Sildenafil, Tadalafil, cGMP | Sildenafil:8, Tadalafil:3, cGMP:10 | 0.63 | 0.78 |
| eNOS | Vina | L-Arginine, NOHA, L-NAME | L-Arginine:15, NOHA:14, L-NAME:8 | 0.15 | 0.89 |
| eNOS | Vinardo | L-Arginine, NOHA, L-NAME | L-Arginine:9, NOHA:4, L-NAME:1 | 0.81 | 0.89 |
| CYP11A1 | Vina | Cholesterol | Cholesterol:2 | 0.91 | 1.00 |
| CYP11A1 | Vinardo | Cholesterol | Cholesterol:1 | 1.00 | 1.00 |
| CYP17A1 | Vina | Pregnenolone, Progesterone, Abiraterone | Pregnenolone:3, Progesterone:2, Abiraterone:1 | 1.00 | 1.00 |
| CYP17A1 | Vinardo | Pregnenolone, Progesterone, Abiraterone | Pregnenolone:2, Progesterone:3, Abiraterone:1 | 1.00 | 1.00 |
| NS5-MTase | Vina | SAM, Sinefungin | SAM:9, Sinefungin:12 | 0.35 | 0.65 |
| NS5-MTase | Vinardo | SAM, Sinefungin | SAM:8, Sinefungin:5 | 0.70 | 0.75 |

NS2B-NS3pro has no known ligand in the panel. AUC 0.5 = chance, 1 = every known ligand better than every other-target compound.

## 5. Top-5 ligands per target (own scale; ranks only)

| Target | Scoring | Top 5 | Bottom 3 |
|---|---|---|---|
| PDE5A1 | Vina | Abiraterone, Tadalafil, Progesterone, Cholesterol, Pregnenolone | L-NAME, L-Arginine, Methylglyoxal |
| PDE5A1 | Vinardo | Abiraterone, Progesterone, Tadalafil, Testosterone, Cholesterol | L-Arginine, NOHA, Methylglyoxal |
| eNOS | Vina | Tadalafil, 20-Hydroxyecdysone, Quercetin, Sinefungin, cGMP | NOHA, L-Arginine, Methylglyoxal |
| eNOS | Vinardo | L-NAME, Cholesterol, Sinefungin, NOHA, Tadalafil | SAM, Sildenafil, Methylglyoxal |
| CYP11A1 | Vina | Abiraterone, Cholesterol, Testosterone, Pregnenolone, Progesterone | NOHA, L-Arginine, Methylglyoxal |
| CYP11A1 | Vinardo | Cholesterol, Abiraterone, Pregnenolone, Testosterone, Progesterone | L-Arginine, Methylglyoxal, Tadalafil |
| CYP17A1 | Vina | Abiraterone, Progesterone, Pregnenolone, Testosterone, Cholesterol | L-Arginine, Tadalafil, Methylglyoxal |
| CYP17A1 | Vinardo | Abiraterone, Pregnenolone, Progesterone, Cholesterol, Testosterone | Sildenafil, Methylglyoxal, Tadalafil |
| NS2B-NS3pro | Vina | Tadalafil, 20-Hydroxyecdysone, Abiraterone, Quercetin, Sildenafil | L-Arginine, NOHA, Methylglyoxal |
| NS2B-NS3pro | Vinardo | 20-Hydroxyecdysone, Abiraterone, Tadalafil, Quercetin, Testosterone | NOHA, L-Arginine, Methylglyoxal |
| NS5-MTase | Vina | Tadalafil, cGMP, Abiraterone, Pregnenolone, 20-Hydroxyecdysone | NOHA, L-Arginine, Methylglyoxal |
| NS5-MTase | Vinardo | Quercetin, Tadalafil, Abiraterone, cGMP, Sinefungin | NOHA, L-Arginine, Methylglyoxal |

## 6. Rank agreement between the two functions

| Level | Name | Spearman raw | Spearman corrected | Best ligand/target Vina | Best Vinardo |
|---|---|---|---|---|---|
| per target (16 ligands) | PDE5A1 | 0.96 | 0.94 | Abiraterone | Abiraterone |
| per target (16 ligands) | eNOS | 0.47 | 0.95 | Tadalafil | L-NAME |
| per target (16 ligands) | CYP11A1 | 0.92 | 0.96 | Abiraterone | Cholesterol |
| per target (16 ligands) | CYP17A1 | 0.87 | 0.74 | Abiraterone | Abiraterone |
| per target (16 ligands) | NS2B-NS3pro | 0.80 | 0.81 | Tadalafil | 20-Hydroxyecdysone |
| per target (16 ligands) | NS5-MTase | 0.69 | 0.92 | Tadalafil | Quercetin |
| per ligand (6 targets) | Sildenafil | 0.60 | 0.26 | PDE5A1 | PDE5A1 |
| per ligand (6 targets) | Tadalafil | 0.77 | 0.66 | PDE5A1 | PDE5A1 |
| per ligand (6 targets) | cGMP | 0.83 | 0.94 | CYP11A1 | CYP11A1 |
| per ligand (6 targets) | L-Arginine | 0.89 | 0.94 | eNOS | eNOS |
| per ligand (6 targets) | NOHA | 0.77 | 0.83 | eNOS | eNOS |
| per ligand (6 targets) | L-NAME | 0.77 | 1.00 | eNOS | eNOS |
| per ligand (6 targets) | Cholesterol | 1.00 | 0.94 | CYP11A1 | CYP11A1 |
| per ligand (6 targets) | Pregnenolone | 0.83 | 0.94 | CYP17A1 | CYP17A1 |
| per ligand (6 targets) | Progesterone | 0.71 | 0.94 | CYP17A1 | PDE5A1 |
| per ligand (6 targets) | Testosterone | 0.60 | 0.89 | CYP11A1 | PDE5A1 |
| per ligand (6 targets) | Abiraterone | 0.66 | 0.89 | CYP11A1 | PDE5A1 |
| per ligand (6 targets) | SAM | 0.49 | 0.83 | CYP11A1 | PDE5A1 |
| per ligand (6 targets) | Sinefungin | 0.71 | 0.66 | PDE5A1 | PDE5A1 |
| per ligand (6 targets) | 20-Hydroxyecdysone | 0.60 | 0.60 | CYP11A1 | CYP11A1 |
| per ligand (6 targets) | Quercetin | 0.71 | -0.37 | PDE5A1 | PDE5A1 |
| per ligand (6 targets) | Methylglyoxal | 0.94 | 0.77 | eNOS | eNOS |
| all 96 cells | all | 0.84 | 0.90 |  |  |

## 7. Reproducibility checks

Maximum absolute difference between the per-target seed-mean RMSDs of this full run and the earlier `benchmark_scoring.py` run (same command, same seeds): Vina 0.0005 A, Vinardo 0.0004 A.
