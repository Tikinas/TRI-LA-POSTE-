# Guide de révision et complétion du rapport TER

> Niveau : Master 1 Optimisation / Recherche Opérationnelle  
> Durée projet : 3 mois  
> Sujet : Optimisation du tri postal à deux passes (La Poste France)

---

## 1. CE QUI DOIT ÊTRE AMÉLIORÉ DANS L'EXISTANT

### 1.1 Introduction

**Problème actuel :** L'introduction présente le contexte général mais ne pose pas clairement la question de recherche.

**À corriger :**
- Formuler explicitement la question centrale : *"Peut-on minimiser le déséquilibre de charge des bacs de tri en réorganisant l'ordre d'affectation des courriers aux positions virtuelles ?"*
- Mentionner dès l'introduction que le problème est NP-difficile (réduction depuis 3-Partition, Garey & Johnson 1979) pour justifier l'approche par solveur exact avec limite de temps
- Préciser la métrique d'évaluation : la **MAD** (Mean Absolute Deviation) dès le début

---

### 1.2 Description du problème (Section machine / physique)

**Problème actuel :** La description du fonctionnement physique de la machine manque probablement de clarté sur le lien entre les deux passes.

**À corriger :**
- Insister sur le fait que la **passe 1** est la seule étape modifiable (c'est là qu'on optimise l'affectation aux positions virtuelles k')
- Clarifier que la **réinjection séquentielle** est automatique et déterministe : les bacs sont vidés dans l'ordre (1, 2, ..., O) cycle par cycle
- Clarifier que la **passe 2** est entièrement déterminée par le choix fait en passe 1 via le mapping modulo : `bac_final(k') = ((k'-1) mod |O|) + 1`
- Ajouter un **schéma** du flux : Tournées → Positions virtuelles → Réinjection → Bacs finaux

---

### 1.3 Modèle mathématique

**Problème actuel :** Le modèle de référence (petites tournées, |M(r)| ≤ |O|) et le modèle déroulé (multi-cycles) sont peut-être présentés sans bien justifier pourquoi le second est nécessaire.

**À corriger :**
- Bien distinguer les **deux modèles** :
  - Modèle de base (Section 3 du rapport) : k ∈ O directement, valide uniquement si |M(r)| ≤ |O|
  - Modèle déroulé (Section 4, contribution principale) : K_max positions virtuelles, mapping modulo
- Justifier **K_max = opt_sessions × |O|** : c'est la capacité physique réelle de la machine (opt_sessions cycles × |O| bacs), pas O²
- Vérifier que la **contrainte de charge** (formule 6/12 dans le rapport) est correctement écrite avec la sommation sur les cycles :

```
L[k] = Σ_{r,j,l} v[r][j] · x[r,j, k + |O|·(l-1)]    ∀k ∈ O
```

- Vérifier que la contrainte d'**ordre strict** est bien : `pos(j) + 1 ≤ pos(j+1)` et non `pos(j) ≤ pos(j+1)`

---

### 1.4 Fenêtrage (windowing)

**Problème actuel :** Le fenêtrage est souvent présenté comme une technique ad hoc sans justification rigoureuse.

**À améliorer :**
- Justifier le fenêtrage mathématiquement : P(r) est la **borne supérieure naturelle** sur les positions nécessaires pour la tournée r
- Présenter les deux approches testées :
  - **Fenêtrage minimal** (v3) : `P(r) = ⌈|M(r)|/|O|⌉ × |O|` — le minimum théorique
  - **Fenêtrage dynamique ratio³** (v5) : bonus proportionnel à `(|M(r)|/m_max)³` — compromis espace/qualité
- Montrer l'impact en nombre de variables actives (ex : 2128 actives sur 4380 totales pour l'instance O20)

---

## 2. CE QUI DOIT ÊTRE AJOUTÉ

### 2.1 Section : Implémentation (si absente)

Ajouter une section courte sur l'implémentation :

```
- Langage : Julia 1.x
- Librairie de modélisation : JuMP
- Solveur : Gurobi 13.0 (licence académique)
- Environnement : Ubuntu 24.04 (WSL2), Intel Core i7-11370H 3.3GHz, 8 threads
```

Mentionner les choix techniques importants :
- Pourquoi JuMP + Gurobi : interface de modélisation propre, solveur MIP état de l'art
- La fixation des variables hors fenêtre via `fix(x[r,j,k], 0.0; force=true)` pour réduire le modèle avant résolution
- `set_time_limit_sec(model, 300.0)` et `MIPGap = 1e-4`

---

### 2.2 Section : Instances de test

Ajouter un tableau descriptif des instances :

| Instance | \|O\| | R | Capacité | opt_sessions | K_max | m_max |
|---|---|---|---|---|---|---|
| Chunk O20 R20 | 20 | 20 | 95 | 1 | 20 | 14 |
| Chunk O40 R40 | 40 | 40 | 205 | 1 | 40 | ~31 |
| Chunk O40 R100 | 40 | 100 | 95 | 5 | 200 | ~40 |
| Contained O20 R40 | 20 | 40 | 75 | 2 | 40 | ~20 |
| Contained O80 R80 | 80 | 80 | 300 | 1 | 80 | ~80 |
| Contained O40 R40 | 40 | 40 | 150 | 1 | 40 | ~40 |
| Skewed O40 R80 | 40 | 80 | 120 | 2 | 80 | ~40 |
| Skewed O40 R100 | 40 | 100 | 60 | 5 | 200 | ~40 |
| Skewed O40 R200 | 40 | 200 | 120 | 5 | 200 | ~40 |

Expliquer les 3 familles :
- **Compacte (Chunk)** : tournées courtes, distribution homogène
- **Contained** : tournées couvrant entièrement les bacs
- **Skewed** : distribution asymétrique avec quelques très grosses valeurs

---

### 2.3 Section : Résultats expérimentaux ← LA PLUS IMPORTANTE

#### Tableau principal à inclure

| Instance | MAD naïve | MAD optimisée | Amélioration | Statut | Temps |
|---|---|---|---|---|---|
| Chunk O20 R20 | 73.4 | **0.0** | **100%** | Optimal | < 1s |
| Chunk O40 R40 | 159.6 | **0.1** | 99.9% | T. limite | 300s |
| Chunk O40 R100 | 360.0 | **0.05** | ~100% | T. limite | 300s |
| Contained O20 R40 | 121.7 | **0.0** | **100%** | Optimal | < 1s |
| Contained O80 R80 | 277.3 | 84.18 | 69.6% | T. limite | 300s |
| Contained O40 R40 | 130.4 | **0.0** | **100%** | Optimal | < 1s |
| Skewed O40 R80 | 215.15 | **0.0** | **100%** | Optimal | < 1s |
| Skewed O40 R100 | 260.45 | **0.0** | **100%** | Optimal | < 1s |
| Skewed O40 R200 | 517.5 | **0.0** | **100%** | Optimal | < 1s |

#### Commentaires à écrire pour chaque groupe de résultats

**Groupe 1 — Instances résolues à l'optimal (MAD = 0) :**
> *6 instances sur 9 sont résolues à l'optimalité prouvée avec MAD = 0, ce qui signifie un équilibre parfait entre tous les bacs physiques. Ces instances (O ≤ 40) sont résolues en moins d'une seconde par Gurobi, confirmant l'efficacité du modèle et du fenêtrage pour des tailles raisonnables. L'amélioration par rapport à la référence naïve atteint 100%, démontrant l'intérêt de l'optimisation.*

**Groupe 2 — Instances quasi-optimales (MAD < 0.1, limite de temps) :**
> *Deux instances atteignent la limite de 300 secondes avec une MAD quasi-nulle (0.05 et 0.1). La solution trouvée est donc pratiquement optimale, mais Gurobi ne peut pas en certifier l'optimalité. Ceci s'explique par une propriété structurelle du problème : la borne duale LP reste à 0 tout au long de la résolution (la relaxation continue du problème admet une solution triviale de valeur 0). Le gap apparent est donc toujours 100% même si la solution entière trouvée est de très bonne qualité.*

**Groupe 3 — Instance difficile (O = 80, 69.6% d'amélioration) :**
> *L'instance Contained O80_R80 est la plus difficile du benchmark. Avec 80 bacs physiques et K_max = 80 positions virtuelles, l'espace de recherche est significativement plus grand. Gurobi atteint une amélioration de 69.6% en 300 secondes (MAD passant de 277.3 à 84.18), ce qui représente déjà un gain substantiel. Une limite de temps plus élevée (600s–1000s) permettrait probablement d'atteindre MAD ≈ 0.*

#### Observations générales à inclure

1. **Faiblesse de la borne LP** : le problème est structurellement difficile pour les solveurs branch-and-bound car la relaxation continue admet toujours la valeur 0 (la borne duale ne progresse pas). C'est une caractéristique connue des problèmes de type bin-packing/3-Partition.

2. **Passage à l'échelle** : les résultats montrent que le modèle passe bien à l'échelle jusqu'à R = 200 tournées (instance Skewed O40 R200, résolue à l'optimal). La limite apparaît pour les grandes valeurs de |O| (O = 80).

3. **Qualité du fenêtrage** : la réduction du nombre de variables actives (de l'ordre de 40–60% selon les instances) est essentielle pour la résolution. Sans fenêtrage, les instances de taille moyenne seraient insolubles dans le temps imparti.

---

### 2.4 Section : Limites et perspectives

**Limites à mentionner :**
- La borne LP = 0 rend impossible la certification d'optimalité pour les grandes instances dans un temps raisonnable
- Le modèle suppose que les poids v[r][j] sont connus à l'avance (pas de variabilité stochastique)
- Le fenêtrage ratio³ est heuristique : il n'y a pas de garantie théorique sur la qualité de la borne choisie

**Perspectives à proposer :**
- **Coupes valides** : ajouter des inégalités de type bin-packing pour améliorer la borne duale
- **Méthodes de décomposition** : décomposer par tournée (Lagrangien) pour les très grandes instances
- **Extension stochastique** : considérer des poids incertains (volumes de courrier variables selon le jour)
- **Comparaison avec une heuristique** : implémenter un algorithme glouton ou de recherche locale comme borne de comparaison supplémentaire

---

## 3. STRUCTURE RECOMMANDÉE DU RAPPORT FINAL

```
1. Introduction
   1.1 Contexte industriel (La Poste, centre de tri)
   1.2 Problématique et objectifs
   1.3 Plan du rapport

2. Description du problème
   2.1 Machine de tri à deux passes (schéma)
   2.2 Paramètres et variables
   2.3 Complexité (NP-difficulté, lien avec 3-Partition)

3. Modèle mathématique
   3.1 Modèle de base (|M(r)| ≤ |O|)
   3.2 Modèle déroulé multi-cycles (contribution principale)
   3.3 Fenêtrage et réduction du modèle
   3.4 Propriétés du modèle (borne LP, structure)

4. Implémentation
   4.1 Architecture logicielle (Julia / JuMP / Gurobi)
   4.2 Lecture des instances
   4.3 Paramètres du solveur

5. Expériences et résultats   ← À COMPLÉTER
   5.1 Instances de test
   5.2 Référence naïve
   5.3 Tableau des résultats
   5.4 Analyse par famille d'instances
   5.5 Discussion sur la difficulté algorithmique

6. Conclusion et perspectives
```

---

## 4. CONSEILS DE RÉDACTION POUR M1

- **Chaque formule** doit être suivie d'une phrase expliquant ce qu'elle signifie physiquement
- **Chaque paramètre** introduit (O, R, K_max, etc.) doit être défini dans un tableau de notations
- **Les résultats numériques** seuls ne suffisent pas : il faut les commenter et expliquer les écarts
- **La conclusion** doit répondre à la question posée en introduction et être honnête sur les limites
- **Longueur cible** pour un TER M1 de 3 mois : 25–40 pages hors annexes
