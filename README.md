# Optimisation du tri du courrier par programmation linéaire en nombres entiers

### Lissage de charge dans les systèmes de tri postal en deux passes (positions virtuelles et fenêtrage dynamique)

Projet de recherche en **Recherche Opérationnelle / Optimisation** portant sur le lissage de charge dans les systèmes automatisés de tri postal (**Tri Complet Distribution — TCD**) à La Poste via la **Programmation Linéaire en Nombres Entiers (PLNE / MILP)**, des **positions de tri virtuelles** et un **fenêtrage dynamique** de l'espace de recherche.

**Projet de recherche académique | Master 1 Informatique — Optimisation en Recherche Opérationnelle (ORO)**  
**Nantes Université (Faculté des Sciences et Techniques) · Laboratoire LS2N · 2025–2026**

**Auteurs :** Tikinas Abboud, Wissem Benaida, Massinissa Sokri  
**Encadrant :** Evgeny Gurevsky  
**Stack technique :** Julia (`1.10.3`) · JuMP (`1.23.5`) · Gurobi (`12.0.0`) · HiGHS · PLNE

---

## Points clés

| Indicateur | Valeur rapportée |
|---|---|
| Élimination maximale de variables (fenêtrage) | Jusqu'à **92,4 %** (`Contained O40-R400`) |
| Plus grande taille de modèle testée | **3 200 000** variables binaires initiales (réduites à **242 186** actives) |
| Réduction du déséquilibre (MAD) | **69,6 % à 100 %** selon les instances testées |
| Benchmark principal | **9 instances** réparties sur **3 familles** (`Chunk`, `Contained`, `Skewed`) |
| Solveur et budget | **Gurobi 12.0.0** via **JuMP 1.23.5**, limite **300 s**, $\text{MIPGap}$ cible de $10^{-4}$ |

---

## 1. Contexte industriel et scientifique

### Tri en deux passes et enjeu ergonomique
Dans les Plateformes Industrielles du Courrier (PIC) de La Poste, les machines de tri (notamment de type *MTIPF*) ne disposent pas d'espace de stockage intermédiaire (*buffer*) et fonctionnent en deux passes :
1. **Passe 1 (Éclatement) :** les plis entrants sont répartis dans des bacs physiques de sortie selon leur position dans la tournée de distribution.
2. **Réinjection séquentielle et Passe 2 (Séquençage) :** les bacs sont vidés puis réinjectés dans l'ordre croissant de leurs indices afin d'ordonner les plis par tournée pour la distribution.

L'affectation classique (*left-aligned*) surcharge systématiquement les premiers bacs tout en laissant les derniers quasiment vides, ce qui crée des charges inégales et imprévisibles lors de la manutention manuelle entre les passes et favorise les troubles musculo-squelettiques (**TMS**).

### Limite du modèle de référence
Les formulations PLNE de référence (s'appuyant notamment sur Braud, 2025 et Amann, 2023) supposent implicitement $|M(r)| \le |O|$ pour toute tournée $r$, ce qui peut rendre le modèle infaisable dès qu'une tournée comporte davantage de plis que de bacs physiques disponibles.

---

## 2. Contributions méthodologiques

### 2.1 Modèle déroulé avec positions virtuelles
Pour lever la contrainte $|M(r)| \le |O|$ et accroître la flexibilité de lissage (y compris sur des instances multi-sessions), l'espace d'affectation est étendu à $K_{\max}$ **positions virtuelles** $\mathcal{K} = \{1, \dots, K_{\max}\}$ :

$$K_{\max} = \left\lceil \frac{m_{\max}}{|O|} \right\rceil \cdot |O| + \text{marge}, \qquad m_{\max} = \max_{r \in R} |M(r)|$$

Chaque position virtuelle $k' \in \mathcal{K}$ est associée linéairement à un bac physique $k \in O$ via une projection modulo :

$$s(k') = ((k' - 1) \bmod |O|) + 1$$

Par exemple, avec $|O| = 4$ bacs physiques :

| Position virtuelle $k'$ | Bac physique associé $s(k')$ |
| :---: | :---: |
| 1 | 1 |
| 2 | 2 |
| 3 | 3 |
| 4 | 4 |
| 5 | 1 |
| 6 | 2 |
| 7 | 3 |
| 8 | 4 |

### 2.2 Fenêtrage dynamique (ratio cubique)
Pour limiter l'explosion combinatoire du nombre de variables binaires (de l'ordre de $|R| \times m_{\max} \times K_{\max}$), chaque tournée $r$ est restreinte à une fenêtre de positions autorisées $P^{(r)} \subseteq \mathcal{K}$ centrée autour de sa position médiane naturelle, selon un ratio cubique :

$$\rho(r) = \left(\frac{|M(r)|}{m_{\max}}\right)^3, \qquad |P^{(r)}| = \max\left(|M(r)|,\; \lfloor \rho(r) \cdot K_{\max} \rfloor\right)$$

L'exposant cubique accentue fortement l'écart entre petites et grandes tournées (une tournée deux fois plus courte que $m_{\max}$ reçoit une fenêtre huit fois plus petite). Les variables situées hors de cette fenêtre sont fixées à $0$ avant la résolution :

$$x_{j,k'}^{(r)} = 0 \qquad \forall k' \notin P^{(r)},\; \forall j \in M(r)$$

---

## 3. Formulation mathématique (PLNE)

### Ensembles, paramètres et variables de décision
* $R = \{1, \dots, |R|\}$ : ensemble des tournées.
* $M(r) = \{1, \dots, |M(r)|\}$ : ensemble ordonné des plis de la tournée $r \in R$.
* $v_j^{(r)}$ : volume (épaisseur / charge) du pli $j \in M(r)$.
* $O = \{1, \dots, |O|\}$ : ensemble des sorties physiques (bacs).
* $L^* = \frac{1}{|O|} \sum_{r \in R} \sum_{j \in M(r)} v_j^{(r)}$ : charge idéale parfaitement équilibrée par bac.
* $x_{j,k'}^{(r)} \in \{0,1\}$ : vaut $1$ si le pli $j$ de la tournée $r$ est affecté à la position virtuelle $k' \in \mathcal{K}$, $0$ sinon.
* $L_k \ge 0$ : charge totale du bac physique $k \in O$.
* $z_k \ge 0$ : écart absolu $|L_k - L^*|$.

### Fonction objectif et contraintes
Minimisation de la **Déviation Absolue Moyenne (MAD)** :

$$\min \; \frac{1}{|O|} \sum_{k \in O} z_k$$

Sous contraintes :
1. **Affectation unique :**
   $$\sum_{k' \in \mathcal{K}} x_{j,k'}^{(r)} = 1 \qquad \forall r \in R,\; \forall j \in M(r)$$
2. **Non-chevauchement par tournée et position :**
   $$\sum_{j \in M(r)} x_{j,k'}^{(r)} \le 1 \qquad \forall r \in R,\; \forall k' \in \mathcal{K}$$
3. **Précédence stricte :**
   $$1 + \sum_{k' \in \mathcal{K}} k' \cdot x_{j,k'}^{(r)} \le \sum_{k' \in \mathcal{K}} k' \cdot x_{j+1,k'}^{(r)} \qquad \forall r \in R,\; \forall j \in M(r) \setminus \{|M(r)|\}$$
4. **Calcul des charges physiques par projection :**
   $$L_k = \sum_{r \in R} \sum_{j \in M(r)} \sum_{s(k') = k} v_j^{(r)} \cdot x_{j,k'}^{(r)} \qquad \forall k \in O$$
5. **Linéarisation de la valeur absolue :**
   $$-z_k \le L_k - L^* \le z_k \qquad \forall k \in O$$
6. **Restriction par fenêtrage :**
   $$x_{j,k'}^{(r)} = 0 \qquad \forall k' \notin P^{(r)},\; \forall j \in M(r)$$

---

## 4. Implémentation et organisation du dépôt

### Environnement logiciel
| Composant | Technologie |
|---|---|
| Langage | Julia 1.10.3 |
| Modélisation mathématique | JuMP 1.23.5 |
| Solveur PLNE principal | Gurobi 12.0.0 |
| Solveur alternatif (scripts annexes) | HiGHS |
| Limite de temps | 300 secondes |
| Gap relatif cible (`MIPGap`) | $10^{-4}$ (`0.0001`) |

### Arborescence du projet
```text
.
├── main.jl
├── v2.jl
├── v4.jl
├── run_all.sh
├── compacte/
├── Contained/
├── skwed/
├── logs/
├── GUIDE_RAPPORT.md
└── README.md
```

### Fonctionnement du pipeline
* **Chargement des données (`load_instance`) :** lit les fichiers texte des instances et construit les ensembles d'indices $M[r]$ ainsi que les volumes $v[r][j]$.
* **Calcul des paramètres dérivés :** détermine la charge cible $L^*$, la solution de référence naïve (*left-aligned*), le nombre maximal de positions virtuelles $K_{\max}$ et les fenêtres $P^{(r)}$.
* **Résolution et indicateurs :** construit le modèle **JuMP**, fixe les variables hors fenêtre à zéro, lance **Gurobi** et mesure la MAD naïve, la MAD optimisée, le gain relatif $\frac{f_1^{\text{naive}} - f_1^{\text{opt}}}{f_1^{\text{naive}}} \times 100$, le $\text{MIPGap}$ et la distribution finale des charges par bac.

### Installation et exécution
```bash
git clone https://github.com/Tikinas/TRI-LA-POSTE-.git
cd TRI-LA-POSTE-
```

Installation des dépendances Julia depuis le REPL :
```julia
using Pkg
Pkg.add(["JuMP", "Gurobi", "HiGHS"])
```

Exécution du script principal :
```bash
julia main.jl
```

*Note technique :* `main.jl` charge par défaut `compacte/instanceChunk_1_O40_R40_C205_opt_1.txt` (modifiable dans l'appel à `load_instance()`). Si tu utilises `run_all.sh`, vérifie les noms des scripts appelés (par exemple `v5.jl` s'il n'est pas présent dans la branche courante).

---

## 5. Résultats expérimentaux

### Familles d'instances testées
* **Chunk :** instances régulières avec des volumes de courrier homogènes entre tournées.
* **Contained :** instances plus contraintes avec des plis de tailles moyennes, laissant moins de marge d'ajustement.
* **Skewed :** instances fortement asymétriques où certaines tournées concentrent une grande partie du volume total.

### Tableau de synthèse du benchmark (9 instances — limite 300 s)

| Famille | Instance | $|O|$ | $|R|$ | $S$ | MAD naïve | MAD opt. | Gain | Statut | Temps |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| Chunk | `020-R20` | 20 | 20 | 1 | 73,4 | 0,00 | 100 % | Optimal | < 1 s |
| Chunk | `040-R40` | 40 | 40 | 1 | 159,6 | 0,10 | 99,9 % | Temps limite | 300 s |
| Chunk | `040-R100` | 40 | 100 | 5 | 360,0 | 0,05 | ≈ 100 % | Temps limite | 300 s |
| Contained | `020-R40` | 20 | 40 | 2 | 121,7 | 0,00 | 100 % | Optimal | < 1 s |
| Contained | `040-R40` | 40 | 40 | 1 | 130,4 | 0,00 | 100 % | Optimal | < 1 s |
| Contained | `080-R80` | 80 | 80 | 1 | 277,3 | 84,18 | 69,6 % | Temps limite | 300 s |
| Skewed | `040-R80` | 40 | 80 | 2 | 517,5 | 0,00 | 100 % | Optimal | < 1 s |
| Skewed | `040-R100` | 40 | 100 | 5 | 215,15 | 0,00 | 100 % | Optimal | < 300 s |
| Skewed | `040-R200` | 40 | 200 | 5 | 260,45 | 0,00 | 100 % | Optimal | < 1 s |

### Expérimentation à grande échelle : `Contained O40-R400`
* **Configuration :** $|O| = 40$ bacs physiques, $|R| = 400$ tournées réparties sur $10$ sessions, $L^* = 1500,0$, $K_{\max} = 400$.
* **Réduction par fenêtrage :** élimination de **2 957 814** variables sur **3 200 000** (**92,4 %**), laissant **242 186** variables actives et **31 720** contraintes.
* **Résultat :** résolution à l'optimalité prouvée avec **$\text{MAD} = 0,0$** ($\text{MIPGap} = 0,0000\,\%$).

### Analyse et limites identifiées
* **Facteur limitant $|O|$ :** la difficulté combinatoire dépend principalement du nombre de sorties physiques $|O|$ plutôt que du nombre de tournées $|R|$ (par exemple `Skewed O40-R200` résolu en `< 1 s` contre `Contained O80-R80` bloqué à la limite de 300 s avec 129 132 variables actives).
* **Paradoxe du MIPGap à 100 % :** sur `Chunk O40-R40`, `Chunk O40-R100` et `Contained O80-R80`, la relaxation continue donne une borne inférieure égale à $0,0$, ce qui produit mécaniquement un MIPGap affiché de 100 % malgré des solutions entières quasi parfaites (ex. 39 bacs sur 40 à $L^* = 475,0$ et un écart de $\pm 1$ unité sur 2 bacs pour `Chunk O40-R100`).
* **Perspectives :**
  * Adapter les heuristiques **Empty-Move** et **Recuit simulé** à l'espace des positions virtuelles (et les utiliser en *warm start* pour Gurobi) pour traiter les configurations industrielles jusqu'à $|O| = 200$.
  * Resserrer les bornes inférieures (relaxation lagrangienne des contraintes de précédence, décomposition de Benders, inégalités valides exploitant la projection modulo).
  * Étendre le modèle à l'optimisation du nombre de sessions (*Vector Bin Packing* avec précédence) et au fenêtrage adaptatif.

---

## 6. Références

1. Braud, E. (2025). *Mail sorting, smoothing and processing at La Poste and their related optimization problems*. Mémoire de Master, University of Turku.
2. Amann, E. (2023). *Contribution à l'optimisation du tri du courrier : application aux plateformes industrielles*. Thèse de doctorat, Nantes Université.
3. Chaize, M. (2021). *Modèles d'optimisation pour les machines de tri courrier*. Actes des journées ROADEF.
4. Rachamadugu, R., & Talbot, B. (1991). *Improving the equality of workload assignments in assembly line balancing*. International Journal of Production Research.
5. Garey, M. R., & Johnson, D. S. (1979). *Computers and Intractability: A Guide to the Theory of NP-Completeness*. W. H. Freeman.

---

## Mots-clés

`Recherche Opérationnelle` · `PLNE` · `MILP` · `Optimisation Combinatoire` · `Julia` · `JuMP` · `Gurobi` · `Lissage de Charge` · `Positions Virtuelles` · `Fenêtrage Dynamique`
