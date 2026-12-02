
# Postal Sorting Optimization Using Mixed-Integer Programming

### Workload Balancing in Two-Pass Postal Sorting Systems

An Operations Research project addressing workload balancing in automated postal sorting systems through **Mixed-Integer Linear Programming (MILP)**, virtual sorting positions, and dynamic search-space reduction.

**Academic Research Project | Nantes Université | 2025–2026**

**Technologies:** Julia · JuMP · Gurobi · HiGHS · MILP

---

## Key Highlights

| Indicator | Experimental Result |
|---|---|
| Maximum variable reduction | 92.4% |
| Largest tested model | 3.2 million initial binary variables |
| Best workload balancing improvement | 100% |
| Benchmark | 9 instances, 3 families |
| Main solver | Gurobi 12.0 |
| Maximum solving time | 300 seconds |

The proposed approach successfully achieves perfectly balanced workloads on several benchmark instances while significantly reducing the size of the optimization model.

---

## 1. Project Overview

### Industrial Context

La Poste operates automated sorting systems in which incoming mail must be organized into delivery routes.

Sorting machines contain a limited number of physical output bins. During the sorting process, these bins must be manually emptied and their contents reintroduced into the machine.

A major operational issue is the uneven distribution of mail across bins.

Conventional assignments tend to overload the first bins while leaving others almost empty.

This creates:

- Uneven physical workloads for operators.
- Unpredictable handling requirements.
- Potential ergonomic risks.
- Inefficient workload distribution.

### Research Objective

The objective is to minimize workload imbalance across physical output bins while preserving the ordering constraints required by the postal sorting process.

The problem belongs to the field of **combinatorial optimization** and is closely related to precedence-constrained assembly line balancing.

Our research investigates whether extending the assignment space through virtual sorting positions can improve workload balancing without violating sorting constraints.

---

## 2. Understanding the Sorting Process

Postal sorting relies on two successive passes.

### First Pass — Distribution

Incoming mail items are assigned to output bins according to their position within a delivery route.

### Sequential Reinjection

The contents of the bins are reintroduced into the sorting machine in a predefined order.

### Second Pass — Sequencing

Mail items are grouped by delivery route, producing sequences ready for distribution.

### Precedence Constraints

Each mail item belongs to a route and has a specific position within that route.

The sorting assignment must preserve the order of consecutive items.

If item `j` precedes item `j+1`, their assigned sorting positions must respect that precedence.

This restriction creates a combinatorial optimization problem: balancing workloads without compromising delivery order.

---

## 3. Mathematical Model

### 3.1 Sets and Parameters

Let:

- `R`: set of delivery routes.
- `M(r)`: ordered set of mail items in route `r`.
- `O`: set of physical output bins.
- `v[r,j]`: workload associated with item `j` of route `r`.
- `K`: set of virtual sorting positions.
- `K_max`: total number of virtual positions.

The ideal workload per physical bin is:

$$
L^* =
\frac{1}{|O|}
\sum_{r \in R}
\sum_{j \in M(r)}
v_{r,j}
$$

### 3.2 Decision Variables

The binary assignment variables are:

$$
x_{r,j,k'} =
\begin{cases}
1 & \text{if item }j\text{ of route }r
\text{ is assigned to }k'\\
0 & \text{otherwise}
\end{cases}
$$

Additional continuous variables represent:

- $L_k$: workload of physical bin $k$.
- $z_k$: absolute deviation from the target workload.

### 3.3 Objective Function

The optimization criterion is the Mean Absolute Deviation (MAD):

$$
\min \frac{1}{|O|}
\sum_{k\in O} z_k
$$

Subject to:

$$
-z_k \leq L_k-L^* \leq z_k
$$

Minimizing MAD encourages a uniform distribution of workloads across the physical bins.

Unlike variance-based criteria, absolute deviations can be linearized directly.

### 3.4 Main Constraints

The model includes:

**Unique assignment**

Every mail item must occupy exactly one virtual position.

$$
\sum_{k'\in K}x_{r,j,k'}=1
$$

**Non-overlapping positions**

For each route, at most one mail item may occupy a given virtual position.

$$
\sum_{j\in M(r)}x_{r,j,k'}\leq 1
$$

**Strict precedence**

Consecutive items within a route must occupy strictly increasing virtual positions.

$$
1+\sum_{k'\in K}k'x_{r,j,k'}
\leq
\sum_{k'\in K}k'x_{r,j+1,k'}
$$

**Physical workload aggregation**

Virtual assignments are aggregated into their corresponding physical output bins.

This mapping is described in the following section.

---

## 4. Contribution I — Virtual Sorting Positions

### Limitations of the Reference Model

The reference MILP formulation restricts assignment decisions to the physical output bins.

As a result, a route cannot contain more mail items than the number of available physical positions.

This becomes problematic when:

$$
|M(r)|>|O|
$$

The reference formulation may then become infeasible.

### Proposed Extension

We introduce an expanded set of virtual sorting positions:

$$
K=\{1,\ldots,K_{\max}\}
$$

These positions represent successive logical uses of the same physical output bins.

They do not require additional physical equipment.

### Modulo Mapping

A virtual position is associated with a physical bin through:

$$
s(k')=((k'-1)\bmod |O|)+1
$$

For example, with four physical bins:

| Virtual position | Physical bin |
|---|---|
| 1 | 1 |
| 2 | 2 |
| 3 | 3 |
| 4 | 4 |
| 5 | 1 |
| 6 | 2 |
| 7 | 3 |
| 8 | 4 |

The physical workload becomes:

$$
L_k =
\sum_{r\in R}
\sum_{j\in M(r)}
\sum_{\substack{k'\in K\\s(k')=k}}
v_{r,j}x_{r,j,k'}
$$

This expression remains linear because the mapping is determined before optimization.

### Benefits

The extended formulation provides:

1. Support for routes longer than the number of physical bins.
2. Greater flexibility in workload distribution.
3. A linear mathematical formulation compatible with MILP solvers.
4. An extended solution space for multi-cycle sorting.

---

## 5. Contribution II — Dynamic Windowing

### The Scalability Challenge

Introducing virtual positions increases the number of binary assignment variables.

A direct implementation can produce a large search space, particularly for instances containing many routes and multiple sorting cycles.

However, smaller routes do not necessarily need access to all virtual positions.

### Proposed Strategy

For each route `r`, we define a restricted set of eligible virtual positions:

$$
P(r)\subseteq K
$$

Assignments outside this window are forbidden:

$$
x_{r,j,k'}=0
\qquad \forall k'\notin P(r)
$$

The window size is determined using a cubic ratio:

$$
\rho(r)=
\left(
\frac{|M(r)|}{m_{\max}}
\right)^3
$$

where:

$$
m_{\max}=\max_{r\in R}|M(r)|
$$

The number of eligible positions is:

$$
|P(r)|=
\max\left(
|M(r)|,
\left\lfloor \rho(r)K_{\max}\right\rfloor
\right)
$$

The window is centered around the route's natural median position.

### Why a Cubic Ratio?

The cubic exponent strongly differentiates short and long routes.

For example, a route half the size of the longest route receives a ratio of:

$$
\rho(r)=\left(\frac12\right)^3=\frac18
$$

This significantly reduces its eligible assignment positions.

### Computational Impact

Dynamic windowing reduces the number of active variables before the optimization process.

On selected large instances, the experiments report reductions between approximately 85% and 92%.

However, reducing the assignment domain introduces a trade-off: optimality for the restricted model does not necessarily imply optimality for the unrestricted virtual-position formulation.

---

## 6. Implementation

The main optimization model is implemented using:

| Component | Technology |
|---|---|
| Language | Julia 1.10.3 |
| Modeling framework | JuMP 1.23.5 |
| Main MILP solver | Gurobi 12.0.0 |
| Alternative solver in experimental files | HiGHS |
| Optimization approach | Mixed-Integer Linear Programming |
| Time limit | 300 seconds |
| Target relative MIP gap | 0.0001 |

### Repository Structure

```text
postal-sorting-optimization/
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

The repository contains:

- Julia implementations of optimization models.
- Benchmark instances.
- Experimental execution logs.
- A batch execution script.
- Supporting technical documentation.

The Julia scripts include different development and experimental variants.

---

## 7. Getting Started

### Requirements

Install Julia and ensure that a compatible MILP solver is available.

The main implementation requires Gurobi and an appropriate license.

### Install Julia Dependencies

Open the Julia REPL and run:

```julia
using Pkg

Pkg.add("JuMP")
Pkg.add("Gurobi")
Pkg.add("HiGHS")
```

### Run the Main Model

Clone the repository:

```bash
git clone https://github.com/Tikinas/postal-sorting-optimization.git
cd postal-sorting-optimization
```

Run the main implementation:

```bash
julia main.jl
```

By default, the main script loads:

```text
compacte/instanceChunk_1_O40_R40_C205_opt_1.txt
```

To test a different instance, modify the path supplied to `load_instance()` in `main.jl`.

### Important Execution Note

The current `run_all.sh` references a development script named `v5.jl`, which is not included in the repository archive used to prepare this README.

Therefore, the batch script requires correction before it can be used to reproduce the full benchmark.

---

## 8. Experimental Evaluation

### Benchmark Families

Three families of instances are considered.

**Chunk**

Relatively homogeneous workloads, generally favorable to balancing.

**Contained**

More restrictive configurations, potentially harder to optimize.

**Skewed**

Asymmetric workload distributions designed to test model robustness.

### Main Benchmark Results

The following values are reported in the academic research report.

| Instance | Naive MAD | Optimized MAD | Improvement | Solver status |
|---|---:|---:|---:|---|
| Chunk O20-R20 | 73.4 | 0.00 | 100% | Optimal |
| Chunk O40-R40 | 159.6 | 0.10 | 99.9% | Time limit |
| Chunk O40-R100 | 360.0 | 0.05 | ~100% | Time limit |
| Contained O20-R40 | 121.7 | 0.00 | 100% | Optimal |
| Contained O40-R40 | 130.4 | 0.00 | 100% | Optimal |
| Contained O80-R80 | 277.3 | 84.18 | 69.6% | Time limit |
| Skewed O40-R80 | 215.15 | 0.00 | 100% | Optimal |
| Skewed O40-R100 | 260.45 | 0.00 | 100% | Optimal |
| Skewed O40-R200 | 517.5 | 0.00 | 100% | Optimal |

**Benchmark interpretation**

According to the detailed results table:

- Six instances have an optimal solver status.
- Three instances reach the 300-second time limit.
- Eight instances achieve approximately 99.9% or greater improvement.
- The most difficult reported instance improves workload balance by 69.6%.

The report also discusses an additional large instance, Contained O40-R400, separately from the nine-instance benchmark.

These results describe the optimization runs reported by the project team.

---

## 9. Large-Scale Experiment

### Contained O40-R400

This experiment investigates scalability for a large number of postal routes.

| Metric | Value |
|---|---:|
| Physical output bins | 40 |
| Delivery routes | 400 |
| Sorting sessions | 10 |
| Initial binary variables | 3,200,000 |
| Eliminated variables | 2,957,814 |
| Remaining active variables | 242,186 |
| Variable reduction | 92.4% |
| Final MAD | 0.0 |
| Reported solver status | Optimal |

Dynamic windowing significantly reduces the active optimization model.

The experiment illustrates the potential of the proposed formulation for handling large numbers of routes when the number of physical output bins remains manageable.

---

## 10. Solver Behavior and Limitations

### Difficulty of Large Instances

The computational experiments suggest that the number of physical output bins has a strong influence on solving difficulty.

For example:

- Skewed O40-R200 reaches an optimal solution rapidly.
- Contained O80-R80 reaches the time limit with 129,132 active variables.

This illustrates the importance of instance structure and formulation size.

### Optimality Gap

On difficult instances, Gurobi may report a high relative MIP gap despite obtaining an excellent feasible solution.

A weak lower bound can prevent the solver from proving optimality within the available time.

Therefore, the following must be distinguished:

- The quality of the best feasible solution.
- The solver's proof of optimality.
- The relative optimality gap.
- The imposed time limit.

### Model Assumptions

The model relies on simplifying assumptions:

- Mail workloads are known in advance.
- Physical sorting constraints are static.
- Sorting sessions follow the modeled structure.
- The benchmark represents controlled experimental conditions.

Further validation would be needed before industrial deployment.

---

## 11. Future Research Directions

Several improvements are proposed in the report.

### Heuristic Optimization

Adapt the Empty-Move heuristic and Simulated Annealing to the virtual-position formulation.

### Hybrid Methods

Combine fast heuristic solutions with exact MILP optimization.

A heuristic could provide an initial feasible solution to Gurobi through a warm start.

### Stronger Formulations

Investigate:

- Valid inequalities.
- Improved lower bounds.
- Lagrangian relaxation.
- Benders decomposition.

### Adaptive Windowing

Adjust the eligible positions dynamically according to instance structure and workload distribution.

### Industrial Scalability

Extend the methodology toward larger sorting systems and more complex operational configurations.

These are future research directions, not features currently claimed as implemented.

---

## 12. Academic Context

**Institution:** Nantes Université  
**Program:** Master 1 Computer Science — Optimization and Operations Research  
**Academic year:** 2025–2026

**Project team:**

- Tikinas Abboud
- Wissem Benaida
- Massinissa Sokri

**Supervisor:** Evgeny Gurevsky  
**Laboratory:** LS2N

The project builds on previous research concerning optimization of postal sorting operations, including the work of Braud (2025) and Amann (2023).

### Selected References

1. Braud, E. (2025). *Mail sorting, smoothing and processing at La Poste and their related optimization problems*. Master's thesis, University of Turku.

2. Amann, E. (2023). *Contribution à l'optimisation du tri du courrier : application aux plateformes industrielles*. Doctoral thesis, Nantes Université.

3. Rachamadugu, R., & Talbot, B. (1991). *Improving the equality of workload assignments in assembly line balancing*. International Journal of Production Research.

---

## 13. Research Keywords

`Operations Research` `Mixed-Integer Programming`
`MILP` `Combinatorial Optimization`
`Julia` `JuMP` `Gurobi`
`Logistics Optimization` `Workload Balancing`
`Mathematical Modeling` `Dynamic Windowing`
