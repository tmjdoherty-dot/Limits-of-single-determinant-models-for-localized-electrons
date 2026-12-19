# The iodine crossing survives additional electrons and virtual orbitals

**New to the queried record, unconfirmed · 2026-12-19**

At 3.56 Å, an 80% squared overlap was attainable without spin–orbit coupling and impossible at nominal coupling in all six enlarged models. In projected atomic orbitals even the optimal two-determinant fidelity was forced to rise in each space. At 4.00 Å that gain was forced in both orbital constructions.

## Ten-orbital comparisons

Intervals enclose the maximum squared overlap with one or two determinants. Endpoints below are rounded outwards in percent. SOC denotes the nominal spin–orbit term.

| Å | Orbitals | $F_1$ scalar | $F_1$ SOC | $F_2$ scalar | $F_2$ SOC |
|---|---|---|---|---|---|
| 3.56 | mo | 81.80–82.23 | 77.96–78.40 | 99.12–99.35 | 99.21–99.48 |
| 3.56 | project | 80.68–81.13 | 76.81–77.26 | 98.86–99.09 | 99.11–99.38 |
| 4.00 | mo | 69.55–69.88 | 65.13–65.53 | 98.15–98.37 | 98.63–98.85 |
| 4.00 | project | 67.45–67.82 | 63.98–64.40 | 96.63–96.85 | 98.59–98.81 |

[All 56 calculations and bounds](iodine_table.md)

- At 3.56 Å in project CAS(14,10), $F_2$ before coupling was at most 0.990850. A coupled pair attained more than 0.991150. The guaranteed increase exceeds 0.030 percentage points. Coupled $F_1$ was below 0.773.
- At that distance in mo CAS(14,10), simply keeping the original eight-orbital space for the trial determinants gave 0.988841 → 0.988379. Independent orbital relaxation gave 0.991215 → 0.992145. The sign of the improvement of the true optimum is unresolved for mo with nine and ten orbitals.
- The [shell test](5_molecules.md) on odd occupation of the first center's three p orbitals alone still excluded 80% for project at 3.56 Å. For mo, its ceiling rose to 0.800231 and 0.802905 in the nine- and ten-orbital spaces. The sharper upper bound below was needed. Ionic configurations outside the p shell are allowed.
- The separate 90% crossing at 3.14 Å failed in mo CAS(14,9), with 0.901212 attained under coupling. The mo ten-orbital interval spans 90%. The project calculation retained the crossing throughout.
- At 2.70 Å both eight-orbital exact $F_2$ scores fell. Achieved scores also fell at nine and ten orbitals, without separation of the optimum bounds.

## Model and checks

The [earlier CRENBL Hamiltonian and spin convention](5_molecules.md) were retained. The next two occupied scalar molecular orbitals below the original five were unfrozen, adding the four predominantly 5s electrons. The same six p orbitals were retained, constructed by projection into the initial six molecular orbitals (mo) or the full original noncore subspace (project). In the larger spaces, the next one or two canonical virtuals above the original lowest virtual were appended after projection against those eight and symmetric orthogonalization. The cuts avoided a degenerate orbital multiplet. The frozen core, basis, geometry and scalar orbital construction were held fixed within each comparison.

Full active-space CI was performed with 14 electrons in 8, 9 and 10 spatial orbitals, equivalently 2, 4 and 6 holes. The matrix dimensions were 120, 3,060 and 38,760. Six distances were used with eight orbitals and four with nine and ten. Nominal and zero SOC were compared in each construction. In the two-hole case the [skew decomposition](6_two_determinants.md) still gives the exact answer. For $h>2$ holes the Hamiltonian was applied by annihilating all pairs, applying the two-hole kernel with the one-body part divided by $h-1$, then recreating the pairs with fermionic signs. Each one-body term is thereby counted once. Two low eigenpairs were computed iteratively with a seeded complex start.

An independent electron-space action was evaluated on every saved four- and six-hole vector after signed complementation. Spin-summed excitation operators $E_{pq}$ were used to apply the Coulomb term as $(pq|rs)(E_{pq}E_{rs}-\delta_{qr}E_{ps})/2$, summed over indices. The largest residual was below $1.65\times10^{-12}$ hartree. The smallest computed gap was above 0.000738 hartree. Stripping the extra virtuals from the integrals recovered the eight-orbital spectra, parity probability and two-hole weights. Refreezing the two additional occupied orbitals recovered the earlier determinant scores. The maximum audited discrepancy was $1.28\times10^{-8}$ across the comparisons, allowing independent orbital gauges. These are numerical eigensolver checks. No interval certification of the ground eigenvalues was performed.

## Bounding a global optimum without optimizing it globally

Let $F_m$ be the supremum squared overlap with a normalized sum of at most $m$ determinants, allowing independent spinors. Occupancy measurements of individual orthogonal orbitals send each determinant to a determinant or zero. For occupation, rotate the occupied basis to put the measured direction's projection in one column, then remove that column by contraction. For vacancy, project every column into the complement. The property persists after any sequence, including decisions based on earlier outcomes.

Use a complete tree of such measurements leaving two holes in each branch. If the **unnormalized** target branch has paired squared skew singular values $w_{bj}$ in decreasing order, then
$$
F_m\le\sum_b\sum_{j\le m} w_{bj}.
$$
Indeed, a normalized trial with branch norms $r_b$ has overlap at most $\sum_b r_b\sqrt{\sum_{j\le m}w_{bj}}$ by the two-hole optimum. Apply Cauchy–Schwarz and $\sum_b r_b^2=1$. An unfinished branch can contribute its entire target norm squared to the bound. A single finished branch also yields a lower bound from its own leading terms, with measured modes restored.

First, the branch with the extra virtuals empty of electrons was used. For the 3.56 Å scalar upper bounds every occupancy pattern of those virtual spinors was subsequently resolved. Within each pattern, valence orbitals were measured until just two holes remained. Different valence orders were compared, taking the tightest upper bound separately for each pattern. In project CAS(14,10), this increased the guaranteed missing norm from 0.008692 to 0.009151 (rounded) and resolved the sign. Optimizing a single contraction subspace alone had been insufficient.

For lower bounds the leading determinants were initialized from the original eight-orbital branch. One spinor at a time was varied, with the other columns and the other determinant fixed. For the isometry $L$ wedging a candidate column against the fixed columns, and the other normalized determinant $b$, put $v=L^\dagger b$. After projecting out $b$, the optimal column direction solves
$$
(I-vv^\dagger)y=L^\dagger(I-bb^\dagger)\psi
$$
on the complement of the fixed columns. For a single determinant the $b$ terms are absent. Normalization and coefficient reoptimization by the determinant Gram matrix were repeated until the gain per sweep fell below $10^{-11}$ or ten sweeps were reached. Direct minor sums checked the final overlaps. These are attainable values. Local convergence alone supplies no upper bound.

## Reproduction and scope

Run with the workspace Modal profile in the topic code folder. All drivers skip archived rows.

1. [larger_modal.py](../code/larger_modal.py), first without arguments and then with `extended`. [Integral worker](../code/larger.py) · [Hole CI](../code/moreholes.py) · [Eight orbitals](../data_larger.jsonl) · [Nine and ten](../data_extended.jsonl)
2. [refine_modal.py](../code/refine_modal.py) · [Independent check and refinement](../code/refine.py) · [Trial orbitals](../data_refine.jsonl)
3. [upper_modal.py](../code/upper_modal.py) · [Branch calculation](../code/upper.py) · [Branch bounds](../data_branches.jsonl)
4. [audit_followup.py](../code/audit_followup.py) locally to check and regenerate the table.

The interval argument is exact for an input state. The numerical separation is conditional on the computed CI states. The enlargement tests the sensitivity of the earlier findings within one pseudopotential and basis. No basis convergence, core correlation, two-electron spin–orbit correction, energy accuracy or experimental threshold follows. The geometries were selected using earlier results. The expanded-space threshold, conditional bound, branch separation and orbital optimization checks returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only.
