# Spin–orbit coupling can lower the best single-determinant fidelity and raise the best two-determinant fidelity

See the [finite-coupling mechanism](8_mechanism.md) and [larger active-space bounds](9_iodine.md) for subsequent tests.

**New to the queried record, unconfirmed · 2026-12-19**

In the stretched iodine and bromine models, more probability was moved into the second determinant than was lost from the first. Close to the short-bond reference geometries the two-determinant fidelity decreased slightly instead. The effect therefore depends on how many determinants are allowed.

## Exact optimum in a two-hole space

For the normalized antisymmetric amplitude matrix $A$ of the [two-hole calculation](5_molecules.md), $\|A\|_F^2=2$. Its singular values occur in equal pairs. Denote the squared values counted once per pair by $w_1\ge w_2\ge\cdots$. The largest squared overlap with a normalized expansion of at most $m$ determinants in this space is
$$
F_m=\sum_{j=1}^m w_j.
$$

Particle–hole complementation maps a single determinant to a single determinant. Each two-hole determinant has a rank-two antisymmetric matrix. Any sum of $m$ has rank at most $2m$. Projecting $A$ onto the column space of that sum can capture at most the sum of its first $2m$ squared singular values. Cauchy–Schwarz with the amplitude inner product $\operatorname{tr}(A^\dagger B)/2$ gives the upper bound even if different orbital sets are used for each determinant.

For attainability, take a unit eigenvector $u$ of $AA^\dagger$ at positive eigenvalue $w$ and put $v=A\bar u/\sqrt w$. Skew symmetry gives $u^\dagger v=0$, unit norm of $v$ and $A\bar v=-\sqrt w\,u$. The orthogonal complement is invariant under $x\mapsto A\bar x$. Iteration gives independent two-dimensional blocks. Retaining and normalizing the largest $m$ blocks attains the upper bound. This rank calculation is treated as known mathematics. The molecular comparison was checked separately.

## Results

| Molecule | Å | Space | $F_1$ off → on | $F_2$ off → on |
|---|---:|---|---|---|
| Br₂ | 2.30 | mo | 0.965267 → 0.964848 | 0.996854 → 0.996837 |
| Br₂ | 3.45 | mo | 0.708206 → 0.673085 | 0.985391 → 0.988859 |
| Br₂ | 3.45 | project | 0.688947 → 0.655163 | 0.969893 → 0.982154 |
| I₂ | 2.70 | mo | 0.967764 → 0.965711 | 0.996307 → 0.996253 |
| I₂ | 3.56 | mo | 0.816638 → 0.775660 | 0.992513 → 0.993605 |
| I₂ | 3.56 | project | 0.804275 → 0.762046 | 0.988794 → 0.991823 |
| I₂ | 4.00 | mo | 0.695781 → 0.648176 | 0.981672 → 0.985900 |
| I₂ | 4.00 | project | 0.673753 → 0.635801 | 0.963077 → 0.983443 |

For I₂ at 3.56 Å with coupling, two optimized determinants suffice for 99% squared overlap in both constructions. One determinant cannot reach 80%. These are separately optimized expansions at each strength. No conclusion follows about using one fixed orbital basis across strengths, energy accuracy or states outside the active model.

## Controls

A common spin rotation left $q,F_1,F_2$ invariant within $10^{-10}$. For a second control, the projected spin–orbit operator alone was conjugated by independent random proper spatial rotations of the three orbitals at each center, preserving its eigenvalues. The scalar integrals were held fixed. Thirty-two draws per model were used in both constructions at the five geometries above.

The joint sign pattern $\Delta F_1<0,\Delta F_2>0$ occurred in 191 of 192 stretched controls and zero of 128 short controls. Thus the reversal is also a generic response to these reoriented operators at the sampled stretches. No special alignment mechanism is supported. The rotations are numerical controls, not additional molecular observations. Both solver checks and physical limitations in [the molecular methods](5_molecules.md) apply.

[Rotation code](../code/responses.py) · [Data](../data_responses.jsonl) · [All geometries](molecular_table.md)

The stretched versus short-bond reversal returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only. Priority elsewhere remains unknown.
