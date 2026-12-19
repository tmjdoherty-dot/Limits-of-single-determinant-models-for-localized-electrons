# Spin–orbit coupling and single-determinant limits in dihalogens

The [larger iodine models](9_iodine.md) retained the 80% crossing. The 90% crossing proved sensitive to the orbital space.

**New to the queried record, unconfirmed · 2026-12-19**

In a valence model of iodine at 3.56 Å, a single determinant can capture more than 80% of the ground-state squared norm without spin–orbit coupling. With coupling, the neutral-shell probability alone rules out 80% for any time-reversal-paired determinant. Direct optimization rules it out even for a determinant with unrestricted spinors. Both orbital constructions gave this result.

The 80% and 90% cutoffs are illustrative wavefunction targets. The distances were selected from an exploratory scan, including a finer grid after the initial results. No universal accuracy threshold or experimental transition is inferred.

## What was measured

The ground-state probability $q$ of exactly five active $p$ electrons per atom was computed for each geometry. By [the shell theorem](4_shells.md), a paired determinant can have at most half its probability in that sector. For $q>1/2$, the squared overlap with the ground state is therefore at most
$$
C(q)=\tfrac12+\sqrt{q(1-q)}.
$$
This follows by resolving both vectors into the sector and its complement and applying Cauchy–Schwarz. The ceiling is one for $q\le1/2$. In particular $q>0.9$ excludes 80% fidelity. Here fidelity means squared overlap. Scalar and spin–orbit Hamiltonians were diagonalized separately at fixed orbitals and geometry. $F_1$ is the exact best single-determinant fidelity in the active model.

| System | Å | Space | $q$ off → on | $C$ on | $F_1$ off → on |
|---|---:|---|---|---:|---|
| Cl₂ | 3.00 | mo | 0.93531 → 0.93678 | 0.74335 | 0.73834 → 0.73432 |
| Br₂ | 3.45 | mo | 0.94935 → 0.96098 | 0.69364 | 0.70821 → 0.67308 |
| I₂ | 2.70 | mo | 0.66516 → 0.66871 | 0.97068 | 0.96776 → 0.96571 |
| I₂ | 3.14 | mo | 0.77539 → 0.78845 | 0.90841 | 0.91144 → 0.89813 |
| I₂ | 3.14 | project | 0.78571 → 0.79809 | 0.90143 | 0.90368 → 0.89047 |
| I₂ | 3.56 | mo | 0.88061 → 0.90394 | 0.79467 | 0.81664 → 0.77566 |
| I₂ | 3.56 | project | 0.88856 → 0.91178 | 0.78362 | 0.80427 → 0.76205 |
| I₂ | 4.00 | mo | 0.95417 → 0.96965 | 0.67156 | 0.69578 → 0.64818 |

At 3.14 Å the exact optimum crossed 90% under both constructions, while the shell ceiling alone was inconclusive. At 4 Å substantial multireference character was already present without coupling. Stronger localization on stretching must therefore be separated from the extra change caused by coupling.

Across 59 retained geometry and orbital choices, $q$ rose and $F_1$ fell at each sampled strength $0,0.5,1,1.5$. These are paired calculations sharing integrals, not independent samples of a population. [All geometries](molecular_table.md) · [One versus two determinants](6_two_determinants.md)

## Hamiltonian and shell definition

- Fixed homonuclear geometries along $z$, distances in Å. CRENBL basis and matching effective core potential from PySCF 2.8.0. Scalar restricted Hartree–Fock was used. All occupied spatial orbitals below the top five were frozen doubly occupied. Only the six active spatial orbitals and their twelve spinors were retained for configuration interaction.
- Three reference $p$ functions per center were taken from the highest occupied triplet of the closed-shell atomic anion in the same basis. For **mo**, projection was into the five highest occupied scalar molecular orbitals plus the lowest virtual. For **project**, projection was into the full complement of the frozen core. For both, symmetric orthogonalization of the six projections was used, preserving their center labels. The resulting subspaces define the measured shells. These are orbital populations, not spatial basin charges.
- For scalar active integrals $(pq|rs)$ in chemists' notation, $f$ was the Fock matrix with frozen core and all six active orbitals filled. The spin–orbit term was defined as $S=(-i/2)\sum_a R_a\otimes\sigma_a$ with $R_a$ the three real projected ECPso integrals. The factor and phase were checked against the native spinor array by basis transformation, yielding $-i/2$ times ECPso_spinor. The projected iodine anion had a lower doublet and upper quartet separated by 0.03135 hartree in this convention. The factor multiplying $S$ was varied alone.
- The active shell has two holes. A $66\times66$ matrix on ordered pairs $i<j$ was built with one-hole operator $-(f\otimes I+sS)^T$, $s$ the strength, and the antisymmetrized scalar Coulomb interaction. The completely filled reference energy was subtracted. Physical electron states follow by particle–hole duality. One hole per center is exactly the neutral sector. Both scalar and coupled calculations include all active spin configurations.
- Given normalized amplitudes $a_{ij}$ for $i<j$, form the antisymmetric matrix $A$ with those upper-triangular entries. Then $q=\|A_{\mathrm{left,right}}\|_F^2$ and $F_1=\|A\|_{\rm op}^2$. The [rank argument](6_two_determinants.md) gives the latter and the optimum for more determinants. No numerical maximization over guesses was used.

## Controls and exclusions

- The entire Hamiltonian was rebuilt in ten-electron occupation space from archived integrals, using $h_{pq}=f_{pq}-\sum_r[2(pq|rr)-(pr|rq)]$ and direct spin-summed excitation operators. Energy relative to the filled reference and first gap were compared for all 256 diagonalizations. For isolated levels, neutral probabilities and all six paired hole weights were obtained independently from electron configurations and the one-body density. The maximum absolute discrepancy across checked quantities was below $1.63\times10^{-13}$. This tests the solvers, with the same input integrals.
- A gap below $10^{-7}$ hartree at any tested strength was used to exclude the entire geometry and space from single-vector comparisons. The excluded cases were Cl₂ 3.50 Å in project, Br₂ 4.00 Å and I₂ 4.70 Å in both. The smallest retained gap exceeded $5\times10^{-5}$ hartree. Individual eigenvectors in degenerate subspaces are arbitrary. A large apparent drop in their fidelity was discarded.
- Limitations include the frozen core, compact basis, active-shell choice, fixed scalar orbitals and one-body effective spin–orbit model. No error estimate for omitted dynamical correlation or for real molecular energies was obtained. No bond-length optimization was performed. The close-to-threshold percentages are conditional on this model.
- Both records returned NOT_TOUCHED for the molecular test, iodine crossings and sampled monotonicity via check.py. Literature scope was the paper catalog only. Priority elsewhere remains unknown.

## Reproduction

From the topic code folder, run `python -B molecule_modal.py` with the designated Modal profile. A pinned one-thread image, one CPU per task and double precision were used. The grid skips completed rows. [Driver](../code/molecule_modal.py) · [Worker](../code/molecule.py) · [Integrals and results](../data_molecule.jsonl)

The independent check and rotation controls are tiny local tasks. Run `python -B electrons.py`, `python -B responses.py` and `python -B tables.py` in order. Completed numerical rows are retained. The final script audits and tabulates the saved results. [Electron solver](../code/electrons.py) · [Spectral checks](../data_spectra.jsonl) · [Audit](../code/tables.py)
