# A scalar screen selects some reversals but misses silver halides

**New to the queried record, unconfirmed · 2026-12-19**

An inexpensive screen based on two scalar fidelities made eight positive calls on a fresh grid and all eight occurred. Eleven more were missed. The effect survives very high initial single-determinant fidelity in some polar molecules. Gold and silver dimers showed the opposite effect at every tested distance.

## Test definition

$F_m$ denotes the greatest squared overlap with a normalized linear combination of at most $m$ determinants, allowing independent spinors. In a two-hole active space these are the [cumulative paired singular weights](6_two_determinants.md). A reversal was scored only for $\Delta F_1<0,\ \Delta F_2>0$ on adding the nominal one-body spin–orbit operator to the scalar Hamiltonian. Strict signs were used even for tiny shifts. A gap below $10^{-6}$ hartree or modulus of time-reversed state overlap below 0.999 at either endpoint excluded the comparison. The prediction uses only scalar scores. Exclusions require reference calculations.

The rule $F_1<0.8$ and $1-F_2>0.005$ was fixed in the logbook before the earlier transfer runs. The relaxed rule and controls were fixed before the 44-case follow-up. All predictions were scored retrospectively from the archived endpoints.

| Set and screen | True positive | False positive | Miss | True negative | Excluded |
|---|---:|---:|---:|---:|---:|
| A, original | 8 | 0 | 3 | 20 | 3 |
| B, original | 8 | 0 | 11 | 25 | 0 |
| B, $F_1$ alone | 8 | 2 | 11 | 23 | 0 |
| B, discarded weight alone | 11 | 4 | 8 | 21 | 0 |
| B, relaxed cutoffs 0.9 and 0.0005 | 11 | 6 | 8 | 19 | 0 |
| S, original | 14 | 1 | 15 | 45 | 3 |

Set A comprised the earlier 34 CRENBL cases. Set B comprised 18 new distances for IBr, ICl and BrCl plus 26 geometries of AuCl, AgBr, AgI and Ag₂. All eight true positives in B were interhalogens. No positive call was made for a new species. On permuting the observed outcomes uniformly within each species, the exact probability of at least eight hits in B was 0.00533, from convolution of the hypergeometric laws. This comparison tests the ordering of geometries within species. Smooth distance scans are dependent, and the screen may encode little more than stretching. No independent-molecule significance is inferred.

## What changed when more electrons were correlated

Scalar RHF orbitals, CRENBL basis and ECP, fixed geometry in Å, and the [earlier spin convention](5_molecules.md) were used. A and B retained the top five occupied spatial orbitals for interhalogens, nine for metal halides and eleven for metal dimers, extending downwards to avoid a cut through a degeneracy. One isolated virtual orbital was retained, always the LUMO here. S repeated every A and B geometry with **all** occupied orbitals represented by the ECP active, still with one virtual, up to 38 electrons in 20 orbitals. This enlargement tests occupied-space selection. The [four-hole study](14_splitting.md) tests virtual-space selection separately.

Of 75 shared clear comparisons, only AuI at 3.50 Å, BrCl at 3.00 Å and ICl at 3.15 Å changed the sign of $\Delta F_2$. The first became positive and the other two negative. The excluded cases were IBr at 4.00 Å, ICl at 3.80 Å and BrCl at 3.70 Å.

| System in S | Å | Scalar $F_1$ | $\Delta F_1$ | $\Delta F_2$ |
|---|---:|---:|---:|---:|
| IBr | 3.70 | 0.691057 | −0.039821 | +0.008543 |
| Au₂ | 4.00 | 0.786704 | +0.0002294 | −0.00000305 |
| AuI | 4.00 | 0.870924 | −0.030145 | +0.00007028 |
| AgI | 4.00 | 0.991765 | −0.002549 | +0.00000339 |
| AgBr | 4.30 | 0.988492 | −0.001687 | +0.00000329 |

The dimer pattern $\Delta F_1>0,\Delta F_2<0$ was shared by all five distances of each metal dimer in both spaces. Some changes are only hundredths of a millionth in squared norm. AgI and AgBr gave eight small reversals in each space combined across the two species. Their practical importance cannot be inferred from signs. The strongest changes here were in the interhalogens.

A separate earlier exploratory all-electron one-body X2C subset in [data_transfer](../data_transfer.jsonl) is outside the table. ThO at 2.2 Å and UO²⁺ at 2.1 and 2.4 Å were true negatives. UO²⁺ at 1.8 Å failed the gap filter. Two ThO jobs timed out. A restricted closed-shell reference and a single virtual give no basis for a quantitative actinide conclusion.

## Reproduction

[All 156 cases](transfer_table.md) · [Frozen screen](../code/predict.py) · [Audit and tables](../code/audit_transfer.py)

- A — [worker](../code/transfer.py), [driver](../code/transfer_modal.py) with argument `ecp`, [archive](../data_transfer.jsonl).
- B — [worker](../code/frontier.py), [driver](../code/frontier_modal.py), [archive](../data_frontier.jsonl).
- S — [worker](../code/semicore.py), [driver](../code/semicore_modal.py), [archive](../data_semicore.jsonl). The packed Coulomb matrix is lower-triangular spatial pairs on each axis, row-major little-endian float64, zlib compressed and base64 encoded.

The generic first-three-orbital partition in the solver has no atomic interpretation for these canonical orbitals. Only the singular weights, symmetry, energies and gaps were used. The transfer rule, dimer contrast and silver-halide question returned NOT_TOUCHED for both check.py records. Literature scope was the paper catalog only. Priority and chemical accuracy outside the models remain unresolved.
