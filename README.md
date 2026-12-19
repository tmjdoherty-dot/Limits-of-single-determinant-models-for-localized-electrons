# Kramers occupancy and spin–orbit effects on determinant fidelity

**Author:** Thomas Doherty, with computational and theory assistance from Codex (OpenAI)

**Status:** Preliminary research · 19 December 2026 · Awaiting independent expert verification

This repository investigates how time-reversal symmetry constrains electron occupancy in Slater determinants and how spin–orbit coupling affects the accuracy of single- and two-determinant approximations.

It contains analytical derivations, numerical validation, molecular configuration-interaction calculations, Python code and archived results.

## Main results

### 1. A sharp bound on simultaneous odd occupancy

Consider a Kramers-paired Slater determinant and $k$ mutually orthogonal, time-reversal-invariant orbital shells. Let $Q$ be the probability that every monitored shell contains an odd number of electrons.

The derived sharp upper bound is

$$
\boxed{Q\leq 2^{-\lceil k/2\rceil}.}
$$

The bound is independent of shell dimension and includes all odd electron counts simultaneously.

| Monitored shells | Maximum simultaneous odd probability |
|---:|---:|
| 2 | 50% |
| 4 | 25% |
| 6 | 12.5% |
| 8 | 6.25% |
| 10 | 3.125% |

Equality requires isolated shell pairs, with one shell paired to the unobserved complement when $k$ is odd, subject to sufficient electron and orbital capacity.

A stronger inequality involving the individual shell probabilities also extends to arbitrary Slater determinants without time-reversal symmetry.

[Full derivation and equality conditions](subjects/chemistry/kramers_occupancy/findings/10_all_shells.md) · [Single-occupancy analysis](subjects/chemistry/kramers_occupancy/findings/1_single_occupancy.md)

### 2. Near saturation determines shell partners

When the joint odd-occupancy probability reaches at least **97.045% of its ceiling**, the analysis establishes a unique pairing of shells recoverable from the occupied projector.

The total squared coupling between different matched groups is bounded independently of the number and size of the shells. The result also provides a quantitative lower bound on the overlap with a factorized determinant.

All 76 numerical examples within the stated theorem range recovered the planted matching.

[Stability theorem and proof](subjects/chemistry/kramers_occupancy/findings/11_matching.md) · [Validation data](subjects/chemistry/kramers_occupancy/data_shell_stability.jsonl)

### 3. Spin–orbit coupling can improve two-determinant fidelity

Let $F_m$ denote the greatest squared overlap with a normalized linear combination of at most $m$ Slater determinants.

In selected molecular models, adding spin–orbit coupling produces opposite changes in the first two fidelities,

$$
\Delta F_1<0,\qquad \Delta F_2>0.
$$

This occurs in stretched interhalogens and selected metal halides. Gold and silver dimers showed the opposite response at every tested distance in both occupied-space selections.

A reduced calculation using the scalar ground state and its first five perturbative corrections predicted both fidelity directions correctly in **75 of 75** retained comparisons on the expanded two-hole grid. An ordinary Krylov calculation of the same dimension succeeded in 40.

[Transfer study](subjects/chemistry/kramers_occupancy/findings/12_transfer.md) · [Response method](subjects/chemistry/kramers_occupancy/findings/13_response.md) · [Molecular results](subjects/chemistry/kramers_occupancy/findings/transfer_table.md)

### 4. Complex orbital separation improves determinant fits

In four-hole silver-halide models, an imaginary initial separation of nearly coincident determinant orbital frames produced better relaxed fits than a real separation in **28 of 28** tested states.

Adding a virtual orbital preserved the fitted two-determinant fidelity gain in stretched AgBr but produced a loss in AgI. These are locally optimized numerical results. The global four-hole optima remain unresolved.

[Analytical explanation and numerical tests](subjects/chemistry/kramers_occupancy/findings/14_splitting.md) · [Four-hole results](subjects/chemistry/kramers_occupancy/findings/metals_table.md)

## Numerical validation

| Investigation | Coverage |
|---|---:|
| Single-occupancy checks | 49 cases |
| Parity and polynomial checks | 39 examples |
| External covariance tilts | 390 tests |
| Unobserved bath checks | 39 examples |
| Shell-matching stability | 112 examples |
| Two-hole molecular comparisons | 156 cases |
| Four-hole molecular comparisons | 39 geometries |

Numerical checks supplement the analytical arguments. The individual reports document the methods, error measurements, exclusions and counterexamples.

## Repository guide

All research materials are under [`subjects/chemistry/kramers_occupancy/`](subjects/chemistry/kramers_occupancy/).

| Resource | Contents |
|---|---|
| [Research overview](subjects/chemistry/kramers_occupancy/overview.md) | Index of all 14 findings |
| [Detailed findings](subjects/chemistry/kramers_occupancy/findings/) | Derivations, proofs and numerical analyses |
| [Python code](subjects/chemistry/kramers_occupancy/code/) | Calculations, validation scripts and computational drivers |
| [Research data](subjects/chemistry/kramers_occupancy/) | Archived results in JSON Lines format |
| [Logbook](subjects/chemistry/kramers_occupancy/logbook.md) | Research development and computational records |

### Reproducing selected checks

| Investigation | Code | Archived data |
|---|---|---|
| Single occupancy | [verify.py](subjects/chemistry/kramers_occupancy/code/verify.py) | [data_checks.jsonl](subjects/chemistry/kramers_occupancy/data_checks.jsonl) |
| Parity bounds | [lee_yang.py](subjects/chemistry/kramers_occupancy/code/lee_yang.py) | [data_roots.jsonl](subjects/chemistry/kramers_occupancy/data_roots.jsonl) |
| Shell matching | [shell_stability.py](subjects/chemistry/kramers_occupancy/code/shell_stability.py) | [data_shell_stability.jsonl](subjects/chemistry/kramers_occupancy/data_shell_stability.jsonl) |
| Molecular response | [compression.py](subjects/chemistry/kramers_occupancy/code/compression.py) | [data_semicore.jsonl](subjects/chemistry/kramers_occupancy/data_semicore.jsonl) |
| Complex orbital separation | [splitfit.py](subjects/chemistry/kramers_occupancy/code/splitfit.py) | [data_splitfit.jsonl](subjects/chemistry/kramers_occupancy/data_splitfit.jsonl) |

## Scope and limitations

- The uniform occupancy ceiling assumes a finite Kramers-paired Slater determinant and orthogonal, time-reversal-invariant shells.
- The stability constants are sufficient bounds whose optimality remains unknown.
- Molecular results depend on the Hamiltonian, geometry and active-space selection. The tested grids contain correlated distance scans and reused cases.
- The response calculation requires spin–orbit integrals. Its prediction accuracy does not establish a computational speedup or a general sign guarantee.
- The four-hole optimization results do not establish global optimality. Some fidelity changes are too small to infer practical chemical significance.

## Research status

The analytical results and computational findings are unconfirmed and remain subject to independent review. The literature search was restricted to a limited paper catalogue, so external priority and originality remain unresolved.

The detailed reports are included to support independent examination, reproduction and critical assessment.
