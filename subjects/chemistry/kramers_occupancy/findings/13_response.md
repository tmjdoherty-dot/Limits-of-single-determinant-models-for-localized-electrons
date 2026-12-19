# Six scalar response vectors predict both signs on the expanded molecular grid

**New benchmark result to the queried record, unconfirmed · 2026-12-19**

The scalar ground vector plus its first five perturbative corrections predicted both fidelity directions correctly for all 75 retained two-hole cases in [set S](12_transfer.md). Six ordinary Krylov vectors succeeded in 40. Only the small projected problem needs a coupled eigensolve for the prediction. The spin–orbit integrals are required. The [scalar-only screen](12_transfer.md) is a different, less informative test.

## Construction and reason for using the subspace

Let $H(t)=H_0+tV$ on antisymmetric hole pairs. For the scalar ground eigenpair $(E_0,z_0)$ let $R$ be $(E_0-H_0)^{-1}$ on its orthogonal complement and zero on $z_0$. With intermediate normalization $\langle z_0,z(t)\rangle=1$, equating powers of $t$ gives
$$
E_j=\langle z_0,Vz_{j-1}\rangle,\qquad
z_j=R\left(Vz_{j-1}-\sum_{\ell=1}^{j-1} E_\ell z_{j-\ell}\right).
$$
After reorthogonalization, $H(1)$ was diagonalized in the span of $z_0,\ldots,z_{m-1}$ and the two cumulative skew weights were computed from its lowest normalized vector. For the control, the same procedure used $H(1)^j z_0$ instead. The primary size $m=6$ was fixed before the first S pilot. Smaller and larger sizes were exploratory. The exact answers were available to the worker for validation, but no coupled eigenpair enters the reduced model.

The inverse scalar gaps amplify the low-energy components of the response. In particular $z_2$ contains two spin–orbit actions and $z_3$ includes the second-order energy feedback. Relative amplitudes at full coupling are redetermined variationally. This avoids reading the sign of a finite-strength change from the [quadratic response alone](8_mechanism.md).

For a simple scalar eigenvalue, the retained space contains a vector at distance $O(|t|^m)$ from the normalized ground state near zero, by Taylor truncation and normalization. Its Rayleigh quotient has error $O(|t|^{2m})$ by stationarity. The Ritz energy error is bounded by the same order, and a positive local gap bounds the Ritz vector error up to phase by $O(|t|^m)$. A maximum squared overlap changes by at most twice the vector distance by testing the same normalized trials. This local estimate supplies no sign guarantee at $t=1$. The perturbation recursion and variational principles are treated as standard methods.

## Both directions correct

A success requires correct signs for **both** $\Delta F_1$ and $\Delta F_2$, including cases where both fall. Scores are counts.

| Space dimension | S response / 75 | S ordinary / 75 | Nominal rotated response / 320 | Fourfold rotated response / 320 |
|---:|---:|---:|---:|---:|
| 2 | 57 | 33 | — | — |
| 3 | 67 | 41 | 218 | 195 |
| 4 | 72 | 47 | 319 | 313 |
| 5 | 75 | 43 | 320 | 309 |
| 6 | 75 | 40 | 320 | 317 |
| 7 | 75 | 44 | — | — |
| 8 | 75 | 54 | 320 | 315 |

The six-vector median absolute change errors for S were $1.25\times10^{-7}$ and $3.44\times10^{-9}$, but maxima reached 0.00276 and 0.00265. A correct sign need not give an accurate magnitude. The smallest absolute reference shifts were $1.08\times10^{-6}$ and $1.61\times10^{-8}$. The smallest retained endpoint gap exceeded 0.000816 hartree. The maximum replay discrepancy including a direct skew-matrix Hamiltonian residual was below $3\times10^{-14}$ in the retained S rows.

On the earlier six-orbital homonuclear halogen grid, both signs were correct in 59/59 retained cases at nominal strength and 59/59 at twice nominal strength, versus 42 and 44 for the six-vector control. Five cases were excluded at each strength. On the [earlier rotations](6_two_determinants.md), the ordinary control already scored 314/320 at nominal strength. At fourfold strength it scored 300/320. The three response failures there were projected iodine at 3.56 Å (rotation 28) and 4 Å (22 and 27), indexed from one. The sign score need not improve with dimension even though the Ritz energy cannot increase.

These are reused grids, not independent samples of chemical space. The main implementation diagonalizes $H_0$ completely. The ordinary control has the same subspace size but no inverse solves. No equal-cost comparison or speedup is claimed. The exact weight readout depends on two holes. A four-hole application would need a separate determinant approximation or bound.

## Files and scope

[Reduced calculation](../code/compression.py) · [S data](../data_semicore.jsonl) · [Comparison table](transfer_table.md) · [Summary](../code/audit_transfer.py) · [Nominal and doubled tests](../code/stress.py) · [Data](../data_stress.jsonl) · [Fourfold tests](../code/strong.py) · [Data](../data_strong.jsonl)

The comparison, 75-case result and rotation stress tests returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only.
