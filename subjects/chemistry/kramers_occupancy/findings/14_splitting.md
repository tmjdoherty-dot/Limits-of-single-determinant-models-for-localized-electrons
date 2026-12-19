# Imaginary orbital splits improve nearly coincident determinant fits in silver halides

**New to the queried record, unconfirmed · 2026-12-19**

Nearly identical determinants appeared in 28 scalar and spin–orbit fits for AgBr and AgI. Better solutions were found in every case by separating the orbital frames in a complex direction. Adding a virtual orbital also exposed a difference between the two halides. The small gain from spin–orbit coupling persisted in the stretched AgBr fits, while a loss was obtained for AgI.

## Four-hole test

The occupied orbitals of [sets A and B](12_transfer.md) were retained for the 39 gold and silver geometries. A second isolated virtual was appended, giving CAS(18,11) for halides and CAS(22,13) for dimers, with 7,315 and 14,950 configurations respectively. An intervening doublet of virtual orbitals was skipped at 28 geometries to avoid cutting a multiplet. Thus these are selected orbital spaces. No continuous potential curve or convergence with orbital count is inferred. The two-hole all-occupied test S and this four-hole test are separate extensions.

The [matrix-free CI and column optimization](9_iodine.md) were adapted to four holes. The trial determinants started from paired singular vectors of the branch where the appended virtual contains no electrons. Single-column sweeps ran up to 40 iterations. Halide two-determinant scores were still changing. The determinant span was then optimized jointly by L-BFGS in complex orbital coordinates, with orthonormalization between optimization rounds.

Let $T$ have the two determinant columns and let $c=(T^\dagger T)^{-1}T^\dagger\psi$. The projected weight has differential
$$
dF=2\Re\langle \psi-Tc,(dT)c\rangle .
$$
Terms containing $dc$ vanish by orthogonality. Each derivative of a determinant replaces one column, so the gradients were obtained by contraction of the four-hole tensor and cofactors of orbital overlaps. When the columns of $T$ nearly coincide, the Gram matrix is ill conditioned. Acceptance between rounds was therefore checked by direct QR of the full determinant vectors. The first joint search was used to generate starting points, without assuming convergence.

## A phase test for coinciding determinants

For orthonormal orbital matrices $A,B$ use the SVD of $A^\dagger B$ to align columns so that $A^\dagger B=\operatorname{diag}(s_i)$. Divide columns of $A+B$ and $A-B$ by $\sqrt{2+2s_i}$ to obtain $C$ and a direction which is then Frobenius normalized to $D$. This gives $C^\dagger C=I$, $C^\dagger D=0$. Consider the unnormalized exterior product
$$
p(z)=\bigwedge_{a=1}^4(C_a+zD_a)=\sum_{j=0}^4 z^j p_j .
$$
For $z\ne0$, the span of $p(z),p(-z)$ has the equivalent basis
$$
L(y)=[p_0+y p_2+y^2p_4,\ p_1+y p_3],\qquad y=z^2.
$$
The limit contains a determinant and a linear combination of single excitations. At $y=0$ the two columns are orthonormal because $\|D\|_F=1$. Write $a=L(0)^\dagger\psi$, $r=\psi-L(0)a$. The preceding differential gives
$$
F(z)=F(0)+2\Re(z^2 g)+O(|z|^4),\qquad g=\langle r,[p_2,p_3]a\rangle.
$$
Here $F(0)$ is defined by the limiting two-dimensional space. If $g\ne0$, a phase $-\arg(g)/2$ improves on that limit for small nonzero steps. A real and a purely imaginary split give opposite leading changes. Thus a nonzero derivative in $y$ excludes a maximum at coalescence along this complex family. This argument concerns a fixed center and direction.

## Tests of the phase and the chemistry

After the first joint fits, all 28 silver-halide states had absolute determinant overlap above 0.99986. Splits of magnitude 0.25 were tried at phases $0,\pi/4,\pi/2,3\pi/4$ relative to the aligned difference. Each was relaxed independently with complex variables. The phase labels describe the initialization only. The imaginary start beat the real start in all 28 states, by $3.59\times10^{-8}$ to $6.05\times10^{-7}$ in squared overlap. Across all 58 metal-halide states it won that comparison 49 times. The best new silver fits had determinant overlaps between 0.868 and 0.959.

A separate Fourier extraction of $p_0,\ldots,p_4$ at five roots of unity recovered the small-step QR scores within $6.7\times10^{-16}$. The central difference in $y$ agreed with $2\Re g$ within $3\times10^{-10}$. Only 23 of 28 initial derivatives favored the imaginary direction. The finite-step and relaxed result cannot be attributed entirely to this local derivative. All 28 best fits exceeded their corresponding tangent limits by more than $3.54\times10^{-8}$.

The following changes in $F_2$ are in **millionths** of squared overlap. The original two-hole optima are exact for the computed vectors. The four-hole scores are the best values attained separately at each endpoint.

| Species | Å | Original | Additional virtual |
|---|---:|---:|---:|
| AgBr | 4.30 | +3.349 | +2.802 |
| AgI | 4.00 | +3.569 | −1.728 |
| AuI | 4.00 | +67.658 | −47.154 |
| Au₂ | 4.00 | −3.038 | −15.923 |

The four longest AgBr distances gave gains, while all seven AgI distances gave losses. Both metal dimers gave a rise in achieved single-determinant fidelity and a fall in the two-determinant score throughout. Earlier 40-sweep fits alone gave the wrong direction relative to the refined AgBr fits at all four long distances. The very small differences and local optimization preclude a conclusion about the signs of the global four-hole optima.

## Validation and files

The largest CI residual was below $2.93\times10^{-11}$ hartree. Removing the extra virtual from each Hamiltonian reproduced the original two-hole weights within $6.1\times10^{-13}$. For the final split fits and retained dimer fits, gradient norms were below $9.3\times10^{-8}$ and direct QR and Gram scores agreed within $3.1\times10^{-15}$. Directional finite differences at perturbed starting points checked the analytic gradients within $2.1\times10^{-9}$ for these runs.

[39 comparisons](metals_table.md) · [Audit](../code/audit_transfer.py)

1. [Four-hole CI](../code/metals.py) · [Driver](../code/metals_modal.py) · [States and initial fits](../data_metals.jsonl)
2. [Joint optimization](../code/joint.py) · [Driver](../code/joint_modal.py) · [Fits](../data_joint.jsonl)
3. [Phase starts](../code/splitfit.py) · [Driver](../code/splitfit_modal.py) · [Fits](../data_splitfit.jsonl)
4. [Tangent test](../code/tangent.py) · [Data](../data_tangent.jsonl)

The analytic split, silver-halide comparison and derivative test returned NOT_TOUCHED for both check.py records. Literature scope was the paper catalog only. Priority is unresolved.
