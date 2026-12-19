# Why two determinants improve at finite spin–orbit strength

**New to the queried record, unconfirmed · 2026-12-19**

Two effects were separated in the [two-hole dihalogen models](6_two_determinants.md). First, the important four spinors rotate. Keeping the original four would have given a loss in every randomized test. Second, the weight left outside those four depends on a competition between Coulomb scattering and the energy required for the scattered pair. At stretched geometries the energy shift was sufficient to explain the sign in a controlled substitution test. The actual molecular operators also reduced the scattering strength, an effect often absent after random rotation.

## Exact elimination of the discarded pair states

Let $H=H_0+tV$ have nondegenerate ground energy $E$ and normalized two-hole state $\psi$. The spin–orbit operator $V$ is one-body. Let $P$ span the four leading natural hole spinors at that strength and $Q=1-P$. The skew decomposition gives
$$
\psi=\sqrt{F_2}\,u+b,\qquad
u\in\wedge^2 P,\quad \|u\|=1,\quad b\in\wedge^2 Q.
$$
There is **no term with one hole on each side**. Write $T$ for the isometry embedding the discarded pair basis and $W$ for the Coulomb part of $H$. A one-body operator cannot move two holes across the split. Thus
$$
s=T^\dagger Wu,\qquad D=T^\dagger H T,\qquad
T^\dagger b=-\sqrt{F_2}(D-E)^{-1}s,\qquad
F_2=\frac{1}{1+\|(D-E)^{-1}s\|^2}.
$$
The inverse exists by the nondegenerate variational minimum and $F_2>0$. With $g=\|s\|$ and $d=g/\|(D-E)^{-1}s\|$, the discarded odds are $(g/d)^2$. The effective denominator $d$ is weighted by the source. It differs from the smallest eigenvalue of $D-E$.

The single-determinant result is compatible with this mechanism. The captured norm is divided between two paired singular values. At 3.56 Å in iodine (mo), the first weight fell by 0.040978 while the second gained about 0.042070. Meanwhile, ionic weight within the normalized leading block fell from 0.11816 to about 0.0958. In the ideal two-site singlet with real in-phase neutral and symmetric ionic amplitudes of weights $1-x,x$, changing to bonding and antibonding orbitals gives paired weights $1/2\pm\sqrt{x(1-x)}$. Reducing $x<1/2$ balances the weights without changing their sum. That two-site example explains the direction of redistribution. The discarded-block calculation is needed for the small change in the sum.

## Energy substitution at fixed coupled orbitals

For the coupled $T,s$ at $t=1$, set $D_0=T^\dagger H_0T$. Evaluate the formula with three choices. Each entry counts improvements relative to the fully optimized scalar $F_2$.

| Calculation | Stretched random | Short random | Stretched physical | Short physical |
|---|---:|---:|---:|---:|
| $D_0$, scalar ground energy | 8/192 | 0/128 | 6/6 | 0/4 |
| $D_0$, coupled ground energy | 192/192 | 0/128 | 6/6 | 0/4 |
| $D$, coupled ground energy | 191/192 | 0/128 | 6/6 | 0/4 |

The first two rows are substitutions into the eliminated equation. They are diagnostics, not self-consistent electronic states. Lowering $E$ at fixed $D_0,s$ decreases each term $|s_j|^2/(\lambda_j-E)^2$ in the eigenbasis of $D_0$ when $E<\lambda_{\min}$. The scalar singlet has zero expectation of $V$, so its variational energy cannot increase on turning on coupling. The energy change is substantial relative to the low scalar pair excitation energies at stretch. For example, in iodine mo the scalar $d$ was 0.36144 hartree at 2.70 Å and 0.06453 at 4.00 Å. The respective energy drops were 0.00346 and 0.01927 hartree.

In all 192 stretched random cases $d$ increased, even though the smallest discarded gap **decreased** in every case. The scattering strength $g$ increased in 82. In all 128 short controls $g$ increased proportionally more than $d$. For actual stretched operators $g$ fell in all six cases, by about 4–18%. At 4 Å in iodine mo, $d$ fell 6.7% while $g$ fell 18.4%. A universal widening of the excitation gap is ruled out. The partition depends on the chosen order of substitutions and the coupled eigenvector. The calculation does not predict the response from scalar data alone.

## Weak coupling can give the opposite sign

Put $A(t)=A+tB+t^2C+\cdots$ for the skew amplitudes. With $z$ the scalar ground vector and $R=(E_0-H_0)^{-1}$ on its orthogonal complement, zero on $z$, the vectors giving $B,C$ are $x=RVz$ and $RVx-z\|x\|^2/2$. In the eigenbasis of $AA^\dagger$ let $p_i$ be its descending eigenvalues and $M=BA^\dagger+AB^\dagger$. The coefficient of $t^2$ in $F_2$ is
$$
\frac12\operatorname{tr}P(BB^\dagger+CA^\dagger+AC^\dagger)
+\frac12\sum_{i\le4<j}\frac{|M_{ij}|^2}{p_i-p_j}.
$$
This follows by second-order Hermitian perturbation of the leading eigenvalue sum. Internal mixing cancels in the trace and only separation across the cut is required. The linear trace vanished numerically. A central difference at 0.0002 agreed within $7.14\times10^{-6}$ across both ranks on the ten physical problems.

Only 54 of 192 stretched rotations had positive quadratic coefficient. For iodine at 3.56 Å the coefficients were −0.005170 and −0.002862 (mo and project). Both scores fell at strength 0.05 and rose above scalar by 0.5. At 4 Å the mo gain was largest on the tested grid near strength 0.5 and became a loss at twice nominal strength. Neither an infinitesimal nor a monotone rule is supported.

## Reproduction and limits

The same seeds, operators and exact scores as in the [rotation controls](6_two_determinants.md) were checked. Projection onto the full two-hole space of the four frozen leading spinors gave a loss for all 320 rotations. That projection already permits two optimized determinants inside the frozen space. The ten physical and 320 rotated comparisons were made in CAS(10,6). The [larger spaces](9_iodine.md) test the sign separately.

[Response code](../code/mechanism.py) · [Coefficients](../data_mechanism.jsonl) · [Scattering code](../code/scatter.py) · [Scattering data](../data_scatter.jsonl) · [Substitution code](../code/counter.py) · [Substitution and strength grid](../data_counter.jsonl) · [Audit](../code/audit_followup.py)

The energy substitution and weak-coupling reversal returned NOT_TOUCHED in both records through check.py. Literature scope was the paper catalog only. Priority elsewhere remains unknown.
