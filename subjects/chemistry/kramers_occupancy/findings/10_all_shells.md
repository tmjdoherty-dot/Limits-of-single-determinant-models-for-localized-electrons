# Arbitrarily many shells, unrestricted odd populations

**New to the queried record, unconfirmed · 2026-12-19**

The restriction to six shells in the [first parity proof](7_parity.md) is removed. Let $k\ge1$ disjoint orthogonal Kramers-invariant orbital shells be measured in a time-reversal-paired Slater determinant. Write $Y_i=1$ for odd occupation and zero otherwise, $p_i=\Pr(Y_i=1)$, and $Q=\Pr(Y_i=1\ \forall i)$. With an unobserved complement called the bath, write $p_b$ for its odd probability.

$$
\boxed{Q\le\left(\prod_{i=1}^k p_i\right)^{1/2}
\begin{cases}1&k\ \text{even},\\ \sqrt{p_b}&k\ \text{odd}\end{cases}
\le 2^{-\lceil k/2\rceil}.}
$$

Every odd electron count is included at once. For example, ten shells can simultaneously be odd with probability at most 1/32. The bound is attained with isolated balanced bonds, one to a bath for odd $k$, when filling and capacity permit. For odd $k$ without a bath the probability vanishes. The local probabilities are physical marginal parity probabilities, unlike the [auxiliary thresholds](4_shells.md).

Two proofs are given. The first suffices for the sharp uniform result and equality. The second gives the product of local probabilities.

## 1. Parity polynomial

This step applies to **any** Slater determinant and disjoint orthogonal subspaces, with no pairing requirement. Use a spinor basis adapted to the measured subspaces. Put $U=I-2P$ for occupied projector $P$. The sign moment for a union $S$ of shells is
$$
a_S=E\prod_{i\in S}(-1)^{N_i}=\det U_{S,S},
$$
where every spinor of each shell in $S$ is included. This follows by applying a row sign flip to the occupied isometry and taking its overlap determinant.

Begin with one variable per monitored spinor. The polynomial
$$
L_0(z)=\det(I+\operatorname{diag}(z)U_{M,M})
$$
on the monitored set $M$ has all principal minors as coefficients. It is nonzero when every $|z_j|<1$, since the added matrix has norm below one.

**Contraction.** Replace two variables in $a+bz+cw+dzw$ by a single variable $s$, keeping only $a+ds$. Disk nonvanishing is preserved. Indeed, fix all other variables inside the disk. Then $a\ne0$ and $|c+dz|\le|a+bz|$ for $|z|<1$, since a violation gives a root in $w$. Average squares on the unit circle by continuity. The result is $|c|^2+|d|^2\le |a|^2+|b|^2$. Interchange the variables and add to get $|d|\le|a|$. This is the disk form of an Asano contraction.

After repeated contraction within each shell, only subsets consisting of whole shells remain. Thus $L(z)=\sum_S a_S\prod_{i\in S}z_i$ is nonvanishing in the open unit polydisk. The probability generating function of the odd indicators is
$$
H(t)=E\prod_i t_i^{Y_i}
=2^{-k}\prod_i(1+t_i)\,
L\left(\left(\frac{1-t_i}{1+t_i}\right)_i\right).
$$
It is nonzero whenever every $\Re t_i>0$.

## 2. Distribution of the number of odd populations

Set every variable to $t$. All roots of the real polynomial $H(t,\ldots,t)$ lie in the closed left half-plane. Each conjugate pair contributes $t^2-2\Re(r)t+|r|^2$ with nonnegative coefficients. Real roots give nonnegative linear factors. Normalize each at one and pair the linear factors, padding by constant factors for missing degrees.

For $k=2m$, the total $Y=\sum Y_i$ therefore has the law of a sum of $m$ independent variables $X_j$ supported on $\{0,1,2\}$. This is a distributional representation. Physical shell indicators need not be independent. For an exhaustive partition of an even-electron state, $H$ on the diagonal is even. All roots must then be imaginary or zero. Equivalently, $Y/2$ is a sum of independent Bernoulli variables. Zero and unit success probabilities are allowed.

For the paired state, $p_i=(1-\det U_{i,i})/2\le1/2$ since eigenvalues of each Hermitian compression occur in equal pairs. Thus
$$
Q=\prod_{j=1}^m\Pr(X_j=2)
\le\prod_{j=1}^m E X_j/2
\le\left(\frac{\sum_i p_i}{2m}\right)^m\le 2^{-m}.
$$
For odd $k$, append the bath. Even total electron number makes its odd parity necessary on the event. The enlarged event has identical probability, proving the odd bound.

## 3. Equality including a bath

For even $k$, equality in the last display requires every $p_i=1/2$, every $E X_j=1$, and no mass at one in any $X_j$. Consequently $Y$ has the law of twice a fair binomial with $m$ trials. Its sign sum $k-2Y$ has variance $4m=2k$.

The [exterior covariance inequality](7_parity.md) is now saturated. At each shell $i$ the entire outgoing exterior weight is in subsets of $i$ and just one other monitored shell. No row in the bath can be nonzero in the columns of $i$, since such a row could be extended to a full independent row basis. No two outside shells can both have nonzero rows either. Each nonzero block has rank at least two by time reversal, so independent rows could be taken from both and extended to a basis. The corresponding minor would contradict saturation.

The monitored projector therefore splits into disjoint isolated two-shell groups. Each group has at least one compressed eigenvalue one half on each side, since $p_i=1/2$. This is sufficient as well, by independent groups and even group charge. For odd $k$ this classification applies after appending the bath as one shell. In contrast with one-doublet sites, additional polar or balanced channels within each matched pair are permitted. Separate odd charge vectors can all contribute to equality.

## 4. Product bound for every specified parity pattern

A stronger consequence of the right-half-plane property is
$$
E\prod_i f_i(Y_i)\ \le\ \prod_i\left(E f_i(Y_i)^2\right)^{1/2}
$$
for arbitrary nonnegative one-site functions. Indicator functions give the product bound, also for mixed even and odd patterns. This part applies even without time reversal. A broken-symmetry determinant can have $p_i=1$, so the uniform paired ceiling does require the symmetry.

**Tilted covariance.** Reweight the law by $\exp(\theta\cdot Y)$ and normalize. This scales each variable by a positive constant, preserving the half-plane property. Write $m_i$ for tilted means and $C$ for their covariance. At every such tilt,
$$
\sum_{j\ne i}|C_{ij}|\le C_{ii}=m_i(1-m_i).
$$
For a nonconstant coordinate write the tilted polynomial as $A+t_iB$. With all other variables in the right half-plane, $B/A$ has nonnegative real part wherever defined, since otherwise $-A/B$ would be an allowed root. Substitute $t_j=(1+\epsilon_j z)/(1-\epsilon_j z)$ for $j\ne i$, with $\epsilon_j=\operatorname{sign}(C_{ij})$ and either sign at zero. This defines a rational function $g(z)=B/A$ on the unit disk with removable singularities only. A pole would take values of negative real part nearby. At zero its value is the positive odds $m_i/(1-m_i)$.

Apply the disk Schwarz bound to $(g(z)-g(0))/(g(z)+g(0))$, which vanishes at zero and has modulus at most one. Thus $|g'(0)/g(0)|\le2$. Differentiation of the log odds with respect to the other log weights gives $C_{ij}/C_{ii}$. The substitutions give the asserted row bound. Constant coordinates are immediate. Consequently $C\preceq2\operatorname{diag}(m_i(1-m_i))$ by $2|uv|\le u^2+v^2$.

**Entropy step.** For the original law $\mu$, let $J(m)$ be the minimum relative entropy $D(\nu\|\mu)$ at specified means $m$ on the same support. In the relative interior of the convex hull of support, the minimizer is a positive exponential tilt. Indeed a feasible full-support mixture exists there, so a zero mass cannot minimize by the infinite negative derivative of $x\log x$ at zero. Lagrange multipliers then give the tilt. Delete fixed coordinates. On the span of support differences, the derivative of the tilt-to-mean map is $C$, invertible on that span. Differentiating $J=\theta\cdot m-\log E_\mu e^{\theta\cdot Y}$ gives Hessian $C^{-1}$ there.

For any tangent vector $v$ the Hessian quadratic form is
$$
\sup_w(2v\cdot w-w^TCw)\ge
\frac12\sum_i\frac{v_i^2}{m_i(1-m_i)}.
$$
The supremum allows all ambient $w$, as kernel directions do not contribute. The right side is half the Hessian form of the sum of binary relative entropies. Integrate along the line from the original means $p$, where both values and first derivatives vanish. It follows that
$$
D(\nu\|\mu)\ge\frac12\sum_i D(\nu_i\|\mu_i).
$$
Boundary cases follow by mixing a vanishing amount of $\mu$ into $\nu$. For positive $f_i$, apply this to the tilt proportional to $\mu\prod_i f_i$. Substitution gives $\log E_\mu\prod_i f_i\le\frac12\sum_i\log E_{\mu_i} f_i^2$ by nonnegativity of each marginal divergence from the tilt proportional to $\mu_i f_i^2$. Approximation covers zeros.

## Validation and scope

[Root and tilt checks](../code/lee_yang.py) · [Data](../data_roots.jsonl) · [Earlier parity controls](7_parity.md)

Thirty-nine finite examples through ten shells included arbitrary spinor rotations, both electron-number parities for unpaired determinants, and matched bonds. Root reconstruction agreed with count probabilities to $2.3\times10^{-15}$. Repeated roots in matched controls were handled by testing the exact binomial coefficients directly. For up to sixteen spinors, independent Slater-minor sums and reflection inversion agreed to $8.7\times10^{-16}$. Across 390 positive external tilts, absolute covariance row excess was at most $2.0\times10^{-15}$ and pattern-bound excess at most $2.3\times10^{-16}$. Numerical checks supplement the proofs.

A [separate bath test](../code/bath.py) left the last shell unobserved in 39 examples. The largest real part of any computed diagonal root in the nonmatched cases was below −0.072. All paired cases passed the bath-corrected product bound, with saturation in the matched controls. [Bath data](../data_bath.jsonl)

The unrestricted result, count factorization, equality, right-half-plane property and product inequality returned NOT_TOUCHED in both records through check.py. The contraction and elementary analytic tools are treated as known mathematics. The literature check was limited to the permitted paper catalog. External priority is unresolved.
