# Near saturation forces nearly isolated bonds

**New to the queried record, unconfirmed · 2026-12-19**

The [single-occupancy ceiling](1_single_occupancy.md) has a stability property. A relative shortfall near zero forces a small **total** squared matrix error, uniformly in the number of monitored sites. No normalization by site count is needed.

## Statement

Use $K,n_i,w_{ij},P$ from the first finding. Put $R=2^{k/2}P>0$ and

$$
A(R)=-\tfrac52\log R+40(1-R)/R.
$$

If $A(R)<1/4$ (for example $R\ge0.995$), edges with $w_{ij}>1/8$ form a perfect matching. Let $Q$ have diagonal $I_2/2$ and on matching edges set $Q_{ij}=K_{ij}/(2\sqrt{w_{ij}})$, with other blocks zero. This is a balanced dimer projector. For the monitored-to-bath block $C$ of the full projector,

$$
\|K-Q\|_q^2+\|C\|_q^2\le2A(R),\qquad
\|B\|_q^2=\tfrac12\operatorname{tr}_{\mathbb C}(BB^\dagger).
$$

The constants are sufficient, with no optimality claim. This result uses the **uniform** ceiling, not the generally smaller charge-dependent one.

## Proof

**Charge imbalance and bath coupling.** Put $d_i=n_i-1/2$, $\ell_i=n_i(1-n_i)-\sum_{j\ne i}w_{ij}$, $D=\sum_i d_i^2$, $L=\sum_i\ell_i$. Projector multiplication gives $CC^\dagger=K-K^2$ and $L=\|C\|_q^2$. The charge bound gives $R\le\prod_i(1-4d_i^2)^{1/2}\le e^{-2D}$.

The coefficient of $\prod_{i\in S} z_i^2$ with all other exponents zero in $G$ is $p_S^2$. Its determinant uses both columns of $K$ on $S$ and both of $I-K$ elsewhere. Their individual squared lengths are $n_i-\ell_i$ or $1-n_i-\ell_i$. Column Hadamard bounds on this coefficient and its complement give

$$
\sqrt{p_S p_{S^c}}\le\prod_i[(n_i-\ell_i)(1-n_i-\ell_i)]^{1/4}
\le 2^{-k/2}e^{-L}.
$$

Summing with weights $\sqrt{p_Sp_{S^c}}$ gives $R\le e^{-L}$.

**Cost of edges on the same side of a cut.** For the auxiliary binary sample $X$ let $Y=\sum_{i<j} w_{ij} X_iX_j$, $Z=\sum_{i<j} w_{ij}(1-X_i)(1-X_j)$, $W=Y+Z$, and $\mu=EW$. A strengthened Hadamard bound on a positive Hermitian contraction $B$ is

$$
\log\Delta B\le\sum_i\log B_{ii}-\sum_{i<j}|B_{ij}|_q^2 .
$$

Here diagonal scalars and quaternion entry norms are used. Along the line from its diagonal to $B$ with off-diagonal increment $H$, the first derivative at zero vanishes. The second derivative at the intermediate matrix $B_t$ is $-\|B_t^{-1/2}HB_t^{-1/2}\|_q^2\le-\|H\|_q^2$. Integration gives the bound, extended to singular matrices by a limit.

Applying this to $\Delta(K_S)$ and $\Delta(I-K_{S^c})$ in step 2 of the first proof inserts the factor $e^{-W/2}$ in the bound for $\sqrt{p_Sp_{S^c}}$. As $W$ is complement invariant, the arithmetic–geometric mean inequality gives

$$
R\le\sum_S\sqrt{p_Sp_{S^c}}e^{-W(S)/2}\le E e^{-W/2}.
$$

**Controlling the mean without a size factor.** Write $y=EY$. Two disjoint edges have joint inclusion probability at most the product of their inclusion probabilities by the block determinant inequality on $K$ (the Schur complement subtracts a positive matrix). For a fixed edge the sum of weights touching either endpoint is at most $1/2$, as each row has budget at most $1/4$. The joint event with a touching edge is contained in the event for the fixed edge. Expanding $Y^2$ thus gives $EY^2\le y^2+y/2$. The same bound holds for $Z$ using $I-K$.

Since $1-e^{-Y/2}\ge Y/(2+Y)$, Cauchy–Schwarz gives, for $y>0$,

$$
1-R\ge E\frac{Y}{2+Y}\ge\frac{y^2}{2y+EY^2}\ge\frac{y}{5/2+y}.
$$

Adding the resulting bounds on $EY$ and $EZ$ yields $\mu\le5(1-R)/R$.

**Recovering the matching.** Let $M=\sum_{i<j:\,w_{ij}\le1/8}w_{ij}$. The two-site inclusion formula gives

$$
\mu=\sum_{i<j}w_{ij}(1/2+2d_i d_j-2w_{ij})\ge M/4-D/4 .
$$

Indeed $2d_id_j\ge-d_i^2-d_j^2$, each row budget is at most $1/4$, and $1/2-2w_{ij}\ge1/4$ on weak edges and is nonnegative elsewhere. Thus

$$
B_* = D+L+2M\le3D+L+8\mu\le A(R).
$$

At most one strong edge can touch a site. Summing $1/4-w_{i,\mathrm{partner}}$ over the sites, taking the weight as zero for an unmatched site, gives exactly $B_*$. If $B_*<1/4$ every site must be matched. Expanding the norm using $K^2+CC^\dagger=K$ now gives

$$
\|K-Q\|_q^2+L=\sum_i(1/2-\sqrt{w_{i,\mathrm{partner}}})\le2B_* .
$$

## Checks

- In [the saved checks](../data_checks.jsonl), internal and bath mixing were tested at 0.2, 0.05, 0.01 and 0.002 radians. At 0.002 the relative losses were both about $4\times10^{-6}$, with $B_*$ about $4\times10^{-6}$ and $2\times10^{-6}$ respectively. The intermediate inequalities were checked in [verify.py](../code/verify.py).
- At angle $\pi/4$ in the four-site control the squared edge weights tie at $1/8$. The first floating-point test misclassified ties as strong. A tolerance of $10^{-14}$ was added for numerical classification only. All 49 original cases and 19 controls were rerun. The proof uses strict inequality.
- The near-equality and matching claim returned NOT_TOUCHED in both check.py records. A separate paper-catalog search on negative dependence and dimension-independent rigidity also returned NOT_TOUCHED. No external priority check was made.
