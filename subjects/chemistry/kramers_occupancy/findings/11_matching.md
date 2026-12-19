# Shell partners can be recovered near the parity ceiling

**New to the queried record, unconfirmed · 2026-12-19**

Nearly maximal odd occupancy forces almost all intershell density into disjoint pairs, independently of shell size and number. A single nearly balanced orbital channel is **not** implied. Many polar channels can collectively produce nearly fair parity.

## Statement

Use the [arbitrary-shell setting](10_all_shells.md). For odd initial shell count append the entire bath as one shell. This leaves the event unchanged by even total electron number. Write $k=2m$ for the resulting even count, $P$ for the occupied spinor projector, and $Q$ for the all-odd probability. Any bath still unmonitored is retained separately. Set
$$
D=-\log(2^m Q).
$$
If $D\le0.03$ (at least $e^{-0.03}\simeq97.045\%$ of the ceiling), the edges
$$
\|P_{ij}\|_{F,\mathbb C}^2>1/4,\qquad i\ne j
$$
are exactly a perfect matching of the monitored shells. Let $C$ be obtained by keeping only diagonal blocks on those two-shell groups and on the remaining bath, deleting all couplings between groups. Then
$$
\|P-C\|_F^2\le 8.3D.
$$
Rounding the eigenvalues of $C$ at one half yields a paired determinant of the original particle number, factorized over the groups, with squared overlap at least $1-8.3D$. No optimality of the constants is claimed.

## Deficit in the variance budget

Write $Z_i=(-1)^{N_i}$, $a_i=E Z_i\ge0$, $A=\sum_i a_i$. By the [count factorization](10_all_shells.md), the number of odd populations has the law of a sum of $m$ independent variables $X_j$ supported on 0, 1, 2. Write $r_j=2\Pr(X_j=2)$ and $c_j=\Pr(X_j=1)$. Then $2^mQ=\prod r_j$ and $\sum(r_j+c_j)=m-A/2$. Consequently
$$
D=A/2+\sum_j[c_j+r_j-1-\log r_j].
$$
Every term is nonnegative. Thus $a_i\le0.06$ and $0<r_j<1.3$ since $0.3-\log(1.3)>0.03$. Integrating $(x-1)/x$ from one to $r$ gives $(r-1)^2\le2.6(r-1-\log r)$ in this range. As $r+c\le2$, $(r+c-1)^2\le(r-1)^2+2c$. The latter crude bound would give a coefficient three on $c$ after adding $c$. A sharper estimate uses $2(r-1)+c\le 0.6+1=1.6$, hence
$$
2k-\operatorname{Var}\Big(\sum_i Z_i\Big)
=4\sum_j \big[c_j+(r_j+c_j-1)^2\big]\le10.4D .
$$

## Recovering a partner from exterior weights

Set $U=I-2P$. In the [exterior expansion](7_parity.md) of columns $U_{:,i}$, let $x_{ij}$ be the probability that selected rows leave shell $i$ but stay inside $i\cup j$. Row subsets have probabilities equal to squared minors. Define
$$
\delta_i=1-a_i^2-\sum_{j\ne i}x_{ij}
$$
where $j$ ranges only over monitored shells. This is the weight escaping to the bath or to several outside shells at once. The covariance estimate $2|\operatorname{Cov}(Z_i,Z_j)|\le x_{ij}+x_{ji}$ yields
$$
2\sum_i a_i^2+\sum_i\delta_i\le 2k-\operatorname{Var}\Big(\sum_i Z_i\Big)\le10.4D.
$$

The columns themselves form a paired isometry. By the [two-copy counting identity](1_single_occupancy.md) applied to these columns, row counts have the law of a sum of two independent identical auxiliary counts. The probability of staying in $i$ in one copy is $a_i$, since the two-copy probability is $a_i^2$. Let $h_j$ be the single-copy probability of leaving only into $j$, suppressing $i$ in the notation. Then
$$
x_{ij}=2a_i h_j+h_j^2,\quad \sum h_j\le b=1-a_i,\quad
\delta_i\ge b^2-\sum h_j^2.
$$
Writing $h=\max h_j$ and $s=b-h$ gives $\delta_i\ge bs$. Hence $s\le0.312/0.94<0.332$ and $h>b/2$. Also $\sum h_j^2\le h^2+s^2$, so $\delta_i\ge2s(b-s)$. On this increasing branch $s<0.216$ since $2(0.216)(0.94-0.216)>0.312$. Thus $h>0.724$ and $s\le\delta_i/1.448$.

Let $j$ be the maximizer and $B$ all rows outside $i\cup j$. The probability of no row in $B$ is $(1-s)^2=\det(I-U_{B,i}^\dagger U_{B,i})$. Therefore
$$
\|U_{B,i}\|_F^2\le -2\log(1-s)\le2(1.13)s<0.489,
$$
where $-\log(1-s)/s$ increases to less than 1.13 at 0.216. Meanwhile the total expected number of rows outside $i$ is at least $2b\ge1.88$ by the two copies. This expectation is $\|U_{i^c,i}\|_F^2$ by the one-body density of the column determinant. Exactly one outside block has squared norm above one. Hermiticity makes the choices reciprocal. Off the diagonal $U=-2P$, proving the threshold rule.

The total squared deleted norm in $P$ is at most twice the sum from monitored columns, to include the reverse bath terms. Hence it is bounded by
$$
\frac{2}{4}\frac{2(1.13)}{1.448}\,10.4D<8.3D
$$
for positive $D$, with zero leakage at zero. Put $L=\|P-C\|_F^2=\operatorname{tr}(C-C^2)$. For the rounded projector $R$, $\|C-R\|_F^2\le L$ by eigenvalue rounding. Orthogonality of diagonal and deleted blocks gives $\|P-R\|_F^2\le2L<1$, forcing equal ranks. Time reversal is preserved. The squared determinant overlap is the product of squared principal cosines and is at least one minus the sum of squared sines, $1-\|P-R\|_F^2/2$.

## Obstruction and tests

For two shells joined by $d$ independent paired channels of occupation $1/4$ on the first side, $2Q=1-4^{-d}$. Every compressed occupation remains $1/4$ or $3/4$. Thus even exponentially small parity deficit permits a fixed spectral distance from the half-occupation required for exact saturation. The theorem controls the shell pairing.

[Checks](../code/shell_stability.py) · [112 saved examples](../data_shell_stability.jsonl). Two or four doublets per shell, two through eight shells, with and without a bath. Internal and intershell quaternion rotations were used. All 76 cases inside the theorem range recovered the planted matching. The largest leakage and infidelity ratios to $D$ for $D>10^{-9}$ there were below 2.015 and 1.001. Eight controls outside the range lacked a threshold matching. Both the general stability claim and the quantitative projector and fidelity version returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only.
