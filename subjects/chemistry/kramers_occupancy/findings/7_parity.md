# Summing over odd oxidation states

**Subsequent result.** The [general proof](10_all_shells.md) covers every shell count. The covariance and equality arguments below are also used there.

**New to the queried record, unconfirmed · 2026-12-19**

The [fixed-count ceiling](4_shells.md) was recovered for **any odd charge simultaneously on up to six shells** of arbitrary dimensions. Two different odd charges need not be distinguished. For example, the probability of odd counts on six shells, each permitting 1, 3 or 5 electrons, is at most 1/8 in a paired determinant. Fixed-count maximizers show sharpness. An arbitrary unmeasured bath is allowed.

For any shell count $k$, the same sharp bound $2^{-\lceil k/2\rceil}$ was obtained for independent two-shell subsystems with overlapping shell labels. In general, only a weaker all-size bound was obtained below. The first unresolved sizes are seven with a bath and eight exhaustive shells.

## Covariance of the parity signs

Write $P$ for the occupied spinor projector, $U=I-2P$, $Z_i=(-1)^{N_i}$ and $a_S=E\prod_{i\in S}Z_i$. By counting, $a_S=\det_{\mathbb C}U_{S,S}$ with all spinors of the indicated shells included. Each is nonnegative by Kramers degeneracy. Write $a_i=a_{\{i\}}$, $C=\operatorname{Cov}(Z)$.

For any real weights, even the absolute covariances satisfy
$$
\sum_{ij}|w_i w_j C_{ij}|\le 2\sum_i w_i^2(1-a_i^2).
$$

To see this, expand the unit exterior product of the columns of $U$ belonging to shell $i$ in the basis of spinor subsets. Squared moduli sum to one by unitarity. The original subset carries weight $a_i^2$. Let $x_{ij}$ be the weight of all other subsets wholly in $i\cup j$. For fixed $i$ these sets of subsets are disjoint, hence $\sum_{j\ne i}x_{ij}\le 1-a_i^2$.

In the Laplace expansion of $a_{ij}$ by the columns of $i$, the unchanged subset gives $a_i a_j$. All remaining products use complementary subsets in $i\cup j$. Cauchy–Schwarz gives
$|C_{ij}|\le\sqrt{x_{ij}x_{ji}}$.
Summing $2|w_iw_j C_{ij}|\le w_i^2x_{ij}+w_j^2x_{ji}$ over unordered pairs and including the diagonal proves the claim. This step uses only the reflection and orthogonal shell partition.

For $A=\sum a_i$ and $B=\sum_{i<j}a_{ij}$ it follows that
$$
\operatorname{Var}(\sum Z_i)\le 2(k-\sum a_i^2),
\qquad B\le k/2 + A^2/2-\sum a_i^2.
$$
The one-sided second-moment bound gives
$$
Q=\Pr(\text{all odd})\le
\frac{2(k-A^2/k)}{2(k-A^2/k)+(k+A)^2}\le\frac{2}{k+2}.
$$
Indeed, for centered $X$ of variance $v$, applying Markov to $(X-v/t)^2$ gives $\Pr(X\le -t)\le v/(v+t^2)$ for $t>0$. Any six shells may also be retained alone for a bound of 1/8 at larger sizes.

## Exhaustive even partitions suffice

If $k$ is odd, odd counts require odd bath parity by even total charge. Append the bath as an extra shell. For even $k$, the bath must be even on the target event. Merging it into the last shell therefore only enlarges the event. In an exhaustive partition complementary moments coincide and
$Q=2^{-k}\sum_S(-1)^{|S|}a_S$.

- Two shells give $Q\le 1/2$ by either marginal.
- Four give $8Q=1-A+B/2\le2-A+A^2/8\le2$.
- Six give $32Q=1-A+B-\frac12\sum_{|S|=3}a_S\le4-A+A^2/3$. This is at most four up to $A=3$. For $A\ge3$ the one-sided bound gives at most $9/(9+81)=1/10$.

Thus the odd-count ceiling survives unrestricted summation through six. For eight exhaustive shells a fourth-order sum with positive sign remains. Pair covariance alone does not close this argument.

## Equality for exhaustive four and six

Equality requires $A=0$ and saturation of the covariance sum. Thus $\sum_{j\ne i}x_{ij}=1$ for every $i$. The exterior product for each shell can exit into only one other shell at a time. If the rows of $U_{:,i}$ in two different outside shells were nonzero, each of those two row groups would have complex rank at least two by time reversal. One independent row could be selected from each and extended to a full row basis. Its nonzero minor would have exited into two shells. Hence there is a unique outside neighbor, reciprocal by Hermiticity. The projector is block diagonal on matched shell pairs.

Conversely, an isolated pair with $a_i=0$ has odd parity on both shells with probability one half. Equivalently, the compressed projector has at least one eigenvalue one half. Additional fluctuating channels are allowed. A product over matched pairs attains equality.

## Arbitrary networks of independent bonds

Assume a direct sum of occupied projectors on orthogonal subshells, each term supported on one or two parent shells, with the bath included as needed. Parities of separate terms are independent by factorization of the counting determinant. Each two-shell term flips both signs with probability $p_e\le1/2$, otherwise neither. It can be sampled by activating edge $e$ with probability $2p_e$ and flipping an independent fair coin on each active edge.

For an exhaustive partition with $k$ vertices and $c$ active connected components including isolated vertices, the conditional all-odd probability vanishes if any component has odd size. Otherwise it is $2^{c-k}$. Each component supports precisely the even-parity patterns uniformly. After fixing coins outside a spanning tree, the tree coins are determined successively from the leaves for each admissible pattern. Thus $c\le k/2$ whenever success is possible. Merging a bath or adjoining it preserves the model. For general determinants the required orthogonal decomposition has not been established.

## Tests

[Parity controls](../code/parity.py) · [84 rows](../data_parity.jsonl) · [Network controls](../code/graph.py) · [12 rows](../data_graph.jsonl)

The first 32 comparisons used stored direct minor probabilities. Random quaternion rotations, weak mixing and balanced and polarized bonds were included. The minimum eigenvalue of twice the covariance diagonal minus the entrywise absolute covariance was above $-3\times10^{-15}$. Balanced disconnected pairs with two channels each attained the ceiling through ten shells. Joining these pairs by fair bonds gave $2^{1-k}$, also through ten. Numerical agreement beyond six is not a general proof.

## Record scope

Both records returned NOT_TOUCHED for the covariance and five/six-shell results. Broad equality wording returned MIXED on papers and the graph wording MIXED on own results. The specific six-shell equality argument and the active-component probability formula both returned NOT_TOUCHED on recheck. The elementary graph count is treated as known. Only the paper catalog was queried via check.py. Priority outside those records is unknown.
