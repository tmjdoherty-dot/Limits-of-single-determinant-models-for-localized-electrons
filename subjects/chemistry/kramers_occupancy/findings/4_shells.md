# Sharp localization bound for atomic shells

The restriction to specified odd charges was removed in the [unrestricted parity theorem](10_all_shells.md).

**New to the queried record, unconfirmed · 2026-12-19**

Any specified odd electron count can be targeted in each of several shells, irrespective of how those electrons are arranged inside a shell. For example, at most one quarter of a paired determinant can have the specified counts $p^5,d^7,f^3$ simultaneously, measured by squared norm. An unmeasured bath is allowed.

## Statement

Take $k$ disjoint orthogonal time-reversal-invariant subspaces, shell $i$ containing $d_i$ Kramers pairs. For $0\le r_i<d_i$ integral, let $Q$ be the probability of $N_i=2r_i+1$ for every $i$ in a time-reversal-paired Slater determinant. Write $u_i$ for the upper tail above $r_i$ of a sum of independent Bernoulli variables with parameters the eigenvalues of the projector compressed to shell $i$, counted once per Kramers pair. Then

$$
Q\le\min\left\{2^{-\lceil k/2\rceil},\ \prod_i\sqrt{2u_i(1-u_i)}\right\}.
$$

The uniform bound is attained for every admissible list of shell sizes and odd targets when filling and bath are free. In each shell $r_i$ spectator pairs are filled, one active pair is retained and the rest are empty. The active pairs are linked by balanced dimers, one to a bath pair for odd $k$. Filled and empty spectators give no fluctuations. Polar dimers saturate the second bound for even $k$. Unitary changes of Kramers bases inside a shell leave the observable unchanged.

Only the number of specified **odd** charges is needed. Additional restrictions on other shells can be discarded for an upper bound. Even targets alone allow probability one.

## Proof by crossing a threshold

Apply the [auxiliary sample construction](1_single_occupancy.md) to all individual doublets including the bath. Let $L_i$ count the selected pairs of shell $i$ in one sample and $L'_i$ in its independent copy. The physical vector has the distribution of $L+L'$. The marginal polynomial of $L_i$ is the product of the linear eigenvalue factors by the same restriction argument as in [the odd case](3_odd.md).

Set $B_i=1_{\{L_i>r_i\}}$. The event $L_i+L'_i=2r_i+1$ implies $B_i+B'_i=1$. The converse can fail. The vector $B$ has negatively associated coordinates, as proved below. Consequently for any subset $A$,

$$
\Pr(B_A=\mathbf 1)\le\prod_{i\in A}u_i,\qquad
\Pr(B_A=\mathbf 0)\le\prod_{i\in A}(1-u_i).
$$

Write $b_S$ for the probability that precisely the thresholds in $S$ were exceeded. Applying the two bounds to the larger of $S,S^c$ gives
$b_S b_{S^c}\le 4^{-\lceil k/2\rceil}$. The odd-case argument bounds the probability of opposite threshold vectors. The charge-dependent proof in [steps 2–3](1_single_occupancy.md) uses only these two inclusion inequalities and therefore applies verbatim with masses $b_S$ and marginals $u_i$. This proves both inequalities. The $u_i$ are auxiliary tail probabilities. The product formula does not substitute physical probabilities of exact shell charges for $2u_i(1-u_i)$.

## Negative association, with proof

The required fact is that two increasing indicators $A,B$ on disjoint coordinate sets of the full auxiliary sample have nonpositive covariance. The proof is included to avoid dependence on an external literature lookup.

**Properties under conditioning and tilting.** If the occupied space has quaternion dimension $h$, the full sample selects $h$ doublets. In the complex Kramers representation of the occupied isometry $V$, its mass on $S$ is $|\det_{\mathbb C} V_S|$ for $|S|=h$ (both rows per doublet). This follows by setting all other variables to zero in the counting determinant. Thus supported sets are bases of the quaternion row space. If a supported set contains $i$ and another excludes it, some replacement of $i$ by a row from the latter set is a basis. Indeed the remaining $h-1$ rows span a proper hyperplane. This exchange preserves any commonly pinned coordinates.

Positive reweighting by $\prod_j t_j^{X_j}$ is obtained by scaling both rows of pair $j$ by $\sqrt{t_j}$ and orthonormalizing the columns. The latter changes every mass by the same factor. Pairwise covariances of distinct coordinates are nonpositive, since they are minus the squared quaternion norms of the off-diagonal projector entries. Pinning coordinates of positive-probability events is a limit of such tilts towards zero or infinity. Thus after any pins and further positive tilts, the remaining sample still has fixed size, the exchange property and nonpositive pairwise covariances.

**Induction.** Induct on the number of unpinned coordinates, uniformly over all such laws. The assertion is immediate for at most one. For any free coordinate $j$, the mean conditional covariance of disjoint increasing indicators given $X_j$ is nonpositive by induction. Hence if their covariance were positive, every free coordinate would have to be nonconstant and

$$
\operatorname{Cov}(A,X_j)\operatorname{Cov}(B,X_j)>0
$$

by total covariance, since the between-group term is that product divided by $\operatorname{Var}(X_j)$.

First take $A=X_i$. If its covariance with $B$ were positive then $\operatorname{Cov}(B,X_j)<0$ for every $j\ne i$ by pairwise nonpositivity. This argument continues to hold under all tilts of the other coordinates in an open neighborhood of one, and any positive tilt of $i$ since the difference of the two conditional means of $B$ is unaffected by that tilt.

Take the tilt of $i$ to zero or infinity. In each conditional law all remaining covariances with $B$ are nonpositive and sum to zero by fixed size. Thus each is zero throughout that neighborhood. These covariances are the derivatives of the conditional mean of $B$ with respect to the other log tilts. Each conditional mean is therefore constant on an open set. Clearing the normalizing polynomial and comparing coefficients shows that $B$ is constant on each conditional support. Positivity would require $B=1$ throughout $X_i=1$ and $B=0$ throughout $X_i=0$. Exchanging $i$ for another row only adds a coordinate seen by $B$ or leaves its arguments unchanged. This contradicts monotonicity.

For general $A,B$, each coordinate lies outside the arguments of at least one of them. The singleton result makes at least one covariance nonpositive. Strict positivity of the product would then force both negative at every coordinate, contradicting fixed size. This completes the induction. Decreasing indicators follow by negating both centered indicators. Thresholds on disjoint shells are increasing functions of disjoint sets, as required.

## Parity without a specified charge

For one shell, $\Pr(N_i\ \mathrm{odd})=[1-\prod_j(1-2\lambda_{ij})^2]/2\le1/2$ by setting the counting variable to $-1$. Thus the sharp uniform bound also holds for unrestricted odd parity on one or two shells. For more shells an exact evaluation is available by inclusion of parity signs,

$$
\Pr(\text{all odd})=2^{-k}\sum_{A\subseteq[k]}(-1)^{|A|}
\det_{\mathbb C}(I-2K_{\cup_{i\in A}i}).
$$

Here the subscript denotes the union of the selected shells. Unrestricted parity is not monotone in $L_i$. The exponential bound for a prescribed charge vector is not established by this proof for the union over odd vectors. In the two-hole dihalogen model, odd counts on both shells already imply exactly five on each.

## Controls and scope

[Direct minors and independent half-samples](../code/shells.py) were checked in 32 cases, including 24 quaternion-mixed controls. The largest random ratio to the sharp uniform ceiling was 0.27621 rounded up. Four shells with charges $(3,1,3,1)$ gave 0.25 for balanced bonds and 0.11621 for polar bonds, saturating the respective bounds after within-shell rotations. In one random two-shell example the exact target, opposite thresholds and odd parity gave 0.01195, 0.04839 and 0.25445 respectively. [Saved data](../data_shells.jsonl)

The prescribed-charge, threshold and unrestricted-parity questions returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only. Priority elsewhere remains unknown.
