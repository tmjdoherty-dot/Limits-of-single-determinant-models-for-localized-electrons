# Exact maximum for an odd number of monitored orbitals

**New to the queried record, unconfirmed · 2026-12-19**

The unmatched orbital must be bonded to the bath at the maximum. For three, five and seven monitored doublets the maximum probability of finding one electron on each is respectively one quarter, one eighth and one sixteenth. With no bath the probability is zero for odd size, by even total charge.

## Sharp bound

The [counting-polynomial construction](1_single_occupancy.md) is used. For a time-reversal-paired Slater determinant the vector of charges on $k$ monitored Kramers pairs is distributed as $X+Y$, with $X,Y$ independent copies of a binary sample with subset masses $p_S$. Write $m=\lceil k/2\rceil$.

For each cut $S,S^c$, let $A$ be the larger side, ties arbitrary. One sample pattern requires inclusion of all of $A$, the other exclusion of all of $A$. Applying both Hadamard bounds on **the same side** gives

$$
p_Sp_{S^c}\le\prod_{i\in A} n_i(1-n_i)\le 4^{-|A|}\le 4^{-m}.
$$

With $P$ the probability of simultaneous single occupation,

$$
P=\sum_S p_Sp_{S^c}
\le 2^{-m}\sum_S\sqrt{p_Sp_{S^c}}\le 2^{-m}.
$$

The last step follows from arithmetic–geometric mean. For $k=2m-1$, one member of a balanced dimer can be left unmonitored alongside $m-1$ fully monitored balanced dimers. Each supplies probability $1/2$ independently. A bath with one doublet suffices. Sharpness is over determinants with sufficient electron and hole capacity.

## Necessity at equality

Equality forces $p_S=p_{S^c}$ for every cut. Every supported cut must have sizes $m,m-1$, with the two totals equally likely. The restricted projector $K$ has eigenvalues $\lambda_j$ counted once per Kramers doublet. Setting every variable to $t$ in the auxiliary polynomial gives

$$
\prod_{j=1}^k (1-\lambda_j+t\lambda_j)
=\frac12 t^{m-1}(1+t).
$$

Thus there are $m-1$ eigenvalues one, $m-1$ zero and a single half. Write the full projector in blocks $K,C,C^\dagger,D$, with $C$ mapping bath into monitored space. From $CC^\dagger=K-K^2$ the range of $C^\dagger$ is exactly one bath doublet. It is an eigenspace of $D$ of eigenvalue $1/2$ by $DC^\dagger=C^\dagger(I-K)$. All remaining bath modes decouple.

On the enlarged set of $2m$ doublets there are exactly $2m$ electrons. Single occupation on the original sites forces single occupation on the added site. The even ceiling is therefore attained on the enlarged set. The [even equality theorem](1_single_occupancy.md) forces isolated balanced dimers, one of which meets the bath. Only a change of basis inside the bath was needed.

## Checks

- Direct Slater-minor sums in [shells.py](../code/shells.py) attained $2^{-m}$ for $k=1,3,5,7,9$ within $4\times10^{-16}$. Random rotations with five or seven monitored pairs stayed below it. [Data](../data_shells.jsonl)
- The uniform bound, odd equality and spectral reformulation returned NOT_TOUCHED for both records via check.py. Literature scope was the paper catalog only. Priority elsewhere remains unknown.
- The previous uniform inequality remains valid. Its strict odd-size case is resolved here.
