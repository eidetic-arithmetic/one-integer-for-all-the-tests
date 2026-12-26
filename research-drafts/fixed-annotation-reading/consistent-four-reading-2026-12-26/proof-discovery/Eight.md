# Why eight groups improve the four-reading construction

26 December 2026 · [Problem and previous construction](Pair-Colors.md) · [Current upper bounds](Unrestricted.md) · [Exact arithmetic](eight.py)

A page in the distinguished part gets an infinite sequence of pairs
of three-bit labels. Two pages consult the first level where their
group labels differ. They use the other two labels at that level to
choose a sign. This small change raises the unconditional bound on
the [fixed binary four-reading problem](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md)
to

$$
\lambda\ \ge\
\frac{2478706166013970901909180459}{233600000000000000000000000}
>10.610899683.
$$

There is a converse. We optimize the **signed moment gain** exactly
over recursive splits with arbitrary finite branching, arbitrary
child masses and pairwise orthogonal centered sign functions at each
child. The optimum is $21/73$. Equality forces eight equal masses
at every genuine split and forces the affine geometry of eight points
on the contributing quartets. The restriction on sign functions is
substantial. The general signed moment problem and the unrestricted
four-reading optimum are open.

## The construction

Use the [same masks](Pair-Colors.md#what-to-keep-from-the-nine-page-witness)
and independent page colors with masses $a,(1-a)/2,(1-a)/2$. An
internal A pair has **one** mark B or C, encoded as a sign. Let
$F$ be its conditional mean given the two independent page labels,
symmetric and with zero row means. Conditional on all labels any
remaining randomness is independent across pairs. With $C$ the
mean product of $F$ around a four-cycle and $K$ the mean product
on all six pairs of four independent labels, the
[loss calculation](Pair-Colors.md#correlate-the-marks-without-changing-the-other-losses)
gives the mean score

$$
11-\frac{47a^4-64a^3+216a^2-112a+28}{32}
+\frac{a^4}{32}J(F),\qquad J(F)=5K-9C.
$$

The old rule [centered a quadratic sign](Pair-Colors.md#a-finite-rule-with-positive-gain)
by randomly changing some positive outcomes. Instead, save the ties
for a fresh use of the same construction. At each level give every
A page an independent uniform $y\in\mathbb F_2^3$ and an independent
uniform $x$ in the same space. At the first level with $y_i\ne y_j$
set

$$
F_{ij}=(-1)^{(x_i+x_j)\cdot(y_i+y_j)}.
$$

The unresolved event has probability zero, also conditional on
either page. Integrating the other $x$ gives zero row means. For
a finite implementation stop at depth $h$ and use an independent
fair sign on each still tied pair. Its conditional mean on a tie
is zero.

Average the first $x$ labels. At each vertex the sum of the incident
differences of $y$ must vanish. In a four-cycle this forces equal
opposite labels. Two distinct alternating labels contribute
$8\cdot7/8^4=7/512$. In the clique this forces the sum of the four
labels to be zero. Four distinct labels contribute
$8\cdot7\cdot6/8^4=42/512$ since the fourth is determined by the
first three. Two disjoint equal pairs give zero on averaging the
two independent internal signs. In both calculations all four
labels coincide with probability $1/512$, in which case we start
again. Thus

$$
C=7/511,\qquad K=42/511,\qquad
J=147/511=21/73.
$$

At depth $h$ the gain parameter is $(21/73)(1-512^{-h})$. Set
$a=285407/10^6$. By the [finite template theorem](../ops/repo-map-2026-12/reusable-mathematics/continuations/fixed-pages.tex#L81-L159),
for each $n\ge4$, $M_{n+3}$ is at least the displayed rational lower
bound on $\lambda$ times $\binom n4$. Indeed some template attains
at least the expectation at each depth. Pass to the limit at fixed
$n$. For the implementation and limit one never has to store an
infinite label.

## Which splits does the converse cover?

Each node has finitely many children of positive conditional masses
$p_i$ summing to one. Given a page in child $i$, for every other
child $j$ there is a sign $h_{ij}$ on the page. These functions
have mean zero and are pairwise orthogonal in that child. They need
not be jointly independent. Across children $i,j$ the rule is

$$
s_{ij}\,h_{ij}(u)h_{ji}(v),\qquad s_{ij}=s_{ji}\in\{-1,1\}.
$$

Inside child $i$ use a symmetric kernel $D_i$ bounded by one with
zero row means. It may use the very same page variables. A terminal
node uses the zero kernel. For an infinite recursion require the
probability that four independent pages are still together on a
nonterminal node at depth $h$ to tend to zero. In the construction
above $h_{ij}(x)=(-1)^{x\cdot(i+j)}$ and all $s_{ij}=1$.

**One-step inequality.** With these hypotheses, even for arbitrary
such $D_i$,

$$
J(F)\le \frac{21}{73}\left(1-\sum_i p_i^4\right)
          +\sum_i p_i^4 J(D_i).
$$

Iteration proves the converse, since $|J|\le14$. In particular if
a split of this kind beats $21/73$, one of its internal rules already
does so.

### The cycle costs and the quartet constraint

Write $F=A+D$ for the off-block and diagonal kernels, also viewed
as self-adjoint integral operators with the probability measure.
The cycle mean is the squared Hilbert–Schmidt norm of $F^2$.
Orthogonality makes $A^2$ block diagonal. On child $i$ its kernel
is $\sum_{j\ne i}p_jh_{ij}(u)h_{ij}(v)$. The terms $AD+DA$
are off-block and $\langle A^2,D^2\rangle=\|AD\|_{\rm HS}^2$.
Consequently

$$
C(F)\ \ge\ \sum_{i\ne j}p_i^2p_j^2+\sum_i p_i^4 C(D_i).
$$

A clique split $3+1$ gives a singleton with a cubed centered sign.
In a split $2+1+1$ a singleton sees a squared sign times a centered
one. In a $2+2$ split the four cross terms multiply to one and the
two independent inner terms average to zero. This accounts for
all mixed patterns with a repeated child except the all-in-one
contribution $\sum_i p_i^4K(D_i)$.

For four distinct children write $T_{ijkl}$ for the conditional
clique mean. Up to the six fixed signs this is the product at the
four vertices of the triple moments
$t_i(j,k,l)=\mathbb E_i h_{ij}h_{ik}h_{il}$. Fix $i,j,k$. Drop
the last two factors in the absolute product. Cauchy–Schwarz and
Bessel's inequality give

$$
\sum_{l\notin\{i,j,k\}} |T_{ijkl}|
\le
\left(\sum_l t_i(j,k,l)^2\right)^{1/2}
\left(\sum_l t_j(i,k,l)^2\right)^{1/2}\le1.
$$

The sums use the same distinct indices. For example at $i$ project
the unit function $h_{ij}h_{ik}$ onto the orthonormal family
$h_{il}$. Thus even a fractional completion has total mass at most
one for each ordered triple.

### Arbitrary masses

It remains to prove

$$
5\sum_{i,j,k,l\ {\rm distinct}} |T_{ijkl}|p_i p_j p_k p_l
-9\sum_{i\ne j}p_i^2p_j^2
\ \le\ \frac{21}{73}\left((\sum_i p_i)^4-\sum_i p_i^4\right).
$$

Polarize each quartic symmetrically. In each of the four slots use
$p_i=\int_0^1 {\bf1}_{p_i\ge t}\,dt$ with its own variable.
The four sets in any integrand are nested. By symmetry put them
in increasing order, with sizes $a\le b\le c\le d$. Empty sets
give zero. There are at most $a(b-1)(c-2)$ units of distinct
quartet mass by choosing three distinct indices and using the
completion bound on the fourth. Pair the slots in the three
possible ways for the cycle term. The polarizations of
$\sum_{i\ne j}p_i^2p_j^2$ and $(\sum p_i)^4-\sum p_i^4$ are
respectively $a(c+2b-3)/3$ and $abcd-a$. It suffices to check

$$
5(b-1)(c-2)-3(c+2b-3)\ \le\ \tfrac{21}{73}(bcd-1).
$$

Set $d=c$, which can only decrease the right side. The difference
is affine in $b$. At $b=1$ the left side is nonpositive. At $b=c$
the right side minus the left, times 73, is

$$
(c-1)(c-8)(21c-176).
$$

This is nonnegative for every positive integer $c$. Integrate.
This proves the one-step inequality.

### Equality recovers the geometry

At a genuine split equality requires equal masses. Otherwise
there is positive measure of nested quadruples with the first
three sets equal and nonempty and the last strictly larger. The
step $d=c$ is then strict. With equal masses the factorization
forces exactly eight children.

Now every triple saturates the completion inequality, and every
nonzero quartet has positive sign. In the proof of that inequality
one may keep the factors at **any two** vertices of a given triple.
For a nonzero quartet equality forces the absolute values of the
two omitted factors to be one. Permuting the triple and the fourth
vertex therefore gives absolute value one at every vertex. Each
triple has exactly one completion. At child $i$ this means

$$
h_{ij}h_{ik}=\pm h_{il}\quad\text{almost surely}
$$

for its completed quartet. Modulo constant signs the seven functions
together with the identity form an elementary abelian group of order
eight. Fix one child as zero and use this group there to label the
others by nonzero three-bit vectors. The contributing quartets
containing zero now sum to zero. In a contributing quartet omitting
zero, no three labels can sum to zero, since that triple already
has its unique completion. Given three independent labels, their
three pair sums are therefore forbidden as the fourth label, leaving
only their triple sum. This proves the asserted affine geometry.
It classifies the contributing quartets, without asserting uniqueness
of every underlying probability space. Equality in the cycle bound
also requires $AD=0$.

## Reproduce and try to beat it

Run `leancap-run python3 -B proof-discovery/eight.py` from the root.
It runs the [old local checks](lift.py#L117), directly averages the
first level on all $64^3$ translated triples, then checks the
recursion by a second sum over the $8^4$ group choices. It also
checks the factorization by interpolation and the final rational
arithmetic. The argument for arbitrary kernels is above.

**First missing hypothesis.** The recovery experiment suggested
looking for structure inside a part. It gives no reason for a cross
kernel to factor through one orthogonal sign at each end. A promising
way out of this class is to let the same sign face several neighbors,
computing the additional off-block entries of $A^2$ before spending
the extra clique correlations. A second is to change the pure AAA
masks. Keep the other masks legal and shared, and rederive the score
before optimizing its moments.
