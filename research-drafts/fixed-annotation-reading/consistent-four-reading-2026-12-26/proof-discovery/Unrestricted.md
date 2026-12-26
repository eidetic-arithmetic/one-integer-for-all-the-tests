# How to price a pair graph without guessing its structure

[Four binary readings](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md) · [Lower construction](Pair-Colors.md) · [Tripartite ceiling](Tripartite.md)

Write $M_n$ for the largest size of a minimal failure in the
[fixed annotation problem](../ops/repo-map-2026-12/reusable-mathematics/continuations/fixed-pages.tex#L81-L159)
with $n$ pages, binary replies and four purchases. The replies
on each task can have arbitrary joint support. The policy may
adapt the order of purchases to the replies. Success on each
task depends on the unordered set of purchased pages.

**Theorem.** For all $n\ge4$,

$$
\frac{M_n}{\binom n4}
\le T+\frac{K}{n-3},\qquad
T=\frac{640093341904448167}{60000000000000000}<10.668222366,
\qquad K=2.642 .
$$

This improves both constants in the
[earlier estimate](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md#upper-bound-by-retaining-the-actual-triple).
There are **no hypotheses on the pair graph** or on the choices
of legal triple masks. The limit lies above 10.610899683 by
[using eight groups to mark internal pairs](Eight.md).
The sharper [tripartite estimate](Tripartite.md) still needs
$o(n^2)$ edits to complete tripartite.

## Which step travels?

The [first upper proof](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md#upper-bound-by-retaining-the-actual-triple)
prices two extensions of an ordered pair. It bounds every graph on
four pages separately. The graphs seen on overlapping sets of four
pages must themselves come from one graph. A distribution on the
small graphs need not have this property.

The [outside-page argument](Tripartite.md#use-an-outside-page-to-see-an-ordinary-graph)
has a step that needs only a symmetric bit on each pair and independent
sampling. It allows signed prices whose expectation on the induced
graph is nonnegative. There the bit came from looking at a triple
through one fixed outside page. **Use the pair graph itself.**
There is no need to choose colors or to require any perfect scores.
The calculation can see six positions in the graph while enumerating
triple masks on only four.

A second difficulty appears at finite $n$. The graph prices use
sampling with replacement. The original proof samples without
replacement. Keeping track of how equal sampled positions change
the graph allows us to charge that error and the pair-extension
variance on the same four pages.

## The two prices

Normalize the singletons to 0. An edge means that the pair retains
both 01 and 10. A nonedge retains 00. On each triple choose any
minimal cover of its predecessor lines and use it everywhere.
On four positions let $k$ be the largest size of a minimal cover of
the resulting lines. The finite template theorem bounds the required
ratio by the largest average $k$ on distinct four-sets.

Use each of the three entries of the [integer data](unrestricted.json)
in turn. Take the integer vector in `pairs` indexed first by
$e_{ij}$ and then by the lexicographic rank starting at zero of

$$
(e_{ih},e_{jh},\text{mask of the triple in the order } i,j,h)
$$

among the legal choices. Divide by $10^8$ to obtain $v(i,j,h)$.
The bit of the mask for $(x,y,z)$ is in position $x+2y+4z$.
There are 14 or 17 choices according as $e_{ij}=0$ or $1$.

For any four positions let $d(i,j,h,l)$ be the entry of `delta` for
their pair graph divided by $10^9$. Use lexicographic edge order
starting at the least significant bit. Give two positions with
the same page a nonedge. This is a symmetric bit of the pages.
The [signed graph test](Tripartite.md#a-signed-graph-adjustment-with-nonnegative-mean)
applies unchanged to the `graphs` data. For every graph on six
positions it bounds the average $d$ on its fifteen four-sets below
by a sum of averaged scalar products. In an independent sample
both continuations of each fixed ordered root have the same
conditional law and are independent. Thus

$$
\mathbb E_{\rm iid} d \ge 0.
$$

That test includes repeated page identities, since these still
induce a graph on the sampled positions.

## Keep the price of each repetition

In the next display brackets denote averaging over the 24 orders
$(i,j,h,l)$ of a fixed four-set of distinct pages. Write
$v_h=v(i,j,h)$ and similarly for $v_l$. For each certificate put

$$
\begin{aligned}
B &= k+[v_h\cdot v_l]+[d(i,j,h,l)],\\
U &= [\|v_h\|^2 + 6d(i,i,j,h)],\\
V &= [4d(i,i,i,j)+3d(i,i,j,j)],\\
W &= [d(i,i,i,i)].
\end{aligned}
$$

Let $\mathbb E$ average over uniform distinct four-sets, and set
$m=n-3$. Then

$$
 \mathbb E k \le
 \mathbb E\left(B+\frac{U}{m}+\frac{V}{m(m+1)}
                 +\frac{W}{m(m+1)(m+2)}\right).
$$

Indeed, given $i,j$, the expected product of vectors sampled
without replacement from the remaining $n-2$ pages, plus
$\mathbb E_h\|v_h\|^2/m$, is $(n-2)\|\mathbb E_h v_h\|^2/m$.
This uses the same triple reply on every extension. For the graph
terms split independent sampling by the equality partition of the
four positions. The numbers of partitions for types
$1111,211,31,22,4$ are $1,6,4,3,1$. Each partition with $r$
blocks has probability $(n)_r/n^4$, using falling factorials.
Divide by the probability of four distinct pages. The resulting
expectation is exactly the graph part of the right hand side.

For $m\ge8$, set

$$
 A=U+\frac{\max(0,10V+W)}{90}.
$$

Since $W\ge0$ in all three tables,
$(V+W/(m+2))/(m+1)\le\max(0,V+W/10)/9$.
So $\mathbb E k\le \mathbb E(B+A/m)$.

## One polynomial for all library sizes

Give the three certificates subscripts $0,1,2$. Write $y=m-8$.
Use nonnegative weights $y^2,45y,450$ on the three upper bounds.
After multiplying the desired inequality by
$m(y^2+45y+450)$, it suffices that the following polynomial have
nonnegative coefficients for every local assignment.

$$
 y^2\big((8+y)(T-B_0)+K-A_0\big)
 +45y\big((8+y)(T-B_1)+K-A_1\big)
 +450\big((8+y)(T-B_2)+K-A_2\big).
$$

The [coefficient test](unrestricted.py#L76) multiplies by
$90\cdot24\cdot10^{16}$. The coefficient minima, from highest
degree to constant, are

$$
0,\quad 6486994441000740,\quad 294331247514428400,\quad
2951124986614698000.
$$

In particular $T$ suffices even before taking the other weights
into account in the limit. For $1\le m\le7$ use $k\le11\le T+K/7$.
This proves the theorem.

## Search and verification

To find the data, first minimize an upper bound on $B_0$ subject
to the six-position graph tests. The scalar products are entries
of positive semidefinite matrices. With the first witness fixed,
the four coefficient conditions give a second semidefinite problem.
For the maximum in each $A$ impose both linear inequalities.
Varying the two positive weights changes the finite correction.
For example the simpler linear weights $y,16$ gave a correction
near $2.94/m$ in the search. Quadratic weights allow a second
adjustment term that vanishes at infinity. Round matrix factors to
integers and add the smallest common integer shift that makes every
graph margin nonnegative. All claims use the resulting integer
arrays. The search gives no optimality claim for either constant.

Run with Python and NumPy from the repository root.

~~~sh
leancap-run python3 -B proof-discovery/unrestricted.py
leancap-run python3 -B proof-discovery/unrestricted_check.py
~~~

* The [first test](unrestricted.py#L92) checks all 15,201 labeled
  assignments, generates the ordered vector keys from the covers
  and uses [maximal independent sets](cube_check.py#L12) for $k$.
* The [second test](unrestricted_check.py#L51) uses
  [the earlier line recursion](../ops/repo-map-2026-12/reusable-mathematics/continuations/profiles.py#L19-L35)
  on 2,769 assignments up to pair graph symmetry and the earlier
  lists of vector keys. It computes the required slope as the
  largest of $8(B_i-T)+A_i+c_i(B_{i+1}-T)$ with $c_0=45,c_1=10$
  and the last term omitted for $i=2$. This gives
  $951011883425983321/360000000000000000<2.642$.
* Both read the same rounded data and use the same function for
  pair Gram matrices. The [first graph test](tripartite.py#L43)
  sums over all vertex orders. The [second](tripartite_check.py#L43)
  generates the orbits by adjacent swaps. Each checks all $2^{15}$
  graph codes. The three minimum graph margins, in the integer units
  used [here](Tripartite.md#a-signed-graph-adjustment-with-nonnegative-mean),
  are $6340401360000000000$, $1029041856000000000$ and
  $3959364816000000000$.

A remaining obstruction is that even a realizable distribution
of pair graphs can be coupled to local triple choices that cannot
coexist on five pages. The first question is which of the cheap
four-page choices extend at all. A second is whether their
frequencies can be those of one common extension.
