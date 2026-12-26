# Arbitrary triple choices on a tripartite pair graph

**Theorem.** In the [binary four-reading model](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md#a-choice-available-in-the-middle),
suppose the normalized pair graph differs from a complete tripartite
graph on a fraction $e$ of all pairs. Write $\bar k$ for the mean
maximum last cover size on four distinct pages and
$p=n(n-1)(n-2)(n-3)/n^4$. For $n\ge4$, with $U=10^9$ and $6T=2334083692$,

$$
\bar k\ \le\ 4+\frac{7-T/U}{p}+42e.
$$

In particular for $e=o(1)$ the limiting upper bound is **$15916479077/1500000000<10.610986052$**.
Part sizes and all legal triple choices are arbitrary. The hypothesis
on three-color four-sets in the [earlier bound](Perfect.md) drops out
entirely. The [six-bit construction](Pair-Colors.md) is within
$0.000105514$ of this bound. A larger fixed gain over that construction
would require positive edit distance from every complete tripartite graph.
The unrestricted problem remains open.

## Use an outside page to see an ordinary graph

A difficulty in a six-page calculation is the number of triple
assignments. Already two pages of each color allow $4^{12}5^8$
assignments. Here is how we use even **seven** pages for one part of
the argument. Fix an outside page $h$. On pages of a single other
color put an edge at $ij$ if the mask on $ijh$ is 22. This reads one
bit from a triple and gives a graph. No uniformity in $h$ is needed.

We certify a signed adjustment on four-vertex graphs whose expectation
is nonnegative by testing graphs on six vertices. The adjustment can
then be used on **five** pages including $h$. Combined with squares of
conditional expectations on five pages, it leaves very few assignments
cheap enough to participate in a six-page counterexample. We match
these assignments on their common triples.

## Sampling and labels

For now assume the pair graph is exactly tripartite. Draw pages
independently with replacement. Choose a legal mask once for every
three-page multiset with repetitions as well. Use the same choices
each time those pages occur. The bound for independent sampling below
holds with arbitrary common sampling weights on the pages.

Singletons retain zero. Like colors retain $00$, unlike colors
both $01,10$. A triple's word $(x,y,z)$ has index $x+2y+4z$.
Use the colors $0,1,2$, sort each triple by color and number its
possible masks from zero in the following lists.

| Colors | Masks in label order |
| --- | --- |
| All equal | 1, 22 |
| Repeated color first | 22, 24, 103, 105 |
| Repeated color last | 22, 66, 61, 105 |
| All distinct | 22, 60, 90, 102, 104 |

The [cover enumeration](cube_check.py#L12) gives precisely these lists
and the maximum size $k$ of a minimal cover of the four families of
lines coming from the four triples. Equivalently, take the complement
of a maximal independent set in the graph of lines on binary words.
Every mask in the table is symmetric on positions of like color.
On three distinct colors labels $1,2,3$ ignore respectively the bit
of color $0,1,2$. They follow that color under any color permutation.
All other labels stay fixed. Thus the table also specifies how to
transport labels when sorting a sample or renaming colors.

## The five-page inequality in expectation

Put $U=10^9$, $T=2334083692/6$. Let $F$ be five sampled positions.
In the sums below, $Q$ runs over four positions in $F$, $R$ over
three positions, and $h,\ell$ are the two positions outside $R$.
Define an integer

$$
J(F)=\left\lfloor U\left(
  \frac15\sum_Q(11-k(Q))-\frac1{10}\sum_R G_R(h,\ell)
\right)\right\rfloor-D(F).
$$

Here $G_R$ is a sum of averages of scalar products. Each product
uses the same function of the fixed root $R$ and one extra page in
both slots. Conditional on the three root pages the two extra pages
are independent with the same law. Thus each product has expectation
equal to the squared norm of a conditional mean, averaged over roots.
We specify the functions below.

The term $D(F)$ vanishes unless exactly four positions have one color
and the remaining page has another. In that case form the graph above
on the four like-colored positions using the remaining page. Set
$D(F)=\delta(H)$ for this graph $H$, using the integer table
`delta` in the [certificate](tripartite.json). We prove
$\mathbb E D(F)\ge0$ below. Hence

$$
\mathbb E J(F)\ \le\ U\,\mathbb E(11-k).
$$

The [finite test](tripartite.py#L328) establishes that on **every**
six-position assignment of colors and legal labels,

$$
\sum_{F\in\binom{[6]}5}J(F)\ \ge\ 6T.
$$

By exchangeability this gives $\mathbb E J(F)\ge T$. In particular
$\mathbb E k\le 11-T/U=15916479077/1500000000$.

For uniform sampling, the four pages are distinct with probability
$p$. On every assignment $4\le k\le11$, as checked on all 15,201
labeled four-page assignments with arbitrary pair graph
[here](tripartite.py#L315). Consequently $p\bar k+4(1-p)\le 11-T/U$.
To handle pair errors, correct the pairs and choose new legal masks on
the affected triples. A uniform four-set contains a changed pair with
probability at most $6e$. Its score changes by at most seven. This
proves the theorem.

## A signed graph adjustment with nonnegative mean

Encode a graph on ordered vertices as an integer with its edge bits
in lexicographic order of pairs, starting at the least significant bit.
The [graph check](tripartite.py#L43) first verifies invariance of
$\delta$ under all vertex permutations. For every six-vertex graph
$H$ it then checks

$$
\frac1{15}\sum_{Q\in\binom{[6]}4}\frac{\delta(H[Q])}{U}
\ \ge\
\frac1{720}\sum_{\pi\in S_6}\sum_{r\in\{0,2,3,4\}}
 v_{\pi,r}\cdot v'_{\pi,r}.
$$

In the order $\pi$, take the first $r$ vertices as ordered roots.
Set $m=\lfloor(6-r)/2\rfloor$. The next $m$ vertices and the
following $m$ vertices give the two continuations separately.
Each entry of `graphs` gives $r$, a root graph code and a matrix.
If the key is absent use zero vectors. Otherwise read the row for
each continuation and divide by $10^8$. To index a row, place roots
first and read all edge bits having at least one endpoint in the
continuation, in lexicographic pair order. Take the lexicographically
least word over permutations of that continuation, keeping the roots
fixed. Index rows in increasing order of the distinct resulting words.

Now condition on the position and identity of the outside page and
the common color of the other four. Draw six independent pages of
that color and apply the displayed inequality to their graph. Each
four-vertex marginal has the required law. For each fixed order and
roots the two continuations are conditionally independent and
identically distributed. This makes the expected right side
nonnegative, proving the claim about $D$. The same argument works
for any symmetric binary relation on independent samples.

The checker covers all $2^{15}$ graphs by permuting 156 representatives.
After clearing denominators by $720U(10^8)^2$, the minimum difference
is $3786770880000000000$.

## The vectors on triples

The [remaining matrices](tripartite.py#L175) are in `vectors`.
All entries are divided by $A=10^7$. Each $G_R$ is the sum of a
triple contribution and a pair contribution.

* For an ordered root triple, record its color word and its label.
  Carry these to one of the following types by permuting both root
  positions and colors, transporting labels as above.
  Use the last nine matrices, in this order.

  $$
  (000,0),(000,1),(001,0),(001,1),(001,2),(001,3),
  (012,0),(012,4),(012,1).
  $$

  A continuation is the extra page's color followed by the labels
  of its triples with root pairs $01,02,12$ in that order. Index
  matrix rows in lexicographic order of all legal continuations.
  For each relabeling use it on both continuations and take the
  scalar product of their rows. Average over all relabelings to
  the displayed types.
* Choose one of the three root pairs. Give its two sorted colors
  followed by the color of the remaining root page. Carry this word
  by a color permutation, sorting the pair again, to one of
  $000,001,010,012$. Use the first four matrices in this order.
  Rows are indexed lexicographically by the extra page's color and
  the label of its triple with the chosen pair. Average the scalar
  product over the admissible color permutations and over the
  three pair choices.

A common relabeling of the two continuations preserves the
conditional square argument. The averages also make $J$ independent
of the ordering of positions and naming of colors.

## Replay and size of the search

From the repository root with NumPy installed, run
`leancap-run python3 -B proof-discovery/tripartite.py`.
The [checker](tripartite.py) uses the [integer data](tripartite.json)
and [cube enumeration](cube_check.py). No optimization solver is needed.

The [five-page loop](tripartite.py#L227) fixes color multiplicities in
decreasing order, sorts the positions by color and enumerates every
triple assignment. Integer entries represent $72A^2G_R$. The factor
72 comes from six times the triple term plus twice each of three
pair terms, then summing the average over root symmetries with weight
12. Each pair has one or two color maps and the number of root
symmetries divides 12. The numerator for the floor is therefore
$144A^2\sum_Q(11-k(Q))-\sum_R 72A^2 G_R$, divided using floor
division by $720A^2/U$.

The checker bounds each row's squared norm before scaling by
24 times the square of the scale. Cauchy–Schwarz bounds every partial
dot product in absolute value by the same quantity. The numerator
above is bounded in absolute value by
$(144\cdot55+10\cdot72\cdot48)A^2<2^{63}$.
The signed table has absolute entries at most $10U$.
Graph sums after taking dot products and the sums of six face values
use Python integers.

Among 4,174,848 five-page assignments the minimum $J$ is
$w=380029293$. Any violating six-page assignment must have **every**
five-page face below $6T-5w=433937227$. Only 9,063 five-page
assignments meet this threshold. The [join](tripartite.py#L269)
returns the labels to the actual colors of each face and matches
faces in order of omitted position $5,4,0,1,2,3$ with positions
numbered from zero. Each new face must agree on every previously
specified triple and fills in its own remaining labels. This visits
all possibilities with six surviving faces. The table gives the
counts and minimum sums. The target is $6T=2334083692$.

| Color multiplicities | Assignments | Minimum sum |
| --- | ---: | ---: |
| 6 | 50,334 | 2334084636 |
| 5+1 | 2,627 | 2334084146 |
| 4+2 | 6,305 | 2334084088 |
| 4+1+1 | 7,441 | 2334083692 |
| 3+3 | 12,399 | 2334084108 |
| 3+2+1 | 12,154 | 2334083898 |
| 2+2+2 | 18,387 | 2334084184 |

The [second check](tripartite_check.py) shares the five-page table
with the first. It computes graph orbits by adjacent swaps, checks
the action on masks directly and evaluates both averages over root
labelings from their definitions. For the last step it reverses the
tie order for the colors, then extends **one triple at a time**.
At each step it intersects the available labels from the three faces
containing that triple. Run
`leancap-run python3 -B proof-discovery/tripartite_check.py`.
Both joins give the same 109,647 assignments by count and the
same minimum in every row. The minimum is attained on a $4+1+1$
sample. This proves sharpness for the particular six-face inequality,
leaving open whether such samples can coexist in larger templates.

This last reduction uses only a uniform lower bound on individual
face values and agreement on shared variables. It can be used whenever
a sum of overlapping local scores must exceed a threshold and few
local assignments come close to the individual minimum.
