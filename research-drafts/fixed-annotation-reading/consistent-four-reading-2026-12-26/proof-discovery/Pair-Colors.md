# A color on a pair raises the four-reading lower bound

**Later on 26 December.** [Eight groups](Eight.md) gives a sharper
unconditional lower bound of **10.610899683** by keeping these masks
and changing the joint law of the marks. The earlier rule below is
also used by the [prospective recovery experiment](pair-study/README.md).

[The task](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md)
· [What happens on nine pages](Nine.md)
· [Why one mask per color pattern stops earlier](README.md#can-recoloring-triples-improve-the-four-page-construction)

**Theorem.** For adaptive purchases of four distinct pages with fixed
binary replies, let $M_n$ be the largest cardinality of an
inclusion-minimal family of tasks defeating every policy, in the
fixed-annotation model of the linked problem. Then

$$
\lambda=\lim_{n\to\infty}\frac{M_n}{\binom n4}
\ \ge\ \frac{93984282732099467390736533}{8857350000000000000000000}
\ >\ 10.610880537 .
$$

In fact for every $n\ge4$, $M_{n+3}$ is at least this fraction times
$\binom n4$. The three extra pages matter in this finite statement.
The [unrestricted upper certificate](Unrestricted.md)
gives $\lambda<10.668222366$.

The [conditional upper bound](Tripartite.md) is below 10.610986052 if
the pair graph differs from complete tripartite in $o(n^2)$ places.
It allows arbitrary masks. With almost every three-color set scoring
eleven, [duplicating positions](Perfect.md#duplicate-a-positive-density-pattern)
explains the appearance of a shared mark.
This construction satisfies both conditions. Under those conditions
the possible further gain is less than 0.000119.

## What to keep from the nine-page witness

The small optimum contains information beyond its score. In one part,
each of three pairs makes a different choice available to all outside
pages. Two pairs point one way and the third points the other way. The
choice belongs to the **pair**, so every occurrence of that pair must
use it. It is possible to extend this feature to arbitrarily many
pages even though the small pattern itself cannot hold on every triangle.

Color the pages independently with probabilities $a,b,b$ for $A,B,C$,
where $b=(1-a)/2$. Use the complete tripartite pair graph. Thus a pair
of like colors retains $00$, a pair of different colors both $01,10$.
Singletons retain zero. Give **each pair of A pages** a mark B or C by
a rule to be specified. In part order, index a triple word by
$x_1+2x_2+4x_3$ and record a set of words by its bit mask. Use these
choices.

| Triple | Mask |
| --- | --- |
| ABC | 60 |
| AA with one outside page | 22 when the mark equals its color, 105 otherwise |
| AAA | 1 when the three marks agree, 22 otherwise |
| BBB or CCC | 1 |
| Any remaining triple | 105 |

Every mask here is a minimal cover of the preceding lines. Each word
in a minimal cover is alone on some line, so by induction its order can
be reached by unique replies. Optimize the last minimal cover separately
on each four-set. Its size $k$ is a valid score. The
[finite template theorem and proof](../ops/repo-map-2026-12/reusable-mathematics/continuations/fixed-pages.tex#L81-L159)
give $M_{n+3}\ge L_n$ for the optimum template sum $L_n$. A random
consistent assignment of expected score $s$ on each four-set gives
$L_n\ge s\binom n4$. Independence of scores on different four-sets
is unnecessary. This proves the asserted finite and limiting
comparisons as soon as the mean is calculated.

## Why complementary choices appear

Fix all rainbow masks at 60 and suppose each part has at least two pages.
Require $k=11$ on every four-set of three colors. The
[local calculation](lift.py#L93) gives the complete possibilities for
the two faces of such a set which have just two colors.

| Set | Masks in face order |
| --- | --- |
| AABC | $(22,105)$ or $(105,22)$ |
| ABBC | $(105,105)$ |
| ABCC | $(105,105)$ |

Fix the A pair and vary the B and C pages independently. Every B choice
is the complement of every C choice. Each side is therefore constant,
giving exactly one mark per pair. Conversely any marking works. Giving
AAB and AAC separate fresh choices would allow $(22,22)$ and $(105,105)$,
with respective scores 7 and 8. This argument imposes nothing on pure
triples. Our rule for those is a further choice.

## Independent marks

First use independent fair marks. Here is the exact distribution,
obtained by enumerating at most six pair marks.

| Type | Score and probability | Mean loss from 11 |
| --- | --- | ---: |
| AAAA | 4 with $2/64$, 7 with $30/64$, 8 with $32/64$ | $115/32$ |
| BBBB, CCCC | 4 | 7 |
| AAAB, AAAC | 8 with $1/8$, 10 with $6/8$, 11 with $1/8$ | $9/8$ |
| AABB, AACC | 10 and 11 with $1/2$ each | $1/2$ |
| All others | 11 | 0 |

For example let $Z$ be the number of monochromatic triangles of marks
on four A pages. The 64 assignments give $Z=0,1,2,4$ respectively
18, 32, 12, 2 times. The scores are $7,8,7,4$, respectively. A triple
of agreeing marks on three A pages gives scores 8 and 11 in some
order for the two outside colors. Otherwise both scores are 10.

Weighting the types by their multinomial probabilities gives mean loss

$$
D(a)=\frac{115}{32}a^4+14b^4+9a^3b+6a^2b^2
=\frac{47a^4-64a^3+216a^2-112a+28}{32}.
$$

Already $a=285334/10^6$ gives $11-D(a)>10.610840064$. The derivative
has numerator $47a^3-48a^2+108a-28$ over 8 and the second derivative
is positive. This optimization applies to this one-parameter rule only.

## Correlate the marks without changing the other losses

Independently give each A page a uniform label in a finite set.
Conditional on all labels, sample the pair marks independently. Encode
B by $+1$ and C by $-1$. Let $F(x,y)$ be the conditional mean mark on
a pair of labels $x,y$, symmetric and of mean zero in $y$ for each $x$.

The single-mark distribution is fair. Each pair of incident marks is
independent since on conditioning on the shared vertex they are
independent fair bits. A triangle of marks is monochromatic with
probability $1/4$, by expanding the indicator of three equal signs as
one quarter of one plus the three pair products. Since the two outside
colors have the same mass, the sum of the AAAB and AAAC contributions
stays fixed even if the two monochromatic triangles have different
probabilities. Only the AAAA contribution can change.

For independent uniform labels $x_1,\ldots,x_4$, write
$F_{ij}=F(x_i,x_j)$ and

$$
C_4=\mathbb E F_{12}F_{23}F_{34}F_{41},\qquad
K_4=\mathbb E\prod_{i<j}F_{ij}.
$$

Two particular triangles in the four-set are both monochromatic with
probability $(1+C_4)/16$. Indeed fix their common edge, its labels
$x,y$ and its sign. A new vertex completes the triangle in that sign
with probability
$(1+\mathbb E_z F(x,z)F(y,z))/4$. Square and average. The linear term
vanishes by the zero row means. For all six marks to agree the
probability is $(1+3C_4+K_4)/32$. Expand the sum over signs of the
products of the six conditional probabilities. Only even edge subsets
survive, and a vertex of degree one gives zero after integrating its
label. The remaining subsets are the empty set, the three four-cycles
and the whole clique.

On the four possible values of $Z$ the score is exactly
$7+Z-2\binom Z2+5\mathbf{1}_{Z=4}$. Here $\mathbb E Z=1$ and
$\mathbb E\binom Z2=6(1+C_4)/16$. Four monochromatic triangles force all
six edges to agree. Hence the new score averaged over **all** four-sets
is

$$
11-D(a)+a^4\frac{5K_4-9C_4}{32}.
$$

This identifies the next experiment. A gain needs a signed clique
moment more than $9/5$ times the signed cycle moment. Adding ordinary
blocks of constant signs need not do that.

### A finite rule with positive gain

Use six-bit labels. For $t=x+y$ with bitwise addition modulo two let

$$
Q(t)=t_1t_2+t_3t_4+t_5t_6\pmod2.
$$

When $Q(t)=0$ use B with probability $8/9$. Otherwise use C. Thus
$9F$ is 7 or $-9$. There are 36 inputs of the first kind and 28 of the
second since the sign sum is $(3-1)^3$. The row means vanish. The
reason to try a quadratic sign is that the sum of its six pair values
on a four-set equals $Q(x_1+x_2+x_3+x_4)$ modulo two. Expand the
quadratic and note that each vertex occurs three times and each cross
term once.

For the actual centered rule one may translate the first label to
zero and sum over only $64^3$ triples, allowing repeated labels. The
[integer sums](lift.py#L74) give

$$
C_4=\frac7{729},\qquad K_4=\frac{9982}{177147},\qquad
\frac{5K_4-9C_4}{32}=\frac{34601}{5668704}.
$$

Substitute $a=14269/50000$ to obtain the fraction in the theorem.
$\square$

## Reproduction and next questions

Run `python3 -B proof-discovery/lift.py`. The [averaging code](lift.py#L27)
assigns each pair once, restricts to the three marks of each face, tests
the triple choice and [enumerates maximal cliques](cube_check.py#L13)
in a cube graph's complement to score the last cover. More explicitly,
a line is an edge of the cube. The complement of a minimal cover is a
maximal independent set of the graph with words as vertices and lines as edges. The code lists
it as a maximal clique in the complementary graph. The
[verification](lift.py#L117) checks every type, the loss polynomial
at five rational points and both lower comparisons without floating
point decisions.

For an independent calculation run
`leancap-run python3 -B proof-discovery/lift_check.py`.
[Direct enumeration](lift_check.py#L15) tests all subsets of cube words
at each candidate size, looking for a private line for each retained
word. The [probability calculation](lift_check.py#L59) expands one
labelling at a time, integrating the three independent two-bit blocks
separately. Both rational means agree.

The last fraction is a lower bound. Can one optimize the signed
expression under symmetric zero row means? Does sacrificing some
three-color scores buy a larger gain elsewhere? A proof that
near-optimal pair graphs are approximately tripartite would reduce a
much larger question. Nothing above assumes that such a reduction is
available.
