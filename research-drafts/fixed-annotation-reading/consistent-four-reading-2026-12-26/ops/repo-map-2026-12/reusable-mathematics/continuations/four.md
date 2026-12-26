# What must the fourth reading know about the third?

Let $M_n$ be the largest size of an inclusion-minimal family of
tasks defeating every policy that buys four distinct pages from
$n$, in any order adapted to the fixed binary replies. Success
for a task depends only on the final unordered set. Each task can
allow any nonempty collection of complete bit vectors, including
correlated possibilities. Success is required for every permitted
vector. Write $\lambda=\lim M_n/\binom n4$.

The [previous bounds](safe-exits.tex#L357-L410) were
$68242/6561\le\lambda\le10.9$. We have

$$
  10.610899683 < \lambda < 10.668222366.
$$

For $n\ge4$ the upper bound on $M_n/\binom n4$ holds with the
additional term $2.642/(n-3)$. The [finite six-page question](safe-exits.tex#L39-L60)
is separate. The new upper bound with this correction does not
improve the six-page estimate.

**26 December.** The [pair-color construction](../../../../proof-discovery/Pair-Colors.md)
improves the earlier 10.57760495 below. It takes a consistent choice
from a [nine-page witness](../../../../proof-discovery/Nine.md) and
places one mark on each pair of pages in a distinguished part.
[Eight recursive groups](../../../../proof-discovery/Eight.md) give the
sharp signed moment gain for recursive orthogonal signs. Run
`leancap-run python3 -B proof-discovery/eight.py` at the repository root
to check the lower arithmetic. The [unrestricted upper bound](../../../../proof-discovery/Unrestricted.md)
combines the original pair-extension calculation below with a signed
price on the pair graph. It sees six positions in the graph and
only four sets of triple masks. [Two integer checks](../../../../proof-discovery/Unrestricted.md#search-and-verification)
verify all library sizes at once.

**How much could the same approach gain?** For complete tripartite
pair graphs up to $o(n^2)$ edits, the [outside-page bound](../../../../proof-discovery/Tripartite.md)
is below 10.610986052. It allows arbitrary part sizes and legal
triple masks. A further gain of 0.000086369 would require positive
edit distance from every such graph. The
[integer certificate](../../../../proof-discovery/Tripartite.md#replay-and-size-of-the-search)
uses graphs on six internal pages and a common outsider.

Assume in addition that all but $o(n^4)$
four-sets meeting all three parts score 11. The
[conditional upper bound](../../../../proof-discovery/Perfect.md)
is 10.610999, even allowing arbitrary part sizes and individual
choices of the triple masks. This proof identifies forced choices
for individual pairs. See the
[sampling argument](../../../../proof-discovery/Perfect.md#duplicate-a-positive-density-pattern)
and the [exact checks](../../../../proof-discovery/Perfect.md#replaying-the-inequalities).

## A choice available in the middle

Use the [finite template theorem](fixed-pages.tex#L81-L159).
Normalize the single retained bit at each page to zero. On each pair
retain 00 or both 01 and 10. Call the latter pairs edges. At each
further set of pages take an inclusion-minimal family of words
covering all preceding lines. A line fixes one retained predecessor
word and leaves one bit free. Each retained word is alone on some
such line. Inductively it has a purchase order with unique retained
replies at every step. Thus on four pages we maximize the **size**
of the last minimal cover. Denote this local maximum by $k$.

The maximum average of $k$ is an upper bound on $M_n/\binom n4$
and has the same limit. The upper comparison uses pruned losing
positions. The converse supplies three extra pages so that after
any changed reply one can complete with just those pages. The
prefix outside the retained family then makes that completion
safe. It would be wrong to apply this converse at the original
finite library size.

Index the words on an ordered triple by $b_1+2b_2+4b_3$.
The mask $u$ includes an index $j$ when bit $j$ of $u$ is set.
For example 105 is the four even words and 22 is the three
singletons. The earlier upper estimate uses just the graph.
Yet the graph on a triple with two edges permits both these
masks. Each choice makes different four-page covers available.

## Lower bound by replacing one triple

Use three parts $A,B,C$ in this order, all cross pairs edges
and all within-part pairs nonedges. Retain the following masks.

| Colors of a triple | Mask |
|---|---:|
| One color | 1 |
| Two colors, except $ACC$ | 105 |
| $ACC$ | 22 |
| $ABC$ | 102 |

The last mask asks for different bits on $A,B$. Ties within a
part can be broken arbitrarily. The [line calculation](four_bounds.py#L24-L53)
checks all triple covers and the following local maxima by
enumerating the last minimal covers.

| Colors of a four-set | $k$ |
|---|---:|
| One color | 4 |
| $ACCC$ | 8 |
| $AACC$ | 10 |
| All other patterns, including $ABCC$ | 11 |

The older choice of 105 throughout the two-color triples lost
three on $ABCC$. The change recovers all three there at the
expense of the two displayed exceptions. If the proportions are
$a,b,c$ with sum one, the limiting average becomes

$$
       11-7(a^4+b^4+c^4)-12ac^3-6a^2c^2.
$$

Taking proportions $350683,392229,257088$ per million gives the
earlier strict lower bound $10.57760495$. The choice is easy to locate. At
fixed $a+c$, the derivative of the loss with respect to $a$ is
$30a^3-2(a+2c)^3$. Its zero gives
$c/a=(\sqrt[3]{15}-1)/2$. One can then optimize two fourth powers
under a fixed sum. Only the rational substitution is needed.

## Upper bound by retaining the actual triple

This first argument gives $10.6727601183+10/(n-3)$.
The [improvement](../../../../proof-discovery/Unrestricted.md#which-step-travels)
uses the same ordered triple and adds another constraint.

Fix distinct pages $i,j,h$. Write $e_{ij}$ for the edge
indicator. Let $f(i,j,h)$ consist of $e_{ih},e_{jh}$ and
the triple mask read in the order $i,j,h$. For each value of
$e_{ij}$ there is a [list of integer columns](four_bounds.py#L58-L105),
one per such $f$. Let $v(i,j,h)$ be that column divided by
$10^5$. On four pages let $Z$ be the average over all 24 orders
of the scalar product

$$
                v(i,j,h)\cdot v(i,j,l).
$$

The [integer verification](four_bounds.py#L108-L148) gives

$$
   \|v\|^2\le 99801964645/10^{10}<10,\qquad
   24\cdot10^{10}(k+Z)\le 2561462428392 .
$$

Here is the complete search space of that verification. After
normalizing singletons, take one representative of every pair graph
up to relabeling. Use every combination of minimal covers on its
four triples. There are 2,769 rows. For each, maximize the size of
the minimal cover on the four-set. In [the cover recursion](profiles.py#L19-L35)
branch on a word of the first unhit line. Remove the lines it hits.
Within a minimal cover containing that word the remaining words
form a minimal cover of the residual lines. Conversely only the
new word can lack a private line when one extends a minimal
residual cover. This proves exhaustiveness. All four-set bounds
are invariant under relabeling because all orders occur.

Now take a uniform ordered sample of four distinct pages from
the actual template. Given $i,j$, let $\bar v$ be the mean of
$v(i,j,h)$ on the other $n-2$ pages. The conditional expected
scalar product is

$$
       \|\bar v\|^2-\frac{\mathbb E_h\|v(i,j,h)-\bar v\|^2}{n-3}
       \ \ge\ -\frac{10}{n-3}.
$$

Average the local inequality to obtain this earlier finite estimate
and take the limit. The same triple has to supply the same mask
for all fourth pages. If a fresh triple answer could be chosen
after seeing the fourth page, the two vectors might no longer
be sampled from the same list.

## Reproduction and limits

Run `leancap-run python3 -B four_bounds.py` from this directory.
The proof uses only integers and a final rational comparison.
Semidefinite optimization suggested the two Gram matrices. The
columns are rounded factors. The upper certificate uses neither
a solver's answer nor an assumption of optimality. In particular
the calculation does not show that the optimal graph is complete
multipartite or that one mask per color pattern suffices. A
further observation can compare two continuations of **three**
fixed pages, which requires five pages in total.
