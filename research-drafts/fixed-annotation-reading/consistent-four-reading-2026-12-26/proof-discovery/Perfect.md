# How much can be gained while every three-color set is perfect?

[The four-reading model](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md#a-choice-available-in-the-middle) · [Lower bound](Pair-Colors.md) · [Finite obstruction](Nine.md)

Normalize the singleton replies to zero. A pair either retains 00 or retains
both 01 and 10. The latter pairs are the edges of the pair graph. On a
triple choose any inclusion-minimal cover of its predecessor lines, and
use that same choice on every larger set. On a four-set let $k$ be the
largest size of the last minimal cover. Call a set meeting all three
parts a three-color set. Its ideal score is 11.

**Theorem.** In binary four-reading templates with a complete tripartite pair graph, suppose all but $o(n^4)$ of the four-sets meeting all three parts score 11.
Then the limsup of the average last score is at most **10.610999**.
The same holds if $o(n^2)$ pair entries differ from that graph.
The three part sizes are arbitrary and each triple may choose its own legal mask.

The [six-bit construction](Pair-Colors.md#what-to-keep-from-the-nine-page-witness) is within 0.000119 of this ceiling.
The [outside-page argument](Tripartite.md) drops the perfect-score hypothesis
and lowers the ceiling to 10.610986052. The proof here gives
structural information about which pairs must share a choice.
The [unrestricted upper bound](Unrestricted.md) is below 10.668222366.

**Proof strategy.** Duplicate the positions of a finite sample.
The perfect scores then force a choice shared by all the triples over
an internal pair. Attribute the cost of a two-pair set to the positions
making that choice. When all positions in a group do so, the same signed
fourth moments that gave the lower bound limit how much can be saved.
For partial groups it suffices to bound one increase at a time and
average the resulting inequalities.

## Duplicate a positive-density pattern

Use the [mask conventions](Pair-Colors.md#what-to-keep-from-the-nine-page-witness) and put the repeated pair first on a two-color face.
The loss is $11-k$.
First pass to a subsequence along which the proportions converge.
For now suppose all three limits are positive.
Sample $m$ pages independently from each part.
Each fixed assignment of all the sampled masks whose probability has positive limsup admits a realization in which each of the $3m$ positions has two distinct copies.
All masks on distinct original positions agree for all choices of copies.
Pass first to a subsequence on which this probability is bounded away from zero.
To duplicate one position, square the conditional probability of the current event given all other sampled pages and average.
This gives at least the square of the original probability.
Iterate.
With probability tending to one all these sampled pages are distinct, the pair graph is the prescribed one and all three-color four-sets score 11.
Thus one can insist on all these conditions on the doubled pattern.

There are finitely many patterns for fixed $m$.
It suffices to bound those admitting such a doubling.
Inside one pattern use independent uniform draws with replacement, using both copies for a repeated page in a two-color triple.
Pure triples with repetitions can be assigned arbitrary legal masks.
This convention preserves every three-color condition even for a repeated page.
The errors from repetitions are $O(1/m)$ in the total average.
Weight the four-set types by the limiting proportions and finally take $m$ to infinity.

Encode a rainbow mask 60, 90 or 102 by the part whose bit it ignores, called the owner.
Encode 22 by zero.
Mask 104 is impossible since the two copies of any one page would give two such faces.
For a repeated A pair fix the B and C pages and list the masks with that pair and B or C.
The [local check](perfect.py#L17-L37) gives the following implications.
They do not prescribe the remaining case of one zero and one owner
outside A.

| Two rainbow entries | Allowed ordered pairs |
|---|---|
| Both zero | $(24,105)$ or $(105,24)$ |
| At least one A owner | $(22,105)$ or $(105,22)$ |
| Neither zero and neither A owner | $(105,105)$ |

Consider a fixed A page and its copy.
The two rainbow entries are identical.
For every B and C page at most one of the two displayed choices differs from 105.
Hence either the first choice is always 105 or the second always is.
The zero indicator on that slice depends on just one coordinate.
This holds on every slice along every axis.
Therefore the zero indicator is constant or depends on a single coordinate globally.
Indeed if two cells differing only in A have different indicators, holding C fixed shows the same difference at every B.
Then holding each B fixed shows independence of C.

If zeros occur but are not universal, call their coordinate A.
Write $s$ for the nonzero fraction of A pages and $A_1$ for these pages.
For each B pair the mask with C is 105, since it must belong to both $\{24,105\}$ and $\{22,105\}$ by varying A between zero and nonzero pages.
The same holds after exchanging B and C.
The mask with a zero A page is then 24.
If there are no zeros put $s=1$.
We handle universal zeros separately below.

## Charge a 2+2 loss to its owner

For four distinct pages, compare masks in the order of their parts. For draws with replacement use the repeated-position convention above.

Use positive masses $a,b,c$ without requiring they sum to one.
Weight a type by its multinomial coefficient times its product of masses.
We must bound total loss below by $0.389001(a+b+c)^4$.
The pure loss with $j$ faces of mask 1 is $4,3,4,7,7$ at $j=0,1,2,3,4$ respectively.
Thus if any part has more than $31/10$ times the mean of the other two masses, its pure loss alone suffices.

Keep 2+2 sets only on $A_1,B,C$.
Their four faces have masks 22 and 105, and the loss is at least one if any face has mask 22.
In an AABB set sample a C page.
At each of the four A,B cells charge $1/4$ to its owner if the owner belongs to the cell and the face comprising both pages of the owner's part and the other cell member has mask 22.
At each charged cell the corresponding four-set has a face of mask 22.
At most four cells can be charged and these charges never exceed actual loss.
Do the same for the other part pairs.
By symmetry, averaging the four cells is equivalent to always using the first page in each part for the cell.

For the A contribution fix external B,C pages.
Call an A page active if it is the owner, and let $p$ be the active fraction **inside** $A_1$.
Write $t=1-p$, $P=sp$ and $Q=st$.
Edges within the active pages or from them to any other A page have complementary choices $(22,105)$ or $(105,22)$.
Two inactive pages of $A_1$ give $(105,105)$.
For the other accounts sample the A page in $A_1$ and define the active fraction in the corresponding part.
Over independent draws of the two external pages, the three mean values of $p$ sum to one since each nonzero cell has one owner.
A pure loss can be included in each account for its own part, averaged over these external choices, since it does not depend on them.
In this way the pure and 3+1 losses are counted once, and each 2+2 loss covers its charges across the parts.

## The completely active contribution

Normalize the outside masses to $b=1+d$, $c=1-d$ with $0\le d\le1$.
For a completely active group of mass $x$, let $G(x,d)$ be its pure loss **above** $3x^4$, plus its 3+1 losses against both outside pages, plus the preceding 2+2 charges with both internal pages in the group.
These bounds hold, taking $m_0=\min(2,3c)$ and $C_*=695/912$.

$$
\begin{aligned}
G(x,d)&\ge 6x^2+9x^3+(19-C_*)x^4/32-21xd^2 &&(x\le19/20),\\
G(x,d)&\ge 6x^2+9x^3+\big(6x^2-x(12+9x)^2/12\big)d^2-3x^3d,\\
G(x,d)&\ge 6x^2c^2+4x^3m_0.
\end{aligned}
$$

Give an internal pair sign $+1$ when B gets mask 22 and $-1$ otherwise.
Its contribution inside the 2+2 average is $6x^2b^2$ or $6x^2c^2$ respectively.
Write $\epsilon=1$ for a pure triple of mask 22 and $\epsilon=0$ for mask 1.
The best $\epsilon$ against both external pages is 0 on a monochromatic sign triangle and 1 otherwise.
In order, the losses are $(3,0)$ for all plus, $(0,3)$ for all minus and $(1,1)$ for mixed.
Changing $\epsilon$ adds one against both outsiders.
This proves the last bound.

Write $F(x_1,x_2)$ for the symmetric sign matrix and use uniform averages within the active group. Set

$$
m(i)=\mathbb E_j F_{ij},\quad q(i,j)=\mathbb E_k F_{ik}F_{jk},
\quad h(i)=\mathbb E_j F_{ij}q(i,j),
$$
$$
\mu=\mathbb E m,\quad D=\mathbb E m^2,\quad L=\mathbb E h,\quad R=\mathbb E mh,
\qquad T=\mathbb E q^2,\quad K=\mathbb E\prod_{i<j\le4}F_{ij}.
$$

The all-plus and all-minus triangle probabilities are $(1+3D\pm(3\mu+L))/8$. Thus the ideal 3+1 terms and the 2+2 charges sum to

$$
6x^2+9x^3+6x^2d^2+3x^3D+(12x^2+9x^3)\mu d+3x^3Ld.
$$

The second bound follows using $D\ge\mu^2$, $|L|\le1$ and completing a square.
To show the first, observe that changing $\epsilon$ from ideal saves at most $3/2$ times the number of changed faces on each pure four-set.
Indeed the ideal count $j$ of faces of mask 1 belongs to $\{0,1,2,4\}$, so this follows from the pure loss table.
The 3+1 cost of changing a fraction $f$ of faces is $8x^3f$, covering the possible pure saving $6x^4f$.

Under the ideal choices two specified triangles sharing an edge are both monochromatic with probability $(1+8D+2\mu^2+4R+T)/16$, by squaring $(1+F_{ij}(m(i)+m(j))+q(i,j))/4$ given that edge.
All six signs agree with probability $(1+12D+3\mu^2+12R+3T+K)/32$ by expanding over even edge subsets.
The pure mean loss is

$$
\mathbb E[4-j+2\tbinom j2-5\mathbf1_{j=4}]
=(115+36D+33\mu^2+36R+9T-5K)/32.
$$

Complete the square in $d$ after adding $21xd^2$ to $G$. Relative to $6x^2+9x^3+19x^4/32$, the correction in units of $x^4/32$ is at least

$$
(36+96/x)D+33\mu^2+36R+9T-5K
-\frac8{21x+6x^2}((12+9x)\mu+3xL)^2
\ \ge\ 15D+9T-\tfrac83\mathbb E h^2-5K.
$$

For the second inequality split $D,R,\mathbb E h^2$ into means and covariances.
The centered quadratic is positive since $(21+96/x)(8/3)>18^2$.
The matrix for the means multiplied by $21+6x$ has entries $(864-18x-324x^2)/x$, $90-108x$, $56(1-x)$ in upper triangular order.
It is positive definite.
Up to $x=3/4$ the diagonal product exceeds $668\cdot14$ and the off-diagonal square is at most 8100.
From there to $19/20$ the product exceeds $550\cdot2.8$ and the square is at most 169.

Put $S=\mathbb E q^3$. With $g_{ij}(k)=F_{ik}F_{jk}$ and $F$ also denoting the averaging operator,

$$
K=\mathbb E_{ij}F_{ij}\langle g_{ij},Fg_{ij}\rangle,
\qquad K^2\le \mathbb E_{ij}\|Fg_{ij}\|_2^2=S.
$$

The last identity follows by expanding the square and averaging three independent rows.
Given the two column indices in the expansion, each of the three rows supplies the same correlation, giving its cube.
Always $\mathbb E h^2\le T$.
For $T\ge1/4$, $(1-q)(q+1/4)^2\ge0$ gives $S\le T/2+7D/16+1/16$.
Using $5K\le6S+25/24$ bounds the correction below by $-7/12$.

For $T\le1/4$ put $v(i)=\mathbb E_j q(i,j)=(Fm)(i)$. Then

$$
|h(i)|\le\mathbb E_j|q(i,j)|\le v(i)+2\sqrt{\mathbb E_j q(i,j)^2(1-q(i,j))}.
$$

Indeed the square of the negative part of $q$ is at most $q^2(1-q)$. Also $\|v\|_2^2=\langle m,F^2m\rangle\le\sqrt T D\le D/2$ by Cauchy–Schwarz. Thus

$$
\|h\|_2\le\sqrt{D/2}+2\sqrt{T-S},\qquad
15D-\tfrac83\mathbb E h^2\ge-\tfrac{480}{41}(T-S)
$$

by completing the square. The correction is at least

$$
\max\{19T/3,9T-480(T-S)/41\}-5K
\ \ge\ (1140/139)S-5\sqrt S\ \ge\ -695/912.
$$

The middle bound balances the two affine functions of $T$. This proves the first estimate. A group of zero mass contributes zero.

## Mixed active and inactive pages

Write $U(v,w)=\min(4v^4,8v^3 w/3)$, where $v$ is a part mass and $w$ the total outside mass.
A subfraction $q_0$ of inactive pages has pure excess above $3v^4q_0^4$ and 3+1 costs of at least $q_0^4 U(v,w)$ when all its choices with both outsiders are 105.
Indeed if a proportion $f$ of pure faces there have bit 1, the pure mean loss is at least $\max(3,7-6f)$ and each 3+1 loss averages $f$.
Minimize at 0 or $2/3$, using $q_0^3\ge q_0^4$ for the 3+1 term.

An extra estimate matters when there is only one active page.
On a pure four-set with one active and three inactive pages let $N$ count the three mixed triples having bit 1.
Pure loss is at least $\max(3,5-N)$ by the table, regardless of the inactive face.
Suppose the weighted 3+1 losses on this mixed triple type are at least $M$ for bit 0 and $M+\Delta$ for bit 1, with $\Delta\ge0$.
For fractions $P,Q$ of active and inactive pages, the excess from these pure four-sets and the extra on mixed triples together are at least

$$
\min(8v^4 P Q^3,8v^3\Delta P Q^2).
$$

Indeed if the mean mixed bit is $f$, the sum is at least $4v^4P Q^3(2-3f)_++12v^3\Delta P Q^2 f$. Minimize at 0 or $2/3$.

### The A contribution

Use $b=1+d$, $c=1-d$, $a=r$ temporarily. With $P=sp$, $Q=s(1-p)$ a conditional lower bound is

$$
\begin{aligned}
W_A(p)={}&3r^4+Q^4 U(r,2)+G(rP,d)\\
&+12r^3 P^2(1-P)m_0+24r^3 P Q^2 c+6r^2P Q c^2\\
&+\min(8r^4 P Q^3,16r^3 d P Q^2).
\end{aligned}
$$

Two active and one other A page give three complementary edges even when that other page is a zero page.
One active and two inactive nonzero pages give two complementary edges and one $(105,105)$ edge, costing at least $2c$ with bit 0 and exactly $b+c$ with bit 1, so $\Delta=2d$.
When the first member of the charged pair is active and the second inactive nonzero, the cheaper destination costs $6r^2c^2$.
The other displayed terms are the pure baseline, the inactive group and the completely active group.
Ignore remaining nonnegative losses.
Replace $G$ by its first bound if $r\le19/20$, its second up to $6/5$ and its last thereafter.

If there are no zeros, use this same formula for each part as the central part, taking $s=1$ and labeling its two outsiders in descending mass order.
All costs are homogeneous of degree four, so return to the original units before adding them.

### The other two accounts when zeros occur

Let $x$ be the mass of B or C, $y$ the mass of the other one and $a$ the mass of A.
When the external A page belongs to $A_1$, an active pair must direct mask 22 toward A since the mask toward the other part is always 105.
For a triple containing at least two active pages the weighted 3+1 cost is at least $3a$.
With one active and two inactive it is $2a$ at bit 0 and $a+y$ at bit 1.
Combining the preceding extra estimate with $\Delta=(y-a)_+$ gives the coefficient $\min(24a+8xt,16a+8y,12(a+y))$ below.
An owner receives the 2+2 charge toward A whenever the other A page belongs to $A_1$, giving a further factor $s$.

For a zero external A page the choices are all 24 against A and 105 against the other part.
The first 3+1 loss is always 4 and the other is the pure bit.
Split the pure baseline and its excess between the zero and nonzero external cases with their respective probabilities.
Hence above the pure baseline the two parts together contribute at least

$$
H(a,b,c)=16a(b^3+c^3)+\tfrac43 bc(b^2+c^2).
$$

Indeed the extra from pure and bit costs is at least $\tfrac83\min(b,c)(b^3+c^3)$.
Set aside $(1-s)H$ once.
For each of the two remaining accounts, writing $t=1-p$, use

$$
W_x(p)=3x^4+s\left[t^4U(x,a+y)+x^3p t^2\min(24a+8xt,16a+8y,12(a+y))
+12x^3a p^2(3-2p)+6x^2a^2 s p\right].
$$

### Summing the accounts

For each part $i$ separately, check for all $0\le p\le1$ that

$$
(1-s)H+\sum_{j\ne i}W_j(0)+W_i(0)+\frac{W_i(p)-W_i(0)}p
>0.389001(a+b+c)^4.
$$

At zero use polynomial continuation.
As the three means of $p$ sum to one, multiplying the respective inequalities by $p$, averaging and summing gives exactly the desired lower bound on total loss.

### Replaying the inequalities

Run [the rational checker](perfect.py) from the root.

~~~sh
leancap-run python3 -B proof-discovery/perfect.py
~~~

[The local check](perfect.py#L17-L50) enumerates the covers with
[the maximal-clique method](cube_check.py#L11).
The two [polynomial families](perfect.py#L93-L136) are evaluated on equally spaced grids.
The [subdivision test](perfect.py#L142-L225) works with positive common
denominators.
The first account uses $r=a$, $b=1+d$, $c=1-d$.
For the side accounts use $x=r$, $a=2d$, $y=2(1-d)$.
In either case $0\le d,p,s\le1$.
The sign of the selected account's $U$ term after division is negative, and it changes formula at $r=4/3$.
For all positive minima check every branch.
There are 88 polynomials of separate degrees at most $(4,4,3,4)$ in $(r,d,p,s)$.
The checker obtains their Bernstein coefficients by Lagrange interpolation at equally spaced points in each coordinate.
For degree $n$ the $i$th Lagrange polynomial homogenizes to $\prod_{j\ne i}((n-j)t-j)/(i-j)$ under substitution $t/(1+t)$ and multiplication by $(1+t)^n$.
Divide each coefficient by its binomial coefficient.
Positive entries suffice by nonnegativity and partition of unity.
Otherwise bisect one coordinate.
The two child coefficient lists are binomial averages of initial or final segments, multiplied by $2^n$.
The run checks 615 positive leaves using only integer and rational arithmetic.

An [independent calculation](perfect_check.py#L27-L174) builds the
undivided contributions in a polynomial ring, performs the exact
division by $p$ and checks each degree. It maps powers to Bernstein
coefficients directly on every new box, choosing subdivisions by
interval width. The 88 polynomials passed at 623 leaves.
[Checking word subsets directly](perfect_check.py#L176-L285) confirms
the maxima on 800 local rows. On a doubled two-by-two-by-two sample
the local constraints permit 75 owner arrays with no zero, 42 with
some zeros and one all-zero array. In each case the zero indicator
depends on at most one coordinate. This small check illustrates
the earlier slice argument. Run it with NumPy and SymPy installed.

~~~sh
OPENBLAS_NUM_THREADS=1 leancap-run python3 -B proof-discovery/perfect_check.py
~~~

## If all rainbow masks are 22

Now each pair in any part directs 24 to exactly one of the other parts, with 105 toward the other, by independent variation of the outside pages.
Order the masses $a\ge b\ge c$.
For a part of mass $u$ with outside masses $v\ge w$, let $q$ be the fraction directed at $v$.
The sum of its two 3+1 losses is at least one, and at least four on monochromatic triangles.
The latter have probability at least $1/4+3(q-1/2)^2$ by averaging squared signed degrees.
Thus the common outside weight $w$ contributes at least $4u^3w(7/4+9(q-1/2)^2)$.

On either of the two largest parts also use the weight $v-w$.
The loss against $v$ is at least $3q^2$ on average, by counting pairs of incident 24 choices on the triangle.
It is also at least $f-3q$, where $f$ is the pure bit mean.
Take these bounds with weights $3/4,1/4$.
Combining with pure loss $\max(3,7-6f)$ allows setting $f=2/3$ since $v-w\le6u$ (the largest mass is at most $31/51$ of the total).
The resulting extra above pure baseline is at least $4u^3(v-w)(5/48)$ since $9q^2/4-3q/4+1/6\ge5/48$.

For the two largest parts with corresponding fractions $q,q'$, add the 2+2 charge $18a^2b^2qq'$ from both pairs directing 24 to each other.
Together with their squared deviations this is at least $18b^3c/5$ by minimizing $(q-1/2)^2+(q'-1/2)^2+qq'/2$ at $q=q'=2/5$.
The resulting lower bound

$$
3(a^4+b^4+c^4)+7c(a^3+b^3)+7bc^3+18b^3c/5
+\tfrac5{12}(a^3(b-c)+b^3(a-c))
$$

is at least $0.39(a+b+c)^4$.
Indeed put $x=a-b$, $y=b-c$, $z=c$.
In 300 times the difference the only negative terms are $-1122xyz^2-2611xz^3$.
They are covered by $5382x^2z^2+2118y^2z^2+603z^4$ by two applications of the arithmetic-geometric mean inequality.

## Vanishing parts

With at most two positive limiting masses, for a fixed external page let $q$ be the proportion of internal pairs whose triple has mask different from 105.
The 3+1 loss is at least $2/3$ times the number of equal pairs of non-105 masks among the three such triples.
By averaging at each internal vertex and applying Cauchy–Schwarz to the three non-105 options, the mean 3+1 loss is at least $2q^2/3$.
It is also at least $f-3q$ by comparison with three 105 masks.
Tangency to the first bound at $q=2/9$ and eliminating $q$ give at least $(8f-8/3)/89$.

For masses $a,b$ summing to one, both at least $1/4$, combining this with $\max(3,7-6f)$ on each pure part gives its lowest lower bound at $f=2/3$.
The result $3(a^4+b^4)+(32/267)(a^3b+ab^3)$ is minimized at equality and exceeds $0.389001$.
Otherwise the larger pure part alone suffices.
Sampling errors vanish as before.
