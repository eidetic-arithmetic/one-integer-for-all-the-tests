# Fourier singular values at growing aperture

Research draft, 13 December 2026. This continues [the rectangular Fourier calculation](fourier.md), using its notation. This part is independent of the unimodal variance bound. The two results concern different regimes.

## 1. Main estimate

**Theorem.** There exist absolute constants $c,C,J>0$ such that for any two finite lists of distinct real numbers, any $J\le j\le\min(L,M)$ and

$$
Q=\operatorname{diam}(a)\operatorname{diam}(b)
   \le c\sqrt{j}
$$

one has

$$
\left|\log\frac{(j-1)!\,\sigma_j((e^{i a_p b_q})_{p,q})}
                 {h_{j-1}(a)h_{j-1}(b)}\right|
       \le C(1+Q^2)/j .
$$

In particular the asymptotic equivalent at high index holds uniformly for every fixed aperture, however large. Low-order minors can vanish. Even below the aperture for the index in question there is no restriction on the ratio of the largest to the smallest consecutive gaps of either list.

The mechanism is an asymptotic for the normalized Fourier determinant of a square submatrix of order $l$. If $Q$ is growing, the normalized determinant can be exponentially small on the scale $Q^2$. The cancellation needed for a *relative* estimate on individual singular values happens between two consecutive **averages** of squared normalized determinants. The sampling laws for these averages admit a coupling in which only one entry of each list is added.

## 2. A low-order cumulant bound

Write $U$ for a Haar unitary of order $l$, $A,B$ real diagonal matrices with entries of absolute value at most one, $X=\operatorname{Tr}(AUBU^*)$, and $I(t)=\mathbb E\exp(tX)$. For numerical constants $C_0,c_0>0$ and all sufficiently large $l$,

$$
\left|[t^d]\log I(t)\right|\le C_0^d l^{2-d},
\qquad 1\le d\le c_0 l. \tag{1}
$$

Here the logarithm is formal at zero. No assumption about a zero-free region is made. We use only the low-order unitary Weingarten expansion, as in Goulden, Guay-Paquet and Novak, [*Monotone Hurwitz numbers and the HCIZ integral*](https://arxiv.org/abs/1107.1015), §1. The argument is included to specify precisely which uniformity in the matrix size is needed. For broader large-order asymptotics compare Novak, [*On the complex asymptotics of the HCIZ and BGW integrals*](https://arxiv.org/abs/2006.04304). We do not rely on that paper's uniform nonvanishing claim.

For $d<l$ the formula for $I^{(d)}(0)$ is a sum over permutations $\rho$ of $[d]$ and words $\tau_1\ldots\tau_r$ of transpositions with weakly increasing larger entries, including the empty word. Put $\sigma=\rho\tau_1\cdots\tau_r$. The contribution is

$$
l^{-d}(-l)^{-r}
   \prod_{c\in\operatorname{cyc}(\rho)}\operatorname{Tr}(A^{|c|})
   \prod_{c\in\operatorname{cyc}(\sigma)}\operatorname{Tr}(B^{|c|}).
$$

For instance this follows from the unitary integration formula by expanding the inverse of $\prod_{b=1}^d(l+\sum_{a<b}(ab))$ in the group algebra. The series converges absolutely since $b-1<l$. For $(\log I)^{(d)}(0)$ keep just the words for which $\rho,\tau_1,\ldots,\tau_r$ together act transitively. This is the exponential formula on labelled sets. Disjoint orbits have disjoint sets of larger entries, hence there is exactly one monotone interleaving of the orbit words, and the contribution factors. All coefficients used have degree at most $d$.

Write $v$ and $f$ for the numbers of cycles of $\rho,\sigma$. Expand $\rho$ and $\sigma^{-1}$ each as a product of transpositions with strictly increasing larger entries. The expansion is unique and has respectively $d-v,d-f$ factors: if the largest label is moved, multiplying on the right by its transposition with its preimage fixes that label and increases the cycle count by one. Otherwise ignore the label and continue. Thus we get a transitive identity word
$$
\rho\,\tau_1\cdots\tau_r\,\sigma^{-1}=1
$$
with three monotone blocks and total length $R=2d-v-f+r$. The group of the expanded word still acts transitively. As we form partial products from the identity, each transposition that first joins two components of the graph of previous edges merges two cycles. There are $d-1$ such joins and the total number of cycle splits equals the total number of merges. Consequently $R=2d-2+2g$ with integer $g\ge0$. The absolute contribution above is at most $l^{2-d-2g}$.

**Counting lemma.** In an identity word of $R$ transpositions on $[d]$ with connected edge graph, prescribe one endpoint of each transposition in order. Then the number of words is at most
$$
\binom R{d-1}\operatorname{Cat}_{d-1}\, d^{R-d+1}.
$$
Here $\operatorname{Cat}_h$ denotes the $h$th Catalan number.

*Proof.* Scan the edges backwards, selecting an edge whenever it joins different components of the graph of later edges. The $d-1$ selected positions form a spanning tree. Record the positions and the other endpoint of every **unselected** edge. Commute the unselected transpositions to the front in their relative order, conjugating each selected transposition by the product of the unselected transpositions originally after it. Indeed $tu=u(u^{-1}tu)$. This fixes one known endpoint of each transformed selected transposition. Their ordered product is also known since it inverts the unselected product.

The transformed selected edges still form a tree. Induct backwards: the later transformed selected edges span exactly the same components as all later original edges. The conjugating permutation preserves these components, so the next selected edge unites the same two of them. A skipped edge changes no components. This proves the assertion.

The product of tree transpositions, in any order, is a single cycle since each successive edge merges two cycles. For a prescribed cycle $\pi$ of size $d$, at most $\operatorname{Cat}_{d-1}$ tree factorizations have the prescribed ordered sequence of endpoints. For $d=1$ there is only the empty factorization. If the first prescribed endpoint is $a$, the other endpoint must be $b=\pi^k(a)$ for some $1\le k\le d-1$. The remaining product $(ab)\pi$ consists of two cycles of lengths $k,d-k$. The forest of remaining edges spans exactly those cycles. The prescribed endpoints allocate every remaining position to its cycle, without any choice of interleaving. Induction gives at most $\operatorname{Cat}_{k-1}\operatorname{Cat}_{d-k-1}$ possibilities for this $k$. The Catalan recursion proves the bound and hence the lemma. $\square$

Choose the block boundaries and the three lists of larger entries in at most $C^{d+g}$ ways by the weak composition bound. The counting lemma with these prescribed endpoints bounds the total number of transitive words of fixed $d,g$ by
$$
C^{d+g}d^{d-1+2g}\le (C')^{d+g}d!\,d^{2g}. \tag{2}
$$
The original permutations and word are recovered from the blocks. In particular (2) bounds the sum of all monotone double Hurwitz counts in the labelled walk convention at this degree and genus. The uniformity in genus is useful here. After division by $d!$, (1) follows by summing $l^{2-d}(C')^d(C'd^2/l^2)^g$ and taking $c_0$ sufficiently small.

## 3. A relative estimate at imaginary arguments

Suppose the two diagonal lists lie in $[0,1]$ and replace them by their centered versions. This only shifts $X$ by a constant. Now $\mathbb E X=0$. We claim
$$
\mathbb E e^{tX}\le e^{t^2}\qquad(t\in\mathbb R).
$$
Indeed, for an orthonormal basis $H$ of skew-Hermitian matrices in Hilbert–Schmidt norm, take the fields $D_H$ of left multiplication by $e^{sH}$. Write $Y=UBU^*$. The identities $\sum H^2=-l\mathbf 1$ and $\sum HYH=-\operatorname{Tr}(Y)\mathbf 1$ follow immediately by using the diagonal imaginary units and the two normalized off-diagonal skew-Hermitian matrices per pair. Thus
$$
\sum_H D_H^2 X=-2lX,\qquad
\sum_H(D_H X)^2=\|[Y,A]\|_{\rm HS}^2\le 4l.
$$
Integrating the first equation against $e^{tX}$ and integrating by parts by Haar invariance gives $|(\log I)'(t)|\le2|t|$ on the real line. This proves the claim.

Take $D=\lfloor c_0 l\rfloor$ and let $P$ be the Taylor polynomial of $\log I$ of degree $D$. On the complex circle $|t|=\sqrt D$ both $I$ and $e^P$ have absolute value at most $e^{C D}$, by the real bound and (1) with vanishing linear term. They have the same coefficients through degree $D$. By Cauchy's estimate, for $|t|\le c_1\sqrt D$ the difference is at most $e^{-2CD}$ upon fixing $c_1$ sufficiently small, whereas $|e^P|\ge e^{-CD}$ by the same bound on $|P|$. In particular for $0\le Q\le c_1\sqrt D$,
$$
\log |I(iQ)|^2=-Q^2\operatorname{Var}(X)+O(Q^4/l^2+e^{-CD}). \tag{4}
$$
Indeed odd coefficients are real and hence contribute zero to the real part on this line, and the sum starting with degree four is bounded using (1).

Translate and scale both original lists into $[0,1]$ using their respective full diameters. Denote the resulting lists by $u,v$, and the empirical variance with divisor $l$ by $V$. For every pair $S,T$ of sublists of size $l$, the classical Harish-Chandra–Itzykson–Zuber determinant formula (also see the orbital measure reference in the [Fourier calculation](fourier.md)) identifies the absolute value of its normalized determinant $D_l(i)$ there with $|I(iQ)|$ for the centered sublists of $u,v$. The normalization still uses the original points. By the variance calculation in that note, (4) reads
$$
\log |D_l(i)|^2
 =-Q^2 V(u_S)V(v_T)+O((Q^4+Q^2)/l^2+e^{-CD}), \tag{5}
$$
since the exact variance has the additional factor $l^2/(l^2-1)$. The error is independent of all spacings.

## 4. Coupling the volumes

For a finite list $x$ use the probability law on subsets of size $l$ with weights $\Delta(x_S)^2/Z_l(x)$. One can couple the laws at $l-1,l$ so that the larger sample contains the smaller. Here is a proof. Orthogonalize the first $l$ powers evaluated on $x$ to get orthonormal vectors $q_1,\ldots,q_l$. In the standard exterior basis, the squared coordinates of $w_r=q_1\wedge\cdots\wedge q_r$ give precisely the law of order $r$. Interior multiplication by $q_l$ is a contraction taking $w_l$ to $\pm w_{l-1}$. For any family of $(l-1)$-subsets the coordinates there use only the coordinates upstairs containing one of these subsets. Consequently the mass of the family is at most that of its upward neighborhood. The finite transportation criterion (max flow and min cut) supplies the coupling.

Choose the two subsets independently at each level. Write $R_l$ for the expectation of $|D_l(i)|^2$ under these laws. The exact volume identity is
$$
E_l=\frac{Z_l(a) Z_l(b)}{K_l^2}R_l .
$$
In the coupling each empirical variance changes by $O(1/l)$, by comparison of the first two moments on $[0,1]$. Thus (5) gives the pointwise comparison of squared determinants within a factor $\exp(O((1+Q^2)/l))$ for successive levels. Averaging gives
$$
|\log (R_l/R_{l-1})|\le C(1+Q^2)/l. \tag{6}
$$
Choose the absolute constant in the theorem small enough for (5) to apply at all orders $l\ge j-2$ up to the smaller dimension. In particular all maximal minors are nonzero.

To finish put $s_i=\sigma_i^2$. As in §4 of the Fourier calculation, $h_l/h_{l-1}$ is bounded by half the corresponding diameter. Hence (6) implies
$$
\frac{E_{l-1}E_{l+1}}{E_l^2}\le C Q^2/l^2
$$
for $l=j-1,j$ below the smaller dimension. The Bernoulli argument of that section gives
$1\ge s_1\cdots s_l/E_l\ge1-O(Q/l)$
at these two orders, with equality at the maximal order. For clarity, tilt the independent Bernoulli odds to $s_i\sqrt{E_{l-1}/E_{l+1}}$. The mass ratios at offsets $k$ from $l$ are at most $(C Q/l)^{|k|}$ by log-concavity. Thus the expected absolute offset and variance are $O(Q/l)$, and the sum of the smaller of success and failure probabilities at each site is also $O(Q/l)$. Exactly $l$ sites favor success since their number differs from $l$ by less than one. In fact, conditional on total $l$, missing the favored assignment requires at least two unfavorable outcomes. Their unconditional probability is $O(Q^2/l^2)$ by independence and summing over pairs, and the conditioning event has probability at least $1-O(Q/l)$. This sharpens the product ratio error to $O(Q^2/l^2)$.

Dividing the two product comparisons and using (6) gives the theorem. $\square$

## 5. The transition and its sharpness

For square matrices with $j=n$ and $Q=s\sqrt n$, $0<s\le c$, a more precise formula holds. For the normalized full list $u$ define
$$
D_u(i)=(u_i-\bar u)^2-V(u),\qquad
p_u(i)=\frac{\prod_{k\ne i}|u_i-u_k|^{-2}}
              {\sum_h\prod_{k\ne h}|u_h-u_k|^{-2}},
$$
and similarly for $v$. Draw $i,h$ independently with probabilities $p_u,p_v$. Then
$$
\left(\frac{(n-1)!\,\sigma_n}{h_{n-1}(a)h_{n-1}(b)}\right)^{-2}
 =\mathbb E\exp\left(s^2\big[D_u(i)V(v)+V(u)D_v(h)\big]\right)
       +O(1/n). \tag{7}
$$

Indeed keep the degree-four term in (4). At order $l=n$ or $n-1$ this adds to the right of (5) a term $Q^4 l^{-2} F$ with total remainder $O(1/n)$, where $F$ is a fixed polynomial in the empirical moments through degree four. To see this, for $d=4$ the genus-zero terms in §2 after factoring $l^{-2}$ are a finite signed sum of products of normalized traces of powers of the centered lists, times the fixed Taylor factors. Higher genera contribute $O(l^{-4})$ before multiplication by $Q^4$. Even Taylor terms starting with order six contribute $O(Q^6/l^4)$ by (1). Thus the degree-four correction changes by only $O(1/n)$ after deleting one entry from each list. Also
$$
V(u_{-i})=V(u)-D_u(i)/n+O(1/n^2)
$$
uniformly by the mean and second moment identities. Subtract the full log squared determinant from that for the deletion in (5) with its correction. This gives the exponent on the right of (7) up to $O(1/n)$. The deletion law in §4 is exactly $p_u,p_v$. The comparison of the top $n-1$ product with $E_{n-1}$ has relative error $O(1/n)$ by the strengthened Bernoulli estimate. Averaging the ratios now gives (7), since the exponents are bounded.

Take both normalized lists with three quarters of the points tending uniformly to $0$ and the rest to $1$, along multiples of four. Include both endpoints. Arrange that the deletion falls in the smaller group with probability tending to one, by taking one further point there sufficiently close to $1$: for each fixed size, as that distance tends to zero with other points fixed, the two inverse squared products for that pair diverge and all others stay bounded. Use $a=u,b=s\sqrt n\,v$. The variance tends to $3/16$ and each deletion statistic tends in probability to $3/8$. Thus the ratio of $\sigma_n$ to the factorial prediction tends to
$$
\exp(-9s^2/128).
$$
Consequently $Q=o(\sqrt j)$ is the sharp growth regime for uniform asymptotic equivalence when imposing only an upper bound on aperture. Even an arbitrarily small fixed positive multiple of $\sqrt j$ as an allowed upper bound need not give ratio one.

## 6. What is missing at larger apertures

The transition from formal coefficients to an actual analytic logarithm here uses comparison on a circle whose squared radius is of the order of the number of controlled coefficients. That argument alone would stop around $\sqrt l$ even if the estimate reached $d=l$. Controlling individual singular values farther would also require a replacement for the adjacent-order comparison when $Q^2/l$ is large. It is important to distinguish possible nonvanishing of an individual determinant from control of the full singular spectrum.

**Continuation, 26 December.** [Conditioning at linear aperture](linear-aperture-conditioning.pdf)
resolves the [adjacent-order comparison](linear-aperture-conditioning.tex#L144-L316)
for $Q\le cj$ with every $c<0.165685$, and gives
[a relative equivalent with modified weights](linear-aperture-conditioning.tex#L479-L572)
for $Q=o(j)$. The sharp scale in §5 for using the original
weights is unchanged.
