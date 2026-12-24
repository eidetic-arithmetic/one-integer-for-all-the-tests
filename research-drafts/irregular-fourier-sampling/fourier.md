# The singular spectrum of an irregular Fourier rectangle

Research draft, 13 December 2026. No conjectural inputs.

## 1. Statement and motivation

Take two finite real lists $a=(a_i)_{1\le i\le L}$ and $b=(b_j)_{1\le j\le M}$, each with distinct entries, and consider

$$
A_{ij}=e^{i\,a_i b_j},\qquad Q=\operatorname{diam}(a)\operatorname{diam}(b),\qquad n=\min(L,M).
$$

Here $i$ in the exponent denotes the imaginary unit. The two lists can be irregular sample times and frequencies. There is no restriction on how close distinct points may be. For a list $x$ define the monic orthogonal polynomial norm

$$
h_j(x)=\min_{p\text{ monic},\ \deg p=j}
\left(\sum_l |p(x_l)|^2\right)^{1/2},\qquad 0\le j<\#x.
$$

**Theorem 1.** For every $0<\eta<2\pi$, whenever $Q\le2\pi-\eta$, the singular values in decreasing order satisfy

$$
\boxed{\displaystyle
\sigma_j(A)\ \asymp_\eta\
\frac{h_{j-1}(a)\,h_{j-1}(b)}{(j-1)!}}
\qquad(1\le j\le n). \tag{1}
$$

The constants are independent of both dimensions, the relative numbers of time samples and frequencies, and the pattern of gaps. For $4\le j\le n$ the estimate holds with absolute constants even for $Q\le2\pi$. Every square matrix of order at least three is nonsingular under this last weak inequality. The aperture $2\pi$ cannot be included in the unrestricted two-by-two assertion: the endpoint lists $(0,1),(0,2\pi)$ give identical columns.

The proof takes a detour through a one-dimensional characteristic function. An exact variance obstruction for unimodal distributions gives dimension-free lower bounds on all the required minors. The passage from volumes to individual singular values then uses rapid decay of successive orthogonal norms after factorial normalization.

**Rank question.** F. Ng and J. N. Kutz, [*Stable Takens' Embedding Theorem for Non-Uniformly-Sampled Linear Systems*](https://arxiv.org/abs/2608.14001), v1, Conjecture 1, ask about probability-one full rank of the generalized Vandermonde matrix with distinct powers and distinct phases on the unit circle. Take the specified arguments of the nodes, so that the powers mean $e^{i a_i b_j}$. Probability requires a sampling law. For every fixed distinct frequency list and a jointly absolutely continuous time list, full rank holds almost surely, even simultaneously for every submatrix. Indeed each square minor is real analytic and not identically zero, by taking the times in a sufficiently short interval as in Theorem 1 (or by using small equally spaced times and the Vandermonde identity). Its zero set has Lebesgue measure zero. The same argument interchanges time and frequency or varies both. In particular conjugate frequency pairs can be held fixed. Distinctness alone for arbitrary deterministic inputs is insufficient, even with positive distinct times and arguments strictly between $-\pi$ and $\pi$: take times $1,3$ and frequencies $-\pi/2,\pi/2$. Singular sampling laws supported on aliases are also possible. Formula (1) addresses the quantitative question for nonuniform grids within the indicated aperture.

## 2. A sharp variance obstruction

**Lemma 2.** For a real random variable $Z$ with unimodal density and finite variance,

$$
|\mathbb E e^{iZ}|\ge
\frac{\pi^2/3-\operatorname{Var} Z}
     {\sqrt{(2\pi^2/3)^2+4\pi^2}} .
\tag{2}
$$

The variance threshold for the possibility of a zero is sharp, by the uniform law on $[-\pi,\pi]$.

*Proof.* Center $Z$ and write $m$ for a mode. A unimodal density is a mixture of uniform densities on intervals with one endpoint at $m$. Indeed its superlevel intervals contain $m$ up to endpoints. Split each at $m$, weighting each part by its length in the layer-cake representation. Thus $Z=m+UY$ with $U$ independent uniform on $[0,1]$. The first two moments give $\mathbb E Y=-2m$ and $\operatorname{Var} Z=\mathbb E Y^2/3-m^2\ge m^2/3$. We need only the case of variance less than $\pi^2/3$, so $|m|<\pi$.

For $|x|<\pi$ put

$$
b(x)=\frac{x^3-\pi^2 x+2\pi^2\sin x}{3(1+\cos x)} .
$$

It is odd, strictly increasing and has one-sided endpoint limits $\pm2\pi$. The limits follow by Taylor expansion. To verify monotonicity for $0<x<\pi$, differentiation gives

$$
3(1+\cos x)b'(x)=3x^2+\pi^2-x(\pi^2-x^2)\tan(x/2).
$$

By logarithmic differentiation of the cosine product,

$$
\tan(x/2)=4x\sum_{k\ge0}\frac{1}{(2k+1)^2\pi^2-x^2}.
$$

In the subtracted expression the first term contributes $4x^2$. The rest contributes at most $x^2(\pi^2-x^2)/\pi^2$ since $\sum_{k\ge1}1/[k(k+1)]=1$. Thus the derivative is strictly positive.

Write $B=b(m)$ and

$$
F(x)=\frac{x^3-\pi^2 x+2\pi^2\sin x}{3}-B(1+\cos x).
$$

We have $F(m)=0$ and $(x-m)F(x)\ge0$ on $[-\pi,\pi]$. For $x=\pi+u$, $u\ge0$, three times the first term of $F$ is $3\pi u^2+u^3+2\pi^2(u-\sin u)\ge3\pi u^2$, while $B(1-\cos u)\le\pi u^2$. The negative half-line follows by reflection. Thus the average of $F'$ on any interval from $m$ to $x$ is nonnegative. Taking the mixture gives

$$
0\le\mathbb E F'(Z)
 =\operatorname{Var} Z-\pi^2/3+(2\pi^2/3)\mathbb E\cos Z +B\mathbb E\sin Z.
$$

Cauchy–Schwarz and $|B|\le2\pi$ prove the estimate. $\square$

## 3. Determinants as scalar observations of a convex body

For sorted increasing lists $a,b$ of equal length $l$ let $\Delta(a)=\prod_{p<q}(a_q-a_p)$ and $K_l=\prod_{j=0}^{l-1}j!$. Then

$$
D_l(z)=\frac{K_l\det(e^{z a_p b_q})}{z^{l(l-1)/2}\Delta(a)\Delta(b)}
$$

has removable singularity and value one at zero, by expanding the exponential series and selecting the distinct powers $0,\ldots,l-1$ of least total degree.

Here is the classical orbital integral mechanism in elementary form. Compare G. Olshanski, [*Projections of orbital measures, Gelfand–Tsetlin polytopes, and splines*](https://arxiv.org/abs/1302.7116). Form a triangular array with top row $a$, and rows of lengths $l-1,\ldots,1$ interlacing the preceding row. Each child coordinate lies between the parent's corresponding consecutive coordinates. The array region is a compact convex polytope with nonempty interior in its free coordinates. For the uniform array let $S_j$ be the sum of row $j$ of length $j$, with $S_0=0$. Then

$$
D_l(z)=\mathbb E\exp(z Z),\qquad Z=\sum_{j=1}^l b_j(S_j-S_{j-1}). \tag{3}
$$

Indeed the unnormalized integral is $\det(e^{z a_p b_q})/(z^{l(l-1)/2}\Delta(b))$. Prove this by induction, the one-row case being immediate. With second row $x$, multiply the integral for $x$ and $b_1,\ldots,b_{l-1}$ by $\exp(z b_l(\sum a_p-\sum x_p))$. Integrating the rows of its determinant independently over $[a_p,a_{p+1}]$ produces the adjacent differences of exponentials with frequencies $b_q-b_l$, divided by $z(b_q-b_l)$. The adjacent differences are exactly the determinant obtained by removing the last, constant column after factoring $\exp(z b_l a_p)$ from each original row and taking successive row differences. The sign $(-1)^{l-1}$ cancels that from $\prod_{q<l}(b_q-b_l)$. This proves the unnormalized formula, and setting $z=0$ gives volume $\Delta(a)/K_l$.

The distribution of the linear reading $Z$ has a unimodal density for $l\ge2$. In fact it is log-concave by convexity of the polytope, using Brunn–Minkowski for parallel sections (for a one-dimensional polytope it is uniform). To obtain the variance subtract the means of the lists, which shifts $Z$ by a constant as seen from the determinant by row and column factors. For centered lists the coefficient of $z$ in $D_l$ vanishes and the coefficient of $z^2$ is

$$
\frac{h_2^{\rm sym}(a)h_2^{\rm sym}(b)}{l(l+1)}
+\frac{e_2(a)e_2(b)}{l(l-1)}.
$$

Indeed the two choices of increasing powers at excess degree two are $0,\ldots,l-2,l+1$ and $0,\ldots,l-3,l-1,l$. Their alternants divided by the Vandermonde are $h_2^{\rm sym}(a)=(\sum a_i)^2-e_2(a)$ and $e_2(a)=\sum_{i<j}a_i a_j$. This follows by reducing the last high power modulo $\prod_i(X-a_i)$, as does the excess-one ratio $\sum a_i$. The denominators are the factorial ratios in the series. Consequently for $l\ge2$

$$
\operatorname{Var}Z=
\frac{\sum (a_i-\bar a)^2\sum(b_i-\bar b)^2}{l^2-1}
\le \frac{\lfloor l^2/4\rfloor^2}{l^2(l^2-1)} Q^2 .
\tag{4}
$$

The upper bound maximizes a convex quadratic on the box by moving each entry to an endpoint and balancing the counts. For $l\ge3$ the factor is at most $1/15$ (check odd and even separately). Formula (2) therefore gives an absolute positive lower bound for $|D_l(i)|$ when $Q\le2\pi$, since $4\pi^2/15<\pi^2/3$. For $l=2$ the factor is $1/12$ and the same conclusion holds with an $\eta$-dependent constant at $Q\le2\pi-\eta$. For $l=1$ the modulus is one. The upper bound is always one by (3).

In particular all the lower bounds for orders $l\ge3$ hold also for $Q\le\sqrt5\,\pi-\eta$, with constants depending on $\eta$. The same applies to the $j\ge4$ conclusion of Theorem 1 by the argument below. We do not claim that this enlarged aperture is optimal.

## 4. From volumes to every singular value

Let $E_j$ denote the elementary symmetric function of order $j$ of the squared singular values $s_i=\sigma_i^2$, with $E_0=1$. For a list $x$ put

$$
Z_j(x)=\sum_{|I|=j}\Delta(x_I)^2=\prod_{r=0}^{j-1}h_r(x)^2 .
$$

The second equality follows by Cauchy–Binet on the first $j$ powers and by Gram–Schmidt with monic normalization. Again by Cauchy–Binet $E_j$ is the sum of squared absolute $j$-rowed minors. Thus §3 gives, with **one** pair of constants for all indicated $j$,

$$
E_j\asymp \frac{Z_j(a)Z_j(b)}{K_j^2}.
\tag{5}
$$

This holds for all $j$ under the strict aperture with margin, and for $j\ge3$ under $Q\le2\pi$. Multiplying the minimizing polynomial of degree $r-1$ by the coordinate minus the list midpoint shows

$$
h_r(x)\le\tfrac12\operatorname{diam}(x)h_{r-1}(x).
$$

Hence for $4\le j<n$,

$$
\frac{E_{j-1}E_{j+1}}{E_j^2}\le\frac{C}{j^2}\left(\frac Q4\right)^2 . \tag{6}
$$

We verify that uniformly $E_j\asymp s_1\cdots s_j$ in this regime, a step for which the usual binomial comparison would lose dimension-dependent factors. Assume $n\ge3$, so all $s_i>0$ by the maximal minor estimate. Write $b_j'=E_j/E_{j-1}$. The sequence $b_j'$ is nonincreasing by Newton's inequalities. For $j<n$ and $j$ larger than a fixed constant $J$ in (6), put

$$
z=(b_j'b_{j+1}')^{-1/2},\qquad r=(b_{j+1}'/b_j')^{1/2}=O(1/j).
$$

Draw independent Bernoulli variables with success probabilities $p_i=zs_i/(1+zs_i)$. The probability that their sum $S$ equals $k$ is proportional to $E_k z^k$. Thus the ratio to the probability at $j$ is at most $r^{|k-j|}$. In particular

$$
\mathbb E(S-j)^2=O(1/j),\qquad
\sum_i\min(p_i,1-p_i)\le2\operatorname{Var}S=O(1/j).
$$

For $J$ sufficiently large the number of probabilities at least $1/2$ is exactly $j$: this integer differs from $j$ by at most the last sum plus $|\mathbb E S-j|<1/2$, increasing $J$ to make the total less than one. The probability of selecting exactly the first $j$ indices is at least $1-O(1/j)$ by the union bound. Conditional on $S=j$ that probability is $s_1\cdots s_j/E_j$, proving the comparison, with relative error $O(1/j)$ there. For $j=n$ the product identity is exact.

To cover smaller orders fix an order $K>J$ above the threshold. If $n<K$, the ordinary binomial bound suffices. Otherwise the comparison at $K$ gives $\sum_{i>K}s_i\le C s_K$ by considering terms in $E_K$ using the first $K-1$ indices. For $j<K$ expand $E_j$ according to the number $u$ of indices in this tail. Their elementary sum is at most $(Cs_K)^u/u!$. The other factor is at most $\binom K{j-u}s_1\cdots s_{j-u}$. Since $s_K\le s_j$, summing proves the comparison with a fixed constant for every smaller $j$ too. The same argument covers $n=1,2$ under the strict aperture via the binomial bound.

Consequently $s_j\asymp E_j/E_{j-1}$, and division in (5) proves (1) wherever the two adjacent estimates hold. This proves Theorem 1. $\square$

## 5. A conditioning formula with no separation parameter

For a square $n$-point list,

$$
h_{n-1}(x)=\left(\sum_{i=1}^n \prod_{j\ne i}|x_i-x_j|^{-2}\right)^{-1/2}
$$

by taking the ratio $Z_n/Z_{n-1}$. For a square Fourier matrix the product of these two explicit norms divided by $(n-1)!$ therefore gives the smallest singular value within the stated constant factors. For a rectangular design with more readings than modes, keep the orthogonal polynomial norm on the time list and the explicit expression on the frequency list. Any erasures merely change the retained time list, and within the aperture the same comparison holds with the same constants for every such list. These are finite-window bounds. Probability-one rank alone cannot give convergence to an isometry along a particular infinite sampling scheme.

## 6. Why the endpoint really needs the order cutoff

Take lists $x=(0,\delta,1)$ and $2\pi x$ with $0<\delta<1/2$. The matrix tends to the all-ones matrix. The two-by-two minors are $O(\delta)$ because each is zero at $\delta=0$ and analytic. One minor, using rows $0,1$ in the time list (the two endpoints) and columns $0,2\pi\delta$, has modulus $|e^{2\pi i\delta}-1|\asymp\delta$. Thus $E_2\asymp\delta^2$ and $\sigma_2\asymp\delta$ by the fixed three-dimensional comparison. But $h_1(x)h_1(2\pi x)$ stays bounded away from zero. By §3 the determinant has magnitude comparable to $\delta^2$, so $\sigma_3\asymp\delta$ as well, whereas $h_2(x)h_2(2\pi x)$ is of order $\delta^2$. Thus both orders two and three can violate (1) at $Q=2\pi$, even though every positive-$\delta$ matrix here is nonsingular. Order one itself causes no difficulty: the upper bound by Frobenius norm is immediate. After centering the lists, restrict to at least half the rows with time values in a half-length interval. Recenter these rows and all frequency values by row and column phases, so every resulting phase has absolute value at most $\pi/4$ at aperture $2\pi$. Testing on a constant unit vector gives the lower bound by a constant times $\sqrt{LM}$.

[check_fourier.py](check_fourier.py) reproduces the degenerating example and checks the squared volume bounds on an irregular rectangular design with time separations down to $10^{-14}$. Its numerical output is diagnostic only.
