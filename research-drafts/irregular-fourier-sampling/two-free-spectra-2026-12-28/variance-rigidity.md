# The first Fourier zero at fixed permutation variance

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## The threshold and its scope

For two nonconstant real lists of size $n\ge2$ let $X,Y$ be their
centered Euclidean unit vectors. Write
$$
 t=\frac{\|a-\bar a\|_2\|b-\bar b\|_2}{\sqrt{n-1}},\quad
 e=\sqrt{n-1}\sum_i X_iY_{\pi(i)},\quad
 \delta=\mathbb E\frac{(e^2-1)^2}{1+e^2}
$$
for a uniform permutation $\pi$. Use the continuous normalized
Fourier volume $F(t)$, including Hermite data at ties, as in the
[permutation notes](handoff-2026-12-26/notes/permutation-angle.tex#L34-L89).
In particular $\mathbb E e=0$, $\mathbb E e^2=1$.
Put $B_n=j_{(n-1)/2,1}$. Write $H_m$ for the characteristic
function of twice a $\mathrm{Beta}(m,m)$ variable minus one,
and $b_m$ for the first positive zero of
$2m\int_0^1 r^{2m-1}H_m(rt)\,dr$.

**Theorem.** For every even order and all sufficiently large odd
orders the minimum $t$ at a zero is respectively
$$
 B_{2m},\qquad T_0=\sqrt{(n-1)/n}\ b_m \quad(n=2m+1).
$$
Up to exchange, permutations, shifts and nonzero rescalings,
the only equality pair is one outlier opposite equal numbers
at the two endpoints, with one extra midpoint in odd order.
The infimum for distinct lists is the same, attained only
in order two in this range. The odd excess over $B_n$ tends
to $1/4$.

In every order, $|F(t)|\ge H_{n/2}(t)$ through $B_n$.
Equality at a positive point of this interval characterizes the
even candidate shape. Put $\mathcal S$ equal to the set of
centered unit spikes (one outlier, either sign) and
$\mathcal R=\{\pm1/\sqrt n\}^n$. Then
$$
 \delta\asymp \min_{(V,W)=(X,Y),(Y,X)}
  \big(\operatorname{dist}(V,\mathcal S)^2+
       \operatorname{dist}(W,\mathcal R)^2\big),\qquad
 t\ge B_n(1+c\delta)\quad\text{at any zero}
$$
with absolute constants. In odd order $t\ge B_n+c'$ at zeros
for some absolute $c'>0$.

These estimates concern the standard deviation of a permutation
sum. For diameter product $q$ and empirical variances $v,w$ on
unit intervals, $t/q=n\sqrt{vw/(n-1)}$. In particular the
[weak collapse theorem](weak-collapse.md) leaves a two-spread
problem where this factor can have order $\sqrt n$.

## Angular input

We use the [finite permutation equation and proof](handoff-2026-12-26/notes/permutation-angle.tex#L156-L239)
and the [angle comparison including the quantitative correction](handoff-2026-12-26/notes/permutation-angle.tex#L240-L403).
Those calculations give the modulus and zero inequalities above,
with equality of moduli at a positive point through $B_n$ exactly
when $e^2=1$. They do not assume either target stated in the
introduction of those notes. Briefly, for the sum $L$ of
transposition differences the equation is
$\Psi'=ie\Psi-L\Psi/t$, $\Psi(0)=1$, $\mathbb E\Psi=F$.
The gap $n$ off constants gives the comparison angle
$\arctan(-H_{n/2}'/H_{n/2})$. Testing the defect of direction
against the centered $(e^2-1)/(1+e^2)$, whose Dirichlet energy
is $O(n\delta)$, decreases the comparison speed by $c\delta$.
We supply the two missing steps, the inverse estimate and the
odd comparison with a moving spike.

## Two disjoint exchanges detect the spike

The defect lies between $\mathbb E(|e|-1)^2$ and twice that
quantity. The bilinear statistic for any two centered vectors has
$L^2$ norm the product of their Euclidean norms. At a unit spike
in the first argument it is, up to sign, $\sqrt n Y_{\pi(i)}$.
The triangle inequality therefore gives the upper bound on
$\delta$ by the displayed distances.

Take $n\ge4$. Make independent uniform orderings of the two
index sets, pair consecutive positions in each, and match
corresponding pairs with independent uniform orientations.
If odd, match the two remaining entries. This gives a uniform
permutation. Given the two orderings,
$$
 e=c_0+\sum_{p=1}^{\lfloor n/2\rfloor}a_p\varepsilon_p,\quad
 a_p=\tfrac12\sqrt{n-1}(X_i-X_j)(Y_k-Y_l),\quad
 S=\sum a_p^2,\quad H=c_0^2+S .
$$
The indices are the two pairs in slot $p$, and the signs are
independent. Write $\delta_0$ for the conditional defect. Then
$$
 \delta_0\gtrsim \frac{\sum_{p\ne r}a_p^2a_r^2}{1+S},
 \qquad \delta_0\ge S/4\quad(H>4).
$$
Indeed $\delta_0\ge(\sqrt H-1)^2$, which suffices for $H>4$.
Otherwise put $Z=e^2-1$. The degree-two cube estimate
$\|Z\|_4\le3\|Z\|_2$ follows by induction from
$\mathbb E_\epsilon(u+\epsilon v)^4\le(u^2+3v^2)^2$
and the triangle inequality in $L^2$, giving squared norm
at most $\sum_I 3^{|I|}\widehat Z(I)^2$.
The same estimate at degree one bounds $\|e\|_4$ absolutely.
Cauchy–Schwarz gives
$(\mathbb E Z^2)^2\le\delta_0\mathbb E Z^2(1+e^2)
\lesssim\delta_0\mathbb E Z^2$ conditionally.
Use the coefficients $2a_pa_r$ of the two-sign terms.

In fact $\mathbb E\sum_{p\ne r}a_p^2a_r^2\lesssim\delta$.
Given any one or two pair slots, the conditional expected sum
of the remaining squares is bounded absolutely. For $N$ unused
indices on each side, the mean squared difference on either
side is at most $2/(N-1)$ by the unit norms. Multiply the two
bounds by $(n-1)/4$ and the number of remaining slots, taking
zero if $N<2$. Terms with $a_p^2>4$ thus cost at most a constant
times $\mathbb E\sum a_p^2{\bf1}_{a_p^2>4}\le4\delta$ by
conditioning on slot $p$, and likewise for $r$. For the rest
condition on both slots. Jensen gives
$\mathbb E[(1+S)^{-1}\mid p,r]\gtrsim1$ when both squares
are at most four, proving the assertion.

For a centered unit vector $V$ set
$$
 J(V)=n^{-2}\sum_{i,j,k,l\ {\rm distinct}}
 (V_i-V_j)^2(V_k-V_l)^2
 =\frac4{n^2}\left(n^2-3n+3-n(n-1)\sum V_i^4\right).
$$
The identity follows by expanding, or summing the second
difference over the complement of $i,j$ first. Sampling two
slots gives $\delta\gtrsim J(X)J(Y)$ since the multiplying
factor is
$\lfloor n/2\rfloor(\lfloor n/2\rfloor-1)(n-1)^2 n^4/
(16(n(n-1)(n-2)(n-3))^2)$, bounded below.

We have $J(V)\gtrsim\operatorname{dist}(V,\mathcal S)^2$.
Near a spike at $i$, say within $1/10$, every $|V_i-V_j|$
for $j\ne i$ exceeds $1/2$. Restrict the sum to this first
index. Each pair $k,l$ outside $i$ admits $n-3$ choices of $j$,
and the sum of its squared differences is $2(n-1)$ times the
squared norm perpendicular to that spike, comparable to squared
distance. Away from the spikes,
$\max_i |V_i|\le\sqrt{(n-1)/n}(1-1/200)$.
Use $\sum V_i^4\le\max V_i^2$ for all sufficiently large $n$.
For the finitely many others use compactness. Two disjoint
unequal pairs exist unless all but one entry agree, as is seen
by removing an unequal pair and testing its two entries against
two remaining equal entries if the remainder is constant.

Both vectors cannot be arbitrarily close to spikes at small
defect. For two spikes $\mathbb E|e|=2\sqrt{n-1}/n\le\sqrt3/2$,
and moving them changes this expectation by at most the sum
of the distances. Thus for small $\delta$ one spike distance
is bounded below, forcing the other to be $O(\sqrt\delta)$.
Replacing the nearer vector by its spike in $L^2$ now forces the
opposite sign distance to be $O(\sqrt\delta)$. For larger defect
use boundedness. At $n=3$ the three cyclic shifts give a sum
zero, impossible for three signs, so compactness suffices.
At $n=2$ both distances vanish. This proves the inverse estimate
and classifies equality since a centered sign vector is balanced.
It also gives the even minimum.

## The bounded imbalance at a real zero

In odd order the candidate has a zero at $T_0$ by the simplex
integral. We have $T_0-B_n\to1/4$ by the
[Bessel comparison](balanced-fourier-spectrum.tex#L1593-L1619)
and the [first-zero expansion](handoff-2026-12-26/notes/permutation-angle.tex#L96-L108).
Consider any sequence of odd-order zeros with $n\to\infty$ and
$t=B_n+O(1)$. Thus $\delta=O(1/n)$. After exchange and reflection
write
$$
 X=\sqrt{1-h}\,s+r,\quad
 s=\frac{e_n-\mathbf1/n}{\sqrt{(n-1)/n}},\quad
 r_n=\sum r_i=0,\quad \|r\|^2=h=O(1/n),\quad u=\sqrt n\,Y .
$$
Then $\sum u_i=0$, $\sum u_i^2=n$ and $\sum(|u_i|-1)^2=O(1)$.
In particular $u$ is uniformly bounded. So is $e$, since the
residual contributes at most $\sqrt{(n-1)h}$.

In this regime $\mathbb E e^3=O(1/n)$ at a real zero.
We detail the argument from the [full skewness identity](handoff-2026-12-26/notes/permutation-skewness.tex).
Put $\mu=\mathbb E e^3$, $b=e^2-1-\mu e$, $\tau=\|b\|_2$,
and let $J,L_\perp$ be multiplication by $e$ and the Laplacian
compressed to the complement of $1,e$. Then $\tau^2=O(\delta)$,
$\|J\|=O(1)$ and $\|L_\perp b\|\le 2n\tau$ by the
[two eigenvalues of the square](handoff-2026-12-26/notes/permutation-angle.tex#L302-L323).
At variable time $v$ put $\Psi=f\,1+f'e/i+w$. Thus
$$
 f''+(n/v)f'+f-i\mu f'=-b^*w,\qquad
 w'=(iJ-L_\perp/v)w+b f'.
$$
The propagator $U(v,s)$ of the homogeneous second equation has
norm at most $(s/v)^n$. Integrate the forcing by parts, using
$\partial_s U=U(L_\perp/s-iJ)$. The local term $b f(v)$ in $w$
has real pairing against $b\overline f(v)$. Integrating the
imaginary part of the first equation against $v^n\overline f$
through the zero $t$ therefore gives
$$
 \frac{n|\mu|}{2}\int_0^t v^{n-1}|f|^2\,dv
 \le C n\tau^2\int_{0<s<v<t}s^{n-1}|f(s) f(v)|\,ds\,dv .
$$
After the weight $v^{(n-1)/2}$ the kernel $(s/v)^{(n-1)/2}$
on $s<v$ has row and column integrals at most $2t/(n-3)$.
This proves the assertion by Cauchy–Schwarz.

Grouping the equal indices in the permutation third moment gives
$$
 \mu=\frac{n\sqrt{n-1}}{n-2}
      \left(\sum X_i^3\right)n^{-3/2}\sum u_j^3 .
$$
Since $\sum X_i^3\to1$, we have $\sum u_j^3=O(1)$.
Choose nearest signs $\epsilon_j$ and write $u_j=\epsilon_j+d_j$.
Then $\sum d_j=-\sum\epsilon_j$ and
$\sum u_j^3=-2\sum\epsilon_j+O(\sum d_j^2)$.
Hence $\sum\epsilon_j=O(1)$. Centering and the exact second moment
also give $\sum\epsilon_j d_j=-\sum d_j^2/2$.
Thus both group sums of the $d_j$ are bounded. This step needs
a real zero. Centering and distance to signs alone allow imbalance
of order $\sqrt n$.

## A cofactor which hardly varies on the Airy contour

Put $N=n-1$. A common translation of the rows reduces the exponent
to the first $N$ times $c_i=t\sqrt{(n-1)/n}\,r_i$ and the final
time $T=t\sqrt{1-h}$, with poles $iu_j$.
In particular $\sum c_i=0$, $\sum c_i^2=O(n^2h)=O(n)$.
Write $Y_u(z)=\prod(z-iu_j)$. The zero implies
$$
 0=\oint \frac{e^{Tz}}{Y_u(z)}\,P(z)\frac{dz}{2\pi i},
 \qquad P(z)=\sum_{\ell(\lambda)\le N}
 \frac{s_\lambda(c)s_\lambda[iu-z]}{(N)_\lambda}.
 \tag{1}
$$
Here the second alphabet subtracts $z^k$ from each power sum
and $(N)_\lambda=\prod_{(i,j)\in\lambda}(N+j-i)$.
For distinct knots this is expansion in the last row divided
by the cluster and frequency Vandermondes, up to a nonzero
constant. At $z=iu_j$ the sum gives precisely the normalized
deleted exponential determinant. The polynomial interpolation
argument in the [deletion identity](handoff-2026-12-26/notes/two-spectra.md#a-formula-away-from-the-knots)
applies to this one varying deletion. The formula passes to ties
by continuity since $T$ stays separated from the cluster.
The contour is any positive circuit of the poles.

On every fixed disk about zero,
$$
 P(0)=\exp(-n\sum c_i^2/(2N^2))+o(1),\qquad
 |P(z)-P(0)|\lesssim \sqrt n\,h .
 \tag{2}
$$
For a proof let $d=|\lambda|$. Each column of height $k$ in
$(N)_\lambda$ has geometric mean at least $(N!)^{1/N}\ge N/e$,
by taking the first $k$ factors in decreasing order. Choose small
fixed $\gamma>0$ and large fixed $\beta$ with $\gamma\beta>2e$.
Scale the two alphabets by $\gamma/\sqrt N,\beta/\sqrt N$.
By homogeneity the residual factor is bounded by $2^{-d}$.
On the scaled first side the $\ell^2$ norm of the nonempty
Schur coordinates is $O(\sum c_i^2/N)$. Indeed the square norm
including the empty partition is
$\exp(\sum_{k\ge1}|p_k|^2/k)$ by the Schur Cauchy identity.
Here $p_1=0$ and $|p_k|\le(\gamma^2\sum c_i^2/N)2^{2-k}$
for $k\ge2$, taking $\gamma\max|c_i|/\sqrt N\le1/2$.
On the other side the full norm is bounded by the same identity,
since $u$ is centered and uniformly bounded and only the scaled
second power sum can be of order one. The change in the power
sums has norm $O(N^{-1/2})$ with weights $1/k$, hence so does
the change of the Schur vector. Indeed for two power-sum vectors
$p,p'$ the inner product is $\exp(\sum p_k\overline{p'_k}/k)$,
so the squared distance is bounded on bounded balls by a constant
times $\sum|p_k-p'_k|^2/k$ by Taylor expansion. These identities
also hold for formal subtractions by the homogeneous Cauchy
identity and absolute convergence. Cauchy–Schwarz proves the
second estimate.

At $z=0$ replace the denominator by $N^d$, summing over all
partitions. For each fixed degree the relative change is $O_d(1/N)$
and the tails in both sums are uniformly geometric by the preceding
bounds. Cauchy's identity now gives the exponential of
$\sum_{k\ge1}p_k(c)p_k(iu)/(kN^k)$. Only the second term survives
up to $o(1)$, proving (2). In particular $P(1)$ stays bounded
away from zero, and $P/P(1)-1$ and its first two derivatives
are $O(\sqrt n\,h)$ on fixed disks by Cauchy's estimate.

## The signed comparison in odd order

Now take $t\le T_0$. Write $p=n/2$, $\rho=(p/2)^{1/3}$,
$b=\sqrt{n/(n-1)}$ and $u^0=(-b,\ldots,-b,0,b,\ldots,b)$
with $m$ copies of each nonzero entry. Use
$$
 C(u)=\sum\frac{1-u_j^2}{1+u_j^2}
 =\frac12\sum\frac{(1-u_j^2)^2}{1+u_j^2},\quad
 D(u)=\sum\frac{2u_j}{1+u_j^2},\quad
 C_0=C(u^0)=\frac n{2n-1},\quad D(u^0)=0 .
$$
The second expression for $C$ uses $\sum u_j^2=n$.
Let $\Delta=T_0-T\ge0$, so $\Delta=O(1)$ and $\Delta\ge th/2$.
Use the contour with right edge $\Re z=1+1/\rho$,
$|\Im z|\le R$, closed to the left by a semicircle of radius
$R$ centered at $1+1/\rho$, for a sufficiently large fixed $R$.
Define
$$
 W_0(z)=e^{T_0(z-1)}Y_{u^0}(1)/Y_{u^0}(z),\quad
 Q(z)=e^{-\Delta(z-1)}
 \frac{Y_{u^0}(z)Y_u(1)}{Y_u(z)Y_{u^0}(1)} .
$$
Then $\oint W_0\,dz=0$ exactly by the candidate zero. Moreover
$$
 \left|\oint (z-1)W_0(z)\,dz\right|\asymp \rho^{-2},\qquad
 \int |z-1|^j |W_0(z)|\,|dz|=O(\rho^{-1-j})
 \quad(j=0,1,2).
 \tag{3}
$$
Indeed replace $z$ by $b w$, so the reference has poles
$\pm i,0$ and time $bT_0=b_m$. The
[Airy contour proof](exceptional-fourier-knots.tex#L349-L431)
gives the first derivative limit proportional to
$-\operatorname{Ai}'(-\alpha)\ne0$ at the largest Airy zero.
The shift of origin from $1$ to $1/b$ in the linear factor adds
zero to the integral. The normalization changes by a bounded
factor bounded away from zero since $b-1=O(1/n)$ and the
logarithmic derivative near one is $O(n)$. The rescaled line
has $\rho(\Re w-1)=1+o(1)$, with the same Gaussian majorant
by the displayed Taylor estimates there. On the closing arc
$|z-iu_j^0|\ge R-O(1)$ and the exponential is at most
$e^{T_0/\rho}$, giving exponential decay. Equivalently one
may move the line to the indicated reference line by Cauchy's
theorem for the first moment.

Uniformly on this contour $Q$ is bounded, with bounded first
two derivatives near one. To see this, expand the individual
logarithms of $(1-iu)/(z-iu)$ in real $u$ around each nearest
sign. The zeroth order terms differ from the reference by
$O(1)$ in total by bounded imbalance, the first orders by the
two bounded group sums and the remainder by $\sum d_j^2=O(1)$.
Branches can be chosen at $u=0$ and continued along the bounded
real interval, since the contour stays a fixed distance from
the whole imaginary segment. The estimates hold also on a
fixed small disk around one. Thus $Q(1)=1$ and
$$
 Q'(1)=-\Delta-\tfrac12(C(u)-C_0+iD(u)).
 \tag{4}
$$
Divide (1) by the nonzero constant factors to integrate
$W_0 Q P/P(1)$. Subtract the constant term against $W_0$.
Taylor expansion, (2) and (3) give
$$
 |\Delta+\tfrac12(C(u)-C_0+iD(u))|
 \lesssim \rho^{-1}+\sqrt n\,h=o(1).
 \tag{5}
$$
For clarity the Taylor remainder of $Q$ is bounded by a constant
times $|z-1|^2$ even on the distant part by boundedness there,
and the cofactor error by $O(\sqrt n\,h)|z-1|$.

Round to signs as before. Odd parity gives
$$
 1-|D|\le\sum_j\frac{(1-|u_j|)^2}{1+u_j^2}
 \le 2C .
$$
Hence $D\to0$, $2C\to1$ and $\Delta\to0$.
The gap of the last inequality is the middle sum with each
term multiplied by $2|u_j|+|u_j|^2$. It tends to zero, while
the middle sum tends to one. Thus a smallest absolute entry
$v$ tends to zero and accounts for the entire middle sum in
the limit. All other entries approach signs in squared sum.
Their signs balance since their sum differs from $D$ by $o(1)$
after omission of $2v/(1+v^2)$. Label the other entries
$\epsilon_j b+f_j$ with balanced signs and put $E=\sum f_j^2=o(1)$.

We must retain errors relative to the displacement even when
it is arbitrarily small. The two exact constraints are
$$
 \sum f_j=-v,\qquad 2b\sum\epsilon_j f_j=-v^2-E .
$$
Each signed group sum of the $f_j$ is therefore $O(|v|+E)$.
Taylor expansion around $u^0$ on the same whole contour costs
this much in the linear terms and $O(v^2+E)$ in the remainder.
Exponentiating the resulting logarithm estimate bounds
$Q-1$ on the contour and near one by $O(\Delta+|v|+E)$.
Apply Cauchy's estimate for its second derivative on a smaller
disk and repeat the same integral calculation to obtain
$$
 |\Delta+\tfrac12(C-C_0+iD)|
 \lesssim (\Delta+|v|+E)/\rho+\sqrt n\,h
 =o(\Delta+|v|+E)
 \tag{6}
$$
whenever the last sum is positive. Here $\sqrt n\,h=O(\Delta/\sqrt n)$.

For the real part, $\phi(x)=(1-x)/(1+x)$ has strictly positive
second derivative near $1$. Expand $\phi(u_j^2)$ about $b^2$
on the nonzero reference entries. The summed linear term is
$-\phi'(b^2)v^2$, and the quadratic remainder is at least
$cE$ since $|u_j+\epsilon_j b|$ is bounded below. The central
entry costs $O(v^2)$, so $C-C_0\ge cE-O(v^2)$.
For the imaginary part, the derivative of $d(x)=2x/(1+x^2)$
is even and $d'(b)=O(1/n)$. Thus
$D=2v+O(|v|^3+|v|/n+E)$. If (6) holds with positive divisor,
then $v^2=o(\Delta+|v|+E)$ and its real part forces $\Delta+E=o(\Delta+|v|+E)$ and the imaginary
part then forces $|v|=o(\Delta+|v|+E)$, impossible. Therefore
$\Delta=h=E=v=0$ and $t=T_0$. This proves exact optimality and
uniqueness for all sufficiently large odd orders.

For the remaining finitely many odd orders the defect has a
positive minimum by compactness and the inverse estimate,
since no sign vector is centered in odd order. This
proves the uniform positive additive parity price, without
identifying those finite minima. In the orders with classified
minima the reference zero is simple, by the Bessel equation in
even order and by (3) in large odd order. Split ties while
preserving opposite reflection symmetry. The centered determinant
stays real and the zero persists with converging variance by a
sign change. Equality with distinct knots is excluded by the
classification except at $n=2$.
