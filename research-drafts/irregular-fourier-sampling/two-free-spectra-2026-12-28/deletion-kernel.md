# The mixed response of two free Fourier spectra

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## A Cauchy limit for formal deletions

We prove the [kernel conjecture in the December essay](handoff-2026-12-26/essay.md#delete-a-point-which-was-never-there)
in the [two-free disk](two-free-disks.md#a-uniform-disk).
Both limiting laws can have positive spread. The limiting
kernel has two prescribed marginals on the whole product of
the two interiors. The formal deletion limit is local, a
distinction that matters even for two point masses.

Use centered complex lists $x_i,y_j$ in disks of radii
$a=.27$ and $b=.39$. Centered means empirical mean zero.
Let their laws tend weakly to $\mu,\nu$. Use $e^{ntv}$,
including Hermite evaluation at ties. Let $X,Y$ be the monic
knot polynomials and $E$ the coefficient matrix of the exponential
reduced modulo $X,Y$ in the increasing monomial bases. Let
$b_X(s)$ be the column of coefficients in $t$ of
$(X(t)-X(s))/(t-s)$.

For fixed $d\ge0$ let $T_d(s,v)$ denote the size $n-d$ normalized
determinant with $d$ copies of $s,v$ **formally subtracted**
from the two lists. Precisely, use the [Schur sum and complementary minors](handoff-2026-12-26/notes/two-spectra.md#a-finite-toda-equation-for-repeated-deletions)
with $iq$ replaced by $n$. Thus $T_0=c_n\det E$ with
$c_j=(\prod_{h=0}^{j-1}h!)/n^{\binom j2}$. Keep the exponent
parameter $n$ at all depths.

**Theorem.** There are univalent coordinates $p(s),r(v)$ on
the two limiting contour interiors, both vanishing at zero.
For every fixed $d\ge1$, on a neighborhood of $(0,0)$ the
polynomials $T_d$ are eventually nonzero and locally uniformly
$$
 \frac{T_d(s,v)T_d(0,0)}{T_d(s,0)T_d(0,v)}
 \longrightarrow (1-p(s)r(v))^{-d^2},\qquad
 \frac1{d^2}\partial_s\partial_v\log T_d(s,v)
 \longrightarrow L(s,v)=\frac{p'(s)r'(v)}{(1-p(s)r(v))^2}.
 \tag{1}
$$
The coordinates are determined by the matched inverse graph,
up to $p\mapsto cp,\ r\mapsto r/c$. On the product of its
interiors the kernel satisfies
$$
 \partial_s\partial_v\log L=2L,\qquad
 \int L(s,v)\,d\nu(v)=1,\qquad \int L(s,v)\,d\mu(s)=1 .
 \tag{2}
$$
In particular the limiting mixed responses at adjacent fixed
depths agree, including in the presence of odd moments.
We use the previous independent nonvanishing proof for $T_0$.

## A forced interpolation problem

Use the notation of [the two-free proof](two-free-disks.md#descent-on-the-entire-image-circle),
abbreviating $V_x,W_y$ by $V,W$. Thus
$D(t)=e^{nV(t)}=X(t)e^{na_1(t)}$,
$e^{nW(v)}=Y(v)e^{nb_1(v)}$ and
$\Phi(t,v)=tv-V(t)-W(v)$ has value $C$ on the matched graph.
Finite maps and phases depend on $n$. The maps converge
on the comparison collars. Indeed after subselection the
supporting disk centers converge. Use fixed projection circles
with a small enlargement about these limiting centers. The
uniform contraction and convergence of the Cauchy transforms
give the limiting fixed point. This limit is independent of the
choice of limiting disks. Scale both laws from zero as in the
[continuation proof](two-free-disks.md#why-these-are-inverse-functions).
For sufficiently small scale one can deform the projection circles
to common small circles about zero, since the scaled transforms
are close to reciprocals outside them and the projection inputs
are bounded. At general scale use analytic continuation.

For a parameter $s$ take the unique polynomial $P_s$ of degree
below $n$ such that
$$
 g_s(t)=\oint e^{ntv}\frac{P_s(v)}{Y(v)}\frac{dv}{2\pi i}
 \equiv \frac{X(t)-X(s)}{t-s}\pmod X .
$$
Indeed the column of integrals of $v^j P_s(v)/Y(v)$ with measure
$dv/(2\pi i)$ for $0\le j<n$ must equal $E^{-1}b_X(s)$.
Multiplying this column by $b_Y(v)^\top$ gives $P_s(v)$ by
Cauchy's formula, which also proves that the correspondence
between columns and polynomials is bijective. Consequently
$$
 P_s(v)= b_Y(v)^\top E^{-1}b_X(s)
       = \frac{c_n}{c_{n-1}}\frac{T_1(s,v)}{T_0}.
$$
Put
$$
 K(t)=\frac{e^{na_1(s)}}{D(t)}
       \left(g_s(t)+\frac{X(s)}{t-s}\right),\qquad
 M(v)=\frac{e^{n(C+a_1(s)+b_1(v))}}{\sqrt{2\pi n}}P_s(v).
$$
Then $H(t)=K(t)-1/(t-s)$ is holomorphic through the time
interior, **also when $X(s)=0$**, by the congruence.
We have the exact identity
$$
 e^{na_1(s)}g_s(t)=D(t)H(t)+\frac{D(t)-D(s)}{t-s}.
 \tag{3}
$$

## Controlling the source uniformly

Let $\Gamma_\rho=Z(\{|x|=\rho\})$, and let $M_\rho,H_\rho$
be the respective sup norms on $\Gamma_\rho$ and the time circle.
Take all radii in a sufficiently small fixed interval about one.
There are fixed $\delta,\eta>0$ such that for $|s|\le2\delta$,
$|x|=\rho$ and $z=Z(x)$,
$$
 \Re(V(s)+C+W(z))\le-3\eta,\qquad \Re(xz)>1/2 .
 \tag{4}
$$
At radius one the [initial radial estimate](two-free-disks.md#the-inverse-radial-inequality)
at $u=0$ already replaces $\Re V(0)$ by its upper bound
$\log a$, with strict margin. By centering and Jensen,
$\Re V(s)\le\tfrac12\log(a^2+|s|^2)+.374|s|$
near zero. Also $|xZ(x)-1|\le .104+.374$ on the unit circle.
These strict bounds persist for nearby radii. Decrease $\delta$
so that $2\delta|z|\le\eta$.

For $|s|\le\delta$ the forward identity is
$$
 K(x)=\sqrt{2\pi n}\oint_{\Gamma_\rho}
      e^{n(\Phi(x,v)-C)}M(v)\frac{dv}{2\pi i}
      +\frac{D(s)}{(x-s)D(x)} .
$$
The last term is exponentially small by (4) and
$V(x)=xz-W(z)-C$ modulo periods. Hence $H_\rho=O(1+M_\rho)$.

Fix $\rho<\rho'$ and set $x'=(\rho'/\rho)x$.
In the [finite inverse identity](two-free-disks.md#why-no-finite-determinant-can-vanish-along-a-growing-sequence)
the remainder stays $O(e^{-c n}M_{\rho'})$ for some $c>0$,
since it depends only on the forward drop and the positive
gap just past the saddle. The main term for $M(z)$ is now
$$
 \sqrt{\frac n{2\pi}}\int_0^{x'}
 e^{n(C+W(z)-tz)}
 \left[D(t)H(t)+\frac{D(t)-D(s)}{t-s}\right]\,dt .
$$
The first summand is $O(H_{\rho'})$ after integration by the
radial estimate and the maximum principle. For $|t|\le3\delta/2$
the divided difference is bounded by a constant times
$\sup_{|u|\le2\delta}|D(u)|$, by the Cauchy estimate on the
segment from $s$ to $t$. Thus its contribution there is
exponentially small by (4). For larger $|t|$ the denominator
is separated from zero, the $D(t)$ part costs $O(1)$ by
radial descent, and the $D(s)$ part is exponentially small
by (4) since $\Re(tz)\ge0$ along the segment. This proves
$M_\rho=O(1+M_{\rho'})$.

In fact $M_{\rho'}$ stays bounded uniformly in these parameters
$s$. If it tended to infinity along a sequence, divide by it.
The bounded regular parts and numerators have normal limits
on the respective interiors at $\rho'$ and $\rho$, and the
limiting numerator has maximum one on the interior curve at
$\rho'$. The pole term of $K$ has disappeared on the collar.
The [Gaussian and winding contradiction](two-free-disks.md#why-no-finite-determinant-can-vanish-along-a-growing-sequence)
applies unchanged. This also proves uniform bounds on compact
subsets of both interiors without any division.

## A sphere from the two interiors

Use limiting maps $Z,S$ in the rest of the proof. Take
$\rho<1<\rho'$ as above. Glue the time interior and pole
interior along their matched collars by $v=Z(t)$, using
the comparison curves at radius one as seam. In other words
take the two closed Jordan disks, identify their boundaries
by this map, and use its biholomorphic extension across the
boundary to form charts there. The result is topologically a
sphere, hence by genus-zero uniformization has a global sphere
coordinate $w$. Choose $w=0$ at the time origin and $w=\infty$
at the pole origin. In the two interiors write respectively
$$
 w=p(t),\qquad 1/w=r(v),\qquad t=x(w),\qquad v=z(w).
$$
The two images in the $w$ plane are complementary Jordan
regions. In particular $1-p(t)r(v)$ never vanishes for interior
arguments. The $w$ seam need not be circular.

Take normal limits jointly in $s$ and the evaluation variable,
using the bounds just proved and holomorphy in $s$. The forward
Gaussian gives on the seam
$$
 K_*(t)=\frac{\sqrt{-t^2 Z'(t)}}{t}M_*(Z(t)),
 \qquad \Re\sqrt{-t^2 Z'(t)}>0 .
$$
The left side is the sum of the holomorphic limit of $H$ and
$1/(t-s)$. Its pole survives exactly, so the right side cannot
vanish identically.
Thus the functions
$$
 K_*(x(w))\sqrt{x'(w)},\qquad M_*(z(w))\sqrt{-z'(w)}
$$
agree after choice of signs and define a meromorphic function
of $w$. Indeed the interior derivative has a holomorphic
square root, and on the exterior take
$\sqrt{-z'(w)}=1/(w\sqrt{r'(z(w))})$. The quotient of the
two matching factors has constant sign on the connected seam.
The global function vanishes at infinity and has one simple
pole at $p(s)$ with residue $\sqrt{p'(s)}$. It is therefore
$\sqrt{p'(s)}/(w-p(s))$, and
$$
 M_*(v)=\frac{\sqrt{p'(s)}\sqrt{r'(v)}}{1-p(s)r(v)} .
 \tag{5}
$$
The signs are fixed by the forward Gaussian, independently of
the subsequence. This proves convergence. In particular no
identification of the finite weighted numerator with an
unweighted limit is required.

The [complementary minor identity](handoff-2026-12-26/notes/two-spectra.md#a-finite-toda-equation-for-repeated-deletions)
expresses $T_d$ as a nonzero scalar independent of $s,v$
times $\det(\partial_s^i\partial_v^j T_1)_{0\le i,j<d}$.
Replacing $T_1$ by $M$ changes this by nonvanishing separated
factors, by the triangular product rule. The limiting determinant
for $M$ is
$$
 \left(\prod_{j=0}^{d-1}j!\right)^2
 \frac{(\sqrt{p'(s)}\sqrt{r'(v)})^{d^2}}{(1-p(s)r(v))^{d^2}} .
$$
This follows by confluence of the Cauchy determinant for
$1/(1-p_i r_j)$, or by differentiating and factoring the
Vandermondes. All fixed derivatives converge by Cauchy's
formula. The limiting determinant is nowhere zero on interior
compacta in the domain of convergence. Taking the four-value
ratio and the mixed logarithmic derivative proves (1).
In fact one can keep $s$ near zero and let $v$ range over
compact subsets of its whole contour interior.

## Two marginal conditions and a closed equation

The derivation here works on **any** regular matched graph with
$Z=G_\mu+A$, $S=G_\nu+B$ and holomorphic interior corrections.
It requires neither descent nor a determinant limit. The origins
can be any two chosen interior base points after translation.

On the seam, $x(w)=G_\nu(z(w))+B(z(w))$. Project to the time
side in the sphere coordinate and differentiate. This gives
$$
 x'(w)=\int \frac{r'(v)}{(1-wr(v))^2}\,d\nu(v).
 \tag{6}
$$
Indeed the term $B(z(w))$ extends to the exterior including
infinity and contributes only a constant to the interior
projection. For $v\ne0$ the exterior function $1/(z(w)-v)$
has a pole at $w=1/r(v)$ with residue $-r'(v)/r(v)^2$.
Subtract $w r'(v)/(1-wr(v))$ and the remainder extends to
the exterior including infinity. For $v=0$ the same subtraction
removes the linear term at infinity. Projection and integration
commute by separation from the compact support. The symmetric
formula holds in the $1/w$ chart. Substituting $w=p(s)$
proves both marginals in (2). The differential equation follows
by direct differentiation.

Here is a form of (2) using only real interval data. Take the
exponent $n\gamma t y$, where $\gamma=iq/n\ne0$ and the input
laws $\alpha,\beta$ are on $[0,1]$. In the preceding formulas
make affine changes of the two inputs whose slopes have product
$\gamma$. Write $P(t),R(y)$ for the resulting coordinates and
$k(t,y)$ for the pullback of $L$ without a Jacobian. Thus
$$
 k=\frac{P'R'}{\gamma(1-PR)^2},\quad
 (\log k)_{ty}=2\gamma k,\quad
 \int k(t,y)\,d\alpha(t)=\int k(t,y)\,d\beta(y)=1 .
 \tag{7}
$$
There is a useful version with no derivatives. Use consistent
square roots from the factorization in (7), so that
$\sqrt{k}=f(t)g(y)/(1-PR)$ with $f^2=P'$, $g^2=R'/\gamma$.
Put $k_{ij}=k(t_i,y_j)$ for $i,j=0,1$ and
$$
 A=\int \sqrt{k(t_0,y)}\sqrt{k(t_1,y)}\,d\beta(y),\qquad
 B=\int \sqrt{k(t,y_0)}\sqrt{k(t,y_1)}\,d\alpha(t).
$$
Then
$$
 AB\left(\frac{1}{\sqrt{k_{01}}\sqrt{k_{10}}}
       -\frac{1}{\sqrt{k_{00}}\sqrt{k_{11}}}\right)
 =\gamma(t_1-t_0)(y_1-y_0).
 \tag{8}
$$
Indeed integration of the first marginal in the $t$ direction,
meaning $\int k(t,y)d\beta(y)=1$ integrated from $t_0$ to $t_1$,
gives
$(t_1-t_0) f(t_0)f(t_1)=(P(t_1)-P(t_0)) A$.
Likewise $(y_1-y_0)g(y_0)g(y_1)=(R(y_1)-R(y_0))B/\gamma$.
Expand the difference in (8) to conclude. This is a closed
system for knot values for arbitrary atomic laws. It is a
necessary test. An algebraic solution alone does not give an
embedded collar or either phase inequality.

## Reconstructing an atomic inverse graph

Conversely let the supports consist of distinct $t_i$ and
distinct $y_j$ with positive weights $\alpha_i,\beta_j$,
at least two points on each side. Suppose a matrix of nonzero
complex numbers $D_{ij}$ has the two unit marginals for
$k_{ij}=D_{ij}^2$, and satisfies (8) on every rectangle with
these choices of square roots.

Then the matrix $(1/D_{ij})$ has rank two. Indeed (8) makes
every two-row, two-column minor nonzero, factored as a function
of the row pair times a function of the column pair. Its second
compound matrix has rank one, which gives the assertion by
taking exterior squares. Designate index zero on each side.
Put $f_i=D_{i0}$ and $g_j=D_{0j}/D_{00}$. The matrix
$(f_i g_j/D_{ij})$ has first row and column one. Thus by the
rank-one Schur complement
$$
 D_{ij}=\frac{f_i g_j}{1-p_i r_j},\qquad p_0=r_0=0 .
$$
All coordinates within each list are distinct by the minors.
Define rational functions
$$
 X_0(w)=t_0+\sum_j\frac{\beta_j g_j^2 w}{1-wr_j},
 \qquad Y_0(h)=y_0+\sum_i\frac{\alpha_i f_i^2 h}{\gamma(1-hp_i)} .
 \tag{9}
$$
Equation (8) with base indices zero is exactly
$$
 (X_0(p_i)-t_0)(Y_0(r_j)-y_0)=(t_i-t_0)(y_j-y_0).
$$
Hence by rescaling $p_i\mapsto p_i/c$, $r_j\mapsto c r_j$
for one nonzero constant $c$ and using (9) with the new
coordinates, we have $X_0(p_i)=t_i$ and $Y_0(r_j)=y_j$.
The two marginals give
$X_0'(p_i)=1/f_i^2$, $Y_0'(r_j)=1/(\gamma g_j^2)$.

It remains a geometric question whether a Jordan curve separates
all $p_i$ inside from all $1/r_j$ outside, with $X_0(w)$ univalent
on a neighborhood of the closed inside and $Y_0(1/w)$ univalent
on a neighborhood of the closed outside. If so, (9) gives a
regular inverse graph. In the time chart the function
$\gamma Y_0(1/w)$ has poles of residues $\alpha_i$ in the
$t=X_0(w)$ coordinate by the derivative calculation. The other
chart gives residues $\beta_j$ for $\gamma X_0(w)$ in the
$y=Y_0(1/w)$ coordinate. Subtracting the two Cauchy transforms
therefore gives holomorphic corrections and the two functions
match on a collar, in the scaling of (7). For applications to
weak perturbations with arbitrary additional knots one must
also enclose the two allowed segments. Thus (8) separates
a finite rectangular system from the two univalence tests
and the phase estimates.

## A subcritical obstruction to positivity

One might try to keep $\Re k>0$ on the real rectangle while
continuing (7). Even on a regular inverse graph this fails
for two laws each giving mass $.9$ to zero and $.1$ to one.
Take $\gamma=.99i$. The failure occurs on the branch of the
knot equations issuing from $k=1$. This is a counterexample
to a sign assertion only. The [exact checks](check_deletion_graph.py)
use rational arithmetic and symbolic identities.

Write $a,b,d$ for $D_{00},D_{01}=D_{10},D_{11}$ in this
example and $u=d/a$. The two marginals and (8) become
$$
 a^2=\frac{80}{81-u^2},\quad
 b^2/a^2=\frac{9-u^2}{8},\quad
 \gamma=(.9a+.1d)^2\left(1-\frac{b^2}{ad}\right)
        =\frac{(u-1)(u+9)^2}{10u(9-u)} .
$$
For $\gamma=i\lambda$, $0\le\lambda\le1$, the cubic
$$
 F(u)=u^3+(17+10i\lambda)u^2+(63-90i\lambda)u-81
$$
has exactly one root in the open right half-plane, counted
with multiplicity. At zero this root is one. An imaginary
root $i t$ would give $t^2=243/13$ and
$\lambda=(63-t^2)/(10t)$, outside $[0,1]$.
Thus the simple root continues throughout, and none of
$0,3,9$ is reached. At $\lambda=.99$ the root lies within
$.001$ of $u_0=.556+.608i$. Indeed $|F(u_0)|<.034$,
$|F'(u_0)|>89$ and $|3u_0+17+9.9i|<23$, so the linear term
dominates on that circle. In particular
$\Re u^2<0$ and $\Re k_{11}=\Re(80u^2/(81-u^2))<0$.

To check that the root gives an actual collar at $.99$, put
$$
 \omega=1-\frac{9-u^2}{8u},\qquad
 A=\frac9{9+u},\qquad B=\frac{9-u^2}{8(9+u)},\qquad
 J(w)=A w+\frac{B w}{1-\omega w}.
$$
The two maps are $J(w), J(1/(\omega w))$. Indeed in (9)
take $p_1=1,r_1=\omega$, $f=(a,b),g=(1,b/a)$ and rescale
$f,g$ by reciprocal constants so that $g_0^2=10/(9+u)$.
Then (9) gives these maps directly, and $J(0)=0,J(1)=1$.

Here are details of the domain check. The root enclosure gives
$$
 |\omega-(.148+1.084i)|<.004,\qquad
 |1/\omega-(.124-.906i)|<.005,\qquad
 |B/A|<.128,\quad |B\omega/(1-\omega)|<.10.
$$
These follow by the triangle inequality, using
$\omega=1+u/8-9/(8u)$ and $B\omega/(1-\omega)=u\omega/(9+u)$.
Use the circle with center $c=.8+.22i$ and radius $.9$.
For $w$ in its closed interior, $|1-\omega w|>.36$
by the distance from $1/\omega$ to the disk. For $w$ in its
closed exterior, $|1-1/w|>.36$, since the closed disk
$|w-1|\le.36|w|$ has center $1/(1-.36^2)$ and radius
$.36/(1-.36^2)$ and is strictly inside the circle.
Now a repeated value of $J$ at distinct arguments $v,w$
requires $(1-\omega v)(1-\omega w)=-B/A$, with the same
criterion at a critical point by taking $v=w$. As $.36^2>.128$,
both maps are univalent on neighborhoods of the required regions.

Both image interiors contain the whole unit segment. For
$0\le t\le1$, on $|h-t|=.05$ one has
$$
 |J(h)-h|=\left|\frac{B\omega}{1-\omega}
             \frac{h(h-1)}{1-\omega h}\right|
 \le \frac{.10\cdot .55^2}{.78}<.05 .
$$
Use $|h(h-1)|\le(t+.05)(1-t+.05)$ and
$\Re(1-\omega h)>.78$ on the disk. Hence $J(h)=t$ has
a solution there. It lies in $|h-c|<.9$ since $|c|<.83$
and $|1-c|<.83$. Also $1/(\omega h)$ is exterior, with
infinity allowed. Indeed $|1/\omega-ct|\ge .90+.22t$
by the imaginary part, so $|1/\omega-ch|>.9|h|$.
This completes the regular graph check. The example shows why
univalence and the signs of the phase should be tested directly.

## Recovering the phase without integration paths

In the notation of (9) take sphere points $s,w$ on the seam
and define
$$
 U_{ij}=\frac{(s-p_i)(1-wr_j)}{(w-p_i)(1-sr_j)} .
$$
Use $\Phi(t,y)=\gamma ty-V(t)-W(y)$ with matched derivatives
$\gamma y,\gamma t$ on the seam, and phase constant $C$. Then
$$
 \Re(\Phi(X_0(s),Y_0(1/w))-C)
 =\Re\sum_{ij}\alpha_i\beta_j k_{ij}(U_{ij}-1)
 -\sum_i\alpha_i\log\left|\frac{s-p_i}{w-p_i}\right|
 -\sum_j\beta_j\log\left|\frac{1-wr_j}{1-sr_j}\right|.
 \tag{10}
$$
Indeed hold $s$ fixed. The complex phase derivative in $w$ is
$\gamma(X_0(s)-X_0(w))\partial_w Y_0(1/w)$. Substituting
(9) gives exactly the sum of
$\alpha_i\beta_j k_{ij}\partial_w(U_{ij}-1-\log U_{ij})$.
At $w=s$ both sides vanish. The marginals remove the complex
weights from the logarithms before taking real parts. The same
formula extends to interior $s$ on the time side and exterior
$w$ on the pole side away from knots by continuation, using
limits in the infinity chart.

Thus on a level curve of
$\sum_i\alpha_i\log|s-p_i|-\sum_j\beta_j\log|1-sr_j|$
the forward sign test is purely rational. Such a level curve
still has to separate the required domains and give the right
sign. Formula (10) does not assume either property.
