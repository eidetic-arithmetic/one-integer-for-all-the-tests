# Matched inverse maps for two unrestricted spectra

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## A uniform disk

**Theorem.** For all sufficiently large $n$, take two lists of
$n$ complex numbers, in disks of radii $27/100$ and $39/100$, respectively.
The Hermite matrix of $e^{nxz}$ on these lists is nonsingular.
The centers of the disks are arbitrary.

In particular for real lists on unit intervals, the continuously
normalized Fourier determinant, as an entire function of the
complex aperture $q$, has no zeros in
$$
                  |q|\le 0.4212 n .
$$
Indeed center the intervals, scale the first by $.54$ and
the other by $iq/(.54n)$. The case zero follows by
normalization. This improves the asymptotic unrestricted
[heat-flow disk](linear-aperture-conditioning.tex#L150-L212).
The desired real-axis constant is one.

The two sides may both have macroscopic spread. The key change from
[the collapsing case](weak-collapse.md) is to construct the analytic
corrections on **small** circles around the original spectra, continue
the two identities in the common scale, and perform the finite
inverse comparison on **larger** circles. The entire forward contour
stays on the matched graph. No estimate on an unweighted null
polynomial is required.

## The projection in logarithmic form

Write $a=.27$ and $b=.39$. Translate each list to have mean zero.
This preserves rank by triangular changes of jet bases and
nonvanishing exponential factors. Denote the empirical laws by
$\mu,\nu$, respectively supported in disks of radii $a,b$ with
centers of modulus at most $a,b$. For either law $\sigma$ let
$G_\sigma(w)=\int(w-y)^{-1}\,d\sigma(y)$. For a disk function $H$
and a parameter $s$ define
$$
 {\cal T}_\sigma(H)(s)=
 \oint \log\left(1+\frac{H(w)-s}{G_\sigma(w)}\right)
                    \frac{dw}{2\pi i}.
 \tag{1}
$$
Use a positive circuit just outside the supporting disk, concentric
with it, and the logarithm at one. Write $c,R$ for the center and
radius, and $F=1/G_\sigma$. The following two cancellations
save a factor of two in **every** degree.

For $|w-c|=r>R$,
$$
                |F(w)-(w-c)|\le R .
$$
Indeed $G_\sigma$ is nonzero by $\Re((w-c)G_\sigma)>1/2$.
For $h=(w-y)^{-1}$, average $|(w-c)h-1|^2\le R^2|h|^2$
and expand to obtain
$$
 (r^2-R^2)|G_\sigma|^2\le (r^2-R^2)\mathbb E|h|^2
 \le 2\Re((w-c)G_\sigma)-1 .
$$
Divide by $|G_\sigma|^2$ and complete the square.
The difference $F-(w-c)$ is holomorphic outside the disk and
bounded at infinity. Its Fourier modes on the circle are
nonpositive and hence orthogonal to $w-c$. Thus
$\operatorname{avg}|F|^2\le r^2+R^2$, while $|F|\le r+R$.
In the term of degree one in the logarithm we can drop $w-c$
by holomorphy of $H$. In degree $k\ge2$ use
$\operatorname{avg}|F|^k\le(r+R)^{k-2}(r^2+R^2)$.
Taking $r\downarrow R$ gives for every $k\ge1$
$$
 \left|\oint F(w)^k\prod_{\ell=1}^k H_\ell(w)\frac{dw}{2\pi i}\right|
 \le \tfrac12 R(2R)^k\prod_\ell\|H_\ell\|_\infty
$$
for functions holomorphic on a neighborhood of the supporting
disk, with norms on that disk. Contour independence justifies
the limit even with atoms on the boundary.

Consequently for $\|H\|\le h_0$ and $2R(|s|+h_0)<1$ the bound
on (1) and its Lipschitz constant in $H$ are respectively
$$
 -\tfrac12 R\log(1-2R(|s|+h_0)),\qquad
 \frac{R^2}{1-2R(|s|+h_0)} .
$$
The second bound applies also to the $s$ derivative. Use the
degree estimates with one factor varied and sum the series.
In the sup norm take the closed balls of radii $.135,.093$ in
the disk algebras on $|s|\le .541$ and $|z|\le .781$ respectively.
The simultaneous map
$$
 (A,B)\longmapsto ({\cal T}_\nu(B),{\cal T}_\mu(A))
$$
contracts into this product in the maximum norm. The output
bounds are below $.134,.093$ and the Lipschitz bounds below
$.302,.145$. Indeed the enlarged supporting circles fit strictly
inside the corresponding input disks. The unique fixed point
extends by (1) to $|s|\le1.15$, $|z|\le1.6$ respectively, with
uniform bounds there. On $|s|\le1$ we have $|A(s)|<.374$.

## Separating the inverse Cauchy transform from the correction

A direct derivative estimate on the whole logarithm costs too
much. Write $A={\cal T}_\nu(0)+({\cal T}_\nu(B)-{\cal T}_\nu(0))$.
For the first part, $1/s+{\cal T}_\nu(0)(s)$ is the branch
$z$ of $G_\nu(z)=s$ exterior to the supporting disk, for
$|s|<1/(2b)$. Indeed the [exterior inversion argument](weak-collapse.md#the-reference-inverse)
applies after translation and scaling. The projection identity
follows first near zero by changing variables $s=G_\nu(z)$
in the interior Laurent projection of the inverse, integrating
by parts as in the next section with $B=0$. Continue analytically
through the disk in $s$.

Put $t=|s|>0$, $r=|z-c|>b$ for the supporting center $c$ and
$h=(z-y)^{-1}$. The earlier squared inequality gives
$$
 \left|\frac{\mathbb E h^2}{s^2}-1\right|
 \le\frac{\mathbb E|h-s|^2}{t^2}
 \le\frac{2rt-1}{(r^2-b^2)t^2}-1
 \le\frac{1-\Delta}{1+\Delta},\qquad
 \Delta=\sqrt{1-4b^2t^2}.
$$
For the last step maximize in $rt>bt$, obtaining the maximum
at $(1+\Delta)/2$. Inverse differentiation gives
$|{\cal T}_\nu(0)'(s)|\le 2b^2/(\Delta(1+\Delta))$,
also at zero by continuity.

For the second part refine the absolute moments used above.
At the limiting projection radius $b$ the average of $|F|^k$
is bounded in upper limit by $c_k(2b)^k$, where
$$
 c_2=c_3=1/2,\qquad c_4=c_5=3/8,\qquad c_k=5/16\quad(k\ge6).
$$
To see this at radius $r>b$, write $F/(z-c)=1+\phi$ in the
coordinate $r/(z-c)$. Then $\phi$ maps the disk into itself
and vanishes at zero by the reciprocal bound. The harmonic
majorant of $|1+\zeta|^{2j}$ with its boundary values has
value $\binom{2j}j$ at zero by expansion. Compose with $\phi$
and average to get the bound $r^{2j}\binom{2j}j$ for $|F|^{2j}$.
Use $j=1,2,3$ and bound excess factors by $r+b$.

Differentiate the logarithm series and subtract the terms
without $B$. For power $k$ the difference of the remaining
powers of $s-B$ and $s$ costs at most
$(t+.093)^{k-1}-t^{k-1}$. Hence
$$
 |A'(s)|\le d(t)=\frac{2b^2}{\Delta(1+\Delta)}
  +2b^2\big[L(2b(t+.093))-L(2bt)\big],
 \qquad L(u)=\frac{u+u^2}2+\frac{3(u^3+u^4)}8+
                    \frac{5u^5}{16(1-u)} .
 \tag{2}
$$
This majorant has nonnegative Taylor coefficients and is
convex beyond $[0,1]$ up to the first singularity. At the nine
points $0,1/8,\ldots,1$ it is strictly below, respectively,
$$
 .164,\ .168,\ .175,\ .186,\ .202,\ .227,\ .268,\ .344,\ .529.
$$
Write $D_*(t)$ for the linear interpolant of these upper bounds.

## Why these are inverse functions

Set
$$
 Z(s)=G_\mu(s)+A(s),\qquad S(z)=G_\nu(z)+B(z).
$$
For the centered variable $x$ of law $\mu$ let $D=a+|c|\le.54$ for its
supporting disk center $c$ and $v=\mathbb E|x|^2$.
Then $v+|c|^2\le a^2$, so $v\le D(2a-D)$. In particular
$$
 v\le a^2,\quad \frac{v}{1-D}\le(1-\sqrt{1-2a})^2<.104=:M,
 \qquad \frac{v}{(1-D)^2}\le\frac{a^2}{1-2a}<.159=:V .
 \tag{3}
$$
These follow by maximizing the rational expressions on $[a,2a]$.
At $|s|=1$, centering and the geometric series give
$|G_\mu(s)-1/s|\le M$. Hence $|Z(s)|\le1.478<1.6$, strictly
within the extension disk of $B$. This persists on a fixed
small annulus about the unit circle by uniform derivative bounds.
We will keep $Z(s)$ off the poles of $S$ during continuation.

We claim $S(Z(s))=s$ on this annulus. Multiply both spectra
and both centers by a parameter $\xi$ from zero to one.
All estimates hold throughout, using the same radii $a,b$.
For each fixed pair of empirical laws the corrections vary
real analytically with $\xi$. Indeed locally freeze the
projection circles with a small positive enlargement, so the
integrands continue holomorphically even in a complex neighborhood
of the parameter. The strict estimates on the ball persist by
continuity, and the iterates from zero converge uniformly there.
The locally chosen contours define the same map for nearby
real parameters by deformation through the overlap of the
strict estimates. This also proves analytic dependence of the
extensions in (2).

Once the claim holds for small $\xi$ it continues all the way
to one. Indeed $Z(s)$ starts outside the circle of radius $.391$
about the scaled center $\xi c_\nu$ of the second supporting
disk. At any first contact $z=Z(s)$ with this circle,
$|z|\le.781$ and
$$
 |S(z)|\ge |G_{\nu_\xi}(z)|-|B(z)|
 >1/(2\cdot .391)-.093>1.18 ,
$$
by the reciprocal real-part inequality. But by analytic
continuation up to contact we have $S(z)=s$, impossible on
the chosen thin annulus. Here $\nu_\xi$ denotes the scaled law.
This gives uniform separation even if $|Z(s)|$ drops below
twice the supporting radius.

At zero both corrections vanish and both maps are reciprocal.
For small $\xi$ the maps are therefore close with derivatives
to the reciprocal near $|s|=1$, and have inverse branches
$S_1=Z^{-1}$ and $Z_2=S^{-1}$ there, on a common smaller
annulus. This follows from Rouché on small circles about the
unperturbed inverse values and local uniqueness. The interior
Laurent part of $Z_2$ equals $A$. Indeed for small $s$ its
Cauchy projection is
$$
 \oint \frac{Z_2(u)}{u-s}\frac{du}{2\pi i}
 =-\oint_{|w|=1}\frac{w S'(w)}{S(w)-s}\frac{dw}{2\pi i}
 =\oint_{|w|=1}\log(w(S(w)-s))\frac{dw}{2\pi i}.
$$
Deform the projection circle in the common inverse collar to
$S(\{|w|=1\})$, possible by the uniform closeness to the
reciprocal. Use $u=S(w)$ with reversed orientation and integrate
by parts, using a single-valued logarithm close to zero.
The contribution of $\log(wG_\nu(w))$ is the mean of $\nu$,
zero. The remaining integral is (1), since the contour can
be shrunk to the projection circle for small $\xi,s$ by
closeness to the reciprocal and smallness of $B$ on the region
swept. Equality of germs gives equality of the interior parts
throughout their common disk. Similarly the interior part of
$S_1$ equals $B$.

Moreover the exterior Laurent parts of the two inverses start
with $1/u$. For $Z_2$ the coefficient is
$-\oint w S'(w)\,dw/(2\pi i)=\oint S(w)\,dw/(2\pi i)=1$,
and likewise for $S_1$. Thus $S_1-S$ and $Z_2-Z$ extend to
the respective exteriors as functions of order $O(w^{-2})$.
If neither difference vanishes identically, take a nearby circle
in the common inverse annulus avoiding zeros. The winding of
$(S_1-S)(Z(s))$ is at least two since $Z$ reverses orientation.
But this expression is
$$
 (Z_2-Z)(s)\int_0^1 S'(Z(s)+u(Z_2-Z)(s))\,du .
$$
The winding is at most $-2+2=0$ since the integral is close to
$-s^2$. This contradiction proves agreement for small $\xi$,
and analytic continuation proves the claim.

In particular the image $\Gamma_r=Z(\{|s|=r\})$ for $r$ near one
is simple and encloses the support of $\nu$. It is traversed
clockwise, by the uniform comparison with $1/s$. The interiors
are strictly nested in decreasing order by injectivity and
orientation. All needed collar estimates can be taken uniform.
Indeed the functions and derivatives are bounded on slightly
larger compact annuli. Any subsequential limits still satisfy
$S\circ Z=\mathrm{id}$ there, so the limiting curves are also
embedded and separated at distinct fixed radii.

## Descent on the entire image circle

Let $X,Y$ be the two monic knot polynomials and choose holomorphic
primitives $a_1'=A$, $b_1'=B$ on the large disks, vanishing at
zero. Put
$$
 V_x(s)=n^{-1}\log X(s)+a_1(s),\quad
 W_y(z)=n^{-1}\log Y(z)+b_1(z),\quad
 \Phi(s,z)=sz-V_x(s)-W_y(z).
$$
Both partial derivatives vanish on $z=Z(s)$ in the annulus.
Write $C=\Phi(s,Z(s))$, constant modulo $2\pi i/n$.
Only real parts and exponentials with multiplier $n$ are used.

For $|s|=|w|=1$ the phase difference
$$
 \Phi(s,Z(w))-C=\int_s^w(s-\zeta)Z'(\zeta)\,d\zeta
$$
has real part at most $-.079|s-w|^2/2$.
The reciprocal contributes $-|s-w|^2/2$ to the real part.
For $A$ integrate along the chord, at cost at most $.529$
times $|s-w|^2/2$. For the remaining Laurent terms write
$G_\mu(\zeta)=1/\zeta+\sum_{k\ge2}m_k/\zeta^{k+1}$,
$|m_k|\le v D^{k-2}$. With $\omega=s/w$ the term for $k$
integrates to
$$
 m_k s^{-k}\left(\omega^{k+1}-\omega^k+(1-\omega^k)/k\right).
$$
The bracket factors as
$(\omega-1)(\omega^k-k^{-1}\sum_{j=0}^{k-1}\omega^j)$,
so its modulus is at most $(k+1)|\omega-1|^2/2$.
Now $\sum(k+1)|m_k|\le v(3-2D)/(1-D)^2\le(3-2a)V$.
The sum $.529+(3-2a)V$ is below $.921$. In particular
$\Re(-s^2Z'(s))\ge .079$. Both the quadratic drop and this last
positive bound persist with smaller constants for $|s|=|w|=r$
uniformly near one. For example the respective error bounds
relative to $|\omega-1|^2/2$ become $r^2d(r)$ and
$\sum(k+1)|m_k|r^{-k}$.

## The inverse radial inequality

The other necessary sign is
$$
 \Re(\Phi(us,Z(s))-C)\ge c(1-u)^2,\qquad
 0\le u\le1,\quad |s|=1 ,
 \tag{4}
$$
with positive infinity allowed at a knot. We give the constants
because a Taylor estimate near one does not treat the initial
part of the inverse integral. Write $h=1-u$, $p=x/s$ for
$x$ of law $\mu$, $d_p=(1-p)^{-1}$ and $m=\Re\mathbb E(d_p-1)$.
Then $|m|\le M$, $\mathbb E|d_p-1|^2\le V$. The contribution
from $G_\mu$ to the left is
$$
 -h(1+m)+\mathbb E\log|1-p|-\mathbb E\log|u-p|
 =-h(1+m)-\mathbb E\log|1-h d_p| .
$$
The remaining term is the real part of
$\int_{us}^s(A(v)-A(s))\,dv$.
Its absolute value is at most
$\int_u^1(v-u)d(v)\,dv$, using real $v$ for the radial parameter.
Thus twice this cost is at most
$J(u)=2\int_u^1(v-u)D_*(v)\,dv$, by convexity in (2).

For $0\le u\le1/4$, centering gives
$2\mathbb E\log|1-p|\ge-v/(1-D)\ge-M$ by the power series,
and $2\mathbb E\log|u-p|\le\log(u^2+a^2)$ by Jensen.
Twice the left side of (4) is therefore at least
$$
 -2h(1+M)-M-\log(u^2+a^2)-J(u).
$$
This is concave in $u$ on the given interval, since $u\le a$
and $J''=2D_*>0$.
Its values at the ends exceed $.022$ and $.064$, respectively.

For $1/4\le u\le1$, apply Jensen to $|1-h d_p|^2$ instead.
Twice the left side is at least
$$
 -2h(1+m)-\log(u^2-2uhm+h^2V)-.529h^2 .
$$
This expression is increasing in $m$ on $[-M,M]$ because
$u(1-2M)\ge hV$ implies that the argument of the logarithm
is at most $u$. Set $m=-M$, $k=1-M$, $j=1-2M+V$.
The resulting function is
$$
 f(h)=-2kh-\log(1-2kh+jh^2)-.529h^2 .
$$
The logarithm has positive argument. The sign of $f'(h)$
for $h>0$ is the sign of
$$
 2k^2-j-.529+k(1.058-j)h-.529 jh^2 .
$$
This quadratic has negative leading coefficient and positive
constant term. It has only one positive root, so the minimum is at an
endpoint. We have $f(0)=0$, $f(3/4)>.014$, and
$f(h)/h^2\to2k^2-j-.529>0$. Compactness proves (4).
All displayed decimal inequalities can also be checked by
$-\log x=2\sum_{\ell\ge0}v^{2\ell+1}/(2\ell+1)$ with
$v=(1-x)/(1+x)$ and the geometric tail, using 100 terms. Run [the exact rational check](check_two_free.py)
with `python3 -B check_two_free.py` from this directory.

The inequalities persist uniformly for $|s|=r$ on a smaller
fixed annulus. Indeed replace $a,D,v$ in the moment bounds for
$p$ by $a/r,D/r,v/r^2$, and $d(v)$ in the radial cost by
$r^2d(rv)$. The numerical upper bounds in (2) and (3) have
strict margins, and the small-$u$ endpoint check is strict.
For $u$ just above one use the identity
$$
 \frac{d}{du}\Phi(us,Z(s))
 =-\int_u^1 \frac{-(vs)^2 Z'(vs)}{v^2}\,dv
$$
and the real-part bound on the annulus. This proves the same
quadratic estimate also on that side.

## Why no finite determinant can vanish along a growing sequence

Suppose otherwise. Use the [partial fraction representation](weak-collapse.md#what-is-needed-far-from-the-saddle)
for a null function
$$
 g(s)=\oint e^{nsz}\frac{P(z)}{Y(z)}\,\frac{dz}{2\pi i},
 \qquad \deg P<n,\quad P\ne0,\qquad g/X\ \text{entire}.
$$
Set
$$
 M_n(z)=P(z)e^{nb_1(z)},\qquad
 K_n(s)=\sqrt{2\pi n}\,e^{-nC-na_1(s)}g(s)/X(s).
$$
Denote their maxima on $\Gamma_r$ and $|s|=r$ by $M_r,K_r$,
respectively. Both functions are holomorphic in the enclosed
regions. For $|s|=r$ use $z=Z(w)$, $w=se^{-i\theta}$, in
the positive circuit. The exact formula is
$$
 K_n(s)=\sqrt{\frac n{2\pi}}\int_{-\pi}^{\pi}
 e^{n(\Phi(s,Z(w))-C)} M_n(Z(w))(-w Z'(w))\,d\theta .
$$
The full-circle drop gives $K_r\le C_*M_r$.

Fix two nearby radii $r<r'$ in the common annulus. For $|s|=r$
put $z=Z(s)$, $s'=(r'/r)s$. The [finite inverse identity](weak-collapse.md#the-finite-inverse-and-the-contradiction)
gives exactly
$$
 M_n(z)=\sqrt{\frac n{2\pi}}\int_0^{s'}
  e^{-n(\Phi(t,z)-C)}K_n(t)\,dt+
 \oint_{\Gamma_{r'}}e^{n(\Phi(s',v)-\Phi(s',z))}
 \frac{M_n(v)}{z-v}\frac{dv}{2\pi i}.
$$
The first integrand continues through knots by the factor $X(t)$.
The radial bound (4) and the maximum principle give $O(K_{r'})$
on the segment. The forward drop and the strictly positive
inverse gap at $r'/r$ give $O(e^{-cn}M_{r'})$ for the remainder,
using separation of the two fixed contours. Hence
$M_r\le C_{**} M_{r'}$.

Divide both functions by $M_{r'}$ and take a subsequence with
the maps converging on the annulus. Take normal-family limits
$M_*,K_*$ inside the limiting $\Gamma_r$ and the circle $|s|=r'$.
The maximum on the limiting inner image $\Gamma_{r'}$ is one,
since these curves lie eventually in a fixed compact subset of
the larger limiting interior and converge uniformly.
On every intermediate circle the forward integral now gives
$$
 K_*(s)=\frac{\sqrt{-s^2 Z_*'(s)}}s M_*(Z_*(s)),
$$
where $Z_*$ is the limiting map. Indeed the phase difference
has quadratic term $s^2 Z'(s)\theta^2/2$, with uniformly bounded
cubic remainder. The drop gives Gaussian domination after scaling
by $\sqrt n$, and the normalized amplitudes have uniformly bounded
derivatives on compact subannuli by Cauchy's estimate. Use the
square root with positive real part. On a circle avoiding zeros,
the left side has nonnegative winding and the right side has
winding at most $-1$ by the reversed image orientation.
This proves the theorem.
