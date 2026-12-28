# Two starting points for the Fourier inverse integral

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## An open set of spread pairs through ratio one

**Theorem.** There is a fixed weak neighborhood of the equal
endpoint law on $[0,1]$ such that if **both** normalized empirical
laws belong to it, then for all sufficiently large $n$ there are
no compact Fourier zeros at $0<q\le1.01n$. Arbitrary multiplicities
and interior knots are allowed.

Equivalently it suffices to exclude a sequence with both laws
tending to equal endpoint masses in this range, by metrizability.
The [unrestricted disk](two-free-disks.md) lets us suppose along
a subsequence that $q/n\to4a^2\in[.36,1.01]$. Use the exponent
$ntz$, with lists on $[-a_n,a_n]$ and $i[-a_n,a_n]$ where
$a_n=\sqrt{q/(4n)}$. Write $\mu_n,\nu_n$ for these empirical
laws, $X,Y$ for their monic polynomials and $G$ for a probability
Cauchy transform with kernel $1/(z-y)$.

At the limiting pair the inverse path from the center can have
the wrong sign. We use one starting point on each side. The
corresponding numerators can be very different, but their
difference divided by $Y$ is entire. This lets us move the
difference to a segment on which its contribution is exponentially
small. We keep both spectra free throughout the finite comparison.

## The reference curve

Choose $k>0$ by $a^2=k/(1-k^2)$, so $0<k<.24$. Set
$$
 p=\sqrt k,\qquad L=(1+k^2)/\sqrt{1-k^2},\qquad
 c=(1+k^2)/(1-k^2),\qquad
 x(w)=\frac{Lw}{1+kw^2},\qquad z(w)=\frac{Lw}{w^2-k}.
$$
In particular $x(p)=a$ and $x(i/w)=i z(w)$.
The first function is univalent on a neighborhood of the
closed unit disk by factoring a difference. The second is
univalent on a neighborhood of the closed exterior, including
infinity. The curves $x(|w|=1)$ and $z(|w|=1)$ enclose the two
segments strictly, and have opposite orientations as $w$
runs counterclockwise. Indeed the real cross section for $x$
has ends $\pm L/(1+k)$ beyond $\pm a$, and use rotation for $z$.

Write $Z_0(x(w))=z(w)$ and $S_0(z(w))=x(w)$. In the respective
interiors these extend meromorphically with just the two simple
poles at $\pm a$ and $\pm ia$ respectively, each of residue
$1/2$. For example $L x'(p)/2=1/2$, and
$S_0(z)=i Z_0(iz)$ by rotation. Thus subtracting the two
limiting Cauchy transforms leaves holomorphic corrections.
Use real parts of primitives $V'=Z_0$, $W'=S_0$ with constants
chosen so that
$$
 \Re V(x(w))=\tfrac12\log\left|\frac{w^2-k}{1+kw^2}\right|
              +\Re\frac c{1+kw^2},
 \qquad \Re W(z)=\Re V(iz).
$$
These formulas follow by differentiation. On the paired curve
$\Re(xz-V(x)-W(z))=C=-c$ by evaluation at $w=1$.

## Stability of the inverse equations

There are maps $Z_n=G_{\mu_n}+A_n$, $S_n=G_{\nu_n}+B_n$
which are mutual inverses on fixed collars of the reference
curves and tend to $Z_0,S_0$ there with derivatives.
The corrections are holomorphic through the enclosed regions
and converge locally uniformly there as well. We give the
continuation argument since neither correction is small here.

Use the nested curves $x(|w|=r)$ and $z(|w|=r)$ for radii
$r$ sufficiently close to one. Choose four such radii
$d_1<d_2<1<d_3<d_4$. In the sup norm of continuous functions
holomorphic inside the $x$ curve at $d_3$, vary $A$ near the
reference correction. Invert $G_{\mu_n}+A$ near the $z$ curve
at $d_1$ and project the inverse to its interior Cauchy part
there. Restrict to the closed $z$ interior at $d_2$ to obtain
$B$. Invert $G_{\nu_n}+B$ near the $x$ curve at $d_4$ and
project likewise to the $x$ interior at $d_3$, giving the
update of $A$. The same construction with the limiting laws
fixes the reference correction. The transforms converge uniformly
on fixed neighborhoods of the collars since the segments stay
strictly inside. Simple inversion on a slightly larger collar
and the strict gaps between projection and evaluation curves
make the update holomorphic in the input, with uniform convergence
of the updates and their first derivatives on a smaller ball.
Indeed one can invert on circles of a common small radius around
the reference preimages by Rouché, differentiate by
$\dot F^{-1}=-(\dot F/F')\circ F^{-1}$ and apply the bounded
Cauchy projections across the gaps. The derivatives are compact
operators by holomorphic extension past the evaluation curves.

The derivative of the limiting update has no fixed vector other
than zero. Let $H,J$ be a fixed variation of the two corrections.
Then on the common collar
$$
 E_z=-S_0'\cdot(H\circ S_0)-J,\qquad
 E_x=-Z_0'\cdot(J\circ Z_0)-H
$$
extend to the respective exteriors as $O(z^{-2})$ and $O(x^{-2})$.
Indeed the interior parts vanish by the two linearized projections,
and the integrals of the inverse variations vanish by substitution,
since $H,J$ are holomorphic inside. As in the
[annular matching proof](weak-collapse.md#matching-on-a-fixed-annulus),
continue the exterior parts through the overlap up to any
intermediate comparison curve. Since $E_x=Z_0'\cdot(E_z\circ Z_0)$,
the left winding on a positive $x$ curve avoiding zeros is at
most $-2$ and the right winding at least $-2+2=0$. Here
$Z_0'$ has winding $-2$ by the explicit derivatives of $z,x$.
Thus both errors vanish. The same relation
$H=-Z_0'\cdot(J\circ Z_0)$ now gives winding at least zero on the
left and at most $-2$ on the right, forcing $H=J=0$.

By the compact operator Fredholm alternative, identity minus
the update derivative is invertible. Hence the perturbed
updates have fixed points approaching the reference. Explicitly,
subtract the residual (identity minus update) multiplied by
this fixed inverse from the input. On a sufficiently small ball
the resulting map has derivative norm below $1/2$ for large $n$
and moves the center by $o(1)$. This proves existence and convergence.

Finally the nonlinear fixed points give actual inverses. The two
errors $Z_n^{-1}-S_n$ and $S_n^{-1}-Z_n$ are exterior parts
decaying to order two, since each inverse has exterior coefficient
one by contour substitution and integration by parts. One may
deform each projection curve within the inverse collar to the
nearby image curve before the substitution. On composing the first
error with $Z_n$ it equals the second times an average of $S_n'$
along the segment from $Z_n$ to $S_n^{-1}$. That average has
winding two by convergence to $1/Z_0'$. Thus the first expression
winds at least twice, the second at most zero, unless the errors
vanish. As usual one takes a nearby comparison curve avoiding
isolated zeros. This proves the assertion.

Use primitives
$$
 V_n=n^{-1}\log X+\int A_n,\quad W_n=n^{-1}\log Y+\int B_n,\quad
 \Phi_n(t,v)=tv-V_n(t)-W_n(v)
$$
with constants matched to the reference. Write $z_n(w)=Z_n(x(w))$.
On the collar $\Phi_n(x(w),z_n(w))=C_n$ modulo $2\pi i/n$.
Here $C_n$ denotes the phase constant only. Its real part tends
to $C$. On compacta inside the two contours the real parts of
the primitives have the corresponding upper limits at most
$\Re V,\Re W$, also along varying points. This follows by
truncating the logarithm below before weak convergence and
then removing the truncation. On collars we have actual convergence
of real parts and all derivatives of the local primitives.

## Forward descent on the whole curve

For $|s|=|w|=1$ we claim
$$
 \Re\{x(s)z(w)-V(x(s))-W(z(w))\}\le C-\eta |s-w|^2
 \tag{1}
$$
for some $\eta>0$. First prove strictness off the diagonal.
The real and imaginary parts of $x(e^{i\alpha})$ have the signs
of $\cos\alpha,\sin\alpha$, and for $z(e^{i\beta})$ the signs
are those of $\cos\beta,-\sin\beta$. The potentials are unchanged
by either coordinate reflection. Folding both arguments to the
first quadrant therefore increases the left side weakly.
If they agree after folding but differed before it, the increase
is strict since some nonzero coordinate had opposite signs.

For $s=e^{i\alpha},w=e^{i\beta}$ in the first quadrant, denote
the left side by $F(\alpha,\beta)$ and put
$$
 U(t)=\arg(1+ke^{it}),\quad J(t)=-\arg(1-ke^{it}),\quad
 P(t)=U(t)+J(t)=\arctan\frac{2k\sin t}{1-k^2}
 \quad(0\le t\le\pi).
$$
These functions are nonnegative and concave. For example the
second derivative of $U$ is $-k(1-k^2)\sin t/|1+ke^{it}|^4$,
and $J(t)=U(\pi-t)$. Put $d=\beta-\alpha$. Then
$\partial_\beta F$ is $-\sin(d/2)\cos H$ times a strictly
positive smooth factor, where
$$
 H=d/2+J(\alpha+\beta)+2P(2\beta)+U(2\alpha).
$$
Indeed take the real part of $(x(s)-x(w))iwz'(w)$ using
$x(w)-x(s)=L(w-s)(1-kws)/((1+kw^2)(1+ks^2))$.
By the rotation symmetry $F(\alpha,\beta)=
F(\pi/2-\beta,\pi/2-\alpha)$ the same formula describes
$-\partial_\alpha F$ with the reflected angle $H'$.

Both angles are at least $-\pi/4$. With $t=\pi/2-d$, concavity
and the symmetry of $P$ give
$$
 H+H'\le \pi/2-t+P(\pi/2)+4P(t)+2U(t)<\pi .
$$
For the last inequality replace $k$ by $.24$, increasing
$U,J$. The right side is concave in $t$. At $t=1.1$ its value
is below $3.029$ and its derivative lies between $.026$ and
$.029$, so its tangent is below $\pi$ on $[0,\pi]$.
These bounds follow, for instance, from the alternating sine
and cosine series through degrees 13 and 14 with the next
term errors and the arctangent series through degree 21
with its next term error, using $3.14159<\pi<3.14160$.
Thus at least one cosine is positive. At a pair of unequal
angles one can increase $F$ by moving one angle toward the other,
including at the ends of the quadrant. A global maximum must
therefore be on the diagonal. There $H=3P(2\alpha)<\pi/2$
since $2k/(1-k^2)<1/\sqrt3$. This gives strictly negative
second derivative in $\beta$ on the diagonal, including at the
axes by smoothness. Compactness now gives (1).
The estimate persists for $|s|=|w|=r$ near one and the actual
phases with $z_n$ in place of $z$, by uniform convergence and
the exact vanishing of the first derivative.

## Two inverse paths and the connecting segment

For a point $s$ of the right unit semicircle start at $w=p$
and approach $s$ on the chord $w=p+u(s-p)$, $0\le u\le1$.
The time path is $x(w)$ and starts at $a$. With $z(s)$ fixed
the derivative of the real phase along it is
$$
 -\frac{L^2(1-u)}{2u}\,
 \Re\left[\big(1+R(s)R(w)\big)
       \frac{1-kw^2}{(1+kw^2)^2}\right],
 \qquad R(v)=\frac{v-p}{v+p}.
 \tag{2}
$$
This follows from $z(v)=L((v-p)^{-1}+(v+p)^{-1})/2$.
The real factor after the minus sign is strictly positive for
$0<u<1$, with the bracket having uniformly positive real part
through the endpoint $u=1$.

To check this take the upper half by conjugation. The sum of
the arguments of $R(s)$ and $R(w)$ lies between zero and
$2\arg(s-p)-\arg(s+p)$. The latter increases up to
$\pi/2+3\arctan p<\pi$ as $\arg s$ increases to $\pi/2$.
Indeed the two argument derivatives of $s-p,s+p$ are
$(1\mp p\cos\alpha)/(1\mp2p\cos\alpha+p^2)$, respectively,
and the first is at least the second. Also $|R(s)R(w)|\le1$.
Thus $1+R(s)R(w)$ has argument in $[0,\pi/2)$, whereas the
other factor has argument in $[-3\arcsin k,0]\subset(-\pi/2,0]$.
Compactness proves the assertion. On the left semicircle use
the reflected chord from $-p$.

It follows that $\Re\Phi_n(x(w),z_n(s))-\Re C_n\ge\eta(1-u)^2$
on the respective paths, for all large $n$ and $|s|=r$ near one.
Here and below constants can be decreased. Near $u=1$ use
the positive second derivative from (2), uniform convergence on
a collar and exact criticality. This also allows extending the
chord a short distance past $s$ until $|w|=r'>r$. The intersection
is transverse since $p<1$. On the remaining compact parts use
the upper limit bound for $\Re V_n$, including at real knots.
The paths up to this new endpoint lie inside $x(|w|=r')$.

Let $l=L/(1+k)$ and let $I=[-a,a]$, $J_0=i[-l,l]$.
We need two uniform strict inequalities. For real $t\in I$,
$v\in J_0$ and $|s|=1$ they are
$$
 \Re(V(t)+W(v)-tv)<-C,\qquad
 \Re(V(t)+(x(s)-t)v)<\Re V(x(s)).
 \tag{3}
$$
On $I$ the maximum of $\Re V$ is at zero. On $[-l,l]$ it is
at zero or an endpoint. This follows from the sign of
$z(w)$ on $0<w<p$ and $p<w\le1$. Thus the first inequality
reduces to two gaps, using $\Re(tv)=0$,
$$
 -C-2\Re V(0)=-\log k-c,\qquad
 -C-\Re V(0)-\Re V(l)
 =\operatorname{arctanh} k-\tfrac12\log k-\frac c{1+k}.
$$
Both are positive. They decrease on $(0,.24]$ and at $.24$
exceed $.29$ and $.04$ respectively. For the second gap
use $1/(1-k^2)-1/(2k)+c/(1+k)^2<0$
as an upper bound on its first derivative, since
$c/(1+k)^2\le1$ there. For the second inequality of (3) it
suffices by linearity to take $v=\pm il$. These are points of
the forward contour, so (1) and the first inequality imply it.

Both gaps persist on a fixed small neighborhood of $J_0$ for
the finite phases and nearby comparison radii, by compactness
and the upper limits for the real logarithms. In particular the
second inequality holds on that whole neighborhood when $x(s)$
is replaced by the endpoint of any of the short extensions to
the curve at $r'$. [Exact rational bounds](check_two_anchors.py)
check the numerical margins here and in (1). We use the segment
$J_{n,r}$ joining $z_n(ir)$ and $z_n(-ir)$. It splits the interior
of the $z_n$ curve into two pieces bounded respectively by the
images of the right and left semicircles and that segment.
This follows by transverse intersection at the two endpoints
and separation away from them on the reference curve.

## Using two numerators in one Fourier comparison

Suppose a singular sequence exists. Write
$g(t)=\oint e^{ntv}P(v)/Y(v)\,dv/(2\pi i)$ with $P\ne0$
of degree below $n$ and $g/X$ entire as in the
[finite inverse proof](weak-collapse.md#what-is-needed-far-from-the-saddle).
For a starting point $d=\pm a$, set
$$
 f_d(v)=\frac{P(v)}{Y(v)}-n\int_0^d e^{-ntv}g(t)\,dt,\quad
 M_d(v)=e^{nW_n(v)}f_d(v),\quad
 K(t)=\sqrt{2\pi n}\,e^{-nC_n-nV_n(t)}g(t).
$$
Both $M_d$ and $K$ are holomorphic in the respective interiors.
We suppress $n$ in their names. On the image of the right
semicircle use $M_a$, on the left $M_{-a}$. Denote the maximum
of these two arc suprema by $M_r$ (include both choices at ends)
and the maximum of $|K|$ on the $x$ curve by $K_r$.

The jump $f_a-f_{-a}$ is the entire integral from $-a$ to $a$
with factor $-n$. On the neighborhood of $J_0$ from (3) we get
$$
 |M_a-M_{-a}|\le e^{-\eta n}K_r .
 \tag{4}
$$
Use the maximum principle for $K$ on $I$ and absorb polynomial
factors by decreasing $\eta$. For $|s|=r$ the forward formula is
$$
 K(x(s))=\sqrt{2\pi n}\oint
 e^{n(\Phi_n(x(s),v)-C_n)} M_d(v)\frac{dv}{2\pi i}
$$
with either fixed choice of $d$ and positive orientation.
Changing to the two indicated arc choices costs at most
$e^{-\eta n} K_r$. Indeed the change on one arc is an integral
of the entire difference times the exponential $e^{nx(s)v}$
and a constant, so it can be moved to $J_{n,r}$. Use the
**second** inequality in (3) there. Estimate (1) on both arcs
now gives $K_r\le C_* M_r$.

Fix nearby $r<r'$ and $|s|=r$. Put $z_*=z_n(s)$ and let
$t'=x(w')$ be the endpoint of the extended inverse path at $r'$,
with the starting point $d$ chosen by the semicircle of $s$.
From the [finite inverse identity](weak-collapse.md#the-finite-inverse-and-the-contradiction)
we obtain
$$
 M_d(z_*)=\sqrt{\frac n{2\pi}}\int_d^{t'}
 e^{-n(\Phi_n(t,z_*)-C_n)}K(t)\,dt+
 \oint e^{n(\Phi_n(t',v)-\Phi_n(t',z_*))}
       \frac{M_a(v)}{z_*-v}\frac{dv}{2\pi i}.
 \tag{5}
$$
The second contour is the positive $z_n$ curve at $r'$.
Indeed subtract the integral up to $d$ in the finite inverse
formula. In the remainder we may use any one fixed anchor since
the extra entire function divided by $z_*-v$ integrates to zero,
the point $z_*$ being exterior. At the two ends of the semicircles
one can use either inverse path with its own starting point.

The first term is $O(K_{r'})$ by (2) and the maximum principle.
In the second term change to the two arc choices as in the
forward estimate. The extra denominator stays separated from
zero on the curve and the connecting segment, and introduces
no residue. The extra exponential relative to the forward
estimate has modulus $e^{-n\Re(\Phi_n(t',z_*)-C_n)}$, exponentially
small by the extended path estimate. Equations (1) and (3)
therefore bound the remainder by
$O(e^{-\eta' n}(M_{r'}+K_{r'}))$ for some $\eta'>0$ depending
on the two radii. This proves $M_r\le C_{**} M_{r'}$.

For completeness we give the gluing step. $M_{r'}$ is nonzero,
since otherwise a numerator vanishes identically, incompatible
with the nonzero proper rational part of $f_d$. Divide the
functions by $M_{r'}$. Take the interior Cauchy integral of the
two arc data on the outer $z_n$ curve at $r$. It is uniformly
bounded on compact subsets of the limiting interior. There
it agrees with the respective normalized $M_d$ on each piece
up to exponentially small error, including on the separating
segment away from its ends. Indeed apply the Cauchy formula on
both pieces. The extra integral is the jump (4) over the segment
divided by the Cauchy denominator. For points close to the segment
in a fixed compact set, deform the segment a small fixed distance
to the opposite side of the point within the neighborhood in (4),
leaving its ends fixed. The jump is holomorphic there, and
crossing the point would add only the exponentially small jump
itself. The same argument applies if a nearby inner curve uses
the other label, since the two labels can disagree only near
$J_0$ by convergence. Thus the two arc functions converge after
subselection on intermediate curves to a single holomorphic
$M_*$ inside the limiting outer curve. Its maximum on the
limiting $z$ curve at $r'$ is one. Indeed the closed inner
region at $r'$ and a fixed neighborhood lie in a compact subset
of the outer region at $r$. Thus convergence of the Cauchy
integrals is uniform even on the moving inner boundary, where
the labeled data have maximum one. The normalized $K$ likewise
has a holomorphic limit $K_*$ inside the $x$ curve at $r'$.

On any intermediate circle put
$D(s)=-s^2 x'(s)z'(s)$. By (1) and continuity $\Re D(s)>0$.
Parametrize the forward contour by $v=z_n(se^{-i\theta})$.
The quadratic phase term is
$s^2 x'(s)z_n'(s)\theta^2/2$. The Gaussian limit, justified by
(1), the local uniform Cauchy bounds above and the exponentially
small jump, gives
$$
 K_*(x(s))=\frac{-s z'(s)}{\sqrt{D(s)}}M_*(z(s)).
$$
Here the square root has positive real part. The prefactor has
winding $-1$ since $z'$ has winding $-2$. On a circle avoiding
zeros the left winding is nonnegative and the right winding is
strictly negative. This contradiction proves the theorem.

The use of different starting points in (5) requires no symmetry
of the finite lists. The two strict inequalities (3) are the
conditions to check for extending this construction to more
general limiting laws.
