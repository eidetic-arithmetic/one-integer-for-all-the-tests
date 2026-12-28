# A finite inverse integral for two Fourier spectra

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## What a subcritical zero must retain

Let $0<a<1/2$. Take two complex lists $x_i,y_j$ of length $n$ with
$|x_i|\le a$ and $|y_j|\le1$. At ties use Hermite jets in each variable.
Test the matrix of $\exp(nxy)$.

**Theorem.** If the empirical law of the first list converges weakly to
$\delta_0$ as $n\to\infty$, these matrices are eventually nonsingular.
There is no convergence hypothesis on the second list.

**Fourier consequence.** For every $0<c<1$ there are $\eta(c)>0$ and
$N(c)$ such that at every compact Fourier zero of order $n\ge N(c)$
with $0<q\le cn$, **both** empirical variances on the two normalized
unit intervals are at least $\eta(c)$. In particular one may delete
$o(n)$ entries and let the remaining span shrink to zero on either
side to obtain $\liminf q/n\ge1$.

Indeed, if one variance tends to zero, center that list and multiply
it by $q/(2n)$. Take $i$ times the opposite list rescaled to $[-1,1]$.
This gives the theorem with $a=c/2$. Translations contribute invertible
factors, triangular on jets. A subsequence argument gives the uniform
claim. The deletion assertion follows since the lists are bounded.
In particular *a fixed positive fraction* of each list must stay outside
every sufficiently short interval at a fixed subcritical ratio.

The earlier [cluster theorem](exceptional-fourier-knots.tex#L1594-L1642)
reaches the exact threshold under a much smaller deletion allowance.
Its subcritical comparison charged each exceptional knot to an individual
polynomial root. Here we include **every** knot in the two conjugate
phases. A finite inverse integral closes the comparison on two circles.
Only an exponential-scale preliminary bound is needed away from them.
We do not obtain a bound uniform as $c\uparrow1$.

## The reference inverse

Pass to a subsequence with limiting second law $\nu$ on the closed
unit disk. Write $G_\sigma(z)=\int(z-u)^{-1}\,d\sigma(u)$. The branch
$Z_0(s)$ of $G_\nu(Z_0(s))=s$ at infinity is univalent for $|s|<1/2$
as a meromorphic map, with
$$
 Z_0(s)=1/s+A_0(s),\qquad |Z_0(s)|>1,\qquad
 D_0(s)=-s^2Z_0'(s),\qquad \Re D_0(s)>1/2.
$$
Indeed $\Re(zG_\nu(z))>1/2$ for $|z|>1$, by averaging
$1/(1-u/z)$. On a circle $|z|=R>1$ sufficiently near one,
$|G_\nu(z)|>|s|$. In the reciprocal coordinate Rouché gives a
single simple solution exterior to that circle since $G_\nu$ has
just its simple zero at infinity there. Letting $R\downarrow1$
gives uniqueness throughout the exterior. For $z=Z_0(s)$ and
$h=(z-u)^{-1}$ we have
$$
 (|z|^2-1)\mathbb E|h|^2\le 2\Re(zs)-1,
 \qquad \mathbb E|h|^2<2|s|^2
$$
at $s\ne0$. The first follows from $|zh-1|\le |h|$ and the second
from $2|zs|^2-2\Re(zs)+1-2|s|^2>0$. Thus
$|\mathbb E h^2-s^2|\le\mathbb E|h-s|^2<|s|^2$.
Taking the reciprocal of $\mathbb E h^2/s^2$ proves the real-part
bound. We use $D_0(0)=1$. The argument does **not** imply
$|D_0-1|<1$.

Write $\Gamma^0_r=Z_0(\{|s|=r\})$ and take positive orientation in
the $z$ plane for contour integrals. The interiors contain the closed
unit disk and decrease strictly as $r$ increases. The exterior is
the image of $|s|<r$, including infinity.

## Matching on a fixed annulus

Let $\mu_n,\nu_n$ be the empirical laws. For any closed interval
of radii strictly inside $(a,1/2)$ there exist inverse holomorphic
maps on a neighborhood of the corresponding annulus and its image,
$$
 Z(s)=G_{\mu_n}(s)+A(s),\qquad S(z)=G_{\nu_n}(z)+B(z).
$$
Here $A$ is holomorphic on a disk beyond the largest radius,
$B$ inside and slightly beyond the largest image curve
$\Gamma_r=Z(\{|s|=r\})$ (the smallest radius). They converge to
$A_0,0$ on these compact sets, with derivatives after shrinking
the neighborhoods. In particular $Z\to Z_0$, and the same nesting
and orientation hold there. All statements below concern sufficiently
large $n$ along the subsequence.

Here are details of the projection argument. Choose extra radii
$$
 a<d_0<d_1<d_2<\min r\le\max r<d_3<d_4<1/2 .
$$
Use a small fixed closed sup-norm ball about $A_0$ in the disk
algebra on $|s|\le d_3$ (continuous up to the boundary).
For an input $A$, invert $G_{\mu_n}+A$ near $\Gamma^0_{d_1}$,
calling the inverse $S_1$. This is a simple local inversion
on a fixed collar, by uniform convergence of $G_{\mu_n}$ to $1/s$
away from $|s|\le a$ and smallness of the ball. More explicitly,
on a compact collar lying strictly between the images at $d_0,d_2$,
small circles about the unperturbed preimages have a uniform
positive boundary separation by univalence. Rouché gives the
branches, which agree by local uniqueness. Project $S_1$ by the
interior Cauchy integral on $\Gamma^0_{d_1}$ to get $B$.
At $G_{\mu_n}=1/s$ this projection is zero for **every** input
in the ball. Indeed $1/s+A$ is then univalent on a disk slightly
beyond $d_1$ and maps it over the entire exterior of
$\Gamma^0_{d_1}$, with inverse vanishing at infinity. This follows
by stability of the embedding on a larger compact disk inside
$d_3$, using the reciprocal chart at the pole.

Consequently $B=o(1)$ uniformly on and inside $\Gamma^0_{d_2}$,
and its Lipschitz constant there in the input is $o(1)$.
For the latter statement, the directional derivative of $S_1$
in a direction $H$ is $-H(S_1)/(G_{\mu_n}+A)'(S_1)$.
Subtract the derivative with $1/s$ in place of $G_{\mu_n}$,
whose projection vanishes. The difference on the projection curve
is $o(1)\|H\|$ by interior Cauchy estimates and uniform simple
inversion. The gap between the curves bounds the projection.
These estimates also hold on a slightly larger compact region.

Now invert $S_2=G_{\nu_n}+B$ near the images from $d_2$ to $d_4$
(shrinking the lower end slightly inward in the $z$ plane if needed).
Write this inverse as $Z_2$. The original transforms converge
uniformly with derivatives on compact subsets of $|z|>1$, so this
inversion is uniformly Lipschitz in $B$ there. Project $Z_2$ on
$|s|=d_4$ to its interior part on $|s|\le d_3$. This maps the
ball to within $o(1)$ of $A_0$ and contracts with constant $o(1)$.
Use its fixed point for $A$ and write $Z_1=G_{\mu_n}+A$.

For clarity, the two projections give actual inverses. On the
overlap $S_1-S_2$ extends to the exterior of $\Gamma^0_{d_1}$
**from its exterior side to infinity**, by the exterior Cauchy
part of $S_1$ minus $G_{\nu_n}$. To compare on the smaller image
curves one continues $S_1$ by the inverse of $Z_1$ through the
annulus. The difference thus extends from each such curve to
infinity, and is $O(z^{-2})$. Indeed the coefficient of $1/z$
of the exterior Laurent part of $S_1$ is one. First deform
$\Gamma^0_{d_1}$ to $Z_1(\{|s|=d_1\})$ within the inverse collar,
possible by uniform closeness. Substitute $z=Z_1(s)$ in the contour
integral, reverse orientation and use
$-\oint sZ_1'(s)\,ds=\oint Z_1(s)\,ds=2\pi i$.
Likewise $Z_2-Z_1$ extends outward from the comparison circles
as $O(s^{-2})$, using $\oint S_2(z)\,dz=2\pi i$ on the
positively oriented image. If either difference vanishes
identically, inverse uniqueness gives agreement. Otherwise choose
a comparison circle in the common annulus avoiding zeros. As $s$ goes
counterclockwise, $(S_1-S_2)(Z_1(s))$ has winding at least two.
But it equals
$$
 (Z_2-Z_1)(s)\int_0^1 S_2'\big(Z_1(s)+t(Z_2-Z_1)(s)\big)\,dt .
$$
The first factor has winding at most $-2$, and the second has
winding two by convergence to $1/Z_0'(s)$ and $\Re D_0>0$.
This contradiction proves agreement. This is the fixed-annulus
version of the [local matching argument](exceptional-fourier-knots.tex#L1678-L1789).

## What is needed far from the saddle

Suppose there are singular matrices along the subsequence. Put
$X(s)=\prod(s-x_i)$, $Y(z)=\prod(z-y_j)$. By partial fractions
there is a nonzero polynomial $P$ of degree below $n$ such that
$$
 g(s)=\oint e^{nsz}\frac{P(z)}{Y(z)}\frac{dz}{2\pi i},
 \qquad g/X\text{ is entire}.
$$
The contour encloses all poles. Indeed the possible residues span
the exponential polynomials with the given frequency multiplicities.
Normalize $\max_{|z|\le1}|P(z)|=1$. Then for every fixed $L>1$,
$$
 \max_{|z|\le L}|P(z)|=\exp(o(n)).
$$

To see this, integrate first on $|z|=2$. The polynomial bound
$|P(z)|\le 2^{n-1}$ there and $|Y(z)|\ge1$ give $|g|\le e^{Cn}$
on $|s|\le1$. Since $|X|\ge(1-a)^n$ on the boundary, the same
bound with a new absolute constant holds for $g/X$ inside.
For fixed $0<b<1/4$ all but $o(n)$ zeros prescribed by $X$
lie in $|s|\le b$. The other factors have modulus at most one
there since $a+b<1$, so $\max_{|s|=b}|g(s)|\le e^{Cn}(2b)^{n-o(n)}$.
Cauchy's estimate gives, for $k\le(1-\epsilon)n$,
$$
 |[z^{-1-k}]P/Y|=|g^{(k)}(0)|/n^k
 \le e^{Cn}(2b)^{n-o(n)} b^{-k}
$$
using $k!\le n^k$. Thus these coefficients decay faster than
$e^{-Kn}$ for every fixed $K$, by taking $b$ small after
$\epsilon,K$ are fixed. Multiplication by $Y$ costs at most $2^n$
in coefficient sum. The coefficients of $P$ in degrees
$\ge\epsilon n$ have the same rapid decay, and all lower ones
are bounded by one. Let $\epsilon\downarrow0$ to get the claim.

## The two holomorphic functions

Fix a compact interval of radii interior to $(a,1/2)$ with
nonempty interior, leaving room for slightly larger and smaller
radii in the matching lemma. Write $a_1'=A$, $b_1'=B$ for the
holomorphic primitives vanishing at zero in the two interiors.
Use local logarithms to put
$$
 V(s)=n^{-1}\log X(s)+a_1(s),\quad
 W(z)=n^{-1}\log Y(z)+b_1(z),\quad
 \Phi(s,z)=sz-V(s)-W(z).
$$
The derivatives are $V'=Z$, $W'=S$ in the overlap, so
$\Phi(s,Z(s))=C$ is constant modulo $2\pi i/n$. The exponentials
with factor $n$ and all real parts are single valued. Define
$$
 M(z)=P(z)e^{n b_1(z)},\qquad
 K(s)=\sqrt{2\pi n}\,e^{-nC-na_1(s)}g(s)/X(s).
$$
These are holomorphic on the respective interiors, across the knots.
Use $M_r=\max_{\Gamma_r}|M|$ and $K_r=\max_{|s|=r}|K|$.
Since $b_1=o(1)$ there and the interiors contain the unit disk,
$M_r\ge e^{-o(n)}$. The reference phase used below is
$$
 \Phi_0(s,z)=sz-\log s-a_{1,0}(s)-\int\log(z-y)\,d\nu(y),
 \qquad a_{1,0}'=A_0,\qquad a_{1,0}(0)=0 .
$$
Only its real part and derivatives are needed. On the matched
annulus $\Re C\to\Re\Phi_0(s,Z_0(s))=1$, by convergence of the
potentials off the supports and then the limit at $s=0$.

## Forward descent without a derivative norm bound

Uniformly on each fixed comparison circle,
$$
 K_r\le C_* M_r .
$$
More precisely the estimate can use $M_{r_-}$ for any fixed
slightly smaller $r_-$, and on compact subannuli strictly beyond
$r_-$ we have
$$
 K(s)=\frac{\sqrt{D_0(s)}}{s}M(Z(s))+o(M_{r_-}).
 \tag{1}
$$
The square root has positive real part. For the bound with $M_r$
it is important on which side of the image curve the local contour
lies.

For fixed $|s|=r$ use the parameter
$$
 y(\theta)=\theta\cot\theta+i\theta
 =\frac{\theta}{\sin\theta}e^{i\theta},\qquad
 w=s/y(\theta),\qquad -\pi<\theta<\pi .
$$
For the reference phase along $z=Z_0(w)$ the derivative with
respect to $\theta$ is exactly
$$
 D_0(w)\frac{d}{d\theta}(y-1-\log y).
$$
Here $y-1-\log y$ is real, even, zero at zero and strictly
decreasing for $0<\theta<\pi$. Its derivative is
$-((\theta\cot\theta-1)^2+\theta^2)/\theta$.
Thus the real phase drops by at least half the scalar drop.
Stop at a fixed $\theta_0$ close to $\pi$ and close the contour
in $y$ on the remaining left arc of radius $\theta_0/\sin\theta_0$.
There the real phase tends uniformly to $-\infty$ as
$\theta_0\uparrow\pi$, by $Z_0(w)=1/w+O(1)$. The image in $z$
is a positive circuit of the poles, since $w$ winds negatively
once inside the punctured reference disk and $Z_0$ has a simple
pole and avoids $|z|\le1$.

Use $Z(w)$ instead on a short fixed arc $|\theta|\le\theta_1$
about zero, small enough that the matched annulus contains it.
Interpolate smoothly back to $Z_0(w)$ by $2\theta_1$ using a
fixed cutoff. This perturbation tends uniformly to zero with
its derivatives, so it preserves the circuit. On the part
$|\theta|\ge\theta_1$ and the closing arc the strict reference
drop gives a contribution $O(e^{-cn})$ to $K(s)$, for some
$c>0$. Indeed the unweighted $P$ has the subexponential bound
on this fixed compact set and the real logarithmic potentials
converge uniformly away from the supports. No continuation of
$b_1$ to that whole contour is required.

On the short arc the exact derivative formula uses
$D(w)=-w^2Z'(w)$, uniformly close to $D_0(w)$.
The phase difference from $C$ is
$-D(s)\theta^2/2+O(|\theta|^3)$, with real part at most
$-c\theta^2$. The integrand after normalization is
$$
 \sqrt{\frac n{2\pi}}\, e^{n(\Phi(s,Z(w))-C)}
 M(Z(w))\,\frac{1}{i}\frac{dZ(w)}{d\theta}.
$$
Since $|w|\le r$, the arc can go **outside** $\Gamma_r$.
Accordingly the immediate bound is $K_r\le C_* M_{r_-}$
for fixed $r_-<r$ by taking $\theta_1$ small. Cauchy estimates
on a still shorter arc bound the derivative of the amplitude
by $O(M_{r_-})$. Rescale by $\sqrt n$ and use the Gaussian
integral with $\Re D>0$. The differential at zero is
$-s Z'(s)=D(s)/s$, giving (1).

For the bound with no radius loss use polynomial growth locally
on the exterior side. On any two fixed nested comparison curves
$M_r=e^{o(n)}$ by the preliminary bound and $b_1=o(1)$.
On a collar $r_0\le |w|\le r$ the three-circles inequality for
$M(Z(w))$ therefore gives
$$
 |M(Z(w))|\le M_r\exp\{o(n)\log(r/|w|)\}.
$$
As $\log |y(\theta)|=O(\theta^2)$ this is absorbed by the
Gaussian drop. This proves $K_r\le C_* M_r$. All estimates
are uniform on smaller closed intervals of radii.

## The finite inverse and the contradiction

Fix $r<r'$ interior to the comparison interval, let $|s|=r$,
$z=Z(s)$, $s'=(r'/r)s$. Then $z$ is exterior to $\Gamma_{r'}$ and
$$
 \frac{P(z)}{Y(z)}
 = n\int_0^{s'}e^{-ntz}g(t)\,dt+
 \oint_{\Gamma_{r'}}e^{ns'(v-z)}
       \frac{P(v)}{Y(v)}\frac{dv}{2\pi i(z-v)} .
 \tag{2}
$$
Indeed integrate the exponential in the formula for $g$ first.
The exponentials cancel in the sum and the remaining integral
is the exterior Cauchy formula, since $\deg P<n$.
There is no ray to infinity.

Multiply (2) by $Y(z)e^{nb_1(z)}$. With $t=us$ on the radial segment,
the first term becomes
$$
 \sqrt{\frac n{2\pi}}\int_0^{s'} e^{-n(\Phi(t,z)-C)} K(t)\,dt,
$$
where the exponential denotes the continued product involving $X(t)$
even at its zeros. In the matched part of the segment
$$
 \frac{d}{du}\Phi(us,Z(s))
 =s(Z(s)-Z(us))=-\int_u^1 D(vs)\frac{dv}{v^2}.
$$
Hence the real phase exceeds its value at $u=1$ by at least
$c(u-1)^2$ there. On the remaining inner part the same reference
inequality holds all the way down to zero using $D_0$.
For the actual phase one only needs an upper bound for
$n^{-1}\log|X(t)|$. Uniformly on the disk it is at most
$\log(|t|+\int|x|\,d\mu_n(x))$ by Jensen. Thus on compact
radial ranges away from zero the reference lower bound for
$\Re(\Phi-C)$ holds up to $o(1)$, and near zero it is bounded
below by a positive constant by taking the radius small first.
The maximum principle for $K$ and the Gaussian integral now
bound this first term by $O(K_{r'})$.

For the remainder use a **forward descent contour** at $s'$
in (2). Deform $\Gamma_{r'}$ to the contour constructed above
for $s'$, keeping the pole $z$ outside. In the reference coordinate
the only possible new obstruction would be $w=s$, equivalently
$y=r'/r>1$. The positive real ray meets the closed $y$ curve only
at one, with $r'/r$ exterior. By compactness and convergence
the deformation preserves the winding about $z$ and gives a
uniform lower bound for $|z-v|$. On the matched short arc the
exponent in the normalized remainder is
$n(\Phi(s',v)-\Phi(s',z))$. The second phase has a fixed positive
real gap over $C$ by the radial estimate. The forward estimates,
with the bounded denominator, therefore give
$O(e^{-c n} M_{r'})$ after decreasing $c$ if needed. Away from
the short arc use the same unweighted subexponential bound as
before. We have proved
$$
 M_r\le C_* K_{r'}+O(e^{-cn}M_{r'})\le C_{**}M_{r'} .
 \tag{3}
$$

Normalize now by $M_{r'}$. The normalized $M$ are bounded inside
$\Gamma_r$ and the normalized $K$ inside $|s|=r'$. By normal
families take limits $M_*,K_*$ on the respective open reference
interiors, using local uniform convergence of the image curves.
The first limit is nonzero since the maximum on $\Gamma_{r'}$
was one and those curves stay in a compact subset of the larger
interior. Equations (1) and (3) yield on $r<|s|<r'$
$$
 K_*(s)=\frac{\sqrt{D_0(s)}}{s}M_*(Z_0(s)).
$$
Take a circle there avoiding zeros. The left winding is nonnegative.
The right winding is at most $-1$ since the square root has zero
winding, the pole contributes $-1$, and the image circle is
clockwise. This contradiction proves the theorem.

## Where the proof uses collapse

The projection and finite inverse arguments are local on separated
contours. Collapse supplies the unperturbed inverse on the whole
punctured disk, a small correction on the frequency side and
subexponential control of the **unweighted** numerator on every
fixed disk. For two spread lists one needs to pay for the numerator
where the forward contour exits the matched collar. A sufficient
replacement for that last estimate is a continuation of the weighted
amplitude bound along the two descending arcs, with exponential
cost strictly less than the phase drop on their distant parts.
Existence of two local inverse germs alone would not supply that estimate.

## Rigidity at the limiting ratio

**Corollary.** Suppose $q/n\to1$ along compact Fourier zeros and
one normalized empirical law tends to a point. That point is an
endpoint and the other law tends to the probability giving half
its mass to each endpoint. This allows $o(n)$ arbitrary exceptions
to a shrinking interval.

**Proof.** Center the convergent list at its mean in the Fourier
scaling above. If its limit is interior, all scaled knots lie in
a disk of fixed radius below $1/2$, already impossible. Pass to a
limiting second law $\nu$ on $i[-1,1]$ and suppose it differs from
the balanced law on $\{i,-i\}$.

Then $Z_0$ continues across both real points $s=\pm1/2$ with
$|Z_0|>1$ and $\Re D_0>0$. Indeed, approaching either along a real
radius, a limiting preimage on $|z|=1$ would have $\Re(zs)\ge1/2$,
forcing $z=\pm1$ with matching sign. The transform is continuous
there. Equality in $\Re(zG_\nu(z))\ge1/2$ forces $|y|=1$ almost
surely and the vanishing imaginary part forces equal masses.
Preimages stay bounded since $s$ stays away from zero.
At an exterior limit the moment estimate gives
$|\mathbb E h^2-s^2|\le |s|^2$. The denominator $\mathbb E h^2$
cannot vanish. From an exterior point $i[-1,1]$ subtends an angle
strictly below $\pi/2$, so the squared reciprocals lie in an open
half-plane through zero. Thus $\Re D_0\ge1/2$ and simple inversion
gives continuation. The same angle test on
$(z-y)^{-1}(z'-y)^{-1}$ gives injectivity of $G_\nu$ on $|z|>1$,
hence uniqueness and joint univalence of the continued pieces.

Choose two small angular neighborhoods of the real rays with a
fixed radial extension across $1/2$ inside them, preserving
$|Z_0|>1$ and $\Re D_0>0$. Take a smooth polar radius $R(\phi)$
equal to $1/2+\delta$ near the real rays and $1/2-\delta$ outside
the concentric neighborhoods of half width, with values between
these bounds. Use the nested curves
$$
 \mathcal C_r=\{rR(\phi)e^{i\phi}:0\le\phi\le2\pi\},
 \qquad |r-1|<\delta/2
$$
for fixed sufficiently small $\delta>0$. All real first knots
are eventually strictly inside the inner boundary with uniform
separation. The closed interiors of the outer curves lie in the
extended domain. So do the descent paths $w=s/y(\theta)$ for
$s$ on these curves. Indeed $|w|\ge1/2$ requires $|s|\ge1/2$
and $\sin\theta/\theta\ge1-O(\delta)$, so $|\theta|=O(\sqrt\delta)$
and the angular displacement stays inside the original neighborhoods.
The closing arcs stay well inside the disk.

Use $\mathcal C_r$ in place of circles throughout matching, with
the algebra of continuous functions holomorphic inside the appropriate
Jordan curve. The estimates require only positive gaps and collar
inversions. The winding proof uses the single pole at zero and
$\Re D_0>0$ on this domain. The preliminary coefficient estimate
is unchanged since $|x_i|\le3/4$ eventually. Forward descent works
through (1) with $K_r\le C_*M_{r_-}$ for every fixed $r_-<r$
in the collar, by continuity of the short arc. Here the suprema
use $\mathcal C_r$ and $Z(\mathcal C_r)$.

No three-circles estimate on these curves is necessary. Take three
parameters $r<r''<r'$ and retain $s'=(r'/r)s$ as before. The
radial segments and the exterior pole test $y=r'/r$ in (2)
are unchanged. The initial segment uses uniform convergence of the
primitives on the star-shaped interior. The forward bound for both
$K_{r'}$ and the remainder uses $M_{r''}$, giving $M_r\le C_*M_{r''}$.
Normalize by $M_{r''}$ and take limits inside $Z_0(\mathcal C_r)$
and $\mathcal C_{r'}$ as in (3). Equation (1) on the intervening
collar again contradicts winding. This proves the corollary.
