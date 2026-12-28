# Varying both laws in a Fourier phase comparison

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## Extremizers of a fixed phase gap

Let $\gamma$ be nonzero and purely imaginary. Use probability
laws $\alpha,\beta$ on the two real segments $[0,1]$. Assume
a regular inverse graph for the exponent $n\gamma t y$.
This means two analytic Jordan contours strictly enclosing the
segments in their respective planes, with a biholomorphic
orientation-reversing boundary correspondence (positive
traversal goes to negative traversal), extending over collars.
The equations on this graph are
$$
 V'(t)=G_\alpha(t)+A(t)=\gamma y,\qquad
 W'(y)=G_\beta(y)+B(y)=\gamma t ,
$$
where $A,B$ are holomorphic through the respective interiors.
Write $\Phi(t,y)=\gamma t y-V(t)-W(y)$ and $C$ for the constant
phase on the graph. Take real parts of the primitives, using
logarithmic potentials for the Cauchy transform terms.

Fix test arguments $t_*,y_*$ in the respective interiors and
off the supports. Consider
$$
 H=\Re(\Phi(t_*,y_*)-C)
$$
as a function of both probability laws, with the inverse graph
continued locally and **the test arguments fixed**. Local
extrema below are in the weak topology. It suffices to test
small mixtures with point masses away from the test arguments.
The assertions apply to either sign of extremum.

**Theorem.** If $t_*,y_*$ both belong to the allowed segments,
every local extremum has finite supports with sizes $m,k$
satisfying
$$
                         |m-k|\le1 .
$$
The same conclusion holds for general interior test arguments
unless one segment maps into a circle in the normalized sphere
coordinate below. In the exceptional case the opposite law
is supported on the endpoints.

This restricts the possible failures of a single strict
inequality. An extremum over contours or over a family of
inequalities need not be an extremum of any one fixed gap.
The result does not reduce the full zero problem to finite
supports without a further argument.

## A first variation on the sphere

Use the [sphere of the matched interiors](deletion-kernel.md#a-sphere-from-the-two-interiors)
with coordinate $w$ taking the values $0,\infty$ at the chosen
time and frequency respectively. Denote the coordinates of the
two points with physical values $t,y$ by $p(t),q(y)$, respectively.
Thus $q$ is the exterior coordinate itself, not its reciprocal.
Write $X(w),Y(w)$ for the physical time and frequency in the two
charts. In a variation use the sphere of the original pair only.

The [local inverse argument](two-anchors.md#stability-of-the-inverse-equations)
works here after absorbing $\gamma$ into the second coordinate.
Indeed one can take nested nearby time curves and their images
as the projection curves. The derivative of the inverse graph map
has winding $-2$ since it takes the positive tangent of a Jordan
curve to the negative tangent of its image. This is the only
specific winding used in the two linear error tests. The
corrections vary analytically under linear perturbations of
the laws of mass zero. This follows from the same compact
projection argument by the analytic implicit function theorem,
since the transforms are analytic in the perturbation parameter
in sup norm on the fixed collars. Primitives can be normalized
by fixing their holomorphic corrections at fixed interior points.

Take signed perturbations $\dot\alpha,\dot\beta$ of total mass
zero supported off the test arguments. Differentiate at fixed
physical arguments. The real functions
$$
       \Re\dot V(X(w)),\qquad -\Re(\dot W(Y(w))+\dot C)
$$
agree on an open collar. Indeed both partial derivatives of
$\Phi$ vanish along the graph so its motion drops out.
Subtract from this glued function
$$
 \int\log|w-p(t)|\,d\dot\alpha(t)
       -\int\log|w-q(y)|\,d\dot\beta(y).
$$
The result extends harmonically across both interiors. For
example the singularities on the time side cancel by the
divided difference $(X(w)-X(p))/(w-p)$, holomorphic and
nonvanishing through $w=p$. The same argument works on the
frequency side, with a reciprocal chart at infinity, where
the two total masses vanish. One can make these subtractions
inside the integrals even for measures with infinite logarithmic
potential at some points. A harmonic function on the sphere
is constant. Comparing zero and infinity yields
$$
 \boxed{\displaystyle
 \dot H=-\int\log|p(t)|\,d\dot\alpha(t)
          +\int\log|q(y)|\,d\dot\beta(y).}
 \tag{1}
$$
The same formula holds for a moving pair of test arguments
when it is a differentiable branch of critical points of the
phase. This statement only uses criticality at the pair
being differentiated.

## The counting argument

At a minimum (1) places the entire first support among maximizers
of $|p(t)|$ on its segment and the second among minimizers of
$|q(y)|$ on its segment. Indeed mix either law with any single
atom and compare its potential value to the average. Continuity
gives equality throughout the support. At a maximum reverse
the two tests. In either case the supports lie on circles
$|w|=a$ and $|w|=b$ for some $0<a,b<\infty$.

The functions $|p(t)|^2$ and $|1/q(y)|^2$ are real analytic
on neighborhoods of the segments. Unless constant they have
only finitely many points at the specified values. If a test
argument belongs to its segment, the corresponding function
vanishes there and cannot be constant. This proves finiteness
when both test arguments lie in their segments.

Suppose neither function is constant. For $k$ atoms on the
second side, [projection in the sphere coordinate](deletion-kernel.md#two-marginal-conditions-and-a-closed-equation)
gives
$$
 X(w)=c+\sum_{j=1}^k\frac{\beta_j}{\gamma Y'(q_j)(w-q_j)},
 \qquad q_j=q(y_j).
 \tag{2}
$$
In particular $X$ is rational of degree $k$. The symmetric
statement holds for $Y$ with the $m$ time poles. There are
no poles at zero or infinity since the tests avoid the supports.

On $|w|=a$ the equation $X(w)=\overline{X(w)}$ is the
intersection of two rational functions
$$
 X(w)=\overline{X(a^2/\overline w)} .
$$
If they agreed identically, the local inverse at any support
point $p_i$ would take the real line into the circle there,
by local uniqueness under reflection. Real analyticity would
make $|p|$ constant throughout the segment. Otherwise there
are at most $2k$ intersections counted with multiplicity, by
clearing denominators. Even if $a=b$, the poles on this circle
are separated from all the $p_i$, so clearing denominators
preserves the local multiplicities there. Each $p_i$ is an intersection. For an
interior time knot the circle is tangent to the curve $p(t)$
there, by the extremum property. The angular derivative of
$X$ is therefore real there and the intersection counts at
least twice. At most two support points are endpoints, so
$2m-2\le2k$. Exchanging sides gives $2k-2\le2m$.

## If an entire segment lies on a circle

Assume $|p|=a$ along the whole time segment. Write (2) as an
integral against $\beta$, with $q=q(y)$ on its support. This
follows by the same projection, since all the support points
are separated from the time domain and from infinity. If
$b\ne a$, $X$ is holomorphic across the whole circle of radius
$a$. Its imaginary part vanishes on an arc and hence on this
circle. The side containing no poles or support of the integral,
including infinity if appropriate, then forces $X$ to be
constant by the maximum principle. Thus $b=a$.

Write $E=q(\operatorname{supp}\beta)$, a proper compact subset
of this circle disjoint from the time arc. The complement of
$E$ in the sphere is connected. Reflection across the circle
and the identity theorem give
$X(w)=\overline{X(a^2/\overline w)}$ throughout this complement.
Under reflection the kernel $1/(w-q)$ becomes
$-1/\overline q-(q/\overline q)/(w-q)$. Hence the coefficient
$c(q)=1/(\gamma Y'(q))$ must satisfy
$$
 c(q)=-(q/\overline q)\overline{c(q)}
$$
on the support. Indeed after subtracting the two representations
the additive constant is zero by the value at infinity, and a
finite measure on the circle with Cauchy transform zero on both
sides vanishes. The two Laurent series give all its Fourier
coefficients. Continuity promotes almost everywhere equality
to equality on the support.

Thus $c(q)/q$ is purely imaginary. Since $\gamma$ is purely
imaginary and nonzero, $qY'(q)$ is real and nonzero. At any
interior frequency knot stationarity of $|q(y)|$ would make
$qY'(q)$ purely imaginary instead. Only endpoints are possible.
The argument is symmetric under exchange of the two laws and
inversion of the sphere coordinate. This proves the theorem.

## A square system and its exact loss of rank

For general atomic laws with $m,k\ge2$ and distinct support
points within each list, use $D_{ij}$ from
[the reconstruction](deletion-kernel.md#reconstructing-an-atomic-inverse-graph).
Impose all unit marginals on $D_{ij}^2$ except one redundant
equation, and only the $(m-1)(k-1)$ rectangles with base
$(0,0)$ in (8) of that note. This gives $mk$ equations.
In this section $\gamma$ can be complex.

**Theorem.** At $\gamma=0$ the system is nonsingular at
$D_{ij}=1$ and determines a unique local analytic branch there.
At every solution with $\gamma\ne0$ and all entries finite and
nonzero it reconstructs the two rational functions
$X(w)=X_0(w), Y(w)=Y_0(1/w)$ of (9) and implies all remaining
rectangle equations. The complex nullity of the square Jacobian
in the entries of $D$ is exactly
$$
 \sum_z\min\{\operatorname{ord}_z X',\operatorname{ord}_z Y'\},
 \tag{3}
$$
summed over common critical points of the two rational maps.
No univalence is assumed here. Thus, away from poles in the
equations and escape to infinity, the algebraic branch can
fail the implicit function test precisely at common ramification.

At the all-ones point the linearized rectangle equations say
that the variation is a sum of a row function and a column
function. Its zero marginals force it to vanish. This proves
the first assertion.

For nonzero coupling set
$$
 f_i=D_{i0},\quad g_j=D_{0j}/D_{00},\quad
 A_i=\sum_j\beta_j D_{0j}D_{ij},\quad
 B_j=\sum_i\alpha_i D_{i0}D_{ij}.
$$
The base rectangles force all $A_i,B_j$ nonzero, with
$A_0=B_0=1$. Define
$$
 p_i=(t_i-t_0)f_if_0/A_i,\qquad
 r_j=\gamma(y_j-y_0)g_jg_0/B_j .
$$
The base equations read exactly
$1-p_i r_j=f_i g_j/D_{ij}$. Substitution into (9) gives
$X_0(p_i)=t_i$, $Y_0(r_j)=y_j$ and the derivative identities
of the reconstruction. In particular the marked points are
distinct within each list, and no $p_i$ equals a $q_j=1/r_j$.
Taking differences of (9) at arbitrary pairs gives the two
integrated marginal identities preceding (9), and hence all
the rectangles. These calculations are rational identities
valid also to first order.

Take a vector in the Jacobian kernel and vary these rational
data to first order. The differential
$$
                  \Omega=\gamma(\dot Y\,dX-\dot X\,dY)
$$
has no poles. Near $p_i$, in the local coordinate $t=X(w)$,
$\gamma Y$ has principal part $\alpha_i/(t-t_i)$, unchanged
to first order. Its variation at fixed $t$, times $dt$, is
exactly $\Omega$. Near $q_j$ use the frequency coordinate,
with a minus sign. This includes $q_0=\infty$. Elsewhere
there are no poles in either variation. Thus $\Omega=0$
on the sphere, and
$$
                 v=\dot X/X'=\dot Y/Y'
$$
is the coefficient of a meromorphic vector field. It is regular
at the marked points, using whichever map is a local coordinate
there, and vanishes at $0,\infty$ since those two marks are fixed.
Its only possible poles are at the points of (3), with order at
most the indicated minimum.

Conversely take any such field. Set $\dot X=vX'$ and
$\dot Y=vY'$. These are first-order variations of rational maps
with simple moving poles. At each marked point move the pole
with velocity $-v$ and use the principal part of the varied map
there. Locally the substitution $w\mapsto w+\epsilon v(w)$
modulo $\epsilon^2$ gives exactly this variation. A residue
of $Y$ in the $w$ coordinate at $p_i$ changes by the factor
$1-\epsilon v'(p_i)$, while the derivative of $X$ at the
moving mark changes by $1+\epsilon v'(p_i)$. Their product,
the residue in the **physical** coordinate, stays fixed.
The other marks work identically in their local charts.
The substitutions also preserve the prescribed values and
at common critical points the products have removable singularities.

To recover a variation of $D$, use the square roots of
$1/X_0'(p_i)$ and $1/(\gamma Y_0'(r_j))$ continuing $f_i,g_j$,
then take $D_{ij}=f_i g_j/(1-p_i r_j)$. The rational maps
must have form (9) to first order by their principal parts
and their values at zero in the respective charts. Therefore
differentiating (9) in the sphere argument gives the two
marginals and taking differences gives the rectangles, all
to first order. This produces a Jacobian kernel vector.

The only ambiguity is the scaling of the sphere coordinate.
Indeed $f_i g_j=D_{i0}D_{0j}/D_{00}$, and the two difference
formulas for the marks leave just the corresponding reciprocal
scalings of $p_i,r_j$. This also holds to first order by the
same identities with the chosen nonzero factors. Thus the
kernel is isomorphic to the space of these fields modulo the
field $v=w$ of infinitesimal scaling. Explicitly the fields
$w/(w-z)^j$, for $1\le j$ up to the multiplicity in (3),
span all the permitted principal parts. After their subtraction
a holomorphic field vanishing at zero and infinity is a multiple
of $w$. This proves (3).

## Where an extremal algebraic collision could occur

Suppose the nullity in (3) is one. Move the common critical
point to infinity by a fixed Möbius change of coordinate and
denote all marks in this coordinate by $p_i,q_j$. They are
finite. Keep $\gamma$ fixed for the moment. For a first-order
change of masses and locations, with both total masses fixed,
the **necessary and sufficient** condition for a first-order
solution is
$$
 \mathcal N=\sum_i p_i\dot\alpha_i-\sum_j q_j\dot\beta_j
       +\sum_i\frac{\alpha_i\dot t_i}{X'(p_i)}
       -\sum_j\frac{\beta_j\dot y_j}{Y'(q_j)}=0.
 \tag{4}
$$
Here derivatives are in the new coordinate. For complex data
this is one complex equation.

Indeed $\Omega$ now has principal parts at $p_i$ equal to
$$
 \left(\frac{\dot\alpha_i}{w-p_i}
    +\frac{\alpha_i\dot t_i}{X'(p_i)(w-p_i)^2}\right)dw,
$$
and at $q_j$ the analogous negative terms. This follows by
varying the principal parts in physical coordinates as above,
using that $dX/(X-t_i)^2$ has zero residue. At infinity $\Omega$
vanishes as a differential because both maps are critical there
and the maps and variations are regular. Thus the coefficient
of $dw/w^2$ in the sum of the principal parts is zero. This
is (4). Conversely the allowed complex parameter velocities for
the linearized system have codimension at most one by (3).
Equation (4) is nontrivial already on the weight variables
by distinctness within each list. This proves sufficiency.

The following consequence concerns a simple fold. Assume that
the second derivative of the square system in a nonzero kernel
direction has nonzero projection onto the cokernel. Locally in
complex parameter space the locus of singular solutions near
this point is then a smooth hypersurface with normal (4).
Indeed solve all but one equation by the implicit function
theorem, retaining one scalar unknown in the kernel direction.
The remaining equation has zero first and nonzero second
derivative in this unknown. Solve its first derivative for
the unknown and substitute. The scalar parameter equation
left over has the asserted nonzero differential up to a factor,
by the linearized solvability criterion.

Now take real locations, positive weights and $\gamma=i\lambda$,
$\lambda>0$. At a local minimum of $\lambda$ on this fold under
real weight and location variations, **the two sets of marks lie
on two distinct parallel lines**. Moreover $X'(p_i)$ and
$Y'(q_j)$ at interior locations are real when both lines are
horizontal. To see this, the real image of (4) from weight
variations and two-sided interior location variations has
dimension at most one. Otherwise solve the two real fold equations
in two of those parameters while decreasing $\lambda$. Changes
of $\lambda$ are legitimate parameters, equivalently rescaling
all times. Weight differences thus place the two sets on parallel
lines. Rotate to make the lines horizontal. The derivative
assertion follows by varying one interior location at a time.

Here is why the two lines cannot coincide. Suppose all the marks
are real after translation. In these coordinates
$$
 X(w)=X(\infty)+\sum_j\frac{\sigma_j}{w-q_j},\qquad
 Y(w)=Y(\infty)+\sum_i\frac{\rho_i}{w-p_i},\qquad
 \sum_j\sigma_j=\sum_i\rho_i=0 ,
$$
by criticality at infinity, with $\sigma_j=\beta_j/(\gamma
Y'(q_j))$, $\rho_i=\alpha_i/(\gamma X'(p_i))$.
Neither map can be real on the real line. For if $X$ were,
all $\rho_i$ would be purely imaginary, forcing $\Re Y$ constant
on that line, inconsistent with distinct $y_j$. The same
holds with the maps exchanged.

Consequently $\Im X$ on the real axis is a nonzero real rational
function with numerator degree at most $k$. It has at least
$2m-2$ zeros counting multiplicity since all interior time knots
give double zeros. Similarly $2k-2\le m$. As $m,k\ge2$, both
must equal two. But then $X$ has opposite residues at the two
real poles, and the difference between its values at the two
real $p_i$ is a nonzero real multiple of either residue. Thus
the residues are real, and $X(\infty)$ is real as well. This
contradiction proves distinctness.

This test addresses only a finite simple fold away from entry
degenerations. The univalence and phase conditions can fail
before the algebraic system becomes singular.
