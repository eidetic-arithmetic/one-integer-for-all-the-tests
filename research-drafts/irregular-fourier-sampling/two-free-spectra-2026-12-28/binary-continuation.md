# Continuing the two atomic Fourier inverse equations

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## Two locations on each side with arbitrary weights

For two probability laws each on two distinct real points, with
strictly positive weights, normalize both supports to $\{0,1\}$.
Use the exponent $n\gamma t y$, $\gamma=i\lambda$.
Consider [the square system of unit marginals and rectangles](graph-variation.md#a-square-system-and-its-exact-loss-of-rank)
in the four square roots $D_{ij}$ of the mixed kernel.

**Theorem.** The analytic branch from the all-ones matrix at
zero continues with finite nonzero entries and nonsingular
Jacobian throughout $0\le\lambda\le1$. If neither law is
balanced, **no** solution with finite nonzero entries has a
Jacobian defect at $0<\lambda\le1$, on any sheet.

This addresses the algebraic part of the inverse-map problem.
The [finite two-location determinant](balanced-fourier-spectrum.tex#L608-L883)
was already classified. To get an open neighborhood theorem
for two spread laws as in [the equal-mass case](two-anchors.md),
the two charts still have to be univalent up to a suitable
separating contour, enclose the whole segments and give the
required phase bounds.

## A scalar continuation equation

Let $a,b$ be the masses at zero, and put
$e=ab+(1-a)(1-b)$, $p=a(1-a)b(1-b)>0$.
The unit marginals say
$$
 D_{ij}^2=1+h u_i v_j,\qquad
 u=(1-a,-a),\qquad v=(1-b,-b).
$$
Set $x=D_{00}D_{11},\ y=D_{01}D_{10}$, so
$$
 x^2=1+eh+ph^2,\qquad y^2=1+(e-1)h+ph^2 .
$$
Then the remaining equation is exactly
$$
                \gamma=\frac{d}{dh}(x-y)^2 .
 \tag{1}
$$
Indeed the product $AB$ of the two overlap sums in
[the rectangle identity](deletion-kernel.md#two-marginal-conditions-and-a-closed-equation)
is $(e+2ph)y+(1-e-2ph)x$. Multiply by $1/y-1/x$.
The marginal equations have independent differentials after
omitting the redundant one wherever the entries are nonzero,
so loss of rank there is precisely vanishing of the derivative
of the right side of (1).

Escape to infinity cannot occur at a finite nonzero coupling.
Indeed at infinity the two square roots are meromorphic with
leading terms $\pm\sqrt p\,h$. If the signs coincide then the
right side of (1) tends to zero, and if they differ it grows
linearly in modulus. A finite zero of an entry cannot obstruct
continuation at nonzero imaginary coupling either. The two
quadratics have no common zero since their difference is $h$.
A simple zero of one makes (1) unbounded. A double zero is
real, and the other quadratic is strictly positive there
(the roots of $x^2$ are negative, those of $y^2$ positive).
Both square roots are then locally real on the real line,
so the limiting right side is real.

If one law is balanced, $e=1/2$. Take $h=i t$, $t\ge0$,
and continue the square roots from one so $y=\overline x$.
Equation (1) reads
$$
 \lambda=4pt+2\frac{d}{dt}
 \sqrt{1+(1/4-2p)t^2+p^2t^4}.
$$
This is strictly increasing from zero to infinity with
positive derivative, since the square root is the Euclidean
norm of $(1,\sqrt{1/4-2p}\,t,pt^2)$, convex by monotonicity
of the norm on the positive orthant and convexity of the
components there. None of the entries vanishes. This proves
the balanced case on the desired branch.

## A common critical point gives two quartics

Suppose the Jacobian is singular at a solution with all entries
finite and nonzero, with $0<\lambda\le1$. The
[Jacobian theorem](graph-variation.md#a-square-system-and-its-exact-loss-of-rank)
gives a common critical point of the rational maps. Move it to
infinity. The maps have degree two, with two distinct simple
poles each. In the coordinate at infinity the linear terms
vanish, so on the plane the two residues of each map sum to
zero. The midpoints of the two pole pairs cannot coincide,
since then each map takes the same value at the two poles of
the other. Translate and scale so that the time marks are
$\pm A$ and the frequency marks $1\pm B$. Here $A,B$ can
be complex. The maps have the form
$$
 X(w)=X_\infty+\frac{U}{(w-1)^2-B^2},\qquad
 Y(w)=Y_\infty+\frac{V}{w^2-A^2}.
$$
Label the marks so that the difference of the plus and minus
values is one for each list. Write $\alpha_\pm,\beta_\pm$
for the corresponding weights.

Put
$$
 s=A+B,\quad d=A-B,\quad R=(1-s^2)(1-d^2),\quad
 H=3-s^2-d^2-s^2d^2,\quad c=R/H .
$$
Here $R\ne0$ by separation of the marks. The two value
differences are $4AU/R$ and $-4BV/R$. The residues of
$\gamma Y\,dX$ at the time marks and $\gamma X\,dY$ at
the frequency marks give
$$
 \alpha_\pm=\frac{\pm\gamma UV(1\mp A)}
                   {A((1\mp A)^2-B^2)^2},\qquad
 \beta_\pm=\frac{\mp\gamma UV(1\pm B)}
                   {B((1\pm B)^2-A^2)^2}.
$$
Summing either pair gives $1=2\gamma UV H/R^2$, so $H\ne0$
and $\gamma=-2(s^2-d^2)/H$ by the value differences.
Write $M=\alpha_+-\alpha_-$, $N=\beta_--\beta_+$. Then
$$
 M+N=\frac{4s(1-d^2)^2}{(s^2-d^2)H},\qquad
 M-N=\frac{-4d(1-s^2)^2}{(s^2-d^2)H}.
$$
These are direct sums of the displayed fractions. Squaring
and using $1+c-\gamma=4(1-d^2)/H$ and
$1+c+\gamma=4(1-s^2)/H$ gives
$$
 4\gamma^2(M\pm N)^2=(1+c\mp\gamma)^3(1-3c\mp\gamma).
 \tag{2}
$$
Both right sides are real and nonpositive. The possible
complex positions of the four marked points have been reduced
to the single complex parameter $c$.

## Reality rules out an unbalanced collision

Write $c=x+i y$, now using real $x,y$ distinct from the square
roots in (1). For $z=1\pm i\lambda$ the polynomial on the right
in (2) is
$$
 P(z)=z^4-6z^2c^2-8zc^3-3c^4.
$$
If $y=0$ the two values are conjugate and real, hence equal.
Thus $MN=0$, so one law is balanced.

Suppose $y\ne0$. Subtracting the imaginary parts gives
$$
 1-\lambda^2=\Re(3c^2+2c^3)=
 2x^3+3x^2-(6x+3)y^2 .
$$
Averaging those same parts and substituting this expression
gives
$$
            (3x+1)^2 y^2=3x^2(x+1)^2 .
$$
Indeed the averaged equation is
$6(1-\lambda^2)\Im c^2+8\Im c^3+3\Im c^4=0$ and one
divides by $8y$. In particular $3x+1\ne0$ and $x\ne-1,0$.
Substitution now yields
$$
 \lambda^2-1=\frac{2x^2(3x^2+8x+3)}{(3x+1)^2},\qquad
 P(1+i\lambda)P(1-i\lambda)
 =\frac{-16(x+1)^6(3x-1)(7x^2+4x+1)^3}{(3x+1)^5}.
$$
For the second identity multiply the two real parts by taking
the square of their average minus the square of their half
difference. The half difference is
$\lambda(12\Im c^2+8\Im c^3)$. The product must be nonnegative
and $7x^2+4x+1$ is positive, giving $-1/3<x\le1/3$.
But then $3x^2+8x+3>0$, contradicting $\lambda\le1$.

Thus for two unbalanced laws there is no singular solution with
finite nonzero entries along this interval. Starting from zero,
a first failure of continuation would have an accumulation point
with finite nonzero entries by (1) and its boundary checks.
The analytic implicit function theorem there continues the
branch, a contradiction. Together with the direct balanced
calculation this proves the theorem.

Run `python3 -B check_binary_continuation.py` with SymPy to
[verify the residue, quartic and real elimination identities](check_binary_continuation.py).
