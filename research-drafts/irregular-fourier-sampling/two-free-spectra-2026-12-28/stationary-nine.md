# Three stationary Fourier zeros in order nine

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## A maximum, a splitting direction and a strict local minimum

Consider the compact Fourier determinant at aperture $q$ for
$$
 (0^2,u,1^6),\qquad (0^d,v^e,1^f).
$$
Use the continuous extension after dividing by both Vandermondes.
There are stationary zeros at the following parameters, each
coordinate within $10^{-12}$ of the indicated value. The last
column bounds the second derivative of aperture along the local
zero curve parametrized by $v$, keeping the multiplicities.

| $(d,e,f)$ | $u$ | $v$ | $q$ | $q''(v)$ |
|---|---:|---:|---:|---:|
| $(3,1,5)$ | .566249346586 | .719650566012 | 17.933106093082 | $(-38,-37)$ |
| $(2,2,5)$ | .472306605832 | .379895678548 | 23.936186502710 | $(1316,1317)$ |
| $(2,1,6)$ | .265027113290 | .265027113290 | 31.491164048089 | $(742,743)$ |

* The first has a strict local maximum on this curve.
* The second has a strict local minimum on the curve. Splitting
  the double interior knot to $v-h,v+h$ while solving for
  $u,q$ gives $-440<q''(0)<-439$ in the $h$ parameter.
* The third is a **strict local minimum among all compact zeros**
  in normalized coordinates, allowing every individual knot
  to move. As usual permutations are identified.

These are all above the [order-nine candidate](endpoint-fourier-tests.tex#L82-L172).
In particular the first two give examples where keeping only
the projected first variation, or even the curvature on the
fixed multiplicity curve, can suggest a spurious competitor.
The third is a genuine nonsymmetric local competitor. None
settles the unrestricted first zero. The finite check below
certifies individual boxes, with no exhaustiveness claim.

## Stationarity with the common real corner

Use physical times $(0^2,x,q^6)$ with $x=qu$, frequencies
$(0^d,v^e,1^f)$ and exponential $e^{\mathrm i t y}$. Let $D(x,v,q)$
be the determinant of the jets with rows and columns in increasing
knot order, then increasing derivative order starting at zero.
The entry indexed by $(t,i),(y,j)$ is
$$
 e^{\mathrm i t y}\sum_{k=0}^{\min(i,j)}
 \frac{\mathrm i^{i+j-k}y^{i-k}t^{j-k}}{(i-k)!(j-k)!k!}.
$$
The determinant differs from the normalized compact determinant
by a nonvanishing analytic factor on each chart. This follows by
confluence, or one can leave all between-group differences in
the determinant and divide only by within-group Vandermondes
when splitting a group.

Use $[a,b]=\Im(\overline a b)$ and set
$U=D_x$, $W=D_v$, $R=D_q$. Solve the three real equations
$$
                 \Re D=\Im D=[U,W]=0 .
 \tag{1}
$$
These use no division by the common corner and include the
case of zero corner. In the three certified boxes we separately
obtain $J=[U,R]\ne0$, respectively in
$(-2,-1)$, $(122,123)$ and $(457229800,457229801)$.
In particular the matrix has corank one. The zeros locally
solve for $x,q$ in terms of $v$, and at (1) we have
$q'=0$, $x'=-\ell$, $\ell=\Re(W/U)$. Differentiating once
more gives
$$
 q''=-[U,\ell^2D_{xx}-2\ell D_{xv}+D_{vv}]/J.
 \tag{2}
$$

The real projection $\Pi(Z)=-[U,Z]/J$ kills both interior
variations and gives $-1$ on the time right-end group variation.
It acts on the analytic determinant just described, extended
across all within-group collisions. Translation of the time
list contributes a scalar times the determinant, so its projected
variation vanishes at the zero. The time left-end group therefore
has projected derivative $+1$. Dilation of all frequencies is
equivalent to dilation of all times up to a nonzero factor
equal to one at identity, so the frequency right-end group
has projected derivative $-q$, and the left group has $+q$.
The interior group derivatives vanish per copy by permutation
symmetry. Thus the [common corner calculation](the-fifth-singular-sample.tex#L3299-L3370)
has the same positive value $q$ on both sides in this normalization,
time span times one and frequency span times $q$. The Hermite
remainder calculation there only needs the two null equations,
corank one and these projected derivatives. It applies here
without a claim of global minimality.

For the last example fix endpoints at $0,q$ and $0,1$.
Use as parameters all inward displacements of individual knots
in these four endpoint groups, measured in physical coordinates,
leaving at least one unmoved in each group. The same analytic
implicit function theorem solves for $x,q$ with these additional
parameters. The derivative of the solved $q$ in any such
displacement is the projected determinant derivative. At the
given zero these derivatives are $1/2,1/6,q/2,q/6$ respectively,
by symmetry within each group and the preceding signs. They
remain strictly positive on a neighborhood. Thus at fixed nearby
$v$ any nontrivial inward displacements strictly increase $q$
by integration on the straight segment in parameter space. At
zero displacement (2) gives the strict minimum in $v$. These
parameters cover all nearby normalized configurations since
both interior knots are simple. This proves full local minimality.

For the middle example, write $C_j$ for the frequency column
of divided derivatives at $v$. The wedge for the split pair,
divided by $2h$, is
$$
 C_0\wedge C_1+
 h^2(C_0\wedge C_3+C_2\wedge C_1)+O(h^4).
$$
Let $S$ be the determinant coefficient of $h^2$. By evenness
the two solved variables have vanishing first derivatives in
$h$, and $q''(0)=-2[U,S]/J$. This is the splitting test used
in the table.

## Replaying the enclosures

Run `python3 -B check_stationary_nine.py` with
`python-flint==0.9.0`. The [verifier](check_stationary_nine.py)
uses 400-bit real and complex balls. A first derivative in
a group of size $m$ replaces its last jet by the next one
with factor $m$. All earlier replacements duplicate a row
or column. For two distinct groups perform both replacements.
A repeated derivative replaces the last jet by the jet two
orders higher with factor $m(m+1)$ and adds the term advancing
the final two jets one order each with factor $m(m-1)$.
These rules also give the full Jacobian of (1).

Let $F$ be the three-vector in (1). Ordinary Newton steps
only choose a dyadic center $c$. On the closed maximum-norm
box $B$ of radius $\epsilon=2^{-155}$ about $c$, the code
encloses the Jacobian $F'(B)$ and verifies with
$L=F'(c)^{-1}$, for each row $i$,
$$
 |(LF(c))_i|+\epsilon\sum_j
       |(I-LF'(B))_{ij}|<\epsilon .
$$
Thus $z\mapsto z-LF(z)$ contracts $B$ strictly into itself.
This proves existence and uniqueness there. The corner,
parameter and curvature enclosures use the whole box. Numerical
search and the size of the raw determinant play no role in
this inclusion test.
