# Finite fibers of the two-spectrum inverse equations

*Jason Gray and Nick Etz · Research note with OpenAI Codex assistance*

## Finiteness on all sheets

Fix any two finite lists of distinct support locations within
each list, at least two per side, with nonzero weights of sum
one on each side. The data can be complex. Fix any $\gamma\ne0$.

**Theorem.** The [square system](graph-variation.md#a-square-system-and-its-exact-loss-of-rank)
has only finitely many solutions with every entry finite and
nonzero, including its singular solutions.

Clear denominators on the open set of nonzero entries. An
infinite fiber of this algebraic system would have a component
of positive dimension and hence a nonconstant holomorphic arc
in its smooth locus. Use the rational reconstruction $X,Y$
along the arc. In the base chart their coefficients vary
holomorphically. Dots denote the derivative along this arc.

The [differential argument](graph-variation.md#a-square-system-and-its-exact-loss-of-rank)
gives
$$
                      \dot Y\,dX-\dot X\,dY=0 .
$$
Indeed at a pole of $Y$ the coordinate $X$ is regular with
nonvanishing derivative, and the principal part of $Y$ as
a function of $X$ is constant along the arc. Use the reverse
argument at the poles of $X$. There are no other poles of the
differential and the sphere has no holomorphic differentials.

Choose a small open disk of ordinary values with a local inverse
branch of $X$ varying holomorphically on a short subarc,
avoiding all poles. The displayed identity says that $Y$ on
this inverse branch, differentiated at fixed $X$, has zero
derivative all along the subarc. Thus all the parametrizations
have a common open germ in their image. Their irreducible
algebraic image curves in $\mathbb P^1\times\mathbb P^1$
are identical, since distinct such curves have finite intersection.

Each parametrization has degree one onto the normalization of
that image. Indeed over $(t_i,\infty)$ there is only the point
$p_i$, since the poles of $Y$ have distinct $X$ values. Its
local degree on the normalization is one since $1/Y$ has a
simple zero there. The map to the normalization is surjective
and the local degrees over any one point sum to the degree.
Thus each sphere is the normalization itself.

It follows that two of the parametrizations differ only by a
Möbius transformation respecting the labels of the marks.
But
$$
           k_{ij}=-\frac{1}{\gamma X'(p_i)Y'(q_j)(p_i-q_j)^2}
$$
in any common coordinate where all marks are finite. This
expression is invariant under that transformation. All squares
of the entries of $D$ are constant and so are the entries on
the subarc, a contradiction.

In particular a meromorphic vector field giving an infinitesimal
Jacobian kernel at fixed parameters can never integrate to a
nonconstant family of solutions there. This conclusion does
not assert uniform boundedness in varying parameters.

## Moving a multiple collision in real parameters

Consider a singularity of complex nullity one at positive
real weights, distinct real knots and $\gamma=i\lambda$ with
$\lambda>0$. Allow real parameter increments $r$, using
independent coordinates on the mass simplices. For the moment
restrict to two-sided variations, fixing any endpoints.
Use the [normal $\mathcal N$](graph-variation.md#where-an-extremal-algebraic-collision-could-occur)
with the unique common critical point at infinity. A change of
$\log\lambda$ contributes as the same relative change of the times.

**Lemma.** Suppose two allowed real parameter directions have
independent images in $\mathbb C$ under $\mathcal N$. For every
real $h$ with $\mathcal N(h)=0$ there are singular solutions
tending to the original one with **external parameters**
$r=\epsilon h+o(\epsilon)$ for all sufficiently small
$\epsilon>0$. It is enough that the two adjusting directions
are two-sided. The conclusion also holds with extra one-sided
components of $\epsilon h$ kept fixed exactly, provided the
starting solution is isolated at fixed data and the same
normal test holds there.

Solve all but one equation by the implicit function theorem,
leaving one complex variable $z$ in the kernel direction.
The remaining equation has the form
$$
 g(z,r)=c z^d+L(r)+O(|z|^{d+1}+|z|\,|r|+|r|^2),
 \quad d\ge2,\quad c\ne0 .
$$
The order is finite by isolation, proved above for nonzero
masses. The real-linear differential $L$ is a nonzero complex
multiple of $\mathcal N$ by the complex first-order solvability
test. Singularity of the full system is equivalent on $g=0$
to $g_z=0$ at fixed $r$, by the same invertible block used
for elimination.

Add corrections in the two adjusting directions to $\epsilon h$.
Solve $g=0$ for those two real corrections by the real implicit
function theorem with $z,\epsilon$ free. The corrections are
$$
                     O(|z|^d+\epsilon|z|+\epsilon^2)
$$
by the expansion and invertibility of the two real columns.
Evaluate the partial derivative $g_z$ at these adjusted
parameters. This is now a continuous function of $z$, possibly
nonholomorphic, of the form
$$
                     dc z^{d-1}+O(|z|^d+\epsilon).
$$
On $|z|=C\epsilon^{1/(d-1)}$ the leading term dominates for
fixed sufficiently large $C$ and sufficiently small $\epsilon$.
The boundary winding is $d-1$, so there must be a zero in
the disk. At this zero the parameter corrections are
$O(\epsilon^{d/(d-1)}+\epsilon^2)=o(\epsilon)$, as required.
The **solution entries** themselves may move on the larger
scale $\epsilon^{1/(d-1)}$. No differentiable choice of a
singular solution is asserted.

## Consequences for two unrestricted lists

**Theorem.** At a local minimum of positive ratio on the
singular solutions with fixed support sizes, finite nonzero
entries and complex nullity one, all the
[parallel-line restrictions](parallel-folds.md#conditions-on-both-supports)
and [overlap obstructions](overlap-energy.md#the-signs-that-must-fail-at-a-minimizing-fold)
hold with their stated ratio ranges, **without a simple fold
hypothesis**. Allowing an extra atom, such a minimum is
impossible over all sheets.

Indeed, if weight and two-sided location variations at fixed
ratio spanned the complex normal plane over the reals, take
a direction decreasing the ratio and cancel its normal by
two such variations. The lemma gives nearby singular solutions
with smaller ratio. Thus these images span at most a real line.
Weight differences in one list already give a nonzero vector.
The [original line argument](graph-variation.md#where-an-extremal-algebraic-collision-could-occur)
from this point uses only that dimension bound. In particular
the two lines are distinct. The residue identities, support
counts, binary and quartic exclusions and squared overlap test
now apply unchanged.

For the last assertion use the [zero-weight row extension](parallel-folds.md#allowing-an-extra-atom).
The invertible new row block gives isolation at fixed enlarged
data by elimination, even though one mass vanishes. The same
normal computation holds. Choose a preimage with $\Im P\ge1$
and use transfer and dilation as the two adjusting directions.
Take the tangent vector with new mass velocity one, compensated
by an old mass, and cancel its normal by those two directions.
The lemma preserves the new weight exactly at $\epsilon$ and
gives
$$
                 \log(\lambda_{\rm new}/\lambda)
                    =-\epsilon\Im P+o(\epsilon) .
$$
This proves the assertion at every positive ratio.

The qualification about sheets matters twice. An arbitrary
preimage may be inaccessible from the branch at zero. Even
for a lift from zero, a multiple collision can split into
several distinct critical values. The winding proof does not
identify which sheets meet at the real singularity obtained.
The [principal continuation argument](parallel-folds.md#which-preimage-counts-on-the-branch-from-zero)
still uses a simple fold.
