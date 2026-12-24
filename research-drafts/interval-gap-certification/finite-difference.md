# A finite difference that detects hidden mass

This mathematical excerpt is the supporting result cited in the interval-gap paper. Let n ≥ 2, put

$$K_n(s)=e^s\quad(s\le0),\qquad K_n(s)=\sum_{j=0}^n s^j/j!\quad(s>0),$$

and observe $Y(t)=\int K_n(t-u)\,d\mu(u)$ for finite nonnegative measures with finite responses. Only
rational locations are used. A truth with k distinct atoms has a
certificate of at most $(n+3)(k+1)$ values against arbitrary positive
finite competitors with finite responses. All comparisons are exact.

## An empty interval in one test

On n+3 equally spaced samples starting at a with step h>0 compute

$$D=e^h\Delta_h^{n+1}Y(a)-\Delta_h^{n+1}Y(a+h),$$

where Δ is forward difference. D is nonnegative and vanishes exactly
when the open span of the samples has zero mass.

Indeed the nth derivative of the kernel is locally absolutely continuous
and the next derivative equals $e^s 1_{s<0}$ almost everywhere.
Repeated integration of differences, first for a single atom, gives

$$D=\int\int_{[0,h]^{n+1}} e^{z+h-u}1_{z<u\le z+h}\,dv\,d\mu(u),
\qquad z=a+\sum v_i.$$

The positive region has positive volume exactly for
$a<u<a+(n+2)h$. Boundaries have zero volume. This uses only finite
differences of finite observations and nonnegative integration. No
derivative of the unknown signal needs to be observed.

## Extracting the atoms

On a passing block with midpoint c the response throughout is

$$P(t)+Se^t,\quad P(t)=\int_{u<c}\sum_{j=0}^n(t-u)^j/j!\,d\mu(u),
\quad S=\int_{u>c}e^{-u}\,d\mu(u).$$

This holds even at the endpoints by agreement of the two kernel pieces.
Recover S by dividing the first difference of order n+1 by
$e^a(e^h-1)^{n+1}$, then interpolate P. Its top three coefficients
give the left moments of orders 0,1,2 triangularly. In fact
$(n-j)![t^{n-j}]P$ is the integral on the left of
$\sum_{i=0}^j(-u)^i/i!$ for j=0,1,2.

Take passing midpoints in increasing order. Left mass zero at the first
and S zero at the last exclude both exterior tails. Difference the left
moments across each adjacent pair to obtain mass m, first moment b and
second moment d. Ignore empty groups. Require $md=b^2$ in every positive
group. The integral of $(u-b/m)^2$ vanishes, so place mass m at b/m.
All tests used only the data and positivity and therefore force every
competitor. Retain a single block from each run of equal left mass.
The compressed list has k+1 blocks and passes the same tests.

## Finding the blocks

Double an integer R from one until the blocks spanning [−2R,−R] and
[R,2R] pass with zero left mass and zero right coefficient respectively.
This succeeds once R exceeds every absolute location. Keep both blocks.
Bisect [−2R,2R] recursively, testing both children whenever a parent
fails. Store the passing blocks and never subdivide them. At every
depth test the accumulated passing midpoints as above. Atoms on
subdivision boundaries are harmless since they lie strictly between
cuts in neighboring open gaps.

At each level at most k disjoint open cells fail. Once the mesh is
less than one third of the smallest interatomic distance, each inner
gap contains a whole empty cell. If an ancestor passed first, its
interior is in that same gap. Thus there is a cut in every gap.
For k ≤ 1 the exterior cuts already suffice. With U the largest
absolute location (zero for empty support), δ the minimum separation
(infinite for k ≤ 1), the search uses

$$O((n+3)[1+\log(2+U)+k\log(2+(1+U)/\delta)])$$

samples. It needs neither parameter. No uniform bound on search length
exists even at k=1. On answers $e^t$ any finite deterministic search
prefix is compatible with $e^u\delta_u$ for every u beyond that prefix.
This forces arbitrarily long runs on actual instances, but does not
force a single admissible instance with infinite runtime.
