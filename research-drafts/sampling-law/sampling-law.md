# What score survives a change of sampling law?

The [Fourier moment proof](fourier-moment.md#proof-by-a-fourier-moment)
uses a **balanced** score. A signed accuracy advantage on
independent uniform vectors may be positive even when the memory
is constant. This note gives the exact replacement for its first
inequality. It works for any public coins and any dimension,
including one. The sharpness examples may use unrestricted dimension.

## One decoder, several test populations

Keep the same state and signed contraction for every test.
Choose $u$ uniformly nonzero. For invertible $X$ draw $v$ uniformly
from the hyperplane $v^TXu=1$ with probability $\theta$, and uniformly
from its complement otherwise. Neither the encoder nor the decoder
is told the mixture. Keep the law of $X$ and the coins fixed.
The signed score is the mean of the answer multiplied by $+1$
on that hyperplane and $-1$ off it. Write $x,y$ for the two
conditional signed scores, averaging also over $u,X$ and the coins.
Both are in $[-1,1]$. The score at mixture $\theta$ is
$\theta x+(1-\theta)y$.

Put $c=(x+y)/2$. For the original Fourier operator $F_X$ averaging
over independent uniform vectors, with the answer reset to zero
at $u=0$, the mean of $\operatorname{Tr}(\rho_X F_X)$ is exactly

$$
                        b=(1-q^{-n})\,2c/q .
$$

Indeed for nonzero $u$ the hyperplane has mass $1/q$ under uniform
$v$. The Fourier weight is one there and $-1/(q-1)$ elsewhere.
Thus both conditional signed contributions have coefficient $1/q$.

**Theorem.** Suppose a finite nonempty list of tests certifies
scores at least $\delta_i\in[-1,1]$ at mixtures $\theta_i$.
Write $s_i=2\theta_i-1$ and $a_i=|s_i|$. The least possible $c$
is the maximum of the following numbers, using each test and
each pair with $s_i<0<s_j$.

1. For one test with $a_i<1$ take
   $$
     L_i=\begin{cases}
       (\delta_i-a_i)/(1-a_i)&\delta_i\ge a_i,\\
       (\delta_i-a_i)/(1+a_i)&\delta_i<a_i .
     \end{cases}
   $$
   At $a_i=1$ use $(\delta_i-1)/2$.
2. For a straddling pair take
   $$
              L_{ij}=\frac{s_j\delta_i-s_i\delta_j}{s_j-s_i}.
   $$

In particular one or two of the tests always certify the full
lower bound. If that bound is positive and $X$ is uniform invertible,
the [ordered moment and measurement](fourier-moment.md#proof-by-a-fourier-moment)
give average recovery at least $b^{2k}/(C_q q^{(n-k)^2})$ for
$0\le k\le n$, using the resulting lower bound for $b$.
No new commutation or simultaneous measurement condition is needed.

**Proof.** Write $x=c+t$, $y=c-t$. Then $|t|\le1-|c|$ and
$c+s_i t\ge\delta_i$. The $i$th constraint alone fits the interval
precisely when $c+a_i(1-|c|)\ge\delta_i$. Solving gives $c\ge L_i$.
Two constraints of opposite signs give a lower and an upper
bound on $t$, compatible precisely at $c\ge L_{ij}$. Constraints
of the same sign impose bounds in the same direction, and
$s_i=0$ gives only the one-test condition. Pairwise intersecting
real intervals have common intersection for this finite list.
Thus the displayed maximum is feasible.

Every feasible pair $x,y$ can actually be used. Store $X$ as a
basis state. For the given query use a diagonal contraction whose
entry at any invertible label $Y$ is $x$ if $v^TYu=1$, and $-y$
otherwise. This operator depends only on the query. It realizes
the same two scores for every $X$. Sharpness is for the implication
from the listed scores to $c$, without a prescribed dimension cap.

**Why the same decoder matters.** Two mixtures $1/4$ and $3/4$
with guarantees $1/2$ each force $c\ge1/2$. With separate decoders,
the constants $-1$ and $+1$ meet the two guarantees. Each has $c=0$.

## The exact threshold under independent uniform queries

Now let the test include $u=0$ and use independent uniform $u,v$.
Before the reset a constant negative answer already scores

$$
                 \delta_0=1-\frac{2(1-q^{-n})}{q}.
$$

A guarantee $\delta\ge\delta_0$ gives **exactly**
$b\ge\delta-\delta_0$ as the best universal bound.
The zero-$u$ part has score at most one, leaving a nonzero-$u$
guarantee $(\delta-q^{-n})/(1-q^{-n})$ at $\theta=1/q$.
Use the first branch of the theorem. Equality is attained with
$y=1$ and $x$ chosen to give equality, answering negatively at
zero. For any lower guarantee the constant answer rules out a
strictly positive bound. In particular the measured excess over
the constant answer is the usable parameter at the entrance to
the moment proof.

For ternary nonzero-$u$ tests the threshold is $1/3$, and above
it $b\ge(1-3^{-n})(\delta-1/3)$. The pair $x=0,y=1$ gives a counterexample to transferring the balanced
formula even at score $2/3$. The discrepancy is not confined to
weak predictors.

**Open question.** When the score barely exceeds the constant
benchmark, how much dimension is needed to attain it? The
implication proved here concerns the certified Fourier mean.
The one-copy lower bound uses that mean. The diagonal sharpness
example spends a full label and gives no matching memory bound.
