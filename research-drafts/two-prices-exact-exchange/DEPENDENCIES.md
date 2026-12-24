# Mathematical proof references

These are the relevant mathematical excerpts cited by the original draft. The first is an excerpt of the general exact-exchange proof, the second proves the joint rate theorem including the pair case, and the third provides the earlier type-count argument. The new manuscript itself proves the specialized reduction and its two-price type theorem. Section and theorem labels in the excerpts retain their original notation; they are not standalone LaTeX documents.

## Price of exact exchange

Original source: `research/what-a-work-makes-possible/exchange.tex`, revision `74dccc0eb`, lines 221-337, Git blob `41e09e15359d5b4ad6c22d0a3ee2ebc519df304c`.

```latex
\]
Allow any finite alphabet in the second problem. For pairs the sum is
one minus total variation distance. For many inputs it is the largest
probability of making all records agree under a joint coupling, by
first allocating the common submeasure and then coupling residuals.
A small value makes a support assertion fragile. It does not estimate
the frequency of a human response.

Call $V\subseteq X^m$ safe at length $m$ if every $H^{[m]}$-face
inside it belongs to $K^{[m]}$. For $2\le t\le s$ consider boxes
\[
  V_1\times\cdots\times V_t\subseteq(X^m)^t
 \quad\text{such that}\quad
  \bigcup_{j\ne i}V_j\text{ is safe for every }i .
 \tag{*}
\]
All the factors may be taken nonempty. Cover only the tuples in
\[
 D_{m,t}=\{(u_1,\ldots,u_t):\{u_j:j\ne i\}\in H^{[m]}
                                      \text{ for each }i\}.
\]
This restriction is essential when persistent cores have different
sizes. The boxes can extend outside $D_{m,t}$. Single-point boxes
qualify, since any set of fewer than $r$ words is safe. Write $B_{m,t}$ for their fractional
cover number (nonnegative weights covering each required tuple to weight at
least one, minimizing total weight). Write $L_{m,t}$ for the same
problem minimizing instead the maximum load
\[
  \max_{j,u\in X^m}\ \sum_{V:\ u\in V_j}w_V,
\]
where $j$ ranges over the $t$ slots. Put $B_{0,t}=L_{0,t}=1$.
Let $T$ be the set of sizes of persistent cores.

\begin{theorem}[Price of exact exchange]\label{thm:rates}
With natural logarithms, both rates exist and are
\[
 \begin{split}
 \lim_n n^{-1}\log p_n
   &=\max_{t\in T}\inf_{m\ge1}m^{-1}\log B_{m,t},\\
 \lim_n n^{-1}\log (1/\delta_n)
   &=\max_{t\in T}\inf_{m\ge1}m^{-1}\log L_{m,t}.
 \end{split}
\]
At length $n=m+1$, the respective prices $p_n,1/\delta_n$ lie above
or equal to the maxima of the corresponding numbers at $m$,
and below or equal to those maxima times, respectively,
\[
 (n|\mathcal P|+|X|)(1+sm\log |X|),
 \qquad n|\mathcal P|+1 .
\]
\end{theorem}

\begin{proof}
Fix a persistent core with letters $c_1,\ldots,c_t$ at one coordinate.
For each safe support take its sections $V_j$ above those letters,
omitting the chosen coordinate. They satisfy (*). Indeed any
$H^{[m]}$-face in a proper union could be lifted, one word at a time,
using just those letters. The lift remains an $H^{[n]}$-face, so
its projection must be a $K^{[m]}$-face. Conversely the union of
these labelled sections for any box (*) is safe. Every $H^{[n]}$-face
there misses a letter of the core, hence uses a proper union and
projects in the chosen coordinate into a proper subset of a $K$-core.

The labelled lift of a tuple is a minimal $H^{[n]}$ failure iff the tuple
belongs to $D_{m,t}$. Test deletion of each word. Thus the supports give
a cover of these tuples, proving the first lower bound. For the other,
split each output $y$ into the nested supports
$\{x:Q(y\mid x)\ge z\}$ with weight $dz$ for $0<z\le1$.
There are only finitely many different sets. Total incident weight
is one at every word, and containment weight on a lift is the common
mass. Restrict to the indicated sections, discard empty boxes, and
divide by the worst common mass.

For the upper bound round the fractional cover by greedy set cover.
With $N$ required points and fractional weight $B$, among $k$ remaining
points one box covers at least $k/B$. Charging its unit cost equally
to the covered points gives total at most $B\sum_{j\le N}1/j$.
Install the corresponding labelled supports for every core and
coordinate. This covers all minimal failures. To cover all words,
take the boxes for just one fixed core and coordinate. Their first
sections cover $X^m$ by the diagonal tuples. Place these sections
separately above each of the $|X|$ letters. This last step costs at
most $|X|$ times the rounded cover size.

For common mass, install weighted labelled supports from the load
problem for every core and coordinate, and add the first sections
above each letter as above. At a given word the latter cost just
one load bound. Normalize by the total load bound, and fill unused
probability separately at each word by singleton records. This
achieves the claimed overlap.

Finally concatenate boxes position by position in the slots.
Safety is preserved under Cartesian product by projection, and
each proper union in a concatenation lies inside a product of
proper unions. The sets $D_{m,t}$ multiply exactly. Product weights
therefore give submultiplicativity for both costs, including the
maximum incident load. Apply the subadditive lemma to the logarithms
and take the maximum over finitely many sizes.
\end{proof}

\paragraph{The pair case.}
If $s=2$, let $a_m$ be the fractional cover number of $X^m$ by
safe sets, counting only simulation. Then $B_{m,2}=a_m^2$ and
$L_{m,2}=a_m$. Indeed the tuple domain is full, the two factors
are independently safe, and the product of optimal fractional
packing weights proves the matching cover lower bound by finite
linear programming duality. For the load lower bound fix one word
and cover the other slot. For the upper bound split and shrink
safe sets to trim any excess at each point to equality before
taking products. The simulation rate alone is $\lim m^{-1}\log a_m$
by the same rounding argument. Thus demanding exactness doubles
that rate and costs its full exponential again in reciprocal common
mass, even though the alphabet for the latter is unrestricted.

For perspective take $K$ to allow only singletons and the empty
set, and $H$ to consist of cliques of a nonempty, noncomplete
simple graph. Safe sets are independent sets of the strong graph
```

## Joint rate region

Original source: `research/what-a-work-makes-possible/parallel.tex`, revision `74dccc0eb`, lines 19-77, Git blob `97627d2964e84c17536814bf2789e62a51f5a8a4`.

```latex
\begin{theorem}[Joint rate region]\label{thm:both}
The pairs of upper rates achievable by a single sequence of exact
instruments for alphabet size and reciprocal worst common mass are
precisely
\[
                         \overline{\bigcup_{m\ge1} E_m}.
\]
This region is convex. It is enough to choose uniformly among incident
records at each case. For $s=2$ both separate minima are simultaneously
attained in rate, without any homogeneity assumption.
\end{theorem}
\begin{proof}
Concatenating covers multiplies the two bounds separately, by the
proper-union argument of Theorem~\ref{thm:rates}. Thus all rational
time shares, adjusted for block lengths, occur as upper bounds.
Repetition with bounded remainders produces bounds for all large
lengths. The labelled section construction of that theorem, including
the extra singletons provision, multiplies both bounds by at most
$n|\mathcal P|+|X|$ at length $n=m+1$. Choosing uniformly among
incident names gives common mass at least the reciprocal of the
largest incidence. To attain a limit of upper bounds, use each
successive block size from a sufficiently late length onward that
its remainder and logarithmic overhead cost less than the desired
successive slack. This proves one inclusion and convexity.

For the converse let the alphabet have size $p$ and worst common
mass $\delta$. Threshold splitting alone might replace one record
by exponentially many. First round each probability down to a power
of two, discarding original values below $\delta/(2p)$. On any
required lift the discarded minima had total at most $\delta/2$,
so the remaining rounded common mass is at least $\delta/4$. Do
not renormalize. Split into nested sets as before, divide weights
by $\delta/4$ and truncate each weight at one. For any chosen core
and coordinate this yields a fractional cover of the tuple domain
with at most
$p(2+\lceil\log_2(2p/\delta)\rceil)$ boxes, and load at most
$4/\delta$. There is no hidden dependence on the number of histories
in this count.

For completeness, repeat independent sampling $k$ times, taking
each box with probability its weight on each repetition. The
probability of missing any particular tuple is at most $e^{-k}$.
At a specified slot and word the exponential moment at one of the
incidence count is at most $\exp((e-1)4k/\delta)$, by independence.
The probability of exceeding $12k/\delta$ is thus at most $e^{-k}$.
There are at most $|X|^{ms}+s|X|^m$ conditions per cover. Take
$k=O(1+m)$ large enough for the union bound. The number selected
is at most $k$ times the list size, and duplicates can be dropped.
For finite upper rates all overheads are polynomial, proving the
reverse inclusion on taking logarithms.

Finally with pair cores, trim a fractional safe cover of value $a_m$
to exact unit point loads as before. Sample $k$ times as above to
cover all points with load $O(k)$ and size $O(ka_m)$, using also
Markov's inequality on the total count and choosing the union-bound
failure probability below $1/2$. All ordered products of that
cover have size $O(k^2a_m^2)$ and load $O(k^2a_m)$. These give the
two lower endpoints simultaneously.
\end{proof}
```

## Global rate GR2

Original source: `research/arithmetic-to-physics/continuation-selected-renormalization/Global-rate.md`, revision `2def83233`, lines 70-83, Git blob `712dd54a047690467bec26d4d3d66dc59588c5a4`.

For the converse take independent block words $V_i$ with law $\pi$. If a code chooses a sequence of boxes $Q^M$, its log size is at least
$$
I(V^M;Q^M)\ \ge\ \sum_i I(V_i;Q_i)
\ \ge\ M I(V_J;Q_J),
$$
with $J$ a uniform independent index. The first inequality uses independence and conditioning. The second follows by revealing $J$, independent of $V_J$. The last channel satisfies the average budget, proving the lower bound after maximizing over $\pi$.

Conversely group input sequences by empirical distribution. For each type choose a minimizing channel at budget $z-\eta>2D$. Round the joint counts within each input row to integers preserving row totals and the allowed support. For fixed $k$ the total variation change is $O_k(1/M)$, so the cost fits $z$ and the information changes by $o(1)$ uniformly by continuity. Draw a box sequence uniformly from the rounded output type. For any fixed word sequence of the specified input type the probability of the required joint counts is
$$
\frac{(\prod_v n_v!)/(\prod_{v,Q} n_{vQ}!)}
     {M!/\prod_Q n_Q!}
=2^{-M I(V;Q)+O_k(\log(M+1))}.
$$
This follows by counting arrangements within rows and applying the factorial estimate $\log(n!)=n\log n-n+O(\log(n+1))$. Taking the reciprocal probability times $Mk\log 3+1$ independent draws, rounded up, leaves fewer than one uncovered sequence in expectation. A fixed cover exists. There are only polynomially many input types for fixed $k$. Unite their covers and take $M\to\infty$, then $\eta\downarrow0$. This proves the additive assertion.
