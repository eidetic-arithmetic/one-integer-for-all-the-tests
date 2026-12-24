# How many failed tasks prove that reading cannot work?

## When reading changes the experiment

Fix a public history h (including paid pages, learned operations and
available probes), remaining integer budget B and possible worlds C.
A world includes any hidden data needed to keep answers consistent.
An action a costs a positive integer and admits reports r on domains
D(h,a,r), covering the worlds. Domains may overlap. After a report
the public state becomes har and possible worlds become C ∩ D.
Encode persistent noise in the world, or allow fresh adversarial replies
by giving every permitted reply at each history. Let S(h) be the worlds
where stopping now suffices. This means the reader will see the actual
task and can ignore irrelevant pages. For a common decision give each
terminal choice its own success set instead. Include at least one stop.
Finite menus and report alphabets suffice throughout.

**Failure calculus.** For each terminal option list all singletons outside
its success set. For each affordable action pool the minimal failures
of its children at budget B minus its cost, using only worlds in the
corresponding report domain. For the parent form all unions taking
one entry from *each* menu, including the terminal ones. Delete supersets.
An empty menu makes the product empty.

These are exactly the inclusion-minimal losing classes. An action fails
when some possible report leaves a losing class, so its bad classes are
the upward closure of the pooled list. Every first choice must fail.
Intersection of upward closures takes unions of generators. Induct on B.
This proves finite witnessing even with infinitely many worlds, since
each union takes finitely many finite sets. With infinitely many moves
it can fail already at cost one if move i works everywhere except at i
on the positive integers. Every finite test passes.

If one pre-reading observation is allowed, it repairs the game precisely
when no report domain contains a whole minimal failure. This includes
set-valued noisy reports. It assumes the observation only restricts C.
The calculus itself also handles non-splitting purchases. For example
each of two tasks needs its own price-three page. A price-one primer
unlocks a price-one diagnostic of the task. The optimal price is five.
Without the diagnostic both pages cost six. Any branch using the
diagnostic must also buy its own page, proving optimality. Dropping
non-splitting actions would lose the optimum.

## A sharp two-page theorem

Here is a quantitative difference between learning from pages and
choosing them in advance. Fix a finite simple graph G without isolated
vertices and with at least one edge. Read any vertex, see one of q
symbols, then read a neighbor. Only the resulting unordered pair
matters for success on a task. Each task has its own arbitrary family
of good edges. The first report can depend on task and vertex. Allow
adversarial sets of possible symbols, always nonempty. A task seen by
the reader at the end need not be identifiable by the selector.

Write m for the number of edges. Let ρ(R) be the fewest edges whose
endpoints cover R. **The largest possible size of a minimal losing class**
over all such libraries and reports is

| Alphabet | Maximum |
|---|---:|
| one | m |
| two | 2m − ρ(all vertices) |
| at least three | 2m − ρ(vertices of degree one) |

Thus with four fully compatible pages the numbers are 6, 10 and 12.
More informative pages can make impossibility *harder to witness*.
There is no conflict with monotonicity of achievable performance.

**Upper bound.** For each first vertex i call a report bad when every
incident edge fails on some task allowing that report. Each i has a bad
report. Call i active if removing some single task makes i a winning
first choice. In a minimal losing class every task repairs some active i.
For each active i select one bad report and take one failing task per
incident edge in that report. These slots must collectively contain every
task, since any task omitted at i cannot repair i.

Start with two slots per edge. Each edge touching an inactive vertex saves
at least one slot. At an active binary vertex the *other* report either
admits a safe edge e, or is itself bad. In the first case every failure
of e allows the selected report. In the second case remove a task that
repairs i. In the other report some edge e now works, so only the removed
task could fail e there. If that task cannot give the selected report,
its removal would leave the selected report bad. Thus again every failure
of e allows the selected report. At a leaf the same conclusion holds
for any alphabet when i is active, since removing one task must remove
every failure of its sole edge.

For each such e with both endpoints active use the other endpoint's
witness for both slots. If both endpoints nominate e, any failure works.
The distinct saving edges cover the required vertices. This proves
the bounds. With one symbol there is only one slot per unordered edge.

**Attainment.** Take a minimum covering edge set for the required vertices.
For each selected edge install one task failing only that
edge, reporting zero at both endpoints. On each remaining edge install
two tasks failing only that edge, one reporting zero at each end and
a nonzero symbol at the opposite end. Assign reports away from the edge
arbitrarily. At a vertex incident to a selected edge, every nonzero
report admits that edge. At any uncovered vertex the degree is at least
two and q ≥ 3. Distribute incoming nonzero reports over two symbols so
neither blocks all edges. Zero blocks every vertex. Removing any task
frees its edge at a zero endpoint, making that first vertex successful.
For q = 1 just take one failure per edge.

## Beyond two pages

For a pure family of allowed d-page sets (all size d), take any ordering
of the purchased set, with success depending only on that set and task.
A general upper bound sums the corresponding bounds on links over
possible first vertices. A link deletes the first vertex from all sets
containing it. Indeed choose a bad report for each first vertex and
a minimal losing subclass there. Their union still defeats every first
move. Iterate down to the sharp two-page theorem. On n unrestricted
pages with binary reports this gives

$$
(n)_{d-2}\big[s(s-1)-\lceil s/2\rceil\big],\quad s=n-d+2,
$$

where the prefactor is a falling factorial. For d=n the actual maximum is one. For 2 ≤ d < n the displayed
bound is sharp with history-dependent replies, as proved below.

Run `python3 -B adaptive.py`. It checks 6,400 world-subset and budget
decisions against direct policy recursion, the primer example and 1,628
sharp constructions (every labeled graph without isolates on two through
five vertices for q = 2,3). Enumeration checks the constructions. The
upper bound is the argument above.

## A sharp bound at every depth with changing questions

Assume the report on a purchased page may depend on the public history.
The success criterion still depends only on the final unordered set.
Suppose every allowed (d−1)-prefix has at least two distinct completions,
where allowed means extendible. For q ≥ 2 the upper bound obtained by
summing the sharp two-page answers over all ordered (d−2)-prefixes
is **exact**. In particular on all d-subsets with d < n the binary
answer is the displayed formula above. With at least three symbols
it is the falling factorial (n)ⱼ at j=d. With no feedback the answer
is just the number of allowed sets by one failure per set.

**Construction.** For every ordered prefix P of length d−2 install a
separate copy of the extremal link example. A task fails only on P
together with its unique failed pair, ignoring order. Through the
first d−2 purchases reply zero while the purchased sequence agrees
with the task prefix, one on the first discrepancy. If no discrepancy
occurs, use the link example for the penultimate purchase.

Here is why even one mismatch bit suffices. After the first discrepancy
there are at least two purchases left. Choose any legal next page.
There are still two distinct possible final sets by the completion
hypothesis (extend to length d−1 first). Fix two in public order.
The report on this next page tells whether the first is the task's
unique failed set. If so take the second, otherwise take the first.
Ignore later answers. This defines a legal report table by specifying
the same rule for every such history and arbitrary unused entries.

Against any policy, follow its all-zero prefix. All tasks of that
prefix survive and its link is losing. Conversely, after deleting a
task, choose its prefix. Every discrepancy branch wins by the preceding
rule and the zero branch wins by minimality of the corresponding link.
This proves sharpness, even with deterministic answers. The multiplicity
of orders alone would not prove it. One needs a safe continuation
on **every** branch off the chosen order.

Run `python3 -B depth.py`. Full policy search rejects each whole game
and accepts every single deletion for (n,d) = (4,3), (5,3), (5,4),
(6,4) with two and three symbols. At (6,4) the sizes are 300 and 360,
compared with 15 without feedback.

## What a fixed annotation cannot do

Suppose instead each task fixes one q-valued symbol per page independently
of history. For m allowed sets the size of any minimal losing class is at most

$$m\,[q^d-(q-1)^d].$$

For each task take a policy winning on all the other tasks. Its failure
indicator on the class is precisely that task's coordinate vector.
For each final set E sum the indicators of policy paths ending in E,
then multiply by the indicator that E fails. Before multiplication
each path tests at most d−1 of the d coordinates on E since the last
answer cannot affect success. On one coordinate use the basis consisting
of one and q−1 singleton indicators. Tensor products missing at least
one nonconstant factor (that is, with a constant factor somewhere)
span all these paths. There are the displayed number per set.
Restriction to actual tasks and multiplication by the fixed failure
indicator cannot increase dimension. Summing the spaces over E proves
the bound. For binary (6,4) this gives 225, strictly below 300.
For fixed q the gap grows at least factorially divided by an exponential
on complete families with n=d+1, by the preceding exact formula.

Thus a static annotation and a page that teaches the reader which
question to ask are provably different experiments, even when each
purchase returns one bit and the same page sets count as solutions.
The sharp fixed-annotation value above two pages remains open here.

## A sharper bound from the unread answer

Fix one adversary against every policy in a losing class. At each
reachable history, for every possible nonfinal purchase choose an answer
that leaves a losing class. This exists by backward induction. Do not
answer the last purchase. For each task x run its deletion-winning
policy against this adversary, extending that policy arbitrarily on
histories impossible after deletion. At its final set E there must
be a consistent failing task, and only x can be such a task. Thus x
has a private line in the q-ary cube on E. Fixing all coordinates except
the last purchased one singles out x among the failures of E assigned
to E. In particular all their words are distinct.

For q ≥ 2 let H be the missing words for E. Each assigned word has
q−1 neighbors in H on its private line. A missing word can serve at
most one assigned word in each direction, since that line must contain
only one assigned word. Counting incidences bounds the number assigned by

$$\left\lfloor\frac{d q^d}{d+q-1}\right\rfloor.$$

For binary reports H is a dominating set of the d-cube. In dimension
four its size is at least four by the radius-one ball count, attained
locally by 0000, 0001, 1110, 1111. Thus at (6,4) the earlier bound 225
improves to **180**. This does not assert simultaneous attainment across
the 15 final sets. In any dimension the local binary bound is exactly
two to the d minus the minimum dominating set size, since a neighbor
in the complement gives a private line. One global adversary must
still realize the requisite orders, a constraint the local count omits.

For nonbinary alphabets take the smaller of the dimension and incidence
bounds. For example at d=2 the dimension bound is 2q−1. The private-line
argument is about the actual failing transcripts, so it also applies
when fixed page readings are adversarial sets **with arbitrary combinations
of permitted symbols allowed**. Choose an allowed word for each assigned
task agreeing with the adversary's path, including any permitted last
symbol. A competing word on the private line would reproduce that path.
