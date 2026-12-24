# Exact certificates from overlapping observations

Research note, December 24, 2026. The following two proofs are extracted from the mathematical continuation; the final section records finite exploratory tests, not a proof of the unrestricted higher-depth case.

## Two successive readings with either reply possible

The following resolves the binary overlapping-observation case for every finite graph, with any number of tolerated exceptions.

**Theorem.** Let a finite simple graph without isolated vertices
have $m>0$ edges and minimum edge cover size $\rho$. A policy names
a vertex and sees a bit. Each task allows either or both bits at
each vertex. The policy then names an incident edge. The task has
a fixed set of bad edges. Charge the task once if **any** allowed
reply produces a bad edge. If every policy loses at least $t$
tasks, some subtable of at most $(2m-\rho)t$ tasks proves this.
This is sharp for all positive integers $t$.

**Proof.** Work in an inclusion-minimal subtable. The optimum
equals $t$ and each task is lost by an optimal policy, by deleting
that task. Let $B_e$ be the tasks failing edge $e$. Then
$|B_e|\ge t$ by choosing $e$ regardless of the bit. Call an edge
exact if equality holds. Count all tasks on exact edges once, at
a cost of at most $t$ apiece.

At one vertex let $L_e,R_e$ be the subsets of $B_e$ allowing
the first and second bit. Put $c(e,f)=|L_e\cup R_f|$.
For incident edges $e,f,g$,

$$
               c(e,e)+c(g,f)\le c(e,f)+c(g,e).
$$

Indeed a task allowing one bit contributes equally to both
sides. For a task allowing both, the right side counts a failure
of $e$ twice if $e$ fails and otherwise counts the failures of
$f,g$ separately. Hence if $c(e,f)=c(g,e)=t$, then
$c(e,e)=c(g,f)=t$. In particular **every nonexact edge occurs
on at most one side of an optimal pair** at this vertex.
This uses that the bad edges do not depend on the observed bit.

Count the remaining losses at each vertex. Each nonexact
incidence contributes at most $t$ through its one usable side.
At a vertex incident with no exact edge save another $t$. If no
optimum starts here this is immediate. Otherwise take an optimal
pair. Its two edges are distinct and their two usable sides
together contribute at most $t$. If there are $a$ exact edges
and $b$ still uncovered vertices we have used at most
$(2m-a-b)t$. The exact edges and one edge per uncovered vertex
form an edge cover. This proves the bound. For attainment, take a minimum edge cover. On each selected edge put one task failing just that edge, giving zero at both endpoints. On each other edge put two such tasks, each giving zero at one end and one at the other. At a vertex, any incident selected edge is safe on symbol one. The zero symbol forces one failure at every vertex, and each task can be the sole failure by starting at its zero endpoint. Repeat each task $t$ times. This is the deterministic construction from the mathematical predecessor (reproduced here for completeness).

**A more general deletion test.** Even when $L_e,R_e$ are
arbitrary sets unrelated across the two reports, let their least
union cost be $s$ and $x=\min |L_e|$. In the bipartite graph
of pairs at cost $s$, discard any vertices, and do not charge
tasks in their sets. If the remaining originally participating
vertices number $a,b$ on the two sides, the union of all optimal
losses left to charge has size at most $ax+b(s-x)$.
On an optimal edge the endpoints together cost $s$. Once the
right endpoint has been counted or discarded, adding the left
costs at most $x$, since every right set has size at least $s-x$.
The reverse increment is at most $s-x$. Start each component at
a discarded vertex if present and at one edge otherwise, and
traverse a spanning tree. This proves the claim.

Run `python3 -B overlap_check.py`. The
[local test](overlap_check.py#L13-L45) checks 34,215 multisets
of tasks at degrees two through five, including every deletion
of a common set of options. On [8,400 sampled graphs](overlap_check.py#L48-L110)
through eight vertices the script evaluates every policy and
checks the stronger bound before completing the edge cover.

**Why two matters.** Take a star with $r\ge4$ edges, one per
option, and three reports at the center. Color three core tasks
with distinct options. For each pair of cores make a report
possible on those two tasks and on $r-2$ new private tasks,
one in each remaining color. A task fails just its own color.
At the center one task per report must be paid for, and the
three reports have no common task. Two core tasks suffice.
Every private task occurs in a minimum pair with the opposite
core. At a leaf the only edge fails at least two tasks.
Thus $3r-3>2r$ tasks are necessary at threshold two. This realizes the triangle example in the [exact-certificate predecessor excerpt](exact-certificate-excerpt.pdf), even with fixed colors.

## The exact price of three reports

In the [one-report model](exact-certificate-excerpt.pdf) let
the possible reports be $1,2,3$. Give each report up to $r$
options. They can have arbitrary failure sets. For any positive
threshold $t$ the largest minimal certificate has size

$$
              rt+\max(0,r-3)\lfloor t/2\rfloor .
$$

**Proof of the upper bound.** Restrict to a minimal certificate.
For a subset $S$ of the three reports let $c(S)$ be the minimum
cost of a union taking one option from each. In particular
$c(123)=t$. Write $c_i=c(\{i\})$, $d_i=t-c(\{1,2,3\}-\{i\})$
and $L=\sum d_i$. Then $0\le d_i\le c_i$ and $d_i+d_j\le t$
for distinct indices, by joining the lists for the two pairs.
Thus $L\le\lfloor3t/2\rfloor$.

We will enumerate optimal triples. Once an option at report $i$
has been seen, all its failed tasks have been counted. If the
options in a triple are new just on $S$, the number of new tasks
is at most $t-c(S^c)$. Indeed the tasks in all its other options
have already been counted. Every task is accounted for eventually
since it is missed by some optimum.

If $L\le t$, choose prices $d_i\le b_i\le c_i$ with sum $t$,
possible since $\sum c_i\ge t$. For each $S$ the sum of its prices
is at least $t-c(S^c)$. Thus we can charge $b_i$ just once per
option at report $i$ for a total at most $rt$.

Suppose $L>t$. Use $b_i=d_i$. These prices still cover every
increment, since $d_i+d_j>t-d_k\ge t-c_k$ for three distinct
indices. **Before** listing optimal triples, include a cheapest
pair for each pair of reports, charging their actual combined costs.
Each report uses two distinct options there. Indeed if the pairs
omitting $j$ and $k$ shared an option at $i$, their union would
serve all three and cost at most $2t-d_j-d_k-c_i<t$.
So the first six options together cost at most $3t-L$, and
the remaining options add at most $(r-2)L$. This gives
$3t+(r-3)L$ and proves the bound, also for $r=2$.
For $r=1$ the second case is impossible.

**Sharpness.** One report with $r$ disjoint options of size $t$
suffices for $r\le3$. Otherwise use $\lfloor t/2\rfloor$ identical
copies of the triangle above, merging the reports. For odd $t$
add one fresh private task per option at the first report.
Every policy pays the extra one. Each added task occurs in a
minimum because any option chosen at the first report can be
completed by the opposite core task at the other two. The same
argument works on a star, since every leaf has at least $t$
tasks failing its edge.

Run `python3 -B three_reports.py`. All 150 triangle
tables through $r=12,t=15$ attain the formula. Of 7,000 random
tables, only **five** had $L>t$.

## When the same task occurs at several stages

For deterministic reports, different children of an observation have disjoint populations, and an optimal policy can minimize separately there. Ambiguity breaks both steps. In an optimum paying for task $x$ elsewhere, a local choice losing only $x$ can be cheaper globally than a choice losing a different task. Here ambiguity can be adversarial and is charged once per task.

### Two finite tests (exploratory; no new general theorem)

Run in this folder with Python in ordinary assertion mode.

~~~sh
python3 -B tree_check.py
python3 -B tuples_check.py
~~~

* [Replace whole continuations](tree_check.py). On 693 random games,
  enumerate all 743,512 policies. Order the global optima, keeping
  each that adds a task. The 1,332 retained visits at the roots
  passed the following test. Pick **any** cut across the subsequent
  histories, even at different depths along different paths. At
  each visited history find a cheapest way to use only previously
  paid leaves, charging only the tasks outside this optimum.
  Charge the full value on a first visit. The sum always pays for
  the new tasks. Test the cheapest cut by backwards induction.
  At each repeated history test the disjoint marking events by
  integer arithmetic on all 256 marked sets. This includes the
  sharper test at the very last decision.
* [Make a task fail just one unordered set](tuples_check.py).
  Each symbol specifies positions in a block of a tuple. A
  departure from the designated order chooses a position, while
  continuing to the end selects the private task for that tuple.
  A task absent from a continuation can signal a safe choice between two
  ways to finish. Reconstruct the actual losses on every regular
  transcript. Compare with direct payment tests and expose each
  private task by a policy at the threshold. Three smaller examples
  also enumerate all 3,200 patterns of paid and unpaid positions.

| Pages | Purchases | Block sizes | Symbols including escapes | Loss threshold | Tasks before pruning | Indispensable private tasks |
|---:|---:|---|---:|---:|---:|---:|
| 4 | 2 | 2 | 33 | 23 | 166 | 24 |
| 4 | 3 | 4, 1 | 33 | 11 | 123 | 32 |
| 4 | 3 | 4, 1 | 46 | 41 | 494 | 144 |
| 5 | 3 | 9, 2 | 547 | 23 | 2,514 | 2,048 |
| 5 | 4 | 18, 4, 1 | 93 | 19 | 1,175 | 512 |

The last row also uses some groups of length one. The block sizes
count ordered completions that first leave a chosen route at that
decision. They do not count possible reports.

