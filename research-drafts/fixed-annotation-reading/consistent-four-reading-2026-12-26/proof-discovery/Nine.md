# Exact loss on three parts of size three

**Theorem.** In the [four-page template convention](../ops/repo-map-2026-12/reusable-mathematics/continuations/four.md#a-choice-available-in-the-middle)
take the complete tripartite pair graph with three parts of size three.
Choose a legal mask separately on every triple and reuse it everywhere.
Optimize the final cover independently on each four-set. The minimum
total loss from 11 is **15**, so the maximum total score is **1371**
over the 126 four-sets.

The [seven-page inequalities](README.md#a-sharp-seven-page-obstruction-without-homogeneous-masks)
give at least seven. They cannot by themselves improve it. Number pages
0 through 8 in part order. Put one unit on each of

    0167  0258  0348  1248  1358  2367  4567

and zero elsewhere. [Check all 27 restrictions](nine.py#L60). These
numbers pass, and the theorem shows why local loss counts cannot be
substituted for choices of actual masks.

Number each part from 0 to 2. Take AAA = 22, BBB = CCC = 1 and ABC = 60.
On two-color triples choose 22 for A₀A₁B, A₀A₂C and A₁A₂C and 105
elsewhere. The six AAAB and AAAC sets and the nine A₀A₁BB, A₀A₂CC,
A₁A₂CC sets each lose one. All other sets score 11. [The direct
check](nine.py#L39) uses the [shared tables](overlap.py#L11).

Run `leancap-run python3 -B proof-discovery/nine.py` from the repository
root with a C++17 compiler. [The driver](nine.py) generates all local
tables by the cover recursion and passes them with [integer weights](nine-prices.txt)
to [the checker](nine.cpp). The weights can be arbitrary. They only
move costs between restrictions, and all lower bounds are checked.
No optimization solver is needed.

Independently, [cube_check.py](cube_check.py#L13) treats every binary
line as an edge on the words of the cube. A minimal vertex cover is
the complement of a maximal independent set. The second enumeration
agrees on all 2,784 labelled rows of the fifteen color types. This
checks the local inputs to the calculation. The subsequent reductions
and arithmetic are part of the proof.

## Count a line twice

Write D for total loss. A slice AB|c keeps A, B and one page c of C.
There are nine slices over the three choices of singleton part. A line
through A fixes b,c and varies a. In the order A,B,C write xᵢ for
the two-color mask on the A pair omitting i together with b, and uᵢ
for its analogue with c. Write tᵢ for the mask on i,b,c. Always put
the repeated pair first in a two-color mask. The possible masks are
(1,22), (22,24,103,105), (22,60,90,102,104) for one, two, three colors.
Arrays of length three are stored with the first digit least significant.

Let d(w,x) denote the AAAb loss with AAA mask w and column x.
Let L(x,u,t) be the sum of three AAbc losses on this line. On AB|c
charge each of the three A lines and three B lines

    100 [d(w,x) + d(w,u) + 3 L(x,u,t)] + H(x,u,t).

Add 200 times the sum of the nine AABB losses. Call this slice total Q.
The line also occurs on the slice AC|b, interchanging x,u and swapping
the last two colors of t. The two H terms cancel. In the nine-slice sum
each (3,1) occurs six times, each (2,2) three times, and each (2,1,1)
twice. Thus ∑Q = 600D.

For the exact cancellation, label parts so that A and B have the same
monochromatic mask w and C has v. Use indices 0 and 1 for 1 and 22.
When w differs from v the roles of a line are 0 for A in AB|c, 1 for
A in AC|b, 2 for C in CA|b, and likewise after interchanging A and B.
Reversing the external pages swaps roles 0,1 and fixes 2. When w=v
only role 0 is used and fixed. In [prices](nine.cpp#L111), H is the
potential of the ordered line minus that of its reverse, plus a
supplement. The latter changes sign on reversal by construction.
The checker verifies cancellation for every role and line.
The potential and supplement are invariant under permuting the three
pages in the line. They use sorted lists of the mask indices, and
sums over all three choices of omitted page. The price file has four
blocks in the order below. Each contains 80 weights per role, then
a count and that many index-value pairs for the supplement.

The weights came from asking for a large common lower bound on slices
after moving charges between their shared lines. Their provenance
is immaterial to the inequality. The surviving pairs still have to be
joined. Taking independent minima throughout would not suffice.

## Retain what the other two slices already know

Fix the two directed matrices X and Y on A,B. Their columns are the
x above, one for each external page in the other part. Let m(X,Y)
be the least Q over extensions to one singleton. Every slice AB|c
has those same matrices. The three pair states therefore satisfy

    m(AB) + m(CA) + m(CB) ≤ 200D.

For a contradiction suppose D ≤ 14. Verify the following floors a for
AB and b for CA,CB. Then AB needs only states with m ≤ 2800−2b
and CA,CB only states with m ≤ 2800−a−b.

| wwv | a | b | AB states | CA states | Triples with sum ≤ 2800 |
|---|---:|---:|---:|---:|---:|
| 000 | 918 | 918 | 15 | 15 | 1,476 |
| 001 | 798 | 800 | 3,165 | 693 | 4,766,914 |
| 110 | 953 | 961 | 0 | 0 | 0 |
| 111 | 943 | 943 | 0 | 0 | 0 |

[states](nine.cpp#L211) enumerates each side up to its cutoff **or**
one less than the claimed floor, whichever is higher. Thus a false
floor would be detected even if the two cutoffs already excluded all
states. Enumerate the 3 × 3 array of rainbow masks up to independent
row and column permutations by sorting columns and taking the least
such list over all row permutations. On either side fix u. The three
line charges then depend separately on the three x columns. Begin
with their individual minima and enumerate all combinations of
nonnegative excesses that can fit after paying the opposite side's
minimum. The remaining AABB losses are nonnegative. For a fixed
matrix on one side keep the cheapest u, since AABB does not use it.
Combine the two sides, add the actual AABB costs and retain the
minimum per pair state under the two part permutations.

## Align the pairs and reconcile the rainbow masks

Choose the AB, CA and CB states. At each part, one permutation
identifies the labels used on its two incident pairs, so all 6³
alignments suffice. Pay the actual (3,1) and (2,2) losses. What
remains is the sum of L on 27 lines of the 3 × 3 × 3 rainbow array.

First [minimize each line](nine.cpp#L255) with a common extra charge
per rainbow entry. In the order that puts the line's part first the
charges on the five masks are 0, −2, 1, 1, 0. For each cell their
sum over its three lines is zero by permutation of bit positions.
Try the seven integer multiples in the checker with L scaled by 60.
Every such sum of separate minima is a lower bound. Reject alignments
exceeding the remaining budget, and remove exact duplicates within
each triple of pair states.

Finally [redistribute](nine.cpp#L276) the unmodified line costs scaled
by 30000. At a given cell, fix each of its five masks in turn. Compute
the conditional minimum of each incident line over its other two
entries. Split the sum of the three minima into three equal integer
shares, giving the remainder to the last line. On each incident line,
add its share minus its former conditional minimum to every row with
this cell value. Each complete assignment keeps the same total.
The new conditional minima are exactly the shares. Hence the sum of
unconditional line minima remains a lower bound and exceeding the
budget is decisive. Every updated entry stays nonnegative and extends
to a full array, whose cost is at most 81 × 5 × 30000. The checker
fails if three passes leave even one unresolved array of matrices.

The 000 case rejects all 1,022 surviving alignments on pass one.
For 001 the three passes reject 2,467,342, 133 and 6. This proves
D ≥ 15. The finite result also applies to uniformly sampled triples
of pages from each of three larger parts. It does not determine the
unrestricted density or the finite-library task extremum M₉.
