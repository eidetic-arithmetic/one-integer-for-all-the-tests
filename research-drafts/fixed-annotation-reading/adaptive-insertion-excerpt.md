# Insertion criterion and five-symbol certificate (mathematical excerpt)

Excerpted without changes to the two sections below from the mathematical note cited by the manuscript, at private source revision 82bb12bed943df635b52f4e78815b7ba4437266d. Original source blob `d6a3fe20c9490570e9f04f1f1a8569bd4e0d72c3`. The pre-existing public `adaptive.md` is preserved. The referenced checkers and mathematical manuscripts are alongside this excerpt.

## Can all orders be necessary in the limit?

There is a purely finite criterion, independent of the size of the library.
Write $L_m$ for the [template optimum](fixed-pages.tex#L81-L159).
Use the empty word at level zero. On every nonempty set S choose a
minimal cover of the lines fixing the words on $S-\{i\}$ for every i.
There is no further condition. Indeed delete redundant words level by
level. A previously uniquely reachable word stays as it lies on a line
still required by its predecessor. At the top take a minimal subcover
preserving all the scored words. Conversely **every** retained word is
now uniquely reachable. It has a private line and induction reaches
the parent of that line. Thus $L_m$ is exactly the maximum sum of
top-level cover sizes in this calculation.

Run `leancap-run python3 -B profiles.py`. [The enumerator](profiles.py#L25-L92)
branches on a word covering the first unhit line, requires a private
line, and checks the spare-page construction by solving its actual game.
The optional argument `--bound M D Q` returns the interval on the limiting
number per set. Use tiny sizes. For three binary purchases the totals
$L_m$ for m = 3 through 6 are 5, 20, 48, 96. For four binary purchases
the eleven graphs on four vertices up to relabeling give these local
upper bounds. Each graph has an edge when its pair uses 01 and 10.

| Edges on 0,1,2,3 | Largest minimal cover |
|---|---:|
| none or just 23 | 8 |
| 03 12 | 9 |
| 13 23 | 10 |
| 12 13 23 | 9 |
| 03 12 23 or 03 13 23 | 11 |
| 02 03 12 13 or 03 12 13 23 | 11 |
| five edges | 11 |
| six edges | 10 |

Consequently at (6,4) the bound of 180 above falls to **165**.
Even 11 per set is too large in the limit. The elementary Ramsey bound
$R(4,4)\le\binom63=20$ guarantees a complete or empty four-set on any
twenty vertices. Averaging improves the per-set bound to at most
$11-1/\binom{20}4$.

**Insertion criterion.** The limiting constant for depth d and alphabet
q equals $d!$ if and only if there exist finite families
$F_0,\ldots,F_d$ of words of the corresponding lengths, beginning with
the empty word, satisfying the following rule. For each word at level
$r-1$ and each insertion position choose exactly one new letter.
The resulting words comprise $F_r$. In each new word the specified
insertion position must be the **only** position whose deletion
returns any member of $F_{r-1}$. Even two deletions giving the same
parent are forbidden.

To prove necessity, equality in the limit forces $L_m=d!\binom md$
at every m. Each set of r pages with $r\le d$ then has $r!$ words,
each private on exactly one line. Indeed at r there are at most $r!$
lines by induction, and two private lines spent on one word or an
unused line would give a strict deficit propagating to every superset.
Order the pages. Color each r-set by the family of its words in that
order. There are finitely many colors at each level. Take m large enough
that successive applications of finite Ramsey give d pages homogeneous
at every level. On those pages the private lines say exactly that
deleting any coordinate other than the specified one is forbidden.
Conversely order an arbitrary ground set and put the same family $F_r$
on every r-set in order. Each line is covered exactly once and each
word owns exactly one line. This realizes the full template score for
all m. The limit follows by [Theorem 2.1](fixed-pages.tex#L101-L152).
This last implication concerns the leading constant. Exact finite
attainment also needs a way to escape after a different reply.

**Computation.** [insertions.py](insertions.py) rules out the full
constant at $(d,q)=(4,3)$ and $(5,4)$. Normalize $F_1=\{0\}$.
Up to renaming, $F_2$ is either 01,10 or 01,20. Enumerating all legal
insertions gives 5 third levels at q = 3, none extending through four.
At q = 4 there are 208 third levels, 180 admitting a fourth. To search
these cases keep the basket of legal children at each position. Select
one per basket, immediately dropping a branch if every possible letter
at some next insertion would permit a second deletion into the already
selected words. Adding words cannot repair that obstruction. None admit
a fifth level. Run `leancap-run python3 -B insertions.py`. Positive controls use all
permutations of distinct letters, inserting a fresh one at each step.

Together with the [large-library construction](fixed-pages.tex#L161-L240)
this gives the least alphabet for every order, even just to leading
order, at depths three through five. It is the depth itself. The
pattern changes at six.

## Five symbols suffice for six purchases

Let a(d) be the least alphabet for the limiting number of indispensable
tasks per d-set to be d!. The [insertion criterion](#can-all-orders-be-necessary-in-the-limit)
and the [certificate](six.py#L15-L47) give **a(6) = 5**. Four
symbols already fail at five. For five symbols, start at the empty
word. In each row visit the preceding words in lexicographic order.
For each, visit its gaps from left to right and insert the next digit.

~~~
0
31
230213
423214023142302444221424
142101444321444321444244441024041444403313230014431432410320014231404201441024000231040342104240414300214212420144100210
~~~

On the sixth row insert the least letter whose deletion is the only
way back to the preceding family. There are 274 gaps with one choice,
331 with two, 109 with three and 6 with four. Run `python3 -B six.py`.
For every child the verifier tries **all** deletions, including two
positions returning the same word. It checks that every parent with
each specified gap is reached exactly once. No optimizer is needed.

**All depths.** Given two schemes on disjoint alphabets through depths
d and e, retain the first through level d. At d+j take all shuffles
of a word of the first final family and a word of the second jth family.
Deletion in the first alphabet would leave only d−1 letters there.
Within the second subsequence there is just one legal deletion. For any
gap the preceding letters of the second alphabet specify its insertion
gap in the second subsequence. Thus a(d+e) ≤ a(d)+a(e). Repeating the
certificate and using a different fresh digit for each leftover purchase
gives a(d) ≤ d−⌊d/6⌋. Since a(d)ᵈ ≥ d!, subadditivity and Stirling give

$$\frac1e\le\lim_{d\to\infty}\frac{a(d)}d
  =\inf_{d\ge1}\frac{a(d)}d\le\frac56.$$

These statements concern the limiting density. In a finite game
the answers off each prescribed path still need safe continuations.

**Experiment.** With uniform independent choices among legal next
letters, 351 of 1,000 seeded trials first got stuck at level five,
649 at level six. For a second search stop the random construction at
four. Choose one legal fifth word for each parent and gap. For each
chosen word and each new gap require at least one sixth letter for
which *all* competing fifth words are unchosen. This joint constraint
gave the displayed certificate on trial two. Run
`leancap-run python3 -B six.py --control --find` with OR-Tools
9.15.6755 to repeat the search. Time limits and solver versions can
change which certificate is returned. A failed trial is inconclusive.

