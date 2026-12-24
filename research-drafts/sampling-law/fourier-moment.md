# How much of an inverse is forced by a single singularity bit?

Research proof excerpt (December 13, 2026). The following mathematical sections give the original model and ordered-moment theorem used by the [sampling-law draft](sampling-law.md). The preceding literature pointers and subsequent, unrelated results are omitted. No Lean certification is implied.

## The experiment and the result

Over $\mathbb F_q$, preprocess any invertible $n\times n$ matrix $M$, $n\ge1$. After preprocessing, a single pair of column vectors $u,v$ arrives. Test whether $M-uv^T$ is singular. Only one answer is required, and the stored state may be destroyed. The computation can use arbitrary changes of representation, public coins independent of the input, and a quantum state of dimension $D$. There is no prior shared entanglement. Call the minimum over inputs and queries of twice the success probability minus one the bias, and assume a guarantee $\delta>0$.

**Recovery and space theorem.** Put $X=M^{-1}$ and
$$
 b=(1-q^{-n})\,2\delta/q,\qquad
 C_q=\prod_{j\ge1}(1-q^{-j})^{-1}\sum_{j\in\mathbb Z}q^{-j^2}.
$$
For any integer $0\le k\le n$, a single copy of the stored state and its public coins admit a measurement recovering the entire $X$, on every input, with probability at least
$$
 C_q^{-1} b^{2k} q^{-(n-k)^2}.
$$
Consequently
$$
 D\ \ge\ |\operatorname{GL}_n(q)|\, C_q^{-1} b^{2k} q^{-(n-k)^2}.
$$
For binary matrices at constant bias this requires $n^2-O(n)$ qubits. More precisely, with $d=\log_q(1/b)$ we have
$$
 \log_q D\ \ge\ (n-d)_+^2-O(1)
$$
with an absolute constant. This follows by taking the integer nearest $(n-d)_+$ and using $|\operatorname{GL}_n(q)|=q^{n^2}\prod_{j=1}^n(1-q^{-j})$. Below we match this tradeoff within double-logarithmic overhead at a family of binary biases, and give a constructive implementation of recovery.

The deterministic exact answer table is equivalent to $X$. Indeed, the determinant lemma gives the predicate $v^TXu=1$ (extend a nonzero first vector of a rank-one update to a basis to see $\det(I-ab^T)=1-b^Ta$). Varying the scalar on one vector identifies any matrix entry from coordinate queries, with the all-negative response denoting zero. Thus the realizable exact tables are precisely those giving unique or absent positive nonzero scalings on coordinate pairs, whose reconstructed entries give an invertible matrix reproducing every answer. For instance, a singular candidate $X$ gives a locally bilinear profile that fails the global invertibility test. Exact quantum states for distinct tables must have orthogonal supports, since one effect separates them perfectly. These elementary facts alone give no useful noisy theorem.

## Proof by a Fourier moment

Fix the public randomness for now. Let $B_{u,v}$ be the self-adjoint contraction for the signed answer, with $+1$ denoting singular. Replace it by zero for $u=0$. Write $\rho_X$ for the memory state. For a nontrivial additive character $\psi$ of the field define
$$
 h(z)=\frac{q\,1_{z=1}-1}{q-1}
 =\mathbb E_{\lambda\ne0}\psi(\lambda(z-1)),\qquad
 F_Y=\mathbb E_{u,v}h(v^TYu) B_{u,v}
$$
for **all** matrices $Y$, using independent uniform vectors. For each invertible $X$,
$$
 \mathbb E_{\rm coins}\operatorname{Tr}(\rho_X F_X)\ge b.
$$
Indeed for $u\ne0$ the linear form in $v$ is uniform, and the average absolute value of $h$ is $2/q$. Both the state and the observables can depend on the coins.

Take $2k$ independent vector pairs and scalars as above. On expanding the power in its original order, character orthogonality over the $n^2$ entries shows
$$
 \left\|\sum_Y F_Y^{2k}\right\|
 \le q^{n^2}\Pr\left(\sum_{i=1}^{2k}\lambda_i v_i u_i^T=0\right)=:L.
$$
In fact each surviving ordered product has norm at most one, including its scalar phase. No commuting assumption enters. Absorb $\lambda_i$ in $v_i$. For uniform $U$ of size $n\times 2k$ with columns $u_i$, the probability conditional on $U$ is $q^{-n\operatorname{rank}U}$ by testing the $n$ independent rows of the other matrix against $U$.

The number of rank-$s$ matrices of that size is at most
$\prod_{j\ge1}(1-q^{-j})^{-1} q^{s(n+2k-s)}$.
Factor into two full-rank matrices through dimension $s$, dividing by the number of bases of the intermediate space. Accordingly
$$
 L\le \prod_{j\ge1}(1-q^{-j})^{-1}
 \sum_{s=0}^{\min(n,2k)}q^{(n-k)^2-(s-k)^2}
 \le C_q q^{(n-k)^2}.
$$
The positive operators $F_Y^{2k}/L$ constitute a submeasurement. By convexity on the spectral measure and then on the coins, its success is at least $b^{2k}/L$ (for $k=0$ use the identity power). Finally any measurement guessing a uniform invertible $X$ has success at most $D/|\operatorname{GL}_n(q)|$, by bounding each density matrix by the identity before summing over outcomes. This proves the theorem.

The same space conclusion requires only the preceding signed correlation averaged over uniform invertible $X$. Equivalently one may give the decoder uniform nonzero $u$ and a balanced mix of uniform $v$ on the affine hyperplane and uniform $v$ off it. In this version recovery is guaranteed on average. The prior and this balance matter when $q$ is large.


