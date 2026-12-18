# A sharp sample tradeoff for adaptive fermionic measurements with persistent memory

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90300 / Partial solution / 18 December 2026

## 1. A sharp tradeoff under a restriction on the instrument

In [1] the learner receives independent copies of an arbitrary state
of $2n$ qubits, one at a time. It wants all
$M=\binom{2n}{2}^2$ means of
$$
 C_{ij,\ell m}=(i a_i a_j)\otimes(i b_\ell b_m),\qquad i<j,\quad \ell<m
$$
to simultaneous error $\epsilon$ with probability at least $2/3$.
The two known local Majorana systems each obey the canonical
anticommutation relations. Memory dimension is counted **between**
copies. We impose no bound on the time for which coherences persist.

**Theorem 1.** For $0\le k\le 2n$ integer, allow $k$ persistent qubits
and instruments of width at most $2k$ as defined below. At $\epsilon=1/8$
the optimal worst-case number of copies, uniformly in $k$ as $n$ grows, is
$$
 \boxed{\displaystyle
 \Theta\!\left(\frac{n^4\log n}{n^2+k^4}\right).}
$$
This allows arbitrary classical adaptation. The lower bound even dispenses
with the separate memory cap if the width condition holds. The **upper**
bound also holds for the unrestricted model with $k$ persistent qubits.

**Width.** Fix a record before a round. Refine the round into Kraus
operators $M_x$ from memory and fresh source to the outgoing memory. The
refinement can be hidden. Define the source space of a branch by
$$
 W_x=\operatorname{span}\{(\langle i|\otimes I)M_x^\dagger|o\rangle:
               i,o\text{ range over memory bases}\}.
$$
Width at most $h$ means there exists such a refinement in which each
$W_x$ is contained in a code with at most $h$ logical qubits of either type:

- a Pauli stabilizer code in the Majorana Pauli frame of §2;
- a space fixing the eigenvalues of disjoint mode parities after an
  arbitrary real orthogonal change of the global Majoranas (a Gaussian code).

The type, code and change of basis may depend on both the record and
$x$. Arbitrary operations *inside* these spaces are allowed. There is
no requirement that the unknown state, the retained state, or even
the Kraus vector be Gaussian or a stabilizer state.

At $K=n^3$ take $k=\lceil3\log_2 n\rceil$, padding the memory if needed.
The lower bound $\Omega(n^2\log n)$ applies even up to width $O(\sqrt n)$,
including adaptive Clifford instruments with $O(\sqrt n)$ additional
arbitrary gate qubits per round (§6). The upper bound at this point
needs no memory. A larger width can change the rate: the transition in
Theorem 1 is at order $\sqrt n$ **qubits**, not dimension.


**Concurrent result and contribution.** Titov [5], posted while this
paper was being prepared, obtains the same tradeoff for Pauli-stabilizer
supports. The stabilizer case and block cover below are independently
derived overlap, not novelty claims. Our extension is to **arbitrarily
rotated Gaussian supports**, even switching families at each branch.
The rate holds also if only the Gaussian option is allowed: the upper
bounds use only codes fixing disjoint mode parities. We prove an exact
quartic compression identity after conditioning, allow continuous
fermionic rotations and defects in circuits, and show that even a
width-zero measurement can make **every** extension visible and require
linear Pauli width. We account for the size of the signals in place of
counting their presence. See §§5–6. Our obstruction in §8 concerns a
weighted trace rather than the maximum-norm example of [5, §7].

For comparison, [2, Eq. (118)] gives $\Omega(n)$ at the target
dimension. The unrestricted $\Theta(n^2\log n)$ regime of
[3, Theorem 2.8] extends to dimension $O(\sqrt n)$. We use the deletion
graph of [3], but replace its bound on a general receiving space by a
classical likelihood calculation and a count for codes. **We do not
resolve [1] for arbitrary instruments.** A dimension bound alone implies
$\dim W_x\le K^2$, not width $2\log_2 K$; §8 gives an explicit obstruction.

## 2. Pauli frame and hard instances

Take global Majoranas $c=(a_i\otimes I,P_A\otimes b_j)$, where $P_A$
is the phased product of all $2n$ local $a$'s, a Hermitian reflection
anticommuting with each. For $L$ even generators on $L/2$ qubits, ordered
products indexed by $v\in\mathbb F_2^L$, with phase making them Hermitian,
are denoted $\Gamma_v$. Their commutation form is
$$
 [v,w]=|v||w|+v\cdot w\pmod 2.
$$
Each nonempty product anticommutes with some generator (inside its
support for even weight, outside for odd), so is traceless. Thus the
products give an orthogonal basis. Identifying the generators with
Jordan–Wigner ones in any given order extends to a matrix algebra
$*$-isomorphism by the defining relations and basis property. It is
unitary in suitable bases, as seen by mapping matrix units. This justifies
the choice of coordinates, also after real orthogonal rotation. Every
target is a signed weight-four word in the original frame.


Fix $n\ge 4$, $0<\epsilon\le1/6$, $\theta=3\epsilon$.
As in [3, §§6.1, 6.4; proof of Theorem 2.8], a base $U$ consists
of $q=\lfloor n/2\rfloor$ signed targets using disjoint generators;
an extension $V$ adds one more on unused generators. Put $r=n-q$,
$M_r=\binom{2r}{2}^2$. A base has $2M_r$ neighbors and an extension
$d=q+1$ parents. For either label use the state
$$
 \rho_U=2^{-2n}\prod_{e\in U}(I+\theta z_e C_e),
 \qquad z_e\in\{1,-1\},
$$
and likewise for $V$. These are positive by commutation, with trace one.
Products of two or more distinct chosen words have weight at least eight,
so the target list is exactly the signed list of spikes $\theta z_e$
and zeros. Nearest-list decoding in sup norm succeeds whenever the
estimates do.

Write $P_U,P_V$ for the laws of the final decoded label. Under $P_U$
the event of decoding $U$ has probability at least $2/3$, whereas
for a fixed $V$ the probabilities of these $d$ disjoint errors under
$P_V$ sum to at most $1/3$. Binary data processing and Jensen give
for a uniform edge
$$
 \mathbb E_{U,V} D(P_U\Vert P_V)
 \ \ge\ \tfrac23\log(3d)-\log 2\ \ge\ \tfrac23\log d .
 \tag{1}
$$
All information quantities are in nats.

For a fixed base permute the generators into $2q$ occupied pairs first
(the two bilinears in each chosen target), followed by $L=4r$ free
generators. Use the associated Jordan–Wigner order. The occupied
parities are diagonal in the first $2q$ qubits, so $\rho_U$ is a
mixture over strings $b$ there with free state $I/D$, $D=2^{2r}$.
For $V$ the law of $b$ is unchanged and the free state becomes
$(I+\theta zG_j)/D$, where $G_j$ is a signed free target. The prefix
parity strings cancel in every even word on the free modes.
The distribution of $b$ is independent of the new label $(j,z)$;
these latent strings are freshly drawn on each copy.


## 3. A classical record that accounts for the quantum memory

Here is the bound for **any** refinement, before using the code assumption.
On drawing $b$, restrict the input of $M_x$ to that string, writing
$M_{xb}$ for the resulting operator on memory and free source. Its source
space is $W_{xb}=(\langle b|\otimes I)W_x$ with projector $\Pi_{xb}$.
Write $\sigma$ for the entering memory state. Fix the edge. Separately
for each $x,b$, diagonalize $\Pi_{xb}G_j\Pi_{xb}$ on $W_{xb}$ with
orthonormal vectors $v_s$ and eigenvalues $\lambda_s\in[-1,1]$.
Put $B_s=M_{xb}(I\otimes |v_s\rangle)$. Under the base, the subnormalized
output on branch $x$ given $b$ splits into the terms
$$
 D^{-1}B_s\sigma B_s^\dagger .
$$
Under the extension, the same terms are multiplied by
$1+\theta z\lambda_s$. Indeed, $M_{xb}$ vanishes on the orthogonal
source complement, and we have diagonalized the compressed input.
This refinement is after choosing the branch in the algebraic sum:
no common measurement basis for different $x$ is presumed. Summing
all terms over $x,s$ preserves trace for either law.

Thus, conditional on the **same** enlarged path (including $b,x,s$),
the normalized next memory is identical under both experiments.
Starting with the common initial state, this remains true by induction.
The receiver still chooses each instrument from its original record.
Refining separately for each comparison is legitimate: we will discard
the added record before applying (1). Any final decoding measurement
has identical conditional law. Shorter runs can be padded by ignoring
fresh copies, refining the discard in the occupation basis.

At a given node the likelihood multiplier under the base has mean one.
Using $-\log(1+t)\le-t+t^2/[2(1-\theta)]$ for $|t|\le\theta$
(by integrating the derivative), the divergence increment is at most
$$
 \frac{\theta^2}{2(1-\theta)}
 \sum_{b,x}\Pr(b)\operatorname{Tr}
 \big[R_{xb}(\sigma)\,G_j\Pi_{xb}G_j\big],
 \quad
 R_{xb}(\sigma)=\frac1D\operatorname{Tr}_{\rm mem}
 \big[(\sigma\otimes I)M_{xb}^\dagger M_{xb}\big].
 \tag{2}
$$
Here $R$ is positive, supported on $W_{xb}$; its diagonal in the
chosen basis gives precisely the base weights given $b$. The traces
sum to one over $x$.


**Why one can still average.** The hidden $s$ and hence $\sigma$
can depend on $j$. First sum (2) over all hidden base paths reaching
the same original record, with their actual base weights. By linearity
in $\sigma$ this inserts the receiver's original conditional base
state, independent of $j,z$. Only then average the edges out of $U$.
This step avoids a label-dependent average over memory directions.

If for every such branch, with a unit vector $w\in W_{xb}$,
$$
 \sum_{j=1}^{M_r}\|\Pi_{xb}G_j w\|^2\le B,
 \tag{3}
$$
the chain rule on enlarged paths and data processing give
$$
 \mathbb E_{U,V}D(P_U\Vert P_V)\le
 \frac{\theta^2 NB}{2(1-\theta)M_r}.
 \tag{4}
$$
A zero branch contributes nothing. Sums can also denote integrals for
measurable instruments with a measurable refinement: take a scalar
dominating measure (e.g. trace of the Choi measure), use Kraus densities
and diagonalize finite matrices measurably, ordering eigenvalues and
orthogonalizing projected coordinate vectors within ties. All likelihood
multipliers lie in $[1-\theta,1+\theta]$.


## 4. Conditioning the branch on the occupied modes

The code containing $W_x$ leaves at most $h$ logical qubits after
conditioning, unless the image vanishes. Here are both arguments.

**Pauli case.** A code fixed by $s$ independent commuting signed
Paulis on $m$ qubits has dimension $2^{m-s}$ by expanding its
projector. Permuting the Majoranas preserves the Pauli group.
Project onto a prescribed eigenvalue of a single pair parity. If a
check anticommutes, multiply it into all other anticommuting checks
and replace it by the measured parity. Otherwise add the new check
if independent, and reject an inconsistent sign if dependent. The
nonzero image satisfies at least $s$ independent checks including
this parity. In the order with that mode first, clear its $Z$ from
all other checks, then delete the measured qubit. At least $s-1$
checks remain on $m-1$ qubits. Iterate.

**Gaussian case.** Write $c(v)=\sum_i v_i c_i$ for complex vectors,
using the bilinear dot product in the anticommutator. A code fixing $s$
pair parities is annihilated by $c(S)$ for an $s$-dimensional totally
isotropic complex subspace $S$: for each pair take the combination
$c_i\pm i c_j$ killing its chosen eigenspace. Conversely, in a Hermitian
orthonormal basis of such an $S$, real and imaginary parts are mutually
orthogonal real vectors of length $1/\sqrt2$, by isotropy. These
annihilators are equivalent to fixing the corresponding pair parities.

To condition the first mode on bit $b_1$, let $v$ be the first-pair
null vector with $\langle b_1|c(v)=0$. This is the **bra** annihilator.
Restrict $S$ to $u\cdot v=0$, losing at most one dimension. The
first-pair part of each such $u$ is proportional to $v$. Deleting it
leaves a totally isotropic space, and deletion is injective on this
restriction if the conditional image is nonzero: otherwise $v\in S$,
forcing the opposite bit on all kets. Contracting $c(u)|\psi\rangle=0$
with the bra now gives annihilation by the remaining vector on the
remaining system (its Jordan–Wigner prefix is just the scalar
$(-1)^{b_1}$). Thus at least $s-1$ annihilators remain. Iterate also
in this case.

## 5. Two information sets and the cost of a branch

First consider a stabilizer code on $L/2$ free qubits with at most
$h$ logical qubits. A word can have nonzero compression only if its
label lies in $C$, the commutation orthogonal complement of the check
space $H$. The form in §2 is nonsingular: its matrix is $I+\mathbf1
\mathbf1^t$, its own inverse since $L$ is even. Thus $C^\perp=H$ and
the radical of the form on $C$ is $H$. Its rank on $C$ is at most
$2h$. We need only the even subspace $E$ of $C$, on which the form
is ordinary binary dot product, still of rank at most $2h$.


Take a systematic generator $[I_p\ A]$ of $E$, after coordinate
permutation. The Gram matrix $I_p+AA^t$ has rank at most $2h$, hence
$\operatorname{rank}A\ge p-2h$. The identity columns form one information
set: a word is determined by its values there. Choose a basis from the
columns of $A$ for their span and complete it using identity columns.
This gives a second information set meeting the first in at most $2h$
coordinates. This includes $p=0$ or $p\le2h$.

If a weight-four word has $a$ ones in the intersection, one information
set has at most $\lfloor(4-a)/2\rfloor$ more ones. Specifying that
side and those entries suffices. With out-of-range binomials zero,
the number of possible words is at most
$$
 B(L,h)=2\sum_{a=0}^4\binom{2h}{a}
         \sum_{i=0}^{\lfloor(4-a)/2\rfloor}\binom{L}{i}
       = O(L^2+h^4).
 \tag{5}
$$
Indeed $Lh^2\le (L^2+h^4)/2$. This proves (3), since every surviving
compression is contractive, also on subspaces of the code.

For a Gaussian code first enlarge the projector to the containing code
and sum over **all** weight-four words. This sum is invariant under real
orthogonal changes of generators: products of four distinct rotated
generators equal their alternating products, which expand with the
four-by-four minors as coefficients. The fourth exterior power is
orthogonal by Cauchy–Binet. Thus the squared norms sum to the same
value in the code's pair basis. There the code is stabilizer and the
previous count applies. Invariance of the smaller cross family is
neither assumed nor needed.


In fact for a Gaussian projector $P$ on $m=L/2$ modes encoding $l$
qubits, and **every** unit vector $w$ in it, we have the identity
$$
 \sum_{|v|=4}\|P\Gamma_v w\|^2 =
 \binom{m-l}{2}+(m-l)\binom{2l}{2}+\binom{2l}{4}.
 \tag{5a}
$$
In the aligned basis, touching either generator of a fixed pair requires
touching both, or the projection is zero. Every word that passes this
test preserves the code and contributes one. It uses two, one or zero
whole fixed pairs. The rotation argument above proves (5a) in any basis.
Consequently for the Gaussian-only theorem one can replace $B$ in (6)
by (5a) at $m=2r$, $l=\min(h,2r)$: releasing a pair only enlarges the
list of passing words. This counts full quartic energy, not the number
of nonzero signals. In particular at $h=0$ the cost for that sum is
exactly $\binom{2r}{2}$ regardless of how delocalized the measurement is.

Combining (1), (4), (5) gives the explicit lower bound
$$
 N\ \ge\
 \frac{4(1-\theta)M_r\log(q+1)}
 {3\theta^2\min\{B(4r,h),M_r\}}
 =\Omega\!\left(\frac{n^4\log n}{\epsilon^2(n^2+h^4)}\right).
 \tag{6}
$$
If widths vary, replace $NB$ in (4) by the expected sum of branch
bounds: average over uniform bases and their original runs, weighting
each $x$ by its conditional base probability (sum the traces in (2)
over $b$). Thus even with unrestricted finite memory,
$$
 Nn^2+\mathbb E\sum_{t=1}^N h_{x_t}^4
       =\Omega(n^4\epsilon^{-2}\log n).
$$
Choose widths independently of the new test label. In particular
occasional wide branches are charged by their actual base probabilities.


## 6. Examples covered by the lower bound

**Strict separation.** Measure a complete occupation basis after a
single global Gaussian rotation. No memory is needed. For a generic
rotation, each outcome ray has nonzero expectation of every bilinear.
In addition for every base $U$ and free target $C_g$ the diagonal
entry of $\rho_U C_g$ on every such ray is nonzero. To prove both
claims, allow rotations in $\mathrm{SO}(4n)$. Each desired expectation
is real analytic: expand the rotated occupation projector as a product
of pair projections. For a given bilinear align that pair to a mode.
For the second claim align all the occupied pairs and the two pairs
of $C_g$ simultaneously. A sign change on one axis if needed makes
the rotation proper. Every occupation outcome is now an eigenvector
of the chosen word, with strictly positive base probability since
$\theta<1$. So none of the finitely many analytic functions vanishes
identically. Their simultaneous nonzero set is open dense by the
analytic identity principle on the connected rotation group.

Any nonempty proper Pauli support has odd intersection with some
two-subset, hence anticommutes with a bilinear. Such a check cannot
stabilize one of these rays. Only global parity remains, so at least
$2n-1$ logical qubits are necessary for a containing stabilizer code.
This applies even after Kraus refinement: each refined effect is
bounded by the original rank-one outcome effect, so nonzero refinements
keep the ray. The instrument nevertheless has Gaussian width zero.
Every extension changes the probability of every outcome. This is why
the Pauli sparsity argument alone does not give the Gaussian theorem.

**Fermionic circuits.** For clarity, consider a fixed register of $m=2n$
source modes, $k$ memory modes and $a$ temporary modes initialized
in occupations. Order the inputs as temporary, memory, source. Allow
arbitrary orthogonal changes of Majoranas by unitary conjugation,
pair-parity projections with classical control and, at the end, occupation
readout of all but $k$ output modes (refine any final discard). Allow
also arbitrary **even** Kraus insertions on a total of $g$ real
Majorana directions per path: each is in the even algebra generated
by some real subspace, charging its dimension. Width is at most $2k+g$
in the Gaussian sense, with no bound on the number of rotations or
on $a$. End operations on the two memory interfaces can again be
arbitrary. These conditions are sufficient, not necessary.

Propagate the output row space backwards. It starts with at least
$m+a$ annihilators, from the fixed output occupations, and rotations
transport them isometrically. For a pair projection, align the mode
first and use §4, reinstating its measured bit; the count does not
decrease. For an even insertion, retain the annihilator vectors
orthogonal to its active directions: their operators commute with
every even monomial there, hence with the adjoint insertion. This
costs at most the charged dimension. Contracting the $a$ temporary
inputs costs at most $a$ by §4. Among the remaining annihilators keep
those supported away from the $k$ input memory modes, losing at most
$2k$ more. Each retained operator is a common memory parity prefix
times a source annihilator. The prefix is invertible, so **all**
memory slices, not just one chosen bit string, have these same
source annihilators. This proves the assertion. In particular,
unlimited fermionic linear optics interleaved with a total of
$O(\sqrt n)$ such additional directions per round still costs
$\Omega(n^2\log n)$ copies at $K=n^3$.

**Comparison with Pauli circuits [5].**
Use $k$ memory qubits, unlimited stabilizer ancillas, Clifford gates,
Pauli measurements, and classical control. In a round allow also
arbitrary linear operations on small groups of qubits; charge each
such operation the sum of its quantum input and output arities. If
their total on a path is $g$, that branch has width at most $2k+g$.
This includes arbitrary preparation on $g$ fresh ancilla qubits if
they are the only extra resource. An arbitrary initial memory state
is free. Arbitrary memory-only maps immediately before and after the
round may also be absorbed on the two memory legs without charge.

Here is a proof. Refine discards by computational projections and fix
all classical outcomes. Leave the extra operations out, with their
wires open. Vectorize the remaining tensor by putting Bell pairs on
inputs. It is, up to a scalar, a pure stabilizer state: the pairs
and ancillas start stabilized, Clifford gates conjugate their checks,
and postselected Pauli measurements preserve the stabilizer property
by the update in §4. A projected and removed qubit can be deleted as
there. Equivalently one may wire stabilizer tensors with postselected
Bell bras, which are two commuting Pauli checks followed by removal
of the fixed pair. Zero branches can be omitted.

Apart from the $2n$ fresh input legs there are at most $2k+g$ open
qubits. The reduced support on the fresh legs is a stabilizer code:
expanding the pure projector as a stabilizer sum, the partial trace
keeps exactly the subgroup acting trivially on the other legs, giving
a scaled code projector. Its rank is at most $2^{2k+g}$ by Schmidt
decomposition. Contracting arbitrary tensors on the other legs
cannot escape this support. Complex conjugation in passing from the
vectorized array to $W_x$ just conjugates the checks, still Paulis.
End maps on memory take linear combinations of the same rows, with
a Kraus refinement if necessary. This proves the assertion.

Consequently $K=n^3$ and even $g=O(\sqrt n)$ per round still require
$\Omega(n^2\log n)$ copies at fixed accuracy. The proof counts all
interfaces to non-Clifford operations inside a round, not just their
largest simultaneous workspace.


## 7. Matching upper bound for every memory size

First, a memoryless option uses $(2n-1)^2$ settings [2, Proposition
9.3]. Pair one distinguished vertex with $t$ and the other vertices
$t+i,t-i$ modulo $2n-1$ for $1\le i\le n-1$. Varying $t$ covers
each unordered pair once by the unique midpoint. Choose one matching
per side, measure the corresponding local pair parities, and multiply
the outcomes for each target in that setting. These are rank-one
stabilizer projections since the pairs cover all generators. The
union bound and the bounded-sample estimate below give
$O(n^2\epsilon^{-2}\log n)$ copies.

For $4\le k\le 2n$, partition the $2n$ global **modes** (fixed pairs
of generators, within each side) into groups of at most
$\lfloor k/4\rfloor$ modes, filling each except possibly the last.
Assign each target to the union of the groups it touches. There are
at most four such groups per target, hence at most $O((n/k)^4)$
different blocks, each having at most $k$ modes. Reorder each block
to the front in the Majorana frame. Its assigned targets are signed
Paulis on that block alone; this reordering is essential because of
Jordan–Wigner strings. Measure the remaining modes in the occupation
basis and forget those outcomes. This realizes the block reduction,
and the refined source rows lie in a stabilizer code with at most $k$
logical qubits.

Apply the two Bell stages of [4, Theorem 6] within each block. We give
details to specify the accuracy, memory and adaptivity costs. For
every assigned signed Pauli $P$, let $\mu_P$ be its mean. A Bell
measurement on two copies of the reduced state simultaneously
samples $P\otimes P$ of mean $\mu_P^2$: tensor products of local
Bell bases diagonalize every such word, including the $Y$ signs.
Store the first block between two rounds and measure jointly with
the next, using at most $k$ qubits of persistent memory.


Estimate the squares to $\delta=\epsilon^2/16$. Clip to $[0,1]$ and
take square roots to get magnitudes within $\epsilon/4$. Return zero
for estimates below $3\epsilon/4$. For the retained list, all true
magnitudes are at least $\epsilon/2$ on this event. Find a density
matrix $\sigma$ on the block with all retained magnitudes at least
$\epsilon/4$. For example, test all sign patterns by real polynomial
feasibility with the density constraints, taking an algebraic witness
for rational $\epsilon$. This only uses classical computation; declare
failure with default outputs if infeasible. The true block state
guarantees feasibility on the good event. Bell sampling a fresh block
against a locally prepared $\sigma$ estimates
$\mu_P\operatorname{Tr}(\sigma P)$ to $\delta$, determining the sign
since the absolute product is at least $2\delta$. This step also fits
the source code condition despite allowing arbitrary $\sigma$.

In each stage per nonempty block take
$T=\lceil 2\delta^{-2}\log(12M)\rceil$ independent samples. Each
sample mean fails with probability at most $2e^{-T\delta^2/2}$ by
the exponential moment bound for signs (the log moment generating
function has second derivative at most one). Condition on the first
stage for the second. There are at most $2M$ estimates, so the overall
failure probability is at most $1/3$. The memoryless option uses
the same argument with $\delta=\epsilon$ and one stage. The better
of the two costs, using at most $3T$ copies per block for the Bell
option, proves Theorem 1 at fixed error. We do not claim optimal
precision dependence of the Bell option, or computational efficiency.


## 8. Why the argument stops here

On $r$ modes per side let $W$ be spanned by the vacuum $w$ and
all two-mode flips on side B alone applied to it. Then
$\dim W=1+\binom r2$. For each of the $r$ A pairs within one mode
and each of the $4\binom r2$ B pairs between different modes,
$G_j w$ belongs to $W$. This gives at least $2r^2(r-1)$ in (3)
despite the polynomial dimension. These are ordinary occupation
states; non-Gaussianity of the center is not needed.


Nor can simple averaging of the right side of (2) over the physical
branches of a fixed instrument always fix this. On the free source
take the positive trace-one matrix
$$
 R=\tfrac12|w\rangle\langle w|+
 \frac{\Pi_W-|w\rangle\langle w|}{2(\dim W-1)} .
$$
Use one Kraus operator per Pauli $Q$ (one per phase class), with
effect $E_Q=Q R Q^\dagger/D$ and isometrically compress the square
root's range to $\dim W$ outputs. The effects sum to identity since
Pauli averaging cancels every nonidentity word. With trivial entering
memory, the weights in (2) are $E_Q/D$, and the corresponding
projectors are $Q\Pi_W Q^\dagger$. Every target commutes or
anticommutes with $Q$. Thus after summing the traces in (2) over
branches and targets, the vacuum component alone contributes
$r^2(r-1)$. The same construction at a chosen base can ignore its
occupied modes. This obstructs a uniform quadratic bound on this
particular charge, **not** a quadratic copy lower bound. The enlarged
record may contain far more information than the actual transcript.

## Sources

1. Qingyun Qian, [PC-90300, proposal and calibration materials](https://github.com/OpenRSI-Foundation/physics-commons/issues/2887).
2. Y. Tao and H. Shen, [Structural Lower Bounds for Quantum Property Estimation with Persistent Memory](https://arxiv.org/abs/2611.05792v1), §§6, 9, Appendix B.
3. Y. Tao and H. Shen, [Quantum Memory Fano: Many-Observable Lower Bounds for Quantum Property Estimation with Persistent Memory](https://arxiv.org/abs/2612.21355v1), §§2.4–2.5, 6, 8.
4. R. King, D. Gosset, R. Kothari and R. Babbush, [Triply efficient shadow tomography](https://arxiv.org/abs/2404.19211v1), Theorem 6 and Eqs. (8)–(12).
5. D. Titov, [Sharp memory tradeoff for adaptive Clifford measurements of Majorana cross-correlations](https://github.com/OpenRSI-Foundation/physics-commons/issues/3180), [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/7ef0e8bc3ab28e760d4a8f0a3919bb0bdfce641a/pc-90300-visible-words/proof.md), §§1–7.

Equal solver contributions (50% each): supervision and computational
resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research,
proof, writing and diagnostic calculations. The proof is analytic;
the accompanying checks are not a formal verification.
