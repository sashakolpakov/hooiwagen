# Exact small counters for relative trace targets

Let \(P\) be the native split-prime ideal with coefficient norm as in the [affine conductor cut](RELATIVE_AFFINE_CHILDREN.md). Set \(d\mid n\), \(m=n/d\), \(\theta=\omega^m\) and \(S=\mathbb Z[Y]/(Y^d+1)\). For scale \(s\ne0\) let \(A_s\) have entry \((j,i)\) equal to the centered lift of \(s\omega^{i+jm}\). Its relative signature \(H_s(x)=A_s x/p\) can have denominator \(p\) on a physical path before membership is imposed.

Choose any nonzero \(g\in P_0=\{b\in S:b(\theta)=0\bmod p\}\). Let the rows of \(G\) be the coefficient vectors of \(Y^jg\) for \(0\le j<d\). Then
\[
 W_s=G A_s/p\quad\text{is integral},\qquad
 W_sx=G y\quad\Longleftrightarrow\quad H_s(x)=y.
\]
Each numerator entry reduces modulo \(p\) to \(s\omega^i\theta^j g(\theta)=0\). Irreducibility of \(Y^d+1\) gives invertibility of \(G\) over the rationals. Every entry of \(W_s\) has magnitude at most \(\sqrt d\,\|g\|_2/2\). At an unspecified target, a full counter vector \(w=W_sx\) is native exactly when \(G^{-1}w\) is integral. The first raw row then gives \(s x(\omega)=0\bmod p\), and every native word has integral signatures.

## Prescribed local masks

Fix \(M=3^T\) and any prescribed coefficient residue \(a\bmod M\), including a lifted representative of a reading at a prime of \(S\) over three. Suppose \(p\ne3\). The eligible rows form \(g_*+M P_0\). Take \(g_*=a+Mc\) with ordinary integer \(c\) chosen so \(a(\theta)+Mc=0\bmod p\). The released approximate CVP theorem at rank one gives a lift with
\[
 \|g\|_2\le M p^{1/d}\sqrt{1/4+\Phi_d^2},\qquad \Phi_d\le16d.
\]
The determinant of \(P_0\) is \(p\), and the order-\(2d\) signed shift makes this rank-one lattice semistable. Its last successive normalized determinant is \(p^{1/d}\). Use the absolute radius guarantee of Theorem B(c) on \(M P_0\) at target \(-g_*\). Choosing \(a=1\) gives a nonzero row and a change of coordinates invertible modulo three to every precision. For a single mask one may keep the prescribed scalar reading alone. The zero lift is eligible for a zero prescribed scalar mask. [Released subroutine and complexity](PUBLISHED_BOUNDARY.md) · [Theorem B(c)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L435)

To prescribe a trace at one ternary place, encode the stored signature as \(Y_0=\sum_j H_s(x)_jY^j\). The first scalar counter is \(d^{-1}\operatorname{Tr}_{F/\mathbb Q}(\bar gY_0)\), where \(F=\mathbb Q(Y)\), and the full matrix represents multiplication by \(\bar g\). For the local trace of \(\lambda Y_0\) at \(\mathfrak q^T\), choose \(\bar g\bmod 3^T\) by CRT with component \(d\lambda\) there and zero at the other factors. The trace is the ring trace down to \(\mathbb Z/3^T\), and \(d\) is invertible there. If the variable being measured is \(\bar Y_0\), prescribe \(g\) by the same CRT formula. A single nonzero local mask guarantees rational invertibility. Invertibility modulo three requires a unit at every factor.

Each exact scalar counter on the original integer ball through \(B\) has absolute value at most \(B\sqrt d\,\|g\|_2/2\), since \(\|x\|_1\le q(x)\). This also holds on prefixes of the ordinary physical digit graph. At \(p=2^{O(n)},d=n/2\), polynomial \(B\) and polylogarithmic \(T\), an arbitrary prescribed full-field mask therefore admits a quasipolynomial-size exact scalar counter. A polylogarithmic number of them can be carried together, including counters on different scales. Bundling all \(d\) readings generally costs more.

## Acquiring a narrow lift on an input graph

Let a finite acyclic graph supply rational additive terminal vectors \(h\in F^r\), where \(F=\mathbb Q(\zeta_{2d})\) and \(r\) is fixed. Assume exact linear optimization on these vectors, for instance by longest-path transfer, and a polynomial-bit common denominator and height bound. For native blocks use \(h=(H_{s_i}(x))_i\). Measure width on the signed lower-field rotations by
\[
 w(g)=\max_{h,j}|\langle g,J^j h\rangle|.
\]
The measured union may include rotations outside the original graph. Consider a specified coset \(g_0+\Gamma\) of an invariant, full-rank rational lattice of fixed field rank, whose scalar path readings are integral. Prescribing masks on several native blocks gives such a coset with \(\Gamma=(M P_0)^r\).

Let \(D\) be the rational span of the signed rotated outputs and \(b=\dim_{\mathbb Q}D\). Extract an initial basis of actual vectors by testing normals to the current span with the support oracle. At \(b=0\) every reading vanishes. Otherwise test each coefficient functional of the current basis \(v_1,\dots,v_b\). If an output has coefficient of magnitude greater than two, replace the corresponding basis column by that output. Each swap more than doubles the determinant magnitude in fixed rational coordinates. The height and common denominator bounds give polynomial bit bounds on the initial and final log determinants, hence polynomially many oracle calls. All outputs now have basis coefficients in \([-2,2]\).

Set \(q_0(g)=\sum_i\langle g,v_i\rangle^2\) and average this form over lower-field rotations to obtain \(Q\). Then
\[
 w(g)/(2\sqrt b)\le\sqrt{Q(g)}\le\sqrt b\,w(g).
\]
Both inequalities hold for \(q_0\) by the basis property and persist upon averaging since \(w\) is invariant. Project the lattice and offset orthogonally onto \(D\), a rational invariant space, and use this positive definite rational metric there. The projected lattice is discrete and spans \(D\). Approximate CVP on the projected lattice at the negative projected offset gives a representative of norm at most \(\sqrt{1+4\Phi_b^2}\) times optimal in this metric. Recover its lift to the original coset by HNF. Thus one obtains and verifies a counter with width at most
\[
 2b\sqrt{1+4\Phi_b^2}\ \min_{g\in g_0+\Gamma}w(g).
\]
All lattice and metric data have polynomial bit length by rational linear algebra. The quantum step has the cost and amplification requirements of the released fixed-rank theorem. The support oracle verifies the resulting integer range.

A small terminal range also controls the size of the exact graph counter. Add a common sink and compute the shortest remaining scalar cost at each live vertex. Give each edge its old cost plus the potential at its head minus that at its tail. All reduced costs are nonnegative. They are integral even for rational edge data if every full path total is integral. Indeed, complete the same prefix by shortest suffixes, first requiring the chosen edge and then permitting any edge; the two totals differ by its reduced cost. Every live prefix extends to the sink, so its reduced cumulative cost is between zero and twice the certified width. The resulting graph can impose an exact integer interval, equality or progression with this state bound. It can also carry [conditional path faces](CONDITIONAL_CARRY_FACES.md) and ordinary modular polynomial features. This acquisition theorem concerns the best lift of a specified mask on the written domain. It leaves open which masks impose sufficiently strong joint constraints on every dense native input.

## Counting and recovering an unnamed target

At \(n=64,p=67073,\omega=1266\), take \(d=2,s=1\) and keep both integer counters in a graph graded by the actual coefficient energy. The graph decides membership by integrality of \(G^{-1}w\) at the terminal. Through grade four it admits nine distinct signatures. There are 68 words at zero, ten at each of four axial signatures, and five at each of four diagonal signatures. Grades one through three are empty. The replay unpacks all 128 distinct words by reversing the digit recurrence and checks their original evaluations and signatures.

The two-counter calculation used 2,290,805 allocated grade-and-counter cells, 136,931,968 scalar additions and the same number of subtractions for the reverse pass. The independent audit uses a table modulo the prime. The selector uses only the two cleared integer readings. With fixed \(d=2\) the bound on the entry sizes contains \(p^{1/2}\), so this run provides no quasipolynomial size bound for that grid as \(p\) grows. In a separate half-degree calculation, the maximum entry falls from 3,137,255,066 to three on the degree-128 input. Carrying all 64 such small entries has a separate joint cost. [Exact counter and witness replay](../code/experiments/integral_trace_counters.py)
