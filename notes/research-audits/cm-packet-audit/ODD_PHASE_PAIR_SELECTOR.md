# A quadratic over the residue field proposes odd-prime neighbors

The six/22 problem supplies an integral unimodular Gram matrix \(G\) and an isometric action \(J\) of \(\zeta=\zeta_{2n}\) on a lattice \(L\) of rank \(D=2n\). For each trial prime \(p=3,11\), \(R/p=k\times k\) for \(R=\mathbb Z[\zeta]\) and \(|k|=p^{n/2}\) in the degrees under consideration. Write \(V_+,V_-\) for the two-dimensional \(k\)-spaces of \(L/pL\). They pair perfectly with each other. The distinguished sublattice at the true prime is the preimage of \(W\oplus W^\perp\) for one line \(W\subset V_+\). Given this line, the prior root and short-dual algorithms recover the full first shell and successive minima. The new selector constructs candidate lines directly from a pair of LLL columns. It needs no energy bound on a lift of the modular linear combination. [Weak-word reduction and certification](ODD_WEAK_WORD_ACQUISITION.md) · [Earlier LLL control](../odd-graph-lll-control.md)

## Finite-field identity

Choose the plus factor of \(X^n+1\bmod p\) by lexicographic order of coefficient tuples in increasing powers, using residues \(0,\ldots,p-1\). Use its root \(r=X\bmod P_+\) to present \(k\), and evaluate the negative component at \(r^{-1}\). Conjugation then interchanges components. For \(s\in k^\times,\ c\in\mathbb F_p^\times\), the scalar \(t=(s,c/s)\) has \(t\bar t=c\). All expressions below use just the two component reductions of a lattice column. The coefficient Hermitian form \(H\) is computable from \(G,J\) by tabulating pairings with the \(n\) rotations.

Take \(H\) conjugate-linear in its first argument. For columns \(a,b\) put
\[
 A=H(a,a)_+,\quad B=H(a,b)_+,\quad C=H(b,a)_+,\quad D_0=H(b,b)_+ .
\]
The word \(z=a+tb\) has \(z_+=a_++s b_+\) and \(z_-=a_-+(c/s)b_-\). Its diagonal Hermitian value lies in the diagonal copy of \(k\). Its plus component is \(A+cD_0+s B+(c/s)C\). Thus the complete isotropy equation for \(s\ne0\) is
\[
 P_c(s)=B s^2+(A+cD_0)s+c C=0 .
\]
A convention linear in the first argument interchanges \(B,C\), giving \(C s^2+(A+cD_0)s+c B\). Directly recheck the pairing of the two resulting projections. If isotropic and at least one projection is nonzero, span either nonzero projection and take its opposite annihilator. Both constructions agree if both projections are nonzero. The balanced neighbor is the integral preimage by HNF. The finite-field calculation already specifies it without choosing an integral lift of \(t\).

## Frozen candidate rule

1. From the written integral Gram take the ordered columns of the exact PARI routine \(\texttt{qflllgram}(G)\). Process both primes independently. As single-column controls, record the old whole-word rule and the proposal from each nonzero component separately. The latter may succeed even if the other component is outside the proposed neighbor. Retain their union. An integral basis column is primitive at both primes.
2. Take every unordered pair of distinct columns, ordered by its column indices, and all \(c=1,\ldots,p-1\). For a nonzero polynomial \(P_c\), take every nonzero root in \(k\), counting a double root once. This includes linear polynomials and nonzero constants. For the zero polynomial, try just \(s=r^j,\ 0\le j<2n\), when \(c=1\). Skip the zero polynomial when \(c\ne1\). Keep a separate count of those omissions.
3. Compute both projections and verify isotropy. A nonzero output gives the balanced neighbor above. If both projections vanish and \(c=1,s=r^j\), form the actual integral word \(a+J^j b\). Drop an actual zero. Otherwise divide out the largest power of \(p\) in its written coordinates and retry the whole-word rule on the resulting primitive word. It yields one candidate precisely if its two projections are mutually orthogonal. Drop both-zero outputs at other phases. Signed monomials have unique exponents modulo \(2n\), because \(r\) has exact order \(2n\). This rule includes every isotropic primitive reduction of a nonzero literal signed-rotation sum that had cancelled modulo \(p\).
4. Deduplicate exact projective coordinates within each prime. Record both single-column controls, nondegenerate roots, monomial fallbacks, zero outputs, primitive cancellations, skipped zero polynomials, distinct proposals and overlaps. Distinguish membership in the planted line, when a diagnostic knows it, from acceptance by a certificate computed on the input.

The identity \(H(z,z)\equiv0\bmod pR\) for a primitive \(z\) is equivalent to membership in the balanced neighbor obtained from its first nonzero component. As a single-word prefilter it reproduces the old whole-word test. New candidates arise from the second component alone and, more importantly, from solving the pair equation.

For each prime the number of proposed lines before deduplication is at most
\[
 2D+[2(p-1)+2n]\binom D2 .
\]
This accounts for every degenerate fallback. Factoring the degree-\(n\) defining polynomial and finding roots of degree at most two over \(k\) take expected polynomial bit time using Las Vegas finite-field algorithms. No step enumerates \(k\). Rotation, HNF, exact LLL, canceling a power of \(p\) and testing intersections also have polynomial bit cost in \(n\) and the input size at these fixed primes. One can cache the \(2n\) monomials. The separate verification cost includes failed neighbors. For each neighbor, check integrality in scale \(G/p\), run one bounded fixed-rank marked-root trial, and test whether the verified squared-norm-two vectors span. Any accepted span, even at the wrong prime, certifies a full spanning ball in the original unimodular metric via \(D^{O(p^2)}\) classical enumeration. A full menu pass has quantum quasipolynomial cost; when the distinguished line is in the menu, independent passes give expected zero-error recovery. A bounded pass without an accepted span supplies no negative certificate. [Root and enumeration costs](ODD_WEAK_WORD_ACQUISITION.md#certification-on-either-branch)

## Exact coverage and an obstruction

For analysis only, pick quotient forms \(\ell_+,\ell_-\) with kernels \(W,W^\perp\). For a tested phase with nonzero pair output, the neighbor equals the distinguished one if and only if
\[
 \ell_+(a_+)+s\ell_+(b_+)=0,\qquad
 \ell_-(a_-)+(c/s)\ell_-(b_-)=0 .
\]
Indeed these are precisely the two membership conditions; one nonzero member determines its line. If all four input syndrome values are nonzero, the unique possible parameters are
\[
 s_*=-\frac{\ell_+(a_+)}{\ell_+(b_+)},\qquad
 c_*=\frac{\ell_+(a_+)\ell_-(a_-)}
           {\ell_+(b_+)\ell_-(b_-)} .
\]
Thus such a pair succeeds whenever \(c_*\in\mathbb F_p^\times\), the output is nonzero, and the polynomial is nonzero or the phase passes the stated fallback. The equations also handle zero syndrome values directly. Changing either quotient form by a nonzero scalar preserves these conditions. For the both-zero monomial exception the same membership test instead applies to the primitive integral quotient. The forms are absent from the selector.

There are local configurations where solving the quadratic strictly extends the signed rotations of a given pair. Identify \(V_-=V_+^*\), use \(H(a,b)_+=a_-(b_+)\), and choose \(\xi\in k^\times\setminus\langle r\rangle\), possible when \(|k|-1>2n\). Set
\[
 a_+=(1,0),\quad a_-=(1,0)^*,\qquad
 b_+=(0,1),\quad b_-=(-2\xi,1)^* .
\]
Then \(P_1(s)=2s-2\xi\); its root gives the line \(\langle(1,\xi)\rangle\), with opposite annihilator generated by \((-1,1/\xi)^*\). Neither individual projection of either input proposes that line. No signed rotation in this pair reaches it, since the plus projection would force \(s=\xi\). This finite-field construction establishes strict additional coverage for the pair. It supplies no frequency statement about LLL columns of the hidden lattices.

The zero polynomial can hide exponentially many choices. For fixed \(c\ne0\), take \(a_+=e_1,\ a_-=e_1^*,\ b_+=e_2,\ b_-=-e_2^*/c\). Every \(s\in k^\times\) satisfies \(P_c=0\), and the \(|k|-1\) resulting plus lines \(\langle(1,s)\rangle\) are distinct. More generally, if either pair of projections spans its plane in this degenerate case, that component alone gives \(|k|-1\) distinct lines. Thus enumerating all degenerate-phase neighbors would exceed the stated budget. The calculation also explains why the symmetries alone give no guarantee: for an antiunitary map \(S\) with \(S^2=-1\), the pair \(a,Sa\) has zero cross-pairing and equal diagonal values, hence \(P_{-1}=0\).

An independent uniformly hidden line in a fixed \(k\)-plane is hit by any predetermined list of \(b\) distinct lines with probability \(b/(|k|+1)\). The actual LLL columns depend on the Gram matrix, so this elementary count gives no upper or lower success probability for the selector. Its mathematical guarantee is the syndrome criterion above; its performance on generated hidden inputs is an empirical question. This note specifies the rule before any outcomes from the prospective panel.
