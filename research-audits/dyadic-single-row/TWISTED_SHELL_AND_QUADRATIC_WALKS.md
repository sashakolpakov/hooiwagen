# Exact twisted traces of a physical lattice shell

Alexander Kolpakov

Write the input lattice in an ordinary integral basis as \(L=\mathbb Z^D\), with positive rational Gram \(G\), squared norm \(q(x)=x^tGx\), and a marked isometry \(J\) satisfying \(J^n=-I\) for dyadic \(n\). Given a rational cap \(B\), put \(w_i=\sqrt{B(G^{-1})_{ii}}\) and \(w=\max_iw_i\). Cauchy–Schwarz bounds the absolute \(i\)-th coefficient of every word through \(B\) by \(w_i\). Take an integer \(M>4w\). Let \(P_B\) be the diagonal projector on \(V=L/ML\) onto the reductions of all **nonzero** words of cost at most \(B\). Centering each written coefficient yields the unique candidate and computes the projector entry by exact rational arithmetic. Although centering a general residue can depend on the basis, this selected subset is \(J\)-invariant. A single exact shell or a cost interval has the same properties. For SVP a written basis vector gives an incumbent, so one can take \(\log M\) polynomial in the input bit length.

## Exact readout of a nonidentity rotation

Let \(U|x\rangle=|J^jx+u\rangle\) on \(V\), with \(j\not\equiv0\bmod 2n\). The unnormalized bit \(\operatorname{tr}(P_BU)\) and its entire contributing word, if it exists, can be computed deterministically in polynomial bit time, even for an exponentially large \(M\). No state preparation is required.

Solve \((1-J^j)x=u\bmod M\) by integer normal forms. The order of \(J^j\) is \(2b\) with \((J^j)^b=-I\), so
\[
        (1-J^j)(1+J^j+\cdots+(J^j)^{b-1})=2I .
\]
All solutions of the fixed-point congruence coincide modulo \(M/\gcd(M,2)\). If there is a solution, center it at this latter modulus and check both its original Gram cost and the original congruence modulo \(M\). Every contributing coordinate has magnitude strictly less than half the smaller modulus. Consequently the test returns either the one word and trace one, or trace zero. This covers the case \(J^j=-I\), which can have \(2^D\) fixed residues before the physical cutoff.

The same calculation applies to a word of affine translations, marked rotations and arbitrary diagonal weights with a physical cutoff at some step. Cyclically anchor the trace at that step and compose the affine maps. If their net rotation is nonidentity, the calculation gives at most one path. Compute every other diagonal weight at the **actual intermediate residue** on this path and multiply. These extra weights may depend on the written Gram and coefficients in any efficiently evaluable way. Exact bit or phase readout assumes exact weights encoded in a form supporting multiplication, such as an integral exponent of a specified root of unity. For bounded numerically specified weights it gives the product to the supplied precision. The runtime includes the gate-evaluation and precision costs. A sum of \(T\) explicitly supplied such words costs \(T\) times the per-word bound.

More generally, a supplied integral unimodular map \(A\) with nonsingular \(I-A\) has the same readout whenever \(M/\gcd(M,e)>2w\), where \(e\) is the largest Smith invariant of \(I-A\). Indeed \(e(I-A)^{-1}\) is integral. This allows a written-coordinate intervention that need not preserve the marked module. A trace with net identity and nonzero net displacement vanishes. With both identity and zero displacement the trace can contain the whole physical shell. Finding a successful displacement for one nonidentity rotation is equivalent to finding a qualifying word under the map \(x\mapsto(1-J^j)x\bmod M\). The readout proves no general bound on the cost of choosing that displacement.

## A normal form with one physical cutoff and global Fourier gates

Take an odd prime \(p>4w\) as modulus. Allow arbitrary-depth circuits, charging their written length, of finite Fourier transforms on whole registers or coordinate subregisters, invertible affine maps, and phases \(e_p(F(x))=\exp(2\pi i F(x)/p)\) for written polynomials \(F\) of degree at most two over \(\mathbb F_p\). Gram phases \(e_p(c\langle x,J^j y\rangle)\) are available for an integral Gram, or after clearing its known denominators. The cutoff continues to use the original rational Gram. In any fixed written coordinates these gates can be noncommuting and need not respect \(J\).

For a circuit \(U\), there are a scalar \(C\ne0\), a possibly empty affine space \(A\subseteq\mathbb F_p^D\), and a polynomial \(F\) of degree at most two on \(A\) with
\[
 \langle x|U|x\rangle=C\,1_A(x)e_p(F(x)),\qquad
 \operatorname{tr}(P_BU)=
  C\!\sum_{\substack{0<q(x)\le B,\ x\in L\\x\bmod p\in A}}e_p(F(x\bmod p)).
                                                        \tag{1}
\]
The normal form, including the phase of \(C\), takes deterministic polynomial time in the circuit description, \(D\) and \(\log p\). For an empty diagonal support one can set \(C=1\). The second expression exposes the exact Archimedean sum that remains.

To see this, keep the external label \(x\) and introduce variables for internal Fourier transitions. An affine equality is a delta function and can be represented by a finite Fourier sum with an auxiliary variable. Thus the diagonal, up to a known Fourier normalization, has the form
\[
 \sum_z e_p\big(z^tTz+\ell(x)^tz+q_2(x)\big)
\]
with \(T\) fixed symmetric, \(\ell\) affine and \(q_2\) quadratic. Summing over the radical of \(T\) gives zero unless \(-\ell(x)\in\mathrm{im}(2T)\). These are exactly affine equations on \(x\). On the resulting affine space a single linear solve supplies an affine choice \(z_0(x)\) satisfying \(2Tz_0(x)=-\ell(x)\). Shifting by \(z_0(x)\) leaves the explicit quadratic phase and a Gauss sum independent of \(x\). Diagonalization, or the exact algorithm for quadratic exponential sums, provides a compact exact scalar. Keeping the labels at \(b\) physical projectors instead yields one affine congruence on \(b\) copies and a quadratic-phase sum over those \(b\) physical windows. Their intersections can have correlations across copies. [Cai, Chen, Lipton and Lu, *On Tractable Exponential Sums*](https://arxiv.org/abs/1005.2632) · [Bermejo-Vega and Van den Nest, normalizer circuits](https://arxiv.org/abs/1210.3637)

When \(A\) has dimension \(k\), choose \(k\) original coordinate indices \(S\) whose restrictions constitute coordinates on \(A\). Enumerate
\[
                   \prod_{i\in S}(2\lfloor w_i\rfloor+1)         \tag{2}
\]
possible integer pivot tuples, reconstruct the other residues by linear algebra, center, and check \(q\). Each accepted word occurs once. This prices the sum in (1) as a sparse sum of exact roots of unity and returns every witness in the support. Testing whether this sum vanishes takes polynomial time in the enumeration cost and \(\log p\): the nonnegative occurrence counts for the exponents must all agree, by \(\Phi_p=1+X+\cdots+X^{p-1}\). In particular, when the number of affordable words is less than \(p\), the sum vanishes exactly for an empty intersection. The widths in (2) can be large in a poor written basis. The formula gives a quasipolynomial algorithm on the actual data whenever its product is quasipolynomial, including the cost of all candidates. Without this restriction the affine normal form alone does not evaluate the physical sum.

## How large an invariant support must be

If the **total** circuit \(U\) commutes with the marked action, its diagonal is constant on each marked orbit. Thus its affine support \(A\) in (1) is \(J\)-invariant. The following bound uses this extra symmetry. It does not apply merely because some gates were constructed from \(G\).

Consider a rank-one \(O_K\)-lattice \(L\) of ordinary dimension \(n\), and write \(g=(\det G)^{1/n}\) and \(\mu=\min_{0\ne x\in L}q(x)\). For each shortest word \(v\), the \(n\) vectors \(v,Jv,\ldots,J^{n-1}v\) are independent by irreducibility of \(X^n+1\). Each has squared cost \(\mu\), so Hadamard gives
\[
 H_v=[L:O_K v]\le(\mu/g)^{n/2}\le n^{n/2}.
\]
The last inequality is the elementary Minkowski cube bound. If \(A\) contains \(v\bmod p\), it contains the signed orbit, hence also zero by taking the midpoint of \(v,-v\) in odd characteristic. It is linear and contains the reduction of \(O_Kv\). Smith normal form therefore gives
\[
    \operatorname{codim} A\le v_p(H_v)\le
                     \frac{n\log(\mu/g)}{2\log p}.               \tag{3}
\]
In fact a codimension of \(c\) requires \(p^c\mid H_v\). At \(p\ge n^{1/2+\epsilon}\), every support carrying even one minimizer has dimension at least \(2\epsilon n/(1+2\epsilon)\). At \(p>n^{n/2}\), it is the full space. With full support the invariance also gives \(F(Jx)=F(x)\) modulo \(p\), and invariance under \(-I\) removes its linear part. Thus a single high-precision cutoff with an invariant circuit reduces to a quadratic weighting of the full physical shell whenever it retains a minimum. For the several-cutoff formula the same argument applies to each projected affine support carrying a shortest vector under simultaneous marked invariance. This does not eliminate the correlations between different cutoffs.

If one only asks for a nontrivial rotation-character sector, on a finite \(J\)-invariant set of actual physical words every nonzero orbit is free and provides one vector in each of the \(2n\) character spaces. On \(L/pL\) with odd \(p\) the same holds by the geometric sum above. Thus the sector eliminates zero exactly and leaves one label per scalar orbit in its diagonal spectrum. A stronger intermediate restriction proposed in a lattice Hamiltonian encoding is the kernel of one primitive negacyclic Fourier evaluation. In dyadic unary coefficient coordinates no nonzero word meets this equality, since its coefficient polynomial has degree below the minimal polynomial \(X^n+1\). [Schirman, Ling and Mintert, equation (21) and Appendix B, Theorem 5](https://arxiv.org/pdf/2307.12047#page=14)

## What exact modular traces and local walks can distinguish

Without an Archimedean cutoff the entire trace of modular Fourier, affine and quadratic-phase gates is one quadratic Gauss sum. This remains polynomial in the written length and \(\log M\) for composite \(M\), using the exact exponential-sum algorithm. For isometry-invariant operations there is an independent limitation. Put the primal modular registers on \(L/ML\), dual registers on their character groups, and use the canonical Fourier pairing between them. Use marked rotations, coordinate-free mixing between copies, and modular Gram phases as above. A marked isometry modulo \(M\) intertwines every such operation, using the contragredient change on dual labels. Consequently closed circuit traces and amplitudes between transported labels agree on lattices in the same marked genus at every modulus. This includes adaptive choices based only on such previous answers. At every dyadic \(Q>10\), the scalar coefficient graphs \(y=x\bmod Q\) and \(y=3x\bmod Q\) have squared minima two and ten and are in the same marked genus. The finite modular traces agree exactly, regardless of precision. In contrast a reference to a particular written coordinate, a label selected separately from the full Gram, or the physical cutoff need not be transported by any modular isometry. The path-elimination algorithm still applies to written linear/quadratic gates. The genus conclusion requires the additional intertwining hypothesis. [Explicit local isometries and Euclidean minima](TWO_MARKED_GENERA.md) · [Exact quadratic Gauss sums](https://arxiv.org/abs/1005.2632)

A different restriction applies to local moves on the physical coefficient torus of that graph. Write \(D=2n\), \(L=L_H\), \(\Lambda=M L^\#\), \(M=32Q^2\), and \(A_L=\mathbb Z^D/\Lambda\). Its ordinary unit-step Laplacian already determines \(\mu(L)\) by rounding its first positive eigenvalue after scaling by \(M^2/(4\pi^2)\). Take any \(h\) with \(2hQ\mid M\). Consider an arbitrary word in translations, all marked rotation powers, and diagonal functions of the position modulo \(h\), with the same movement and functions on both graphs. Coin matrices of a common size may also depend on that position. If the total translation Lee length is below \(2M/Q\), the normalized trace of the word is identical for every \(H\equiv1\bmod2\).

Indeed the position map is \(x\mapsto J^j x+u\) with \(\|u\|_1\) bounded by the incurred length, and its path weight is \(h\)-periodic, including the ordered product of any matrix weights. When \(j=0\), a return requires \(u\in\Lambda\). Since \(Q L^\#\) is a signed coordinate permutation of \(L\), and its minimum Lee weight is at least two, the only such displacement below the cap is zero. In that event positions are uniformly distributed modulo \(h\). When \(j\ne0\), put \(T=I-J^j\). The geometric sum gives \(2\mathbb Z^D\subset T\mathbb Z^D\), and \(\Lambda\subseteq 2h\mathbb Z^D\subseteq hT\mathbb Z^D\). A return thus exists precisely when \(u\in T\mathbb Z^D\). All returning positions reduce to \(T^{-1}u\bmod h\), and the number of them is \([T^{-1}\Lambda:\Lambda]=|\det T|\). This proof allows noncommuting kicks, all rotation powers, and every common coarse periodic position weight. It establishes an exact local trace equality. It gives no lower bound for arbitrary arithmetic implementations of large translations, fine position-dependent interventions, or global spectral estimators. [Underlying first-eigenvalue formula and ordinary return moments](TWO_MARKED_GENERA.md#a-global-finite-harmonic-observable)
