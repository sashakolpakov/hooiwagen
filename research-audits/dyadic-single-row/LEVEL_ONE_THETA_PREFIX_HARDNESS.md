# Hard theta prefixes on even unimodular dyadic lattices

Alexander Kolpakov

There is a deterministic polynomial-time many-one reduction from Independent Set on induced triangular-grid graphs to **inequality of two theta prefixes** of free, even unimodular cyclotomic lattices of field rank four. The two inputs have the same dimension and come with their complete first shells. Equality of the prefixes is coNP-hard. With field rank six the reduction compares a single specified Fourier coefficient. On a single rank-four output it is also NP-hard to decide whether the last successive minimum is below a supplied squared-length cutoff. The first shell in all these reductions can be computed during construction.

Throughout, \(R_n=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\). The squared norm is the Gram value. For an even lattice \(M\) its modular normalization is
\[
      \theta_M(q)=\sum_{v\in M}q^{\|v\|^2/2},\qquad q=e^{2\pi i\tau}.
\]
Every output below has level one. The integer Gram matrix, the matrix of the integral isometric scalar action, the cutoff, and the listed first-shell vectors in the written basis are part of the constructed data.

## Which source words survive the cutoff

The hard-annulus reduction constructs a matrix \(M\) over \(R_n\) that is nonsingular over its fraction field and the lattice
\[
 L=M R_n^2=\{(a,b)\in R_n^2:b=Ha\bmod QR_n\},\qquad H=1\bmod 2R_n ,
\]
with the ordinary coefficient metric. Here \(Q\) is dyadic. In the *source* coordinates \(M(x,y)\), \(y\) is the tag. Denote by \(C,\lambda\) the center and scale in that reduction and set
\[
                  E=\lfloor\lambda(C+1/16)\rfloor.
\]
Both \(Q\) and \(E\) are bounded by a fixed polynomial in \(n\), and the grid reduction has polynomial size. Its complete first shell consists of the \(2n\) signed rotations of \(M(1,0)\). [Hard-annulus construction, including the rounded metric bounds](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md) · [Bringmann–Cabello–Emmerich, Lemma 3.1](https://doi.org/10.4230/LIPIcs.SoCG.2017.22)

The source proof gives the following stronger fact than emptiness of the specified annulus. On a YES instance some singly tagged word lies **at or below** \(E\). On a NO instance every word at or below \(E\) has \(y=0\). To see the lower cutoff directly, let \(F(x,y)\) be the unrounded energy and \(N_0=2^{20}(n+1)^2\), so that \(C=N_0+1/2-k\) with \(k\ge0\). For \(F\le C+2\), rounding changes \(\|M(x,y)\|^2/\lambda\) by less than \(1/128\). For \(F>C+2\) the global relative bound keeps that ratio above \(C+1\). On YES the witness has a signed monomial tag and \(F\le C+1/64\). On NO every signed monomial tag has \(F\ge C+7/8-1/128\). On **both** inputs every other nonzero tag has squared coefficient length at least two and \(F>N_0+2\ge C+3/2\). These bounds cover arbitrarily early grades as well as the upper endpoint.

Construct a companion
\[
 L'=M(R_n\oplus 2R_n)\subset L,\qquad L_{\rm ax}=M(R_n\oplus0).
\]
Every word of \(L'\) through \(E\) belongs to \(L_{\rm ax}\), since a nonzero even tag cannot be a signed monomial. The first shells of \(L,L'\) coincide. Write \(F_V(q)=\sum_{x\in V}q^{\|x\|^2}\), with the original coefficient norm. The difference \(F_L-F_{L'}\) has nonnegative integral coefficients. It has a positive coefficient at some grade \(j\le E\) precisely on YES.

## Protecting the entire prefix at level one

Do the following for \(V=L,L'\), with the same parameters. Both \(V\) contain \(2Q\mathbb Z^{2n}\). Consequently \(\mu(V^\#)\ge1/(4Q^2)\) in squared length. For \(B=(V,2G_V)\), where \(G_V\) is the original Gram, \(\mu(B^\#)=\mu(V^\#)/2\ge1/(8Q^2)\). Choose
\[
                            K=16E Q^2 .
\]
Use the scalar discriminant graph with dyadic conductor multiplier \(t=O((1+K)^2)\) and write \(N=nt\). The proof below specifies why the same sparsity argument works through the *closed* squared-length cutoff \(2E\). [Scalar discriminant graph and its Sidon shifts](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md)

In brief, \(A=B^{\perp t}\) carries the \(R_N\)-action that cycles its blocks and multiplies by \(X\) on wrapping. Let \(d\) be a common multiple of the exponents of both \(B^\#/B\), chosen as their least common multiple. It is a power of two, since the ordinary indices of \(L,L'\) in the coefficient lattice are \(Q^n,(2Q)^n\) and the metric was doubled. The scalar construction gives \(f\in R_N\) with \(1+f\bar f\in 2dR_N\). In \((A^\#)^2\) use the lattice
\[
                \Gamma_V=\{(u,w): w-fu\in A\}.
\]
It contains \(A^2\) with index \(|A^\#/A|\). Its determinant is one. For \(w=fu+a\), \(a\in A\), the squared length is even because \(\|a\|^2\) and \(2\langle fu,a\rangle\) are even and \(1+f\bar f\in2dR_N\) with \(d A^\#\subset A\). Polarization gives integrality. Each source is free with explicit basis matrix \(M_V=M\) or \(M\operatorname{diag}(1,2)\), and its dual for the doubled metric has basis \(\tfrac12(M_V^\dagger)^{-1}\) in native coordinates. Here \(\dagger\) is conjugate transpose. Thus \(A\) and \(A^\#\) are each free of rank two over \(R_N\). The map \((u,a)\mapsto(u,fu+a)\) supplies a free basis of the rank-four output. Its ordinary dimension is \(4N\).

Each nonzero dual block costs at least \(1/(8Q^2)\). A vector of squared length at most \(2E\) therefore occupies at most \(K\) blocks across both streams. In the scalar construction one chooses an odd number \(w_0>2K\) of Sidon shifts and a unit \(g\) supported on them. The graph residue streams satisfy \(u_0g\,a=\bar g\,b\), with \(u_0\) a unit. Any nonzero site of \(a\) contributes to \(w_0\) sites on the left. Each other occupied left site meets its translate in at most one place, and each occupied right site in at most two places. One contribution remains uncovered, contradicting the residue equation. A nonzero residue on the right alone is also impossible because \(f\) is a unit modulo \(d\). Hence every vector through the cutoff lies in \(A^2\), and every such vector of \(A^2\) belongs to the graph. In the power-series ring this is precisely
\[
                      \theta_{\Gamma_V}(q)
                 \equiv F_V(q)^{2t}\pmod{q^{E+1}}.                \tag{1}
\]
The doubled physical metric and the half in the modular exponent cancel in (1).

All arithmetic here is deterministic polynomial time. For a power-of-two \(2d\) the scalar construction uses its explicit dyadic formula for \(u_0\), with \(O(\log(2d))\) terms. The odd augmentation of \(g\) makes it invertible modulo \(2d\). The ordinary prime used to lay out the Sidon shifts lies between \(w_0\) and \(2w_0\). A scan in this polynomial numerical interval suffices. Computing \(d\) by Smith form, modular inverses, the two Grams and their markings requires polynomial bit length and time. In particular all explicit matrices and shells have polynomial size in the Independent Set instance.

## Prefix inequality and successive minima

Modulo \(q^{E+1}\), subtract (1) for the two targets. The factorization
\[
 F_L^{2t}-F_{L'}^{2t}
  =(F_L-F_{L'})\sum_{i=0}^{2t-1}F_L^{2t-1-i}F_{L'}^i
\]
preserves nonnegativity. The second factor has constant \(2t>0\), so the prefixes differ exactly on YES. Alternatively, the prefix of a single \(\theta_{\Gamma_L}\) determines \(F_L\) through \(E\). The coefficient of grade \(j\) in its \(2t\)-th power is \(2t[q^j]F_L\) plus an integer computed from earlier grades. This recurrence uses polynomially many operations, and disjoint-ball packing bounds coefficient bit lengths through this cutoff by \(O(N\log(E+2))\). In particular a procedure that recovers the coordinates of the supplied theta series in a conventional level-one modular basis with efficient polynomial-length expansion would compute the hard annulus.

The squared first minimum of both target lattices is \(2\mu(L)<2E\). All shortest words occupy a single one of the \(2t\) blocks, and carry a source minimum there. This lists every one of their \(4nt\) signed shortest words in polynomial time. On \(\Gamma_L\) their rational span \(W\) consists of the two streams of extended \(L_{\rm ax}\)-lines, of field rank two and ordinary dimension \(2N\). On NO every vector through squared length \(2E\) lies in \(W\). On YES put a single tagged witness in one block of each stream in turn. Each is independent of the old line in its stream, and the \(R_N\)-span of the two new words and the first shell is the entire rational space. Independent scalar rotations have the same length. It follows that
\[
              \lambda_{4N}(\Gamma_L)^2\le 2E
                  \quad\Longleftrightarrow\quad \text{YES}.
\]
The same equivalence holds for \(\lambda_{2N+1}^2\). This extends the earlier higher-successive-minimum encoding to level one while keeping the whole first shell explicit. [Source comparison with Blömer–Seifert and Liu–Feng–Pan](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)

## One Fourier coefficient at one grade

Give \(E_8=D_8^+\) two simultaneous negative four-cycles on its coordinates. The underlying permutation and the two sign changes preserve \(D_8\) and its half-integral coset. The fourth power is \(-I\). Thus \(E_8\) is a module of rank two over \(R_4=\mathbb Z[\zeta_8]\). It is free because \(R_4\) has class number one, also directly by Minkowski's ideal bound \((4/\pi)^2 (4!/4^4)\sqrt{256}<3\) and the principal ramified prime of norm two. On \(P=E_8^{\perp N/4}\), cycle the copies with that action at the wrap. This gives a free \(R_N\)-module of rank two. The coefficient of every nonnegative grade in \(\theta_P\) is positive, since \(\theta_{E_8}=1+240\sum_{j\ge1}\sigma_3(j)q^j\). [Zagier, *Elliptic modular forms and their applications*, p. 34](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.1007/978-3-540-74119-0_1/fulltext.pdf#page=34)

Set \(T=\Gamma_L\perp P\), \(T'=\Gamma_{L'}\perp P\). These are free even unimodular \(R_N\)-lattices of rank six. The nonnegative prefix difference for \(\Gamma_L,\Gamma_{L'}\), multiplied by \(\theta_P\), gives
\[
                [q^E]\theta_T>[q^E]\theta_{T'}
                     \quad\Longleftrightarrow\quad \text{YES}.
\]
On NO the two coefficients agree. The source graph is even since \(H=1\bmod 2R_n\). Its nonzero squared energies are at least two. Thus the two rank-four summands have squared minimum at least four, whereas the \(P\) summand has squared minimum two. The complete first shell in each rank-six instance consists of the known \(240\) roots in each of its \(N/4\) copies of \(E_8\). The comparison involves a later coefficient of two actual level-one forms of the same weight. It establishes NP-hardness of coefficient inequality and coNP-hardness of equality on the constructed pairs, without a complexity classification of the general counting function.

The level-one space itself has dimension \(O(N)\). Computing its basis, Hecke operators, or coefficients of a specified eigenform leaves the problem of identifying the form attached to the supplied Gram. Bruin explicitly identifies this issue for computing representation numbers. Greenberg and Voight use neighbor enumeration and class identification for orthogonal Hecke computations. Here the target-specific coordinate acquisition would suffice to solve an NP-hard problem even though the first vectors are available directly. The complexity of reading only an arbitrary input's first occupied grade remains open. [Bruin, *Computing coefficients of modular forms*, p. 19](https://pub.math.leidenuniv.nl/~bruinpj/luminy.pdf#page=19) · [Greenberg and Voight, *Lattice methods for algebraic modular forms on classical groups*](https://arxiv.org/abs/1209.2460)
