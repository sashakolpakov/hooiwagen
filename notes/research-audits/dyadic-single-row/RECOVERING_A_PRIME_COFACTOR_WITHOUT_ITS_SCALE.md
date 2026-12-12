# Recovering a prime cofactor without its scale

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), let \(F=K^+\) have degree \(d=n/2\), and write \(R=O_K\). A unary input is a fractional ideal \(I\) with a totally positive Hermitian weight \(\alpha\in F\). A reference shape is a written totally positive \(\Phi\in F\). The algorithm below recovers a generator of a subideal of unknown prime index from its relative archimedean shape, in deterministic polynomial time in the original bit sizes. The numerical index may exceed every quasipolynomial in \(n\). An application gives both exact first shells of a bare nonprincipal split prime at polynomially growing normalized minima.

Earlier deterministic recovery used one nearest-plane target per possible index. The complete quantum radius-\(5/2\) unary list in the changed metric \(\alpha/\Phi\) also recovers a nearly flat generator whenever its index to the power \(1/d\) fits that radius. The classical search here uses a whole real line in one reduction. It also applies beyond that radius. [Earlier cofactor search](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md) · [Unary radius theorem](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md) · [Earlier thin affine lattice search](RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES.md)

## A polynomial-bit search on the real line

Put \(\mathfrak i=N_{K/F}I\), \(J=(\alpha/\Phi)\mathfrak i\), \(s=(N_F J)^{1/d}\). Write \(\|v\|^2=d^{-1}\operatorname{Tr}_F(v^2)\) and \(m(v)=d^{-1}\operatorname{Tr}_F(v)\). Every nonzero \(v\in J\) has \(\|v\|\ge s\) by ideal containment and AM–GM. For \(g\in I\setminus\{0\}\) set
\[
 D=(g)/I,\qquad M=N_K D,\qquad u=(\alpha/\Phi)g\bar g\in J.
\]
The geometric mean \(t\) of the conjugates of \(u\) equals \(sM^{1/d}\). Compute \(\mathfrak i=(I\bar I)\cap F\) by HNF. One has \(\mathfrak i R=I\bar I\) and \(N_F\mathfrak i=N_K I\), also for fractional ideals and ramified places.

Supply a written binary upper bound \(M_*\ge1\). Take the least power of two \(C\ge M_*^{1/d}\) with \(C\ge1\) and put \(\eta=2^{-3d-14}C^{-2}\). Suppose \(M\le M_*\), no integer \(k>1\) satisfies \(k^d\mid M\), and
\[
               |\sigma u/t-1|\le\eta \quad(\sigma:F\hookrightarrow\mathbb R).                  \tag{1}
\]
No value of \(M,t\) or \(g\) is supplied. Construct a rational \(s'\in[s,2s]\) by comparison of rational powers. Run rational \(3/4\)-LLL on \(J\) with squared norm
\[
                   m(v)^2+\eta^{-2}\|v-m(v)\|^2 .
\]
Keep the prefix through the last Gram–Schmidt length at most \(3Cs'\). It contains \(u\) in its integer span. Indeed (1) bounds its standard deviation by \(\eta t\) and its mean by \((1+\eta)t\), giving weighted norm less than \(3Cs\). A vector using a later basis element has larger weighted norm by its last nonzero coefficient.

Every prefix basis vector has weighted norm at most \(U=6\,2^d Cs\) by the LLL inequalities. Its ordinary norm is at most \(U\) and its distance from the real constant line at most \(\eta U\). Two independent prefix vectors would span area at most \(3\eta U^2<s^2/2\), by expanding their wedge into parallel and perpendicular parts. Their plane lattice has minimum at least \(s\), hence area at least \(\sqrt3 s^2/2\) by planar reduction. The prefix has rank at most one, on every input.

Orient a nonempty prefix generator to positive trace and put \(h=(\Phi/\alpha)v\) for this generator \(v\). Under (1), \(u=kv\) for a positive integer \(k\). The ideal \((h)/\mathfrak i\) is integral, and \(k^d\mid M\). Thus \(k=1\), giving \(h=g\bar g\) exactly and \(M=N_F((h)/\mathfrak i)\). All comparisons and Gram entries in the reduction have polynomial written height, including when \(s\) is very small. A size bound written in binary contributes its logarithm to the cost.

For the prime-index implementation test positivity, ideal integrality, the requested size bound and primality of the computed \(M\). For an odd rational prime \(M\), \(H=(h)/\mathfrak i\) is a single degree-one \(F\)-prime of that norm. An integral \(D\) with \(N_{K/F}D=H\) must be one of the two primes above it if it splits. There is no such \(D\) at an inert prime. Since \(K=F(i)\), at odd primes the order \(O_F[i]\) is maximal locally by its discriminant. For \(M\equiv1\pmod4\), compute a square root \(r\) of the fixed integer \(-1\bmod M\) by Schoof's deterministic polynomial-bit algorithm and form \(HR+(i\pm r)\). For \(M\equiv3\pmod4\) there is no split. At two use the unique ramified prime. The case \(M=1\) uses \(D=R\). On each trial apply prescribed generation to \(ID,h\), using integral data. If a positive integer \(a\) satisfies \(aID\subset R\), solve there with norm target \(a^2h\) and divide the solution by \(a\). Require \((g)=ID\) and \(g\bar g=h\). Test (1) on the resulting element using positive powers and the exact norm. Roots of unity give all associates with the same norm on each successful ideal. Failed trials have the same polynomial time bound. [Schoof, §4](https://doi.org/10.1090/S0025-5718-1985-0777280-6) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

For a homogeneous input this recovers the actual isometry \(I=gD^{-1}\) with weight \(\alpha g\bar g\) on \(D^{-1}\). At a prime cofactor of size \(n^{cn}\), even the best positive invariant change of metric leaves the normalized squared length of this particular \(g\) at least \(M^{1/d}=n^{2c}\) by AM–GM. This observation concerns acquiring a chart. The shortest word of the inverse cofactor with its transported metric can still require a separate solver.

## Exact real-lattice check

In degree eight take \(t=\zeta_{16}+\zeta_{16}^{-1}\), \(\Phi=\alpha=1\) and \(M_*=2^{192}\). The fixture is \(m=23384026294364308788438003348122572490006066877914\), \(M=21\cdot2^{128}+1\), \(p=(m^8+1)/M\) and \(a=-m\bmod p\). Here \(p\) is an 1180-bit prime, checked with PARI's primality proof, and \(5\) is a Proth witness for the 133-bit prime \(M\).

The recovery received \(p,a,M_*\) in the fixed field. It formed the kernel of evaluation at \(a+a^{-1}\bmod p\) on \(1,t,t^2,t^3\). The normalized traces of \(1,t,\ldots,t^6\) are \(1,0,2,0,6,0,20\), so the weighted trace Gram is integral. Exact Gram LLL gave a prefix of rank one. Its positive vector was \((m^2+1)+mt\). Taking its field norm by the multiplication determinant and dividing by \(p\) gave \(7145929705339707732730866756067132440577=M\). The fixture values \(m,M\) were used only to generate the input and check the answer. This computation exercised the real-lattice recovery through the cofactor norm. The split-prime allocation, prescribed-generator algorithm and following first-shell theorem are justified separately.

## Two complete first shells from a binary-large cofactor

The following family has an input-only deterministic polynomial-time search. Its input is \(n,p,a\) for a split prime \(P=(p,\zeta-a)\), and the metric is squared coefficient length \(q_0\). The second query is the fixed affine pole \(z\in R\) with \(\pi z-1\in P\), where \(\pi=1-\zeta\). Put \(L=\log_2(n/2)\),
\[
 T=\prod_{j=0}^{L-1}|16+\zeta^{2^j}|^2,\qquad \Phi=\pi\bar\pi T,\qquad N_0=257^L .
\]
The absolute square notation denotes the algebraic product with its conjugate. Apply the preceding search to \(I=P,\alpha=1,M_*=2^d\) and this \(\Phi\). For each recovered odd prime cofactor \(D\) of norm \(M\ne p\) use \(g\) returned by the norm equation. Put \(b=m(g\bar g/\Phi)\) and \(S=bN_0\). Require all conjugates of \((g\bar g)/(b\Phi)\) to lie in \([999/1000,1001/1000]\), and \(n/(4S)\le10^{-4}\). Finally put \(E_*=(21/10)(257/225)^L\) and require
\[
                  \lceil4E_*\rceil\lceil\log_2 M\rceil<n .                             \tag{2}
\]
These are exact tests on written integers, rationals or signs of real algebraic elements. The algorithm can report that no certificate was found if no trial passes.

Write \(c=0\) for the homogeneous query and \(c=1/\pi\) for the affine query. Every native word has the form \(z=c+(g/\pi)y\), with \(y\in D^{-1}\). For the homogeneous query it also satisfies \(y\in\pi D^{-1}\). For the affine query it satisfies \(1+gy\in\pi R\). Conversely check the original membership, integrality and residue for every proposed word. Since \(D,p\) are odd, \(g\) is a dyadic unit. On integral \(y\), the allowed homogeneous parameters have even coefficient sum; the allowed affine parameters have odd coefficient sum. The homogeneous assertion follows from \(y/\pi\in D^{-1}\), which for integral \(y\) is automatic away from two.

Use the common physical cutoff \(B=(101/50)S\). For both queries through that cutoff the reference form \(Q_T(y)=\operatorname{av}_K(T y\bar y)\) satisfies
\[
   Q_T(y)/N_0\le (\sqrt{101/50}+1/100)^2/(999/1000)<21/10.
\]
This uses \(\|1/\pi\|=\sqrt n/2\); no field square root of \(T\) is needed. Every factor of \(T\) is at least \(225\) at every embedding. Thus \(q_0(y)\le E_*\). If \(y\) is nonintegral, its denominator ideal must equal the prime \(D\). The dyadic denominator-energy bound and (2) exclude this possibility. [Denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

For integral \(y\) here is the remaining finite list. At each half-degree split \(y=u+Xv\), the normalized form \(Q_T/257^L\) restricts on a single occupied child to that child's normalized form. On any two children it is bounded below by \(\rho(A+B')\), where \(A,B'\) are their normalized energies and \(\rho=225/257\). The diagonal follows by half-field trace of \(|16+X|^2\), and the lower bound by \(|16+X|^2\ge225\). At degree two the normalized form is just the sum of the two integer coordinate squares. Induction gives minimum one in every degree, and every nonzero word strictly below \(2\rho\) is a signed coefficient unit. Indeed a mixed split costs at least \(2\rho\); a single split preserves its grade. At a mixed split of grade at most \(21/10\), each child costs at most \((21/10)/\rho-1<2\rho\), so both children are signed units. A single occupied child can be followed to the next split. Consequently **every original word through the cutoff** comes from at most two signed coefficient units, counting the two units individually. [Physical binomial tower identity](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md)

Enumerate those \(O(n^2)\) integral parameters, including zero, and check the two original queries and their exact grades. Exclude the zero homogeneous word. The even witness \(y=1+i\) in the single Gaussian packet has reference grade \(2N_0\). The odd witness \(y=1\) has reference grade \(N_0\). Both are physically within \(B\), so the lists contain every tie of both queries. Every nonzero even parameter has normalized reference grade at least \(2\rho\), whereas the odd witness has physical grade at most \((\sqrt{1001/1000}+1/100)^2 S\). Thus the pole wins strictly. The same lower comparison with the triangle inequality gives an absolute positive multiple of \(S\) for the affine minimum. All successful trials give original words and certify completeness independently.

## Size, class and existence

For each sufficiently large dyadic \(n\), choose a rational prime \(M\equiv1\pmod{2n}\) with \(\log M=\Theta(\sqrt n)\). For existence apply Linnik's least-prime theorem to \(1\bmod 2^{\lceil\sqrt n\rceil}\). The least such prime exceeds the modulus and is at most a fixed power of it up to an absolute factor. Fix one \(D\mid M\). The bare-input solver never searches this progression. Apply the narrow archimedean sampler to \(D^{-1}\) with reference \(\Phi\). This gives \(P=(g)D^{-1}\) at arbitrarily large requested cutoff, with \(g\bar g/\Phi\) as relatively close to constant as required in (1). Choose the cutoff also to pass the test on \(S\) and \(p>M\). The shape and precision have polynomial written size; the construction of \(P\) given \(D\) uses the cited sampler. The existence assertion for \(D\) does not charge a numerical least-prime search to the solver. [Narrow split-prime sampling](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md) · [Effective least-prime bound used in the readout](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

Here (2) passes eventually because \(\log_2(257/225)<1/2\). Also \(M<2^d\) eventually although \(M\) is numerically superquasipolynomial. The scale of the principal multiplier satisfies \(\operatorname{GM}(g\bar g)=(pM)^{2/n}\). The geometric mean of \(T\) is \(256^L\) times a factor bounded above and below by absolute positive constants, from \(N_{K_j/\mathbb Q}(16+\zeta_{2j})=16^j+1\) in the degree-\(j\) layers. The geometric mean of \(\pi\bar\pi\) is \(2^{2/n}\). Therefore both original squared minima, divided by \(p^{2/n}\), have order \((257/256)^L M^{2/n}=\Theta(n^{\log_2(257/256)})\).

The ordinary class of \(P\) has trivial Galois stabilizer. If \([D]=[\sigma D]\) for \(\sigma\ne1\), take \((u)=D/(\sigma D)\). The element \(u/\bar u\) has grade one, and its reduced denominator has norm \(M^2\). The two poles coincide to order two when \(\sigma\) is conjugation and are distinct otherwise. Neither cancels a zero because \(M\) splits completely. This contradicts the denominator-energy theorem for sufficiently large \(n\). In particular \(P\) is nonprincipal and its class is not extended from a proper subfield. The same class argument was used previously for split-prime twists. [Earlier class-stabilizer argument](SQUARE_ROOT_MINIMA_FROM_SPLIT_PRIME_WINDOWS.md)

The shaped cofactor and the bound on all nonintegral competitors are sufficient conditions on these inputs. No theorem here supplies a passing shape or an affordable inverse-cofactor minimum on every prime.
