# Deterministic frames and scalar Fourier equations

Alexander Kolpakov — Advent 2026

Chapter 41.

A finite quotient can be useful even when it has no preferred generator. This chapter constructs a suitable quotient directly from an arbitrary fixed-rank marked lattice and then uses one scalar Fourier reading to obtain an equation on a protected original shortest word. The construction requires neither a cyclic quotient nor a conjugate-coprime ideal.

There are two distinct operations. First, short independent vectors let us round an approximate isometry to a free submodule of the original lattice. This step is deterministic after the developed quantum preprocessing. Second, an explicitly prepared phase on the resulting finite abelian quotient gives a short scalar tag. A polynomial-size bank of half-integral phases ensures that this tag is nonzero with constant probability. A canonical prefix of the actual tag lattice then gives a section of the original source, with its exact original metric.

A proper prefix in the enlarged tag lattice need not project to a proper section of the source. We prove the formation, probability and readout statements without assuming that useful original progress follows. The distinction is the same one that motivates the calibration in [Chapter 40](CALIBRATED_FOURIER_SECTIONS_AND_ORIGINAL_RETENTION.md).

## 1. The input, the output, and the two notions of rank

Fix a dyadic integer \(n\ge4\), and write
\[
 K=\mathbb Q(\zeta_{2n}),\qquad R=\mathbb Z[\zeta].
\]
The original input is an ordinary lattice \(L\) of dimension \(N_0=rn\), given by an integer basis, a positive rational Gram matrix, and an integral isometry \(J\) satisfying \(J^n=-1\). The bound on \(r\) is fixed. Multiplication by \(\zeta\) means applying \(J\).

An ordinary lattice is a free abelian group with a positive quadratic form. Its ordinary rank is its dimension over \(\mathbb Q\). Its native rank is its dimension over \(K\) after extending scalars. Thus one native coordinate consists of \(n\) ordinary coordinates. The input is not assumed free as an \(R\)-module.

Write \(B_{\rm in}\) for the original binary input length and \(\mu(L)\) for the least squared norm of a nonzero word. We use length units for normalized determinants of the original lattice:
\[
          \operatorname{nd}(P)=\operatorname{covol}(P)^{1/\operatorname{rank}P}.
\]
For the later graph lattices it is convenient to use the squared quantity
\[
          g(P)=\operatorname{covol}(P)^{2/\operatorname{rank}P}.
 \tag{41.1}
\]
Every occurrence below states which convention is used.

**Theorem 1 (an acquired scalar equation).** From the written input, a bounded algorithm returns the following correct preprocessing data or recognized failure, charged in the stated error allowance: an actual marked prefix \(M\subseteq L\) containing every original first, an invertible marked map
\[
                       F:K^k\longrightarrow M\otimes\mathbb Q,
                     \qquad 1\le k\le r,
\]
and the finite abelian quotient of the actual overmodule
\[
                  V=F^{-1}M\supset R^k,\qquad H=V/R^k.
 \tag{41.2}
\]
At fixed accuracy parameters the index \(|H|\) has \(O_r(n\log(2n))\) bits, independently of the numerical height of the input presentation.

The subsequent scalar Fourier construction has the following properties.

- A single output at any supplied rational phase retains each fixed original first in an acquired original section, with ideal-law omission at most a chosen \(\beta\).
- A deterministic bank of \(O_r(n^2)\) phases and two outputs at a common phase retain each fixed original first with a nonzero scalar tag at total paid probability strictly greater than \(1/5\).
- The tag lattice has native rank \(k+1\), and its acquired canonical prefix has rank at most \(k\). Its original projection is computed exactly, including vertical prefixes.
- Every candidate is returned with its actual inclusion in \(L\) and exact original Gram. No approximate objective is substituted when comparing original words.

The bounded cost is
\[
 2^{O_r(\log^2(2n))}
   \operatorname{poly}\!\left(
       B_{\rm in},\operatorname{bits}(\gamma),
       \operatorname{bits}(\beta),\operatorname{bits}(\varepsilon),
       \log(1/\delta)\right).
 \tag{41.3}
\]
Here \(\gamma\) is an optional supplied phase, \(\varepsilon\) is the frame accuracy, and \(\delta\) is an implementation-error allowance. For the stated finite bank and fixed parameters, their written sizes are already polynomial in the original input length.

The theorem does not assert that the original section is proper, that the algorithm recognizes which candidate retained a first, or that a shortest word has been recovered.

## 2. The developed algorithmic contracts

We use four previously proved interfaces.

[Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) computes the exact canonical filtration of a marked lattice, with bounded clocks, recognized failures, exact verification, and polynomial original-height output bases. Its increasing quotient scales are normalized determinants in length units. Denote the least and greatest scales by \(s_{\min}\) and \(s_{\max}\).

[Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) gives ordinarily independent original words with
\[
                    \|y_j\|\le2000d\,\operatorname{nd}_j(P)
 \tag{41.4}
\]
in ordinary dimension \(d\). The repeated scale \(\operatorname{nd}_j\) is the canonical scale occupying the \(j\)-th ordinary position. Each returned word, norm and independence assertion is checked. At fixed native rank its bounded cost is quasipolynomial in the field degree and polynomial in the written height. The factor \(2000d\), rather than a sharper primary-source constant, is used throughout this chapter.

The finite range and Fourier constructions of Chapter 6 implement transforms of written finite abelian groups with error at most \(\nu\), using time polynomial in the logarithms of their orders and in \(\log(1/\nu)\). They do not enumerate the group. Their controlled coherent versions use operator-norm errors for gates and a state-vector error for initial range preparation.

[Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md) supplies the bounded coherent copy-and-uncompute interface for a unique canonical output. We only need it if candidate formation is to remain coherent. The measured-label algorithm below already follows from the preceding three contracts.

These are developed algorithms, not additional ideal-lattice sampling or filtration oracles. We charge every invocation and every failed attempt.

## 3. A prefix containing every original first

Apply (41.4) to \(L\) and retain its first output \(y\ne0\). Then
\[
                       t=\|y\|\le2000N_0s_{\min}(L).
\]
Compute the primitive canonical prefix
\[
                                M=L_{\le t}.
 \tag{41.5}
\]
This means the last term whose quotient scales are at most \(t\).

Every lattice vector of length at most \(t\) belongs to this prefix. Otherwise its nonzero projection to the remaining quotient would generate a rank-one ordinary lattice of normalized determinant at most \(t\), although that quotient has least canonical scale greater than \(t\). Orthogonal projection cannot increase length. The assertion includes equality at the cutoff.

Consequently \(M\ne0\) and contains every original first. Uniqueness of the canonical filtration makes its terms invariant under the isometry \(J\), so their ordinary ranks are multiples of \(n\). Let
\[
       \operatorname{rank}_R M=k,\qquad N=kn,\qquad
       s=\operatorname{covol}(M)^{1/N}.
\]
The canonical scales of \(M\) lie between \(s_{\min}(L)\) and \(2000N_0s_{\min}(L)\). Since \(s\) is their dimension-weighted geometric mean,
\[
                              s_{\max}(M)\le2000N_0s.
 \tag{41.6}
\]

Apply Chapter 35 again to the actual original metric of \(M\). It gives \(N\) ordinary independent words \(b_1,\ldots,b_N\in M\) satisfying
\[
                  \|b_j\|\le C_0s,\qquad C_0=(2000N_0)^2.
 \tag{41.7}
\]
They need not generate \(M\) over \(\mathbb Z\). This will not cause an index loss: we use their parallelepiped only to round target columns into \(M\).

Since \(\mu(M)=\mu(L)\), the ordinary Minkowski bound gives
\[
                              \mu(L)\le Ns^2.
 \tag{41.8}
\]
All cutoff and determinant comparisons can be made by rational powers. No lower bound on a gap between canonical slopes is required.

## 4. Field coordinates and the physical target

Choose a \(K\)-basis of \(M\otimes\mathbb Q\) by rational linear algebra on the root orbits of ordinary input basis vectors. Greedily retaining a vector whose \(n\) rotations enlarge the current span suffices. The resulting rational coordinate transformations have polynomial written height.

The original rational bilinear form determines a Hermitian \(K\)-valued form. To see this explicitly, let \(B(u,v)\) be the real bilinear pairing, and define
\[
                       h(u,v)=\sum_{j=0}^{n-1}B(J^j u,v)\zeta^j.
 \tag{41.9}
\]
The normalized trace of \(\zeta^{-j}h(u,v)\) is \(B(J^j u,v)\). Mark invariance implies that \(h\) is conjugate-linear in its first variable, linear in its second, and conjugate-symmetric. Its normalized trace is \(B\). In a \(K\)-basis it is represented by a positive Hermitian matrix \(\mathcal H\).

At each complex embedding \(\sigma\), choose a matrix \(B_\sigma\) such that
\[
                          B_\sigma^*\mathcal H_\sigma B_\sigma=I_k.
 \tag{41.10}
\]
For example, take an inverse Cholesky factor. At the conjugate embedding choose the conjugate matrix. Thus the \(k\) columns define targets in the real extension of \(M\), compatible with the cyclotomic action.

Write
\[
                       q_0(z)=\frac1n\operatorname{Tr}\sum_{i=1}^kz_i\bar z_i.
\]
This is the ordinary sum of the \(N=kn\) squared power-basis coefficients. The real map with matrices \(B_\sigma\) is an isometry from this coefficient metric to the physical original metric.

Fix rational \(0<\varepsilon\le1/4\). Let \(D_{\rm fr}\) be a positive integer scale, chosen later. Multiply the target columns by \(D_{\rm fr}s\). No exact algebraic square root or compositum is formed: certified approximations to the embeddings and these fixed-size matrices are sufficient for the rounding step.

## 5. Deterministic rounding to a free frame

Express each target column in the real basis \(b_1,\ldots,b_N\). Approximate each coefficient to absolute error at most \(1/4\), and round the approximation to an integer. The result is a word \(F_i\in M\). Define
\[
                         F:K^k\longrightarrow M\otimes\mathbb Q
\]
by these columns.

The coefficient error is at most \(3/4\). By (41.7), each column error has physical norm at most \(3NC_0s/4\). At a particular embedding its Hermitian norm is at most \(\sqrt n\) times this amount. Combining \(k\) columns by the elementary Frobenius bound gives
\[
 \left\|\mathcal H_\sigma^{1/2}
      (F_\sigma-D_{\rm fr}sB_\sigma)\right\|_{\rm op}
       \le\frac34N^{3/2}C_0s
       \le C_0N_0^2s.
 \tag{41.11}
\]
Therefore the sufficient choice
\[
                            D_{\rm fr}\ge2C_0N_0^2/\varepsilon
 \tag{41.12}
\]
gives, for every vector in the real extension,
\[
 (1-\varepsilon)D_{\rm fr}s\|z\|_0
       \le\|Fz\|_L
       \le(1+\varepsilon)D_{\rm fr}s\|z\|_0.
 \tag{41.13}
\]
In particular \(F\) is invertible. Since its columns are in \(M\) and \(M\) is an \(R\)-module, \(FR^k\subset M\).

There is no hidden requirement that the \(b_j\) form a true integer basis. The rounded columns are integer combinations of actual words, which is all that is needed. The original or canonical-certificate basis of \(M\) is still available for exact normal-form computations.

The coordinate approximation has polynomial bit cost. A nonzero determinant of a rational matrix of polynomial written height is bounded away from zero by an inverse exponential of a polynomial in that height. Cofactor formulas bound the inverse in the opposite direction. The same argument controls the positive Gram eigenvalues. Thus the target columns, including the factor \(s\), can be approximated sufficiently accurately using polynomially many bits. Rounding an approximation rather than an exact real coefficient avoids any exact tie decision. The resulting integers and \(F\) have polynomial written height.

## 6. The actual finite quotient and the original cap

Define
\[
 V=F^{-1}M\supset R^k,\qquad
 q=[M:FR^k]=[V:R^k],\qquad Q=q^{1/N}.
 \tag{41.14}
\]
Taking determinants in (41.13) and cancelling \(\operatorname{covol}(M)=s^N\) gives
\[
                      (1-\varepsilon)D_{\rm fr}\le Q\le(1+\varepsilon)D_{\rm fr}.
 \tag{41.15}
\]
The numerical index \(q\) may be exponentially large. Its written length is only \(O_r(n\log n)\) when \(D_{\rm fr}\) is a fixed polynomial in \(n\).

For any original first \(z\in L\), its inverse image \(x=F^{-1}z\) obeys, by (41.8) and (41.13),
\[
                        q_0(x)\le U:=
               \frac{N}{(1-\varepsilon)^2D_{\rm fr}^2}.
 \tag{41.16}
\]
Choose \(D_{\rm fr}\) large enough that \(U<1/4\). Then \(x\) is coefficientwise centered and has a nonzero label in \(H=V/R^k\), because a nonzero word of \(R^k\) has coefficient norm at least one.

The exact original objective is
\[
                                  q_L(Fx).
 \tag{41.17}
\]
It is retained as a rational Gram matrix. Near-isometry proves the common cap; it does not authorize replacing this objective by \(q_0\) when choosing an original minimum. Every original tie is protected on every successful preprocessing output.

The quotient may have arbitrary Smith factors. It need not be cyclic or odd. There are no prime-factor, local-unit, or conjugate-coprimality tests in this construction.

## 7. Arbitrary rational phases on the quotient

Let \(V^*\) denote the ordinary dual in the standard normalized trace metric on \(K^k\). Since \(R^k\subset V\) and \(R^k\) is selfdual,
\[
                      V^*\subset R^k,\qquad
                      H^\vee=R^k/V^*.
\]
The groups \(H\) and \(H^\vee\) have order \(q\), with perfect pairing
\[
 \lambda(h,d)=\langle\widetilde h,\widetilde d\rangle\bmod\mathbb Z,
 \qquad
 \langle x,y\rangle=\frac1n\operatorname{Tr}\sum_i x_i\bar y_i.
 \tag{41.18}
\]
Smith normal forms compute the groups, their pairing and character lifts from actual bases.

For \(h\in H\), write \(z(h)\) for its coefficientwise representative in \([-1/2,1/2)^N\). Let \(\gamma\in K^k\) be any supplied rational field vector. Prepare
\[
 |f_\gamma\rangle=q^{-1/2}\sum_{h\in H}
                   e(-\langle\gamma,z(h)\rangle)|h\rangle,
 \qquad e(t)=\exp(2\pi i t).
 \tag{41.19}
\]
We use \(f_\gamma(h)=e(-\langle\gamma,z(h)\rangle)\) for the unit-modulus phase function; the factor \(q^{-1/2}\) belongs only to the state.

The centered representative makes this a well-defined phase even when \(\gamma\) is not a character of the quotient and belongs to no prescribed ideal.

The plus-sign Fourier transform on \(H\) produces an integral character lift \(d\in R^k\), with exact law
\[
 p_\gamma(d)=q^{-2}\left|
       \sum_{h\in H}
          e(\langle z(h),d\rangle-\langle\gamma,z(h)\rangle)
                              \right|^2.
 \tag{41.20}
\]
This is the actual conditional law. No mixture of independent physical coordinates is substituted.

Uniform Smith-coordinate range preparation, reversible centering, rational phase evaluation and the finite cyclic transforms implement (41.19)–(41.20) with bounded polynomial-bit circuits. Their size is polynomial in the logarithms of the Smith factors, the written phase height and the number of requested accuracy bits, not in \(q\). No rare favorable phase or Fourier output is postselected.

## 8. Why a protected word gives small readings

Fix a nonzero protected \(x\in V\) with \(q_0(x)\le U<1/4\). Uniform \(h\in H\) gives a uniform marginal on the finite cyclic grid of each coefficient. The increment \(x_i\) belongs to that same grid. Adding it wraps the centered interval with probability exactly \(|x_i|\). This remains true for an even-order grid and either sign of the increment, using the fixed half-open convention.

The probability of any wrap is therefore at most
\[
                          \varepsilon_x=\|x\|_1\le\sqrt{NU}.
 \tag{41.21}
\]
Off that set,
\[
                          z(h+\ell(x))=z(h)+x .
\]
Fourier orthogonality in (41.20) gives
\[
 \mathbb E_d e(\langle x,d\rangle)
   =q^{-1}\sum_h f_\gamma(h)\overline{f_\gamma(h+\ell(x))}.
\]
The summand off the wrap set is \(e(\langle\gamma,x\rangle)\). Telescoping \(j\) translations thus proves
\[
       \left|1-\mathbb E e(j\langle x,d-\gamma\rangle)\right|
                              \le2j\varepsilon_x.
 \tag{41.22}
\]
Only the unit modulus of the phase on the exceptional set is used. The bound is pointwise in every rational \(\gamma\).

Here is the elementary weak-tail consequence. For \(0<\tau\le1/2\), put \(m=\lceil1/\tau\rceil\). If a centered real number \(Z\) has \(|Z|\ge\tau\), then
\[
 \left|\frac1m\sum_{j=1}^m e(jZ)\right|
        \le\frac1{m|\sin(\pi Z)|}\le\frac12.
\]
Hence the average of \(1-\cos(2\pi jZ)\) is at least \(1/2\). Apply this to the reading in (41.22) and average over \(j\):
\[
 \Pr\!\left(\operatorname{dist}(\langle x,d-\gamma\rangle,\mathbb Z)
                      \ge\tau\right)
       \le2\varepsilon_x(m+1)\le4\varepsilon_x/\tau .
 \tag{41.23}
\]
The same statement holds for every root rotation \(\zeta^j x\), with the same \(\varepsilon_x\).

Set
\[
                 a_i=\overline{d_i-\gamma_i},\qquad
                 y=\left[\sum_{i=1}^k a_ix_i\right]_R .
 \tag{41.24}
\]
There are \(n\) ordinary coefficients of this scalar field tag. In reversed power-basis order they are exactly the centered rotation readings in (41.23). The input has \(N=kn\) coefficients, but the output tag has only \(n\); this is the source of the factor \(k\), rather than an extra vector of \(k\) tags, below.

No independence of the readings is needed. The event \(q_0(y)>B\) implies \(\sum_j\min(1,y_j^2/B)\ge1\). Integrating (41.23) yields
\[
 \Pr(q_0(y)>B)
 \le\sum_j\int_0^1\Pr(|y_j|>\sqrt{Bu})\,du
 \le\frac{8n\varepsilon_x}{\sqrt B}.
 \tag{41.25}
\]
Thus the rational choice
\[
                              B_1=\frac{64k n^3U}{\beta^2}
 \tag{41.26}
\]
gives omission at most \(\beta\).

Changing the lift \(d\) by \(w\in V^*\) changes the uncentered tag by \(\sum_i\bar w_i x_i\in R\). This is field-valued integrality, not merely an integral trace: apply duality to every \(\zeta^j x\), so all coefficients of that field pairing are integers. The tag and its graph are therefore independent of the chosen integral character lift.

## 9. The actual scalar graph and its determinant

Form the native-rank-\((k+1)\) lattice
\[
 \Gamma_a=\{(u,v):u\in V,\ v-a\cdot u\in R\},
 \qquad q_\rho(u,v)=q_0(u)+\rho q_0(v).
 \tag{41.27}
\]
Its exact scalar projection is \(R+a\cdot V\). There is no reason for that projection to be a component of \(V\), and no such assumption is used.

The map
\[
                         V\oplus R\longrightarrow\Gamma_a,
              \qquad (u,w)\longmapsto(u,a\cdot u+w)
\]
is a determinant-one shear. Since \(\operatorname{covol}(V)=q^{-1}\), the metric-weighted covolume is \(\rho^{n/2}q^{-1}\). In ordinary dimension \(n(k+1)\), its squared normalized determinant is
\[
                 g(\Gamma_a)=
                 \rho^{1/(k+1)}Q^{-2k/(k+1)}.
 \tag{41.28}
\]
The rational denominators of \(a\) do not introduce another index factor.

Take
\[
                         \rho=U/B,\qquad E=2U.
\]
The pair \((x,y)\) from (41.24) has squared graph norm at most \(E\) whenever \(q_0(y)\le B\). The determinant gate \(E<g(\Gamma_a)\) is exactly
\[
       2^{k+1}U^kB<Q^{-2k},
 \quad\text{or equivalently}\quad
       q^2(2^{k+1}U^kB)^n<1.
 \tag{41.29}
\]
The second form is a rational exact test.

Compute the complete canonical prefix through squared cutoff \(E\). It contains every graph word of squared norm at most \(E\). If it were the whole graph, all canonical scales would be at most \(\sqrt E\), forcing \(g(\Gamma_a)\le E\), a contradiction. Its ordinary rank is a multiple of \(n\), so its native rank is at most \(k\).

The choice of frame scale can enforce this gate before any unknown word is named. For
\[
                          B=c k n^3U/\beta^2,
                    \qquad c=64\ \text{or}\ 256,
\]
a sufficient condition, using (41.15)–(41.16), is
\[
 D_{\rm fr}^2>
 \frac{2^{k+1}c k n^3N^{k+1}(1+\varepsilon)^{2k}}
      {\beta^2(1-\varepsilon)^{2(k+1)}}.
 \tag{41.30}
\]
Choose a power of two satisfying (41.12), \(U<1/4\), and (41.30). At fixed \(r\) and fixed or polynomial-inverse parameters, it is a polynomial numerical scale. Its selection uses binary comparisons and does not enumerate a quotient or a prime.

## 10. Exact projection back to the original source

Let \(W\subset K^{k+1}\) be the \(K\)-span of the computed prefix, and let \(P\subset K^k\) be its first-coordinate projection. The exact original coefficient section is
\[
                         C=\operatorname{pr}_1(W\cap\Gamma_a).
 \tag{41.31}
\]
This is computed by rational elimination and integer normal forms on the actual lattices. Its image \(FC\subset M\subset L\) receives the restricted original Gram.

If \(W\) contains a nonzero vertical vector, it contains the full vertical \(K\)-line. Then
\[
                            C=V\cap P,\qquad \dim_KP\le k-1.
 \tag{41.32}
\]
Indeed, a lift in \(W\) of any \(u\in P\) can have its scalar coordinate changed arbitrarily, in particular to \(a\cdot u\). On the capture event this case gives a genuine original rank reduction.

If \(W\) has no nonzero vertical vector, it is the graph of a \(K\)-linear form \(T:P\to K\), and
\[
                       C=\{u\in V\cap P:(T-a)\cdot u\in R\}.
 \tag{41.33}
\]
A proper projected space \(P\) again gives original rank reduction. If \(P=K^k\), however, the output is only a full-rank congruence section, and it can equal \(V\).

For \(k=1\), a captured nonzero first coordinate excludes a vertical prefix. The formula reduces to
\[
                              C=V\cap(T-a)^{-1}R,
\]
including \(T=a\), when \(C=V\). If the protected first generates \(V\) as an \(R\)-ideal, every ideal containing it is \(V\). This is an elementary reason that high capture and useful proper-output probability must not be conflated.

Zero original sections are recorded as misses; all other valid structural outputs may be returned as candidates. Their construction and canonical processing have the same charged clocks. The algorithm does not test whether an unknown first was captured.

## 11. A small phase bank that separates literal carries

The single-output bound gives no nonzeroness guarantee for the scalar tag. To obtain one, choose two outputs independently conditional on the same phase and then subtract them.

The needed phases can be constructed deterministically. Use the \(N=kn\) ordinary coefficient positions of \(K^k\). Let \(S=2^\ell\) be the least power of two at least \(16N\), so \(S<32N\). For every \(s,t\in\mathbb F_S\), form
\[
 \epsilon_j(s,t)=\operatorname{Tr}_{\mathbb F_S/\mathbb F_2}(st^j),
                        \qquad0\le j<N.
 \tag{41.34}
\]
Interpret these bits as the coefficients of
\[
                             \gamma_\epsilon\in\tfrac12R^k.
\]
Keep all \(S^2=O_r(n^2)\) list entries with their multiplicities. Sampling the list means choosing the two finite-field elements uniformly, not choosing uniformly among distinct bit patterns.

For a nonzero binary pattern \(w\), the polynomial \(P_w(T)=\sum_{j<N}w_jT^j\) is nonzero of degree at most \(N-1\). Orthogonality in \(s\) gives the exact average
\[
 \phi(w):=\mathbb E_{s,t}(-1)^{\sum_j\epsilon_j(s,t)w_j}
        =S^{-1}\#\{t:P_w(t)=0\}<1/16.
 \tag{41.35}
\]
The important extra fact is \(\phi(w)\ge0\). For \(w=0\), \(\phi(w)=1\). Thus every nonzero pattern has multiplicative contrast at least \(15/16\).

The finite field and the whole bank are acquired at polynomial cost. Search the \(2^\ell=S\) monic binary polynomials of degree \(\ell\), testing irreducibility by Frobenius powers and polynomial gcds. At least one is irreducible. Since \(S=O(N)\), this is a polynomial numerical search, unlike enumerating the original quotient \(H\). Field traces and the \(N\) bits of each bank entry then require polynomial work. The phase coefficients have height at most one.

For a translation label \(b\in H\), define its actual centered carry
\[
                    r_b(h)=z(h+b)-z(h)-z(b)\in R^k.
 \tag{41.36}
\]
Each coefficient, as \(h\) varies, is either zero or one fixed signed unit. Therefore
\[
                         r_b(h)-r_b(h')\in\{-1,0,1\}^N.
 \tag{41.37}
\]
This holds for even grids as well as odd grids. A nonzero difference in (41.37) remains nonzero modulo two. The half-integral phases give
\[
                     e(\langle\gamma_\epsilon,w\rangle)
                              =(-1)^{\epsilon\cdot w},
\]
so (41.35) separates literal unequal carry patterns. There is no reduction of their difference modulo an ideal, and no lower bound on a dual-lattice minimum is needed.

## 12. Exact nonzero probability for two common-phase outputs

Let \(h_0=x\bmod R^k\), of additive order \(d_0\), and draw \(d_0',d_1'\) independently conditional on a common bank phase. Write
\[
                              \Delta=d_1'-d_0'\in H^\vee.
\]
The primes on these symbols distinguish the two samples from the order \(d_0\).

For a translation label \(b\), the one-output characteristic function is
\[
 \mathbb E_d e(\lambda(b,d))
   =e(\langle\gamma,z(b)\rangle)
             \mathbb E_h e(\langle\gamma,r_b(h)\rangle).
 \tag{41.38}
\]
The squared modulus removes the displayed scalar. Orthogonality on the cyclic group generated by \(h_0\) therefore gives
\[
 \Pr(\lambda(h_0,\Delta)\ne0)
  =\frac1{d_0}\sum_{j<d_0}\mathbb E_{h,h'}
       \bigl[1-\phi(r_{jh_0}(h)-r_{jh_0}(h'))\bigr].
 \tag{41.39}
\]
The expectation over the common phase bank has already been taken in \(\phi\). The identity uses two independent quotient samples conditional on that phase; independent phases would be a different law.

Some coefficient of \(x\) is nonzero modulo \(\mathbb Z\). Otherwise \(x\in R^k\), impossible for nonzero \(x\) with norm below \(1/4\). Its additive order \(m\) is at least three: an order-two coordinate has centered magnitude \(1/2\).

As \(j\) ranges modulo \(d_0\), this coordinate of \(z(jh_0)\) runs equally often through its \(m\)-point grid. At a centered step of magnitude \(p\), two independent coefficient carries differ with probability \(2p(1-p)\). Complementary residues give the same product, including the half-grid boundary when \(m\) is even. Hence
\[
 \frac1{d_0}\sum_{j<d_0}
       \Pr(r_{jh_0}(h)\ne r_{jh_0}(h'))
 \ge\frac1m\sum_{a=0}^{m-1}2\frac am\left(1-\frac am\right)
 =\frac{m^2-1}{3m^2}\ge\frac8{27}.
 \tag{41.40}
\]
Only one coordinate is used to prove this lower bound; the algorithm neither knows nor guesses it.

For every unequal pattern, (41.35) gives \(1-\phi\ge15/16\). Substituting in (41.39) proves
\[
                           \Pr(\lambda(h_0,\Delta)\ne0)\ge5/18.
 \tag{41.41}
\]

Choose integral lifts and set \(c_i=\overline{\Delta_i}\). The actual scalar tag is
\[
                                  y=[c\cdot x]_R.
\]
The event in (41.41) makes its zeroth trace coefficient nonzero, so \(y\ne0\).

The direct difference characteristic has twice the one-output error. Indeed, if a centered one-output reading has characteristic \(\chi_j\), its difference has characteristic \(|\chi_j|^2\), and
\[
                    1-|\chi_j|^2\le2(1-\Re\chi_j).
\]
The weak-tail constant is therefore \(8\|x\|_1/\tau\), and the integrated scalar bound is \(16n\|x\|_1/\sqrt B\). Thus
\[
                              B_2=\frac{256k n^3U}{\beta^2}
 \tag{41.42}
\]
gives smallness failure at most \(\beta\).

Use the actual scalar shear (41.27) with \(a=c\), weight \(\rho=U/B_2\), and gate (41.29). It is not an assumed \(V^2\) module when \(k>1\). The proper tag prefix captures a pair with both \(x\ne0\) and \(y\ne0\) with probability at least \(5/18-\beta\).

Take \(\beta=1/32\). Allocate total preprocessing, finite-circuit and recognized-reader error at most \(1/25\). The remaining probability exceeds \(1/5\), since
\[
                      \frac5{18}-\frac1{32}-\frac1{25}
                              =\frac15+\frac{47}{7200}.
 \tag{41.43}
\]

## 13. The unary flat-element specialization

For a unary weighted ideal \(I\) with weight \(\alpha\), put
\[
 q_I(z)=\frac1n\operatorname{Tr}(\alpha z\bar z),\qquad
 g_I=(NI)^{2/n}(N\alpha)^{1/n}.
\]
The marked unary canonical filtration has a single nonzero term: every canonical term is \(J\)-invariant, and its rank is a multiple of \(n\). Thus Chapter 35 supplies \(n\) independent words of length at most \(2000n\sqrt{g_I}\).

One can round a single physical target
\[
                         t_\sigma=D_{\rm fr}\sqrt{g_I/\alpha_\sigma}
\]
directly in their real basis. The \(3/4\) coefficient error gives the embedding estimate
\[
 |\sqrt{\alpha_\sigma}F_\sigma-D_{\rm fr}\sqrt{g_I}|
                              \le1500n^{5/2}\sqrt{g_I}.
 \tag{41.44}
\]
For example \(D_{\rm fr}\ge3000n^3/\varepsilon\) makes this a relative \(\varepsilon\)-approximation. The exact ideal and map are
\[
                   \mathfrak A=(F)I^{-1},\qquad V=F^{-1}I.
\]
Taking norms cancels both \(NI\) and the weight:
\[
            (1-\varepsilon)D_{\rm fr}
               \le(N\mathfrak A)^{1/n}\le(1+\varepsilon)D_{\rm fr}.
\]
Every original first has coefficient norm at most
\(n/((1-\varepsilon)^2D_{\rm fr}^2)\).

This is a simpler formation step than requiring a cyclic or conjugate-coprime cofactor. It suffices because the phase and literal-carry arguments above work on every finite abelian quotient. It leaves the exact weighted objective \(q_I(Fx)\) in place, and it does not select an original minimizing label.

## 14. Bounded workflow, coherent implementation, and costs

The measured-label procedure has a clear dependency order.

First run the certified canonical and independent-vector algorithms to obtain \(M\) and the independent rounding list. Then perform the deterministic frame construction, exact quotient arithmetic, and phase-bank formation. These steps protect all original firsts on every accepted output. Prepare one or two actual conditional Fourier samples. Form the sampled scalar graph and its rational metric. Finally compute its certified canonical prefix and the exact original section (41.31).

The field arithmetic, rational approximation, normal forms, finite-field bank, and original readout are classical. Quantum work is the developed short-vector preparation, finite Fourier sampling, and canonical computation. We make no assertion that every Fourier instance is intrinsically quantum; separately proved classical samplers or stronger-height LLL readers can replace their corresponding operations where applicable.

For coherent formation, keep the phase and Fourier outcome registers. All branches have a common polynomial written-height bound. Chapter 32 therefore lets the unique canonical output and a canonical HNF encoding of \(C\) be copied coherently with bounded error and bounded work registers. Use operator-norm accuracy for controlled phase and Fourier gates and state-vector accuracy for initial range preparation. This controls coherent relative phases as well as measured probabilities. No additional successful-reader postselection or normalization factor is omitted.

The preprocessing may depend on quantum outcomes. Fix an original first for the analysis and condition on any successful preprocessing history. Equations (41.13)–(41.16) then place its actual inverse image in the same stated cap. All subsequent probability estimates are uniform for that fixed word and phase history. Averaging over histories and adding the charged failure probability gives the original-input retention claim. It does not give simultaneous capture of every original first in one trial.

At fixed \(r\), \(\varepsilon\), and \(\beta\), the chosen \(D_{\rm fr}\) is polynomial numerically, while \(q\) can be exponentially large with \(O_r(n\log n)\) bits. Smith-factor transforms operate in the latter bit length. The finite-field bank search has only polynomial numerical size, \(S=O_r(n)\). These are different uses of a size bound and must not be interchanged.

An arbitrary supplied \(\gamma\) can have larger written height; its bits are charged explicitly in (41.3). A smaller binary-written \(\beta\) is also allowed: (41.30) increases \(\log D_{\rm fr}\) by \(O_r(\log(1/\beta))\), and \(\log q\) by \(O_r(n\log(1/\beta))\). The rational parameter lengths charge this increase. The exact cap and determinant tests are unchanged.

All lattice bases and metrics are formed from the original written data and these parameters. There is no repeated exponentiation of a previous output-height bound. At fixed native rank the quantum calls consequently have the quasipolynomial dimension dependence and fixed polynomial original-bit exponent in (41.3). False outputs, recognized failures, and every clocked attempt are included.

## 15. What this supplies to original progress

The theorem supplies an actual finite quotient, an actual phase law, a paid short scalar tag, a proper tag prefix, and an exact original section. The bank additionally supplies a constant probability that the tag is nonzero. It does not supply a useful rate of original rank reduction or strict original congruence cuts.

In particular, a nonvertical prefix can project onto all \(K^k\), and (41.33) can equal \(V\). Even an apparently nontrivial tag equation may therefore leave the full original source. A procedure that filters proper original sections must still measure or prove its proper-output probability and compare it with the omission allowance, as in Chapter 40.

Repeating the bank gives a candidate collection containing a captured first-bearing section with high probability. The useful hit is not identified merely by repetition. A complete original-word terminal or a justified progress criterion is an additional operation.

The improvement proved here is an unconditional simplification of acquisition at every fixed native rank. It removes cyclicity, oddness, conjugate-coprimality, short-basis conversion, factorization, and randomized frame pencils from this equation interface. It does not establish unrestricted exact shortest-vector search.

## 16. Sources and attribution

The full fixed-rank analytical source is [Deterministic free frames and scalar Fourier equations](../../research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_FIXED_RANK_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md), reviewed analytical-source SHA-256 9f41ea4f48a78e471643a4cdb04212fb696d6051b90f1f9895ef7609dffd4246. The unary formation and binary-bank derivation are [Deterministic flat frames and binary carry-phase banks](../../research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_FLAT_FRAMES_AND_BINARY_PHASE_BANKS.md), reviewed source e139bcfd5441213a6e0240c977c8599317768d8c1e75bc59e2b0f52cfc6c08eb. The unrestricted rational-phase step is [Arbitrary rational phases and one-output carry graphs](../../research-audits/global-unconditional-audit-2026-12-06/ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md), reviewed source 5483a3f58a6636504ce227cfcea41de32af1a4faa0ca3575a12ab91cf2c0ac06.

The first-bearing prefix and determinant-relative conditioning are developed in [Chapter 39](COMPACT_CYCLIC_FRAMES_FOR_MARKED_LATTICES.md). We retain its initial canonical preparation, but replace the subsequent cyclic pencil by deterministic rounding into an independent sublattice. The exact canonical algorithm, coherent interface, and independent-vector algorithm are respectively [Chapters 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), [32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md), and [35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md). The finite transforms are the developed Chapter 6 interface. The scalar quantile expands the weighted argument of [Chapter 38](WEIGHTED_FOURIER_PAIRS_AND_ORIGINAL_READOUT.md).

No mathematical programs, numerical experiments, tests, builds, repository edits or Git mutations were used to develop this chapter.
