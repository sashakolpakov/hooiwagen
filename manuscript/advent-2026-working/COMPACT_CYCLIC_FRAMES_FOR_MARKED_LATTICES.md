# Compact cyclic frames for a marked lattice

Alexander Kolpakov — Advent 2026

Chapter 39, 11 December 2026.

A cyclic quotient is a useful way to describe lattice words. It replaces an ordinary integer vector by one residue label, while retaining a formula for the actual word and its energy. Such a description is useful only if its modulus, its physical scale and the change of coordinates have been acquired from the input. A statement that some favorable quotient exists does not provide that acquisition.

This chapter constructs the quotient from a written marked Gram matrix at every fixed native rank. The modulus has \(O_{r,a}(n\log(2n))\) bits, independently of the numerical height of the input presentation. Every original shortest word survives in an acquired primitive prefix and becomes the centered representative of a nonzero label. The exact original quadratic form is retained. No minimizing label is supplied or selected.

The construction has two distinct parts. The canonical and independent-vector algorithms developed in [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) first provide a suitable prefix and a short **integer basis**. Classical rounding then produces a random pencil of nearly scalar isometries. Local matrix probabilities control small primes. Determinant discriminants and column-replacement resultants reduce all large-prime defects to a short list in the proof, without requiring the algorithm to factor or enumerate that list.

## 1. The statement and its exact objective

Let \(n\ge4\) be dyadic, let
\[
 R=\mathbb Z[X]/(X^n+1),\qquad K=\mathbb Q(\zeta_{2n}),
\]
and let \(L\) be a written ordinary lattice of dimension \(N_0=rn\). Its data are a positive rational Gram matrix and an integral isometry \(J\) defining an \(R\)-module of native rank \(r\). Thus \(J^n=-1\). The bound on \(r\) is fixed. No free \(R\)-basis of \(L\) is assumed.

Fix an accuracy exponent \(a\ge1\), and put \(A=\lceil a\rceil\). The algorithm uses only the integer \(A\). We prove the stronger relative error
\[
                        \varepsilon=N_0^{-A}\le N_0^{-a}.
 \tag{39.1}
\]
Write \(\beta\) for the original binary input length.

**Theorem 1 (a compact cyclic frame).** With any prescribed failure allowance \(0<\delta\le1/2\), there is a bounded algorithm of cost
\[
 2^{O_{r,a}(\log^2(2n))}\operatorname{poly}(\beta,\log(1/\delta))
 \tag{39.2}
\]
which returns the following data, or recognized failure. Every completed output is correct.

1. A primitive marked sublattice \(M\subseteq L\), of native rank \(1\le r'\le r\), containing **every** original shortest word.
2. An odd integer \(q>1\), a unit \(\xi\bmod q\) satisfying \(\xi^n=-1\bmod q\), and units \(c_1,\ldots,c_{r'}\bmod q\).
3. The actual coefficient lattice
\[
 V=R^{r'}+\mathbb Z\,v/q,\qquad
 v_{j,i}\equiv c_j\xi^i\pmod q
 \quad(1\le j\le r',\ 0\le i<n),
 \tag{39.3}
\]
and a written marked isomorphism \(\mathcal F:V\longrightarrow M\).

With \(N=nr'\) and
\[
                  s=\operatorname{covol}(M)^{1/N},
\]
there is a positive integer \(D=N_0^{O_{r,a}(1)}\) for which
\[
 (1-\varepsilon)Ds\|z\|_2
       \le\|\mathcal Fz\|_L
       \le(1+\varepsilon)Ds\|z\|_2.
 \tag{39.4}
\]
Moreover,
\[
                         \log q=O_{r,a}(n\log(2n)).
 \tag{39.5}
\]
Every original first has inverse image of coefficient length less than \(1/2\), and hence is the unique centered word of its nonzero cyclic label. The full pulled-back rational Gram is output. Consequently its physical energy can be evaluated exactly at any supplied label, with its original-word inverse.

The quantum work consists only of the already developed canonical and independent-vector algorithms. After their successful preprocessing, the construction is classical randomized polynomial bit time. Its repetitions include every failed trial. Integer factorization is not used.

The near-isometry does not by itself justify optimizing the ordinary coefficient norm instead of the original rational objective. Section 11 gives the precise additional grade-gap condition under which that replacement is valid.

## 2. The two developed quantum contracts

For a Euclidean lattice \(P\), write \(\operatorname{nd}(P)=\operatorname{covol}(P)^{1/\operatorname{rank}P}\). All normalized determinants in this chapter are in **length units**. The canonical filtration has increasing normalized determinants; denote its smallest and largest by \(s_{\min}(P)\) and \(s_{\max}(P)\).

Chapter 31 computes the exact canonical filtration of a written fixed-native-rank marked lattice. Each completed answer has a deterministic certificate. Its terms have polynomial original-height bases, and failed attempts are recognized and bounded. The terms are invariant under every isometry, hence under the mark. Their ordinary ranks are therefore multiples of \(n\).

Chapter 35, Theorem 3, returns an ordinarily independent list \(y_1,\ldots,y_d\) in a marked lattice of ordinary dimension \(d\), with
\[
                 \|y_j\|\le 2000d\,\operatorname{nd}_j(P),
 \tag{39.6}
\]
or recognized failure. Here \(\operatorname{nd}_j\) repeats each canonical normalized determinant according to its ordinary multiplicity. Its bounded cost is
\[
 2^{O((k+1)^4\log^2(2n)+(k+1)^8)}
                  \operatorname{poly}(\beta_P,\log(1/\eta))
 \tag{39.7}
\]
at native rank \(k\) and failure allowance \(\eta\). Every returned lattice word, norm and independence assertion is checked exactly.

We use the developed constant \(2000d\), rather than the sharper constant from the primary short-vector theorem. This changes only absolute polynomial factors in the frame size. No additional short-vector oracle is assumed.

Apply (39.6) to \(L\), and retain its first output \(y\ne0\). Put
\[
                     t=\|y\|\le2000N_0s_{\min}(L).
\]
Compute the exact primitive prefix
\[
                              M=L_{\le t}.
 \tag{39.8}
\]
Every vector of length at most \(t\) belongs to this prefix. To see this, project such a vector to the quotient by the prefix. If the image were nonzero, its length would be at least the smallest normalized determinant of that quotient, which is strictly greater than \(t\). Projection cannot increase length. This is a contradiction. The assertion includes equality at the cutoff.

In particular \(y\in M\), so \(M\ne0\); and every original first has length at most \(\|y\|\), so all of them belong to \(M\). The canonical scales of \(M\) lie in
\[
 [s_{\min}(L),2000N_0s_{\min}(L)]
\]
after taking the prefix. Since \(s\) is their dimension-weighted geometric mean,
\[
 s_{\max}(M)\le2000N_0s,
 \qquad \mu(L)^{1/2}=\mu(M)^{1/2}\le2000N_0s.
 \tag{39.9}
\]
All cutoff comparisons use rational determinant powers. They require no lower bound on a difference between successive slopes.

Apply Chapter 35 once more, now on the actual original metric of \(M\). It supplies \(N\) independent vectors of lengths at most
\[
                              (2000N_0)^2s.
 \tag{39.10}
\]
Only the one original prefix is used. There is no recursive enlargement of native rank or iteration of a polynomial in the input height.

## 3. From independent words to an integer basis

Independent short vectors need not generate the lattice. The finite-index correction must be performed, because the residue distributions used later require a genuine basis.

Let the vectors in (39.10) be \(y_1,\ldots,y_N\). Set
\[
 M_i=M\cap\operatorname{span}_{\mathbb Q}(y_1,\ldots,y_i),
 \qquad M_0=0.
\]
Each \(M_i\) is primitive, and \(M_i/M_{i-1}\) is infinite cyclic. In the \(y_i\)-coordinate, its image is a discrete subgroup of \(\mathbb Q\) containing \(\mathbb Z\), since \(y_i\in M_i\). Its positive generator is therefore at most one.

Lift that generator to \(M_i\). Subtract integer multiples of the preceding \(y_j\) so that its first \(i-1\) coordinates in the ordered independent list lie in \([-1/2,1/2]\). Call the resulting vector \(e_i\). Its last coordinate remains a generator, so induction shows that \(e_1,\ldots,e_i\) is a basis of \(M_i\). All subtractions are by actual lattice vectors.

The triangle inequality gives the safe estimate
\[
 \|e_i\|\le (N+1)(2000N_0)^2s
           \le C_B N_0^3s,
 \qquad C_B=2\cdot2000^2.
 \tag{39.11}
\]
Primitive intersections, the rank-one coordinate image and the lifts are computed by rational elimination and integer normal forms. They have polynomial bit cost. The procedure never lists the finite quotient generated by the initial independent vectors.

This proves that the full prefix has a true short ordinary basis. It does not assert a small condition number for that basis; no such assertion is needed below.

## 4. An approximate intertwining isometry

We now need a real isometry from the standard coefficient space onto the physical space of \(M\), respecting the mark. We will approximate only its \(r'\) native generator columns.

Choose a rational \(K\)-basis of \(M\otimes\mathbb Q\), by testing rational ranks of marked orbits. Let \(T\) be the ordinary orbit-basis matrix, and let \(J_0\) be the standard block signed shift on the coefficient cube. Then
\[
                     J_MT=TJ_0,
 \qquad B=T^{\!t}G_MT>0.
\]
Since \(J_0\) is orthogonal and the physical mark is an isometry,
\[
                         BJ_0=J_0B.
\]
The positive inverse square root \(B^{-1/2}\) also commutes with \(J_0\). Thus
\[
                            C=TB^{-1/2}
 \tag{39.12}
\]
is an isometry from the ordinary Euclidean coefficient space to the physical space, and intertwines the marks.

Only certified rational approximations are used. Here is one explicit way to acquire them. Clear the rational denominators in the characteristic polynomial of \(B\), isolate its distinct real roots, and, for a distinct eigenvalue \(\lambda\), use the spectral projector
\[
              P_\lambda=
                 \prod_{\mu\ne\lambda}
                    \frac{B-\mu I}{\lambda-\mu}.
\]
Then \(B^{-1/2}=\sum_\lambda\lambda^{-1/2}P_\lambda\). Repeated eigenvalues cause no difficulty: the product is over distinct eigenvalues, and a rational symmetric matrix is diagonalizable.

Integer polynomial bounds give inverse lower bounds of polynomial bit length for distinct-root separations and positive eigenvalues. Determinant bounds do the same for the coordinate-to-physical norm. Outward rational intervals therefore approximate each required target column to physical error at most \(s\), in polynomial bit time. The scalar \(s\) is obtained from the positive rational determinant by root comparisons. No field containing all eigenvalues is constructed.

For the main growing-dimensional construction, put
\[
 H=N_0^{16},\qquad T_0=N_0^8,\qquad K_0=N_0^5,
 \qquad D=2^{30}N_0^{A+40}.
 \tag{39.13}
\]
For each native generator of the source cube, approximate its target \(DsCe\), round the resulting coordinates in the actual basis \(e_1,\ldots,e_N\), and add independent uniform integer coefficients from \(\{0,\ldots,H-1\}\). These \(r'\) columns form \(U\).

Independently choose \(r'\) columns \(V_1\) from the same boxes around zero. Also choose \(r'\) auxiliary columns \(W_j\), independently from those boxes. The latter are needed only in the probability proof and may be discarded afterward. Extend each native column by its \(n\) signed rotations to obtain ordinary integer matrices from the coefficient cube to \(M\).

Finally choose an integer \(t\) uniformly from \(\{0,\ldots,T_0-1\}\) and set
\[
                              \mathcal F=U+tV_1.
 \tag{39.14}
\]
All randomness is in these finite boxes. No successful outcome has been postselected at a small probability without a cost bound.

The approximation, rounding and random additions give, on each native generator, error at most
\[
                [1+2C_BN_0^4H(1+T_0)]s.
\]
The same bound holds on its rotations. Hence the ordinary operator error is at most
\[
 \sqrt{N_0}[1+2C_BN_0^4H(1+T_0)]s
       \le(1+4C_B)N_0^{57/2}s
       <\varepsilon Ds.
 \tag{39.15}
\]
The last inequality follows from (39.13), \(1+4C_B<2^{30}\), and \(57/2<40\). This proves (39.4) on **every** trial, not just on a favorable residue event. It also proves that \(U\) and \(\mathcal F\) are invertible over \(\mathbb Q\).

The ordinary integer determinant of \(\mathcal F\), computed in the basis of \(M\), is its index. Dividing physical covolumes by \(s^N\) gives
\[
 (1-\varepsilon)^ND^N
       \le |\det_{\mathbb Z}\mathcal F|
       \le(1+\varepsilon)^ND^N.
 \tag{39.16}
\]
This already proves the bit-size bound (39.5). It does not yet prove that the quotient is cyclic or that every track amplitude is a unit.

## 5. The exact local conditions

At a rational prime \(p\), reduce the map \(\mathcal F:R^{r'}\to M\) modulo \(p\). Since \(R\) is a Dedekind ring, \(M\) is projective. Over the finite semilocal ring \(R/pR\), its reduction is free of rank \(r'\). Equivalently, choose a basis independently at every local factor and combine them by CRT. The algorithm need not know those local bases; they justify the probability calculation.

At \(p=2\), the ring is local with residue field \(\mathbb F_2\). We require invertibility on that residue field, which is equivalent to odd index.

At an odd prime, the polynomial \(X^n+1\) is separable. Its roots have order \(2n\), and Frobenius acts by raising a root to its \(p\)-th power. Thus every residue factor has degree
\[
                    f=\operatorname{ord}_{2n}(p),
\]
and there are \(n/f\) factors. They are unramified.

The desired local conditions are as follows.

- If \(f>1\), all native matrices must be invertible.
- If \(f=1\), at most one site may be singular. At that site the native matrix must have corank one and its kernel vector must have every track coordinate nonzero.

The first two requirements make the ordinary additive cokernel cyclic: any singular site of degree \(f>1\), or two different singular sites over the same \(p\), gives ordinary corank at least two modulo \(p\). A single degree-one site can contribute an arbitrary power \(p^e\), still cyclic. The last requirement will force every amplitude in (39.3) to be a unit.

## 6. Small primes: a positive probability without factoring

Fix \(V_1,t\). At each \(p\le K_0\), the \(r'\) random columns of \(U\) are within total variation
\[
                            \frac{r'Np}{H}
 \tag{39.17}
\]
of uniform on \((M/pM)^{r'}\). For one integer coordinate, each residue class receives either \(\lfloor H/p\rfloor\) or \(\lceil H/p\rceil\) points. Its variation is at most \(p/H\); product coupling gives (39.17). Translation by the rounded center or by \(tV_1\) does not change the bound.

Summing over all small primes costs at most
\[
                           \frac{r'NK_0^2}{H}=o_r(1).
 \tag{39.18}
\]
No independence between distinct rational primes is assumed in this sum.

Under the uniform model the matrices at distinct residue factors of one prime are independent. At two, the probability of invertibility is
\[
                        \prod_{i=1}^{r'}(1-2^{-i})>0.28.
 \tag{39.19}
\]
For a direct lower bound, take the product through \(i=4\) and multiply it by \(1-\sum_{i\ge5}2^{-i}=15/16\). The result exceeds \(0.28\), and bounds all finite products from below.

Over a field of size \(z\), the singular probability of a uniform square native matrix is
\[
 1-\prod_{i=1}^{r'}(1-z^{-i})
             \le\sum_{i=1}^{r'}z^{-i}\le\frac1{z-1}.
 \tag{39.20}
\]
For \(f>1\), sum this over the \(n/f\) sites. The total over nonsplit primes is \(o(1)\), as the following elementary bounds show.

For \(f=2\), the possible odd primes satisfy \(p\equiv\pm1\pmod n\) and \(p\ge n-1\). Summing reciprocal squares in these progressions gives \(O(1/n)\) after the factor \(n/f\).

For \(4\le f\le\sqrt n\), the order \(f\) is dyadic. Repeated squaring gives
\[
 \nu_2(p^f-1)=\nu_2(p-1)+\nu_2(p+1)+\nu_2(f)-1.
\]
One of \(p-1,p+1\) has valuation one. It follows that \(2n/f\) divides the other, so \(p\ge2\sqrt n-1\). The crude sum \(O(n\sum_{j\ge\sqrt n}j^{-4})\) is \(O(n^{-1/2})\). For \(f>\sqrt n\), use \(O(n\sum_{j\ge3}j^{-\sqrt n})=o(1)\). These bounds also cover the harmless replacement of \(p^f\) by \(p^f-1\).

At a split prime \(p=2n\ell+1\), exclude two distinct singular sites. Their probability is at most \(\binom n2/(p-1)^2\), and
\[
 \sum_{\ell\ge1}\binom n2(2n\ell)^{-2}
                       \le\frac{\pi^2}{48}.
 \tag{39.21}
\]
This sum includes all possible positive integers in the progression, so it needs no prime-counting estimate.

To control amplitudes, delete one native column. For \(r'>1\), the remaining \(r'\times(r'-1)\) random matrix is dependent with probability at most
\[
              \sum_{j=0}^{r'-2}p^{j-r'}
                        \le\frac1{p(p-1)}.
 \tag{39.22}
\]
A corank-one square matrix has a kernel vector with zero \(j\)-th coordinate precisely when the columns remaining after deletion of column \(j\) are dependent. If its corank is at least two, the same deletion test also fails. Summing (39.22) over sites, deletions and split primes costs \(O_r(1/n)\). For \(r'=1\) this event is empty.

Combining (39.18)–(39.22), all desired small-prime conditions hold with probability at least
\[
                         0.28-\pi^2/48-o_r(1)
                             >0.07-o_r(1).
 \tag{39.23}
\]
This is an unconditional estimate. Later large-prime bounds will be added to its failure probability, not conditioned on small-prime success.

## 7. Generic determinant witnesses

A defect at an unknown large prime must be caught without a scan over primes. Define the ordinary integer polynomials
\[
 \begin{split}
 f(Z)&=\det_{\mathbb Z}(U+ZV_1),\\
 f_j(Z)&=\det_{\mathbb Z}\bigl((U+ZV_1)
                  \text{ with native column }j\text{ replaced by }W_j\bigr).
 \end{split}
 \tag{39.24}
\]
Replacing a native column replaces that generator and all of its rotations. Consequently
\[
                   \deg f\le N,\qquad \deg f_j\le N-n.
\]
The polynomials are used in the proof; the algorithm does not need to factor their values or enumerate their exceptional primes.

Their coefficients have \(O_{r,a}(N\log(2N_0))\) bits. To see this without using the condition number of the written input basis, expand a coefficient multilinearly. It is a sum of at most \(2^N\) physical determinants. Every column has length at most \(P(N_0)s\), for a fixed polynomial \(P\). Hadamard bounds the physical determinant by \(P(N_0)^Ns^N\). The ordinary determinant in the actual basis of \(M\) is obtained by dividing by its covolume \(s^N\). Thus the coefficient magnitude is at most
\[
                              2^NP(N_0)^N.
 \tag{39.25}
\]
The original-coordinate height has cancelled from this bound.

We require that \(\deg f=N\), that \(f\) have no repeated complex root, and that
\[
                           \operatorname{Res}(f,f_j)\ne0
 \tag{39.26}
\]
for all relevant columns. The last conditions may be omitted at native rank one.

Here is an explicit witness that these are nonzero polynomial conditions in the sampled coefficients. Complexify the native module. It becomes a product of \(n\) independent embedding components of dimension \(r'\). The ordinary coordinate variables for each generator are an invertible linear coordinate system on that whole product.

Choose an invertible complex matrix \(B_0\) whose inverse has no zero entry. At each component \(\sigma\), set
\[
 U_\sigma=\operatorname{diag}(\lambda_{\sigma,1},\ldots,
                         \lambda_{\sigma,r'})B_0,
 \qquad V_{1,\sigma}=B_0,
 \tag{39.27}
\]
with all \(N\) values of \(\lambda_{\sigma,i}\) distinct. The ordinary determinant has exactly the \(N\) distinct roots \(-\lambda_{\sigma,i}\). At such a root only one component is singular, and its kernel is spanned by \(B_0^{-1}e_i\), whose coordinates are all nonzero.

After any one native column is deleted, the remaining columns are independent at every component, including that singular component. For each auxiliary \(W_j\), avoid the finitely many corresponding hyperplanes at all roots. Also avoid the spans of the remaining leading columns, if a full leading degree for \(f_j\) is needed. These finitely many proper hyperplanes cannot cover the component space. Thus each replacement determinant is nonzero at every root of \(f\), proving (39.26).

This witness need not be a physical near-isometry. It proves that the polynomial in the independent ordinary sampling variables is not identically zero. Translating the variables for \(U\) by its fixed rounded center does not change that fact.

A determinant has total degree at most \(N\) in its entries. A Sylvester determinant has size \(O(N)\), so the product of the leading-coefficient, discriminant and replacement-resultant tests has total degree \(O_r(N^2)\). A nonzero polynomial of total degree \(d\) vanishes on independent interval samples of size \(H\) with probability at most \(d/H\). For completeness, write it as a polynomial in the last variable: outside the zero set of its leading coefficient it has at most its degree in that variable many roots; induction on the other variables gives the remaining degree contribution. Hence the probability that any of the generic conditions fails is
\[
                                  O_r(N^2/H).
 \tag{39.28}
\]
There is no algebraic-existence assumption hidden in this probability estimate.

## 8. Large primes: nonzero reductions and bounded exceptional support

We first ensure that \(f\) does not become the zero polynomial modulo a large prime. The integer \(\det U\) is nonzero by the physical comparison. By (39.25), it has only \(O_{r,a}(N)\) rational prime divisors greater than \(K_0\).

At each such prime require \(\det V_1\not\equiv0\pmod p\). For fixed \(p,U\), this determinant is a nonzero polynomial in the independent ordinary coefficients of \(V_1\): the free module \(M/pM\) has a basis of \(r'\) native generators, which gives an invertible example. Its degree is \(N\).

An interval coefficient modulo \(p\) has maximal point mass at most \(1/p+1/H\). The same induction used above, with this bound in place of \(1/H\), gives failure probability at most \(N(1/p+1/H)\). Therefore the total loss is
\[
                     O_{r,a}(N^2(K_0^{-1}+H^{-1}))=o_{r,a}(1).
 \tag{39.29}
\]
For every other large prime the constant coefficient \(\det U\) is nonzero; for a divisor of \(\det U\), the leading coefficient \(\det V_1\) is now nonzero. Thus \(f\bmod p\) is a nonzero polynomial for every \(p>K_0\).

Fix choices of \(U,V_1,W_j\) satisfying (39.26)–(39.29), before drawing \(t\). If \(\mathcal F\bmod p\) has ordinary corank at least two, all cofactors vanish. The determinant differentiation formula then gives
\[
                          f(t)=f'(t)=0\pmod p.
\]
Consequently \(p\) divides the nonzero integer \(\operatorname{Res}(f,f')\).

If the ordinary corank is one, the singularity lies at exactly one split degree-one site. If its kernel has zero \(j\)-th native coordinate, deletion of that column leaves a dependence. The dependence survives replacement by \(W_j\), so
\[
                           f(t)=f_j(t)=0\pmod p.
\]
Then \(p\mid\operatorname{Res}(f,f_j)\). These two cases cover every large-prime defect in Section 5.

By (39.25) and the Sylvester determinant bound, all these nonzero integer resultants together have
\[
                         O_{r,a}(N^2\log(2N_0))
 \tag{39.30}
\]
bits. Their large-prime support therefore has at most \(O_{r,a}(N^2)\) members. At each such prime, the already nonzero polynomial \(f\bmod p\) has at most \(N\) roots. The final interval draw of \(t\) hits them with probability at most \(N(1/p+1/T_0)\). Hence the total remaining risk is
\[
                 O_{r,a}(N^3(K_0^{-1}+T_0^{-1}))=o_{r,a}(1).
 \tag{39.31}
\]
The list of exceptional primes is a proof device. Neither that list nor the resultants need be computed by the trial verifier. We have conditioned only on choices made before \(t\); no step assumes independence from small-prime success.

Equations (39.23), (39.28), (39.29) and (39.31) give a fixed positive trial-success probability for all sufficiently large \(n\), at fixed \(r,a\). For example it is eventually greater than \(1/32\).

## 9. Bounded dimensions and exact trial verification

The finitely many smaller degrees do not require an unproved limiting argument. Here \(n,r\) are bounded constants. At every prime there is a positive probability of satisfying the desired local conditions; taking all native matrices invertible is one example. At odd primes the local failure probability is \(O_{n,r}(p^{-2})\), because a single split corank-one site is permitted and the other defects have at least two linear conditions. This summable bound makes the product of the local success probabilities positive.

The constants can be made effective. Choose a fixed cutoff past which the explicit \(C_{n,r}/p^2\) bound applies and its tail is small. Compute the finite product of local success probabilities up to that cutoff. Increase the cutoff until the remaining reciprocal-square tail is small compared with that positive product. Joint near-uniformity modulo the product of those finitely many primes follows by increasing the coefficient box. For intermediate primes use the one-prime bounds and interval errors exactly as above.

More concretely, replace the parameters in (39.13) by
\[
 H=Z^{16},\quad T_0=Z^8,\quad K_0=Z^5,
 \quad D=2^{30}Z^{A+40},
\]
where \(Z\ge N_0\) is a sufficiently large computable constant for these bounded dimensions. The number of exceptional large primes remains bounded, since its logarithmic-height bound is divided by \(\log K_0\). Every large-prime and interval error tends to zero as \(Z\) grows. The physical error remains smaller than the fixed desired relative error. These finitely many constants are absorbed into \(N_0^{O_{r,a}(1)}\); none depends numerically on the original presentation height.

On every trial, compute the Smith form of the ordinary matrix \(\mathcal F\) in the actual basis of \(M\). Require odd determinant and a cyclic cokernel of order \(q>1\). If these tests pass, compute the cyclic generator and the track data as follows.

The coefficient lattice
\[
                            V=\mathcal F^{-1}M
\]
contains \(R^{r'}\), because the columns and rotations of \(\mathcal F\) belong to \(M\). Its quotient by that cube is isomorphic to \(M/\mathcal F R^{r'}\). Smith form gives an integral \(v\) such that \(v/q\) generates this quotient. Its exact order is \(q\), so
\[
                           \gcd(q,v_1,\ldots,v_N)=1.
\]
The standard mark acts on the cyclic group by a unit \(t_*\bmod q\), and \(t_*^n=-1\). It is computed by a Bezout combination of the coordinates of \(v\), or directly in the Smith coordinates.

Writing \(\xi=t_*^{-1}\), the signed shift equation \(J_0v=t_*v\pmod q\) gives
\[
                          v_{j,i}=c_j\xi^i\pmod q,
\]
including the signed seam. Test \(\gcd(c_j,q)=1\) for every track.

The successful local conditions imply these gcd tests. For any \(p\mid q\), the vector \(v\bmod p\) is nonzero, since otherwise \(v/q\) would have order at most \(q/p\). It belongs to the ordinary kernel of \(\mathcal F\bmod p\), whose dimension is one by cyclicity. In the split-field decomposition this is the unique native kernel line. Its every track coordinate is nonzero by the deletion conditions. The coefficient vector of the primitive split idempotent has nonzero entries, since \(p\nmid2n\); equivalently use the geometric progression with unit ratio. Thus \(c_j\not\equiv0\pmod p\) for every track. This proves unit amplitudes even when \(p\) occurs to a high power in \(q\).

Conversely, Smith form and the computed gcds directly certify the required cyclic presentation. No local basis, prime factorization or exceptional-prime list is supplied to the verifier. The near-isometry can also be checked by exact algebraic comparisons of the rational pulled-back Gram with the two scalar multiples in (39.4), using \(s^2=(\det G_M)^{1/N}\).

## 10. Word recovery, clocks and original heights

The exact word map is the composition of the written matrix \(\mathcal F\) with the primitive inclusion \(M\hookrightarrow L\). Its inverse on \(M\) is retained. The objective on coefficient words is precisely
\[
                           G_V=\mathcal F^{\!t}G_M\mathcal F.
 \tag{39.32}
\]
It may retain large original rational denominators. A near-isometry in physical norm is not a bounded-denominator assertion.

For every original first \(x\), equations (39.4) and (39.9) give
\[
          \|\mathcal F^{-1}x\|_2
                   \le\frac{2000N_0}{(1-\varepsilon)D}<\frac12.
 \tag{39.33}
\]
It therefore lies strictly inside the centered coefficient cube. Its label is nonzero: a nonzero integral coefficient vector has length at least one. Two representatives of the same label differ by an integral vector, so there is at most one representative whose coordinates all lie strictly between \(-1/2\) and \(1/2\). Every original first is this centered representative of its own label.

At a supplied label \(k\), compute the actual coefficient word
\[
                              z(k)=[kv]_q/q.
 \tag{39.34}
\]
Then \(\mathcal Fz(k)\) is an original lattice word, and its exact energy is obtained from (39.32). The list of all nonzero labels contains every original first, but its numerical size \(q\) is not charged as a polynomial. The theorem supplies the compact presentation and exact evaluation, not optimization over that list.

All three preprocessing stages—the first independent-vector call, the exact prefix, and the second independent-vector call—use the developed bounded recognized-failure contracts. Allocate total failure at most \(\delta/2\) to them by fresh retries. Conditional on their successful exact outputs, the pencil trials have a fixed positive success probability uniform over the actual input at these parameters. In the growing-dimensional case \(1/32\) is a valid eventual bound; use the effective positive bound of Section 9 in the remaining fixed dimensions. Bounded independent repetitions make pencil exhaustion at most \(\delta/2\). A failed preprocessing stage or exhausted pencil returns recognized failure, not an incomplete presentation.

The output height has a direct bound. Chapter 31 gives a polynomial-height basis of \(M\). Chapter 35's accepted vectors have polynomial original-coordinate height from their actual norm cutoffs and the least eigenvalue bound for the input Gram. Primitive intersections and the true-basis construction have determinant-bounded rational and integer descriptions. The approximate intertwiner requires only polynomially many bits, as shown in Section 4. All sampled coefficients and scalar parameters have \(O_{r,a}(\log(2n))\) bits; rounded target coordinates have polynomial original height.

Consequently every trial matrix, Smith transformation, inverse map and pulled-back Gram has polynomial original height. The quantum costs remain (39.2), and the remaining work is classical polynomial bit work per trial. The exponent on \(\beta\) is fixed: no recursive processing takes a power of a previous input height. The especially small bound (39.5) concerns the quotient modulus; it does not erase the original-height cost of the exact word maps or objective.

This proves Theorem 1.

## 11. When ordinary Euclidean minimization is valid

Suppose \(c>0\) is a common rational step for the original squared grades:
\[
                             q_L(L)\subseteq c\mathbb Z.
\]
One possible choice is the positive rational gcd of the Gram diagonal entries and twice its off-diagonal entries. If
\[
                   \frac{4\varepsilon\mu(L)}{(1-\varepsilon)^2}<c,
 \tag{39.35}
\]
then every ordinary Euclidean first of \(V\) maps to an original first.

Indeed, compare an ordinary first \(z\) with the preimage \(z_0\) of any original first, which belongs to \(M\). The two-sided physical estimate gives
\[
 \|\mathcal Fz\|_L^2
  \le\left(\frac{1+\varepsilon}{1-\varepsilon}\right)^2\mu(L)
  =\mu(L)+\frac{4\varepsilon\mu(L)}{(1-\varepsilon)^2}
  <\mu(L)+c.
\]
It is a nonzero word of \(L\), so its grade cannot lie strictly between the first grade and the next possible grade. It must be an original first.

For an integral unimodular original lattice, use \(c=1\). Minkowski's ordinary cube bound gives \(\mu(L)\le N_0\), whether or not the selected prefix is proper. Taking \(a=3\) gives (39.35) in every allowed dimension. More generally, a known polynomial bound on \(\mu(L)/c\) permits a sufficiently large fixed accuracy exponent.

For an arbitrary rational metric, \(\mu(L)/c\) may be binary-large. No fixed polynomial relative-error choice is asserted to preserve the unweighted minimizer in that case. The exact objective (39.32), and every original first's centered label, remain valid without that extra promise. Even in the integral unimodular case, the corollary still requires optimizing the resulting cyclic lattice; it is not a shortest-vector solver.

## 12. Source attribution and the remaining operation

The constructive source is the peer proof [Nearly isometric cyclic cube frames at fixed native rank](../../research-audits/dyadic-single-row/NEARLY_ISOMETRIC_CYCLIC_CUBE_FRAMES_AT_FIXED_NATIVE_RANK.md), frozen local SHA256 a44367474d7ecc7f73e8bba652d8bfb6eb7d20cafaa6fe20bf051f5815677da0. The linked source at peer checkpoint `1057c52b82eff5938f430e041c1289cb80e0669a` preserves those reviewed bytes. The present development uses the already proved Chapter 35 constant \(2000d\), and the fixed multiplier \(2^{30}\) in (39.13), instead of importing the sharper primary constant used in that source.

The minimum-preserving prefix antecedent is Section 5 of the reviewed [fixed-rank filtration-reset note](../../research-audits/global-unconditional-audit-2026-12-06/FIXED_RANK_BALANCED_DYADIC_BASES_BY_CANONICAL_FILTRATION_RESET.md). Chapters 31 and 35 provide its operative algorithms and all quantum/failure costs. The earlier same-rank cyclic compiler and the unary random-pencil construction are credited in the peer source; no novelty claim about cyclic reduction or local generator selection is needed here.

The output is an input-acquired compact finite quotient, with all track amplitudes units, an exact objective and complete original first-shell coverage. The remaining question is how to select a minimizing label or a minimum-preserving useful section within that quotient. Neither compactness of its binary description nor the near-isometry supplies that selection.

No mathematical program, numerical experiment, test or build was used in this derivation.
