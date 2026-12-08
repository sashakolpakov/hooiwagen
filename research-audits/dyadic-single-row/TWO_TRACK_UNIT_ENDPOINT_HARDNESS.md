# Hardness of the best unit frequency on two marked tracks

Alexander Kolpakov

Let \(n\ge2\) be a power of two and \(D=2n\). An input gives in binary an odd \(Q\), a unit \(\xi\) with \(\xi^n=-1\bmod Q\), and two units \(c_1,c_2\bmod Q\). Its \(D\) steps are \(u_{j,i}=c_j\xi^i\) for \(j=1,2\) and \(0\le i<n\). With centered integer residues, define
\[
 S(k)=\sum_{j,i}([ku_{j,i}]_Q/Q)^2,\qquad
 \lambda(k)=D^{-1}\sum_{j,i}\cos(2\pi k u_{j,i}/Q).
\]
**Theorem.** Exact minimization of \(S\) over \(k\in(\mathbb Z/Q)^\times\) is NP-hard under deterministic polynomial-time disjunctive truth-table reductions. The same reduction applies to returning a maximizing unit frequency for \(\lambda\), or computing its maximum to a requested additive accuracy \(2^{-b}\), with \(b\) polynomial in the source bit length. All the query steps themselves are units, and the computation uses two marked tracks at every branch. A uniform random choice from the deterministic menu gives a single branch with constant one-sided error for the decision reduction.

The source is exact coefficient-Euclidean CVP for a principal ideal \(aR\) in \(R=\mathbb Z[\zeta]\), \(\zeta^n=-1\). Liu, Feng and Pan give integral \(a\ne0,T\in R\), a nonnegative squared threshold \(\Delta\), and a deterministic X3C reduction with distinct integer YES and NO grades. Their rank-two tagging construction also identifies the last successive minimum. Here the tag is read by coprimality of a frequency in an explicitly constructed cyclic quotient. [Liu–Feng–Pan, Theorem 1.1 and §5](https://arxiv.org/html/2608.23828v2#S1.SS1) · [Same-rank cyclic quotient](SAME_RANK_CYCLIC_CUBE.md) · [Rough specialization and its transposed Krylov test](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

## The protected cyclic factor

Write \(q_0\) for squared coefficient length, additively over tracks. Put \(C=\max(\Delta,q_0(T))\). Choose integral \(M\) with \(M^2>1+\max(C,q_0(a))\), and set \(B=M^2+C\). In \(R^2\) put
\[
 l_1=(a,0),\quad l_2=(-T,M),\quad L=Rl_1+Rl_2,
 \quad m=2^n+1,\quad \pi=2-\zeta,\quad K=Rl_1+\pi Rl_2 .
\]
Evaluation \(\zeta\mapsto2\) identifies \(L/K\) with the additive group of \(\mathbb Z/m\), via the coefficient \(y\) of \(l_2\). For \(q_0(w)\le B<2M^2\), every nonzero tag is a signed monomial. Its image in \(\mathbb Z/m\) is a unit. Its optimal first-track cost equals \(\operatorname{dist}(T,aR)^2\), since multiplying by that monomial is an isometry of \(aR\). The least cost over all tags with \(y(2)\) a unit is consequently
\[
 b_* = M^2+\operatorname{dist}(T,aR)^2\le B .
\]
Tag zero may have much smaller cost. The following construction protects the quotient by \(K\) while making at least one branch accept any fixed optimal word. No factorization of \(m\) or prime-supply hypothesis is required.

The matrix \(W_0=[l_1,\pi l_2-l_1]\) gives an \(R\)-basis of \(K\). In that basis \(ml_2\) has coordinates \((h,h)\), where
\[
 h=m/\pi=\sum_{i=0}^{n-1}2^{n-1-i}\zeta^i .
\]
All coefficients of both tracks are units modulo \(m\), including at repeated prime factors.

## A deterministic menu of cyclic quotients

Set \(d_K=[R^2:K]\), \(q=md_K\), so \(qR^2\subset mK\). Put \(H_0=[K:qR^2]\) and \(E_0=H_0(2D)!\). Use the field-generator pencil from the rough specialization with this prescribed \(W_0\). Its deterministic part is recalled here. Choose an odd prime \(p_0\nmid E_0\) by scanning successive primes. Since \(K/q\subset H_0^{-1}R^2\), add \(qE_0\) times an integral matrix to \(W_0\) to make its quotient by \(q\) equal to the companion of \(Z^2-p_0\) modulo \(p_0^2\). Then add \(v q E_0p_0^2\operatorname{diag}(\zeta,2\zeta)\). Among \(D(D-1)+1\) successive integers \(v\) some makes the ordinary characteristic discriminant nonzero, by its nonzero leading term. Call the resulting matrix \(W\), put \(A=W/q\) and \(X=H_0^2 A\). Eisenstein at any prime above the unramified \(p_0\) gives field degree two over \(\mathbb Q(\zeta)\). Distinct ordinary eigenvalues then give \(\mathbb Q[X]\) degree \(D\). The inclusions \(R^2\subset K/q\subset H_0^{-1}R^2\) imply \(X\) preserves both \(R^2\) and \(K\). All changes were by columns in \(mK\).

Let \(F_t=qt\,\mathrm{Id}+W\), \(P(t)=[K:F_tR^2]\) with oriented determinant before taking absolute value. This integral polynomial has degree \(D\) and leading coefficient \(H_0\). Set \(E_1=E_0|\operatorname{disc}(\operatorname{char}_{\mathbb Q}(H_0 A))|\). At primes dividing \(E_0\), \(P(0)\) is a unit since \(W_0\) is a local basis and the perturbations vanish on reduction in \(K\). At primes outside \(E_1\), \(q^{-1}K\) is locally the coefficient module and \(A\) has separable ordinary characteristic polynomial, so \(F_t\) has cokernel of mod-prime dimension at most one. Thus whenever \(\gcd(P(t),E_1)=1\), the finite group \(K/F_tR^2\) is additively cyclic. Its order is \(Q_0=|P(t)|\).

For a nonzero \(w\in L\) through \(B\), the integer
\[
 d_w=[K:\mathbb Z[X]mw]\le
 (m^2 B)^{D/2}\max(1,\|X\|_{\rm op})^{D(D-1)/2}/\operatorname{covol}(K)
\]
is finite by the degree-\(D\) field property and bounded by Hadamard on the Krylov columns. Compute a common integer upper bound \(Y\ge2\) by rounding up with a rational upper norm. Set \(H=3D(1+\lceil\log_2Y\rceil)\). The \(D\) integral determinants
\[
 d_i=|\det[e_i,X^{\mathsf T}e_i,\ldots,(X^{\mathsf T})^{D-1}e_i]|>0
\]
are computed once in ordinary coefficient coordinates. Take the positive progression modulus \(b=m E_1 H!\prod_i d_i\). Deterministically find \(t_0\bmod b\) with \(\gcd(P(t_0),b)=1\). At primes dividing \(E_0\), zero works. At every other prime dividing \(b\), \(p>2D\) and \(P\) is nonzero modulo \(p\), hence some integer \(0,\ldots,D\) avoids its roots. For each candidate \(j\) and remaining modulus \(N\), remove the good primary part \(N/\gcd(N,P(j)^{\lceil\log_2(2N)\rceil})\), assigning \(t_0=j\) on that part. Use modular powering and CRT. This is the factor-free coprime partition of the same-rank pencil.

Try the \(H\) consecutive progression points \(t=t_0+(J+j)b\), \(0\le j<H\). Increase \(J\) once so each scale \(s=qt\) satisfies \(s\ge100(B+1)\), \(\rho=\|W\|_{\rm op}/s\le1/[100(B+1)]\), and \(Q_0>1\) by the determinant lower bound. For every fixed capped \(w\ne0\), at most \(D\log_2 Y\) branches have \(\gcd(P(t),d_w)>1\). Indeed every prime of \(d_w\) dividing \(b\) was removed. Any other prime \(p\) exceeds \(H\), the \(H\) arguments are distinct modulo \(p\), and \(P\) has at most \(D\) roots there. On every remaining branch \(mw\) generates \(K/F_tR^2\): the index of its Krylov image divides both \(d_w\) and \(Q_0\), and \(X\) on the cyclic quotient is ordinary scalar multiplication. This is a per-witness statement. All matrix sizes, indices' bit lengths, the numerical number \(H\) of branches, and the lengths of \(H!\), \(b\) and the chosen \(t\)'s are polynomial in the source bit length. No branch is required to have a rough order. [Field pencil and index bound](ROUGH_CYCLIC_CUBE_QUOTIENT.md#one-endomorphism-with-a-field-of-degree-d) · [Coprime partition](SAME_RANK_CYCLIC_CUBE.md#removing-the-exceptional-rational-primes-without-factoring)

## Every step is a unit

Write \(F=F_t\). Obtain a generator \(z\) of \(K/FR^2\) by integer Smith form. Put \(u_0=Q_0F^{-1}z\). For \(p\mid Q_0\), \(u_0\ne0\bmod p\) since \(u_0/Q_0\) has additive order \(Q_0\). The commuting endomorphism \(X\) acts on this quotient by an integer, so \(Xu_0\equiv c u_0\bmod Q_0\). If \((u_0)_i=0\bmod p\), every column of the transposed Krylov matrix for \(e_i\) pairs to zero with \(u_0\bmod p\), contrary to \(p\nmid d_i\). Hence every entry is a unit modulo \(Q_0\).

The extension \(L/FR^2\) is cyclic of order \(Q=mQ_0\) since its kernel and quotient have coprime cyclic orders. A generator is \(z'=mz+Q_0 l_2\), giving \(u=Q F^{-1}z'\in\mathbb Z^D\). Modulo \(Q_0\) its coordinates are \(m^2u_0\), since \(Q_0mF^{-1}l_2\) is integral. At the primes of \(m\), \(F\) in the \(W_0\)-coordinates is the identity modulo \(m\), so \(mF^{-1}l_2\equiv(h,h)\bmod m\) in the localization at those primes. Thus
\[
 u\equiv Q_0^2(h,h)\pmod m .
\]
Every entry of \(u\) is a unit modulo \(Q\). The action of \(\zeta\) on the cyclic group is an automorphism, so unwinding the negacyclic shift presents the two tracks as progressions with the same unit ratio \(\xi\), with \(\xi^n=-1\). The coefficients, ratio and all lifts are obtained by rational linear algebra and modular arithmetic.

For a label \(k\) of a word \(w=xl_1+yl_2\), its residue modulo \(m\) is \(Q_0^{-1}y(2)\). In particular a unit frequency always gives a word with unit tag. Conversely every fixed capped word of unit tag has a unit frequency on more than two-thirds of the branches: \(mw\) generates the subgroup of order \(Q_0\) on those branches. This proof needs neither simultaneous retention of all short words nor unit residues for arbitrary sums of coordinate steps.

## Decision gap and rejected branches

On branch \(t\) the centered cube vector \(v(k)=([ku_i]_Q/Q)_i\) satisfies \(w=Fv(k)\in L\). If \(k\) is a unit then \(q_0(w)\ge b_*\). On a branch retaining an optimal word its preimage under \(F\) has squared norm at most \(b_*/[s^2(1-\rho)^2]<1/16\), so is already centered. For every \(k\),
\[
 s^2(1-\rho)^2 S(k)\le q_0(Fv(k))\le s^2(1+\rho)^2 S(k).
\]
Consequently the minimum of the branch-scaled unit minima \(s^2 S(k)\), over all branches, rounds to \(b_*\).

For the cosine endpoint let \(E(k)=D(1-\lambda(k))/(2\pi^2)\). On the centered cube \(4S/\pi^2\le E\le S\) and \(S-E\le(\pi^2/3)S^2\). On a good branch \(s^2E\le b_*/(1-\rho)^2\). On *any* branch with \(s^2 E\le B+1/2\), one has \(S\le3(B+1)/s^2\) and \(s^2(S-E)<1/100\); the same lower grade bound gives \(s^2E\ge b_*/(1+\rho)^2-1/100\). Every larger endpoint cost exceeds \(b_*+1/2\). Thus minimizing the branch-scaled unit endpoint costs and rounding again gives \(b_*\). For a decision use cutoff \(M^2+\Delta+1/2\), or take the OR of the individually rounded threshold decisions. Rational evaluation of \(\pi\) and of the endpoint comparisons to scaled error \(<1/8\) preserves the gap. An absolute eigenvalue error \(1/(16Ds^2)\) suffices with polynomially many binary digits. Thresholds for a decision oracle can equivalently be rounded to dyadic rationals inside this margin. A unit endpoint frequency can be checked by exact gcd, then evaluated to this precision. All \(H\) queries, including unsuccessful ones, are charged. [Cayley cosine estimates](CYCLIC_CAYLEY_SPECTRAL_GAP.md#transferring-the-integer-energy-gap)

This establishes hardness for selection in the primitive-frequency sector. An unrestricted first minimum or second adjacency eigenvalue also considers nonzero frequencies divisible by a prime of \(m\). These include the tag-zero kernel that the source reduction deliberately leaves available.

### Supplying the unrestricted first shell

The query maker can supply the full first shell on the hard source family. In the notation of Liu–Feng–Pan's §3.2 the generator is \(a=2P\zeta+2h(\zeta^2)\). The \(W\) terms of \(h\) have unit coefficients on distinct sites, and \(P\ge9W+1\) on nontrivial X3C instances. Thus \(q_0(a)=4(P^2+W)\). For any nonzero \(x\) other than a signed coefficient axis,
\[
 q_0(ax)\ge4(P-W)^2q_0(x)\ge8(P-W)^2>4(P^2+W).
\]
The homogeneous ideal has exactly the orbit of \(a\) at its first grade. In \(L\), all nonzero-tag words cost at least \(M^2>1+q_0(a)\). The source grades are integral. The query distortion separates \(q_0(a)\) from every higher grade since \(q_0(a)<B\) and \(\rho\le1/[100(B+1)]\). The \(2n\) vectors \(F^{-1}\zeta^j l_1\) have equal energy by scalar isometry, each has norm below \(1/2\), and their labels are distinct because their pairwise distances are below one. These nonzero nonunit labels and their physical words can be computed using the Smith chart. Thus the unit-sector queries can be accompanied by their entire unrestricted first shells. The promise that every affordable nonzero word has unit label fails on these queries. [Source generator and coefficient bounds](https://arxiv.org/html/2608.23828v2#S3.SS2)
