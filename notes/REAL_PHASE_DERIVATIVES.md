# Repeating a Galois test on the source phase

A missed target for a split-prime ideal can be recovered by testing a Galois difference of its phase. This difference can lie in a small prime-generated group even when the phase itself lies outside the group. A single inverse step costs a polynomial factor at the precision needed to recover a short word. Several tests on the same phase can be intersected before any solutions are listed.

Use the native power-of-two field of degree \(n\ge4\), \(R=\mathbb Z[X]\), \(X^n=-1\), \(T=\mathbb Z[X+X^{-1}]\), \(\pi=1-X\), and \(P=(p,X-\omega)\). Take \(M=2^k>2\sqrt B\) and \(J=kn+2\). Write \(Q=R/(\pi^J)\) and \(U=Q^\times\). Complex conjugation and \(\sigma(X)=X^5\) preserve the defining ideal. For \(z\in U\) put \(D(z)=z/\sigma(z)\). This is a homomorphism of finite abelian groups.

## A repeatable search

Start with a written subgroup \(H\subseteq U\), for example phases computed from the native ideal and its conjugate, or the modular images of units supported on a specified prime set. For each of the two translated sources of a word, allow its phase to belong to
\[
                 H\ \cup\ D^{-1}H\ \cup\cdots\cup\ D^{-j}H.
\]
An inverse denotes the full preimage. The two phases can occur at different depths. Keep earlier sets even if \(\sigma\) moves the input prime and the sets are not nested. [Acquiring initial phases](REAL_SOURCE_PHASES.md)

Each retained class \(z\) with \(v_\pi(z-1)=1\) or 2 gives a candidate slope
\[
       u=(X-X^{-1})z/(z-1)-X \pmod{MR}.
\]
Test that it lies in \(T/MT\). The two spare digits in \(J\) suffice because \(X-X^{-1}\) has valuation two. One may first impose \(z\bar z=1\) in \(Q\). All true phases satisfy this equation. Write the word as \(f=a+Xb\) with \(a,b\in T\). For one of \(e=0,p\), the two translates \(f+eX,f+p+eX\) have common unit denominator \(b+e\). Dividing by this real denominator preserves each phase. The two slopes give \(b+e=p/(u_2-u_1)\), \(a=u_1(b+e)\) modulo \(M\). Center the physical coefficients and check the native congruence and original energy. This includes every word through \(B\) whose translated phases satisfy the tested conditions. [Joint price and modulus](REAL_SLOPE_CUT_JOIN.md)

For any written unit \(d\), the unit solutions of \(z=d\sigma(z)\), if any, form one coset of \(U^\sigma\). Put \(b_0=\lceil J/n\rceil\). Reduction from \(R/2^{b_0}R\) onto \(Q\) commutes with \(\sigma\) and surjects on the additive cokernels of \(\sigma-1\). A finite group endomorphism has equally large kernel and cokernel. In the coefficient basis the signed permutation \(\sigma\) has two positive cycles, at \(1,i=X^{n/2}\). At each of the other \(\log_2 n-1\) valuations of the coefficient index there are two negative cycles. Indeed powers of 5 give the residues that are 1 modulo 4 at the corresponding dyadic conductor. The two cycles correspond to the two odd residue classes modulo four, with a shift of the exponent by \(n\) negating the physical coefficient. This shift is reached when each cycle closes. A positive cycle contributes \(2^{b_0}\) choices and a negative one contributes two. Thus
\[
                         |U^\sigma|\le 2^{2b_0}(n/2)^2.
\]
Through polylogarithmically many inverse steps, the full list and its two-translation join have quasipolynomial cost when \(M\) is polynomial in the input size and \(H\) has quasipolynomial size. The guarantee for a shortest word requires that its phases be covered within these steps.

## Computing the joint list before expanding any single one

Take written tests \(F_i(z)\in c_i H_i\), where \(F_i\) acts in additive exponent coordinates by a written sum or composition of Galois operators. Iteration counts can be given in binary. The groups \(H_i\) are given by generators. This includes \(D^j\), the unit norm test and comparison with an input-dependent coset. **Emptiness and the exact number of simultaneous phase solutions are computable in polynomial bit time** in \(J,n\) and the written data. Listing all \(W\) joint phase solutions costs a further \(W\) times a polynomial in these parameters. This count includes phases that a subsequent slope or physical check discards.

Indeed, put \(g_s=1+\pi^s\), \(1\le s<J\). Every unit has a unique expression with exponents zero or one on this ordered list. At depth \(s\), multiply by \(g_s^{-1}\) if necessary to remove the leading digit. Each successive residue quotient is binary. Record the digits of \(g_s^2\), all at strictly later positions. The integral relations \(2e_s-\operatorname{digits}(g_s^2)\) have triangular matrix of determinant \(2^{J-1}=|U|\), so they give a complete presentation of \(U\). Local multiplication, inversion and sifting use polynomial-bit arithmetic in the power basis modulo \((\pi^J)\). Sift the images of the generators to obtain the matrix for each automorphism. Reduce the new vectors modulo the triangular relations after each matrix product or squaring. The reduced entries are binary.

Preimage and intersection are linear congruences on one common exponent vector. Apply integer normal forms to the stacked system, with separate unknown exponents for each target subgroup and relations for each congruence. Project the integral solution lattice onto the common exponent vector. Hermite normal form gives polynomial-bit bases and a particular solution when one exists. For the homogeneous system, the projected lattice \(A\) contains the relation lattice \(L\). The exact count in the nonempty case is \([A:L]\). Triangular representatives of \(A/L\) enumerate each solution once. This prices deep iterates directly, including when intermediate preimages are large. For a union of separately specified tests, charge its number of branches.

## Size of deeper inverse layers

Write \(n=2^\ell\). A nonempty fiber is one coset of the kernel. The following bound applies before the reality and norm filters.

Put \(\log_+ x=\max(0,\log_2 x)\). For all \(j,b_0\ge1\) the logarithm to base two of \(|\ker D^j|\) is at most
\[
 O\left(b_0+j\big(1+\log_+(n b_0/j)\big)
               +j\big(1+\log_+(n/j)\big)^2\right).                 \tag{*}
\]
One can also cap the logarithm by \(J-1\). To prove (*) it suffices to use the full rational modulus \(2^{b_0}\). The surjection \((R/2^{b_0}R)^\times\to Q^\times\) commutes with \(D^j\), so it surjects also on its cokernels. On finite abelian groups the kernel and cokernel of an endomorphism have the same size.

First consider the additive action on \(R/2^aR\) for \(a\ge1\). The basis elements \(1\) and \(X^{n/2}=i\) are fixed. For each \(0\le b\le\ell-2\), the exponents \(t\) with \(0<t<n\) and \(v_2(t)=b\) give two negative signed cycles of length \(n/2^{b+2}\). Indeed if \(X^t\) has order \(2^s\), \(s=\ell+1-b\ge3\), multiplication by five on its exponent has order \(2^{s-2}\), and its halfway power sends \(X^t\) to \(-X^t\). This follows from \(v_2(5^{2^j}-1)=j+2\). Modulo the sign there are two orbits, distinguished by the odd exponent modulo four. At \(s=3\) the signed cycles each have length one. The additive kernel of \((1-\sigma)^j\) therefore has exact logarithm
\[
      D_a(j)=2a+2\sum_{b=0}^{\ell-2}\min(j,a\,2^b).
\]
On a negative cycle of length \(d\), identify the coordinates with \(\mathbb Z_2[Z]/(Z^d+1)\). Multiplication by \(1-Z\) is a uniformizer with residue field of size two and \((2)=(1-Z)^d\) as ideals, also for \(d=1\). Modulo \(2^a\), its \(j\)-th power has kernel of size \(2^{\min(j,ad)}\). In particular \(D_a(j)=O(a+j(1+\log_+(na/j)))\) by summing the short cycles geometrically. Put \(D_0(j)=0\).

Now filter the unit group of \(R/2^{b_0}R\). If \(b_0\ge3\), dyadic logarithm and exponential on \(1+4R_2\) and \(4R_2\), with \(R_2=\mathbb Z_2[X]/(X^n+1)\), are mutually inverse, commute with \(\sigma\), and take the subgroup \(1+2^{b_0}R_2\) onto \(2^{b_0}R_2\). These statements follow from convergence of the usual series on \(4R_2\). Consequently the contribution from \(1+4R_2\) modulo \(2^{b_0}\) is \(D_{b_0-2}(j)\). For \(b_0\ge2\) there is also a layer \((1+2R_2)/(1+4R_2)\) isomorphic via \(1+2x\mapsto x\bmod2\) to the additive \(R/2R\), contributing \(D_1(j)\). For \(b_0=2\) only the latter layer is present. For \(b_0=1\) neither layer is present. In an equivariant short exact sequence the kernel in the middle has size at most the product of the two outside kernel sizes.

The remaining characteristic-two units can be handled without charging all their elements. For dyadic \(d\) put \(B_d=\mathbb F_2[Z]/(Z^d-1)\), with \(\sigma Z=Z^5\). Squaring on \(B_{2d}^\times\), with the image identified by the substitution \(Z^2\), surjects equivariantly onto \(B_d^\times\). Its kernel is \(1+(1+Z^d)B_{2d}\). This ideal squares to zero, the multiplier \(1+Z^d\) is fixed, and multiplication by it identifies additive \(B_d\) equivariantly with the square-zero ideal. Thus the characteristic-two unit contribution is bounded in logarithm by
\[
       \sum_{d=1,2,4,\ldots,n/2}\ \sum_{\mathcal O}
                       \min(j,|\mathcal O|),
\]
where \(\mathcal O\) ranges over the cycles of multiplication by five on \(\mathbb Z/d\mathbb Z\). In fact each additive permutation cycle has dyadic length \(L\), so its binary module is \(\mathbb F_2[Z]/((Z-1)^L)\). At \(d=1,2,4\) all exponents are fixed. At larger \(d\), additive orders \(1,2,4\) give four fixed coordinates, and order \(2^s\), \(3\le s\le\log_2 d\), gives two cycles of length \(2^{s-2}\). The terms for \(d\le j\) sum to at most \(2j\). Each larger \(d\) contributes \(O(j(1+\log_2(d/j)))\), hence the full sum is \(O(j(1+\log_+(n/j))^2)\). Combining the layers gives (*).

At the native recovery precision \(J=O(n\log n)\), including the two guard digits, one has \(b_0=O(\log n)\). Every \(j=o(n/\log\log n)\) gives \(\log_2|\ker D^j|=o(n)\): the term \((j/n)(1+\log_+(n/j))^2\) tends to zero and \(j\log(2b_0)/n\) also tends to zero. In particular one may take \(j=\lfloor n/(\log\log n)^2\rfloor\) for all sufficiently large \(n\). With a subexponential written panel this gives a deterministic subexponential local renewal computation. Polylogarithmic depth gives quasipolynomial local cost. For a fixed pair of translations the squared list size also remains subexponential in this regime. Selecting a small initial group that covers a winning pair at an affordable depth remains necessary.

## What exhaustion costs

Every local Galois action is trivial on each two-element quotient of the successive principal unit groups. Thus \(D\) takes the \(s\)-th unit filtration group into the next one, and \(D^{J-1}(U)=\{1\}\). Every short word is eventually covered with both translations. Full exhaustion is expensive. For every one of the \(M^{n/2}\) real residues \(u\), CRT gives an integral lift with \(u+X\in P\). Its actual unitary phase reconstructs that residue. A uniform quasipolynomial bound needs coverage while the joint phase lists are still small, or a way to select a winning word without listing their full contents.

## Native check

At \(n=8,p=337,\omega=191,M=8\), use the common cap 15 for the original group and its enlargement. The initial one-pair group produces 48 real slopes. Testing both prescribed translation choices gives best squared length seven. One inverse step gives 256 slopes, of which 24 occur in the first list. Using their union returns \((-1,0,0,-1,0,0,0,-2)\), of squared length six. In the winning pair at \(e=0\), the slope \((5,6,1,5)\) is present only in the first list, and \((0,6,0,5)\) only in the added list. The latter admits a phase with derivative \(-1\). Independent native enumeration excludes all nonzero energies through five in 51 nodes. LLL already gives six here. The fixture was selected after screening small split primes. The comparison holds the translations, energy cap and reconstruction rule fixed. Run the replay with `--verify-brute` to compare both generated sets against all 4,096 real slopes. [Executable comparison](../code/experiments/real_phase_derivative.py)
