# Boolean information in norms of unary words arbitrarily close to the first minimum

Alexander Kolpakov

For every fixed \(0<\eta<1\) there is a polynomial-time randomized many-one reduction from Independent Set to a word problem on one integral ideal \(I\) in the dyadic ring \(R_n=\mathbb Z[X]/(X^n+1)\), with the ordinary Euclidean coefficient metric. The additional tests use only the integer
\[
                       A(x)=\gcd\!\left(|N(x)|,\prod_{i=1}^s P_i\right)
\]
at named rational primes. On a NO graph no word of any length passes the tests. On a YES graph, with probability \(1-o(1)\), a word passes with
\[
                      0<q_0(x)\le (1+n^{-1+\eta})\mu(I).
\]
Here \(\mu\) denotes squared length. The reduction uses no shortest-vector queries and produces a public numerical cap \(n\). The stronger YES assertion concerns the energy of a witness relative to the actual minimum. The public cap can exceed that relative bound. A second construction below supplies a public cap strictly below \(1.8\mu(I)\) on a random unary prime ideal with high probability.

## A chain of scalar congruences

Write \(s\) for the number of graph vertices and handle bounded \(s\) directly. Set \(Y=2^{4s}\), and choose a fixed integer \(K>6/\eta+6\). Take the least dyadic \(n\ge(s+2)^K\) and \(T=\lfloor n/(s+2)^3\rfloor\). Sample \(T\) independent panels. Each contains \(s\) independent uniform rational primes \(P\in[Y,2Y]\) with \(P\equiv1\bmod 2n\), and one uniformly random primitive \(2n\)-th root \(u\bmod P\) for each. A panel imposes \(x(u)=0\bmod P\) at all its sites. Start \(I_0=R_n\) and intersect with successive panels to obtain \(I_1,\ldots,I_T\).

The dyadic interval contains \(\gg_K Y/(n\log Y)\) eligible primes by Siegel–Walfisz, since \(2n\le(\log Y)^{K+2}\) for large \(s\). Sample uniformly in the progression and certify primality. Powering a random nonzero element to \((P-1)/(2n)\) and checking that its \(n\)-th power is \(-1\) samples the desired root with acceptance probability \(1/2\). Sampling takes polynomial expected time, and a polynomial cutoff makes any abort over all panels negligible. For example, allow \(s^{K+4}\) trials at each prime and root, including uniform integer sampling with a binary rejection cutoff. Rejecting duplicate rational primes in the whole chain loses at most \(O((Ts)^2 n\log Y/Y)=o(1)\). Probability calculations use independent draws before discarding collisions. On sampling failure output a fixed NO instance. [Siegel–Walfisz, Koukoulopoulos, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

Every \(I_j\) has index at most \(D=(2Y)^{Ts}\) in \(\mathbb Z^n\), with \(\log D=O(n/s)\). For large \(s\), \(2^n>D\). Two distinct points of \(\{0,1\}^n\) have the same residue modulo \(I_T\); their nonzero difference has squared length at most \(n\). The successive positive integer minima \(\mu_j\) increase weakly from one, and
\[
                 \sum_{j<T}\log(\mu_{j+1}/\mu_j)=\log\mu_T\le\log n.
\]
Choose \(j\) uniformly from \(0,\ldots,T-1\), independently of the panels. For every chain the probability of \(\mu_{j+1}/\mu_j>1+n^{-1+\eta}\) is at most
\[
       \frac{\log n}{T\log(1+n^{-1+\eta})}=O(s^3\log n/n^\eta)=o(1).
\]
This chooses the stage without knowing any lattice minimum. In the output it suffices to generate the prefix through the tested panel.

## All patterns on the current panel

Name the primes \(P_1,\ldots,P_s\) and roots of the panel following \(I_j\). For \(S\subseteq[s]\), impose only its sites on \(I_j\), giving an ideal between \(I_{j+1}\) and \(I_j\). Fix a shortest vector \(x_S\) by a mathematical tie rule depending only on this ideal, such as lexicographically least coefficients at its minimum. The proof uses these witnesses without constructing them. Each has squared length at most \(\mu_{j+1}\le n\), and each selected rational prime divides its field norm. For \(i\notin S\), condition on the previous panels and the primes and roots named by \(S\), before conditioning on stage quality or global distinctness. Then \(x_S\) is fixed and \(P_i\) is fresh. Normalized Parseval and arithmetic-geometric mean give \(1\le |N(x_S)|\le n^{n/2}\). The fraction of eligible rational primes dividing this norm is at most
\[
        O_K\!\left(\frac{n\log n}{\log Y}\cdot
                            \frac{n\log Y}{Y}\right)
                  =O_K(n^2\log n/Y).
\]
A union bound over \(s2^s\) incidences is \(o(1)\). It excludes divisibility at any prime ideal above an unselected rational prime. No independence between witnesses is needed. The good stage, distinct primes and this simultaneous event hold together with probability \(1-o(1)\). On it every subset has a word within the relative bound, shortest in its own specified subideal, satisfying
\[
                         A(x_S)=\prod_{i\in S}P_i .                       \tag{1}
\]
If access to a shortest-vector oracle is available, a positional perturbation makes the minimizing autocorrelation canonical, with polynomial bit length and the original grade ordered first. The same argument applies word for word to this tie rule and gives one oracle call per requested pattern; all tied outputs share the same absolute norm. [Canonical profile and distinct-prime readout](../lee-local-density/ADAPTIVE_PRIMARY_PROFILE_GUARDS.md)

The ideal \(I_j\) can be written as \((M,X-\xi)\). Take \(M\) the product of the earlier primes and \(\xi\) the CRT lift of their roots. Its bit length is \(O(n/s)\). For an empty prefix use \(I_0=R_n\). All reported prime and lattice data have polynomial size. Module rank is one.

## Testing Independent Set with one gcd

For requested independent-set size \(1\le k\le s\), require
\[
       A(x)\ge Y^k,\qquad P_iP_j\nmid A(x)\quad
                                \text{for every graph edge }\{i,j\}.
\]
Any passing word gives an independent set of at least \(k\) vertices: its dividing-prime set is independent, and \((2Y)^{k-1}<Y^k\). Conversely (1) supplies a passing witness at the stated grade for any independent set of size \(k\). The computed field norm is an ordinary integer determinant, so a supplied word and all tests have deterministic polynomial verification cost.

Consequently the total decision language using the supplied cap is in NP and is NP-hard under one-sided randomized polynomial reductions. The same reduction distinguishes the promise YES case of a witness within \(1+n^{-1+\eta}\) of the unrestricted minimum squared length from the NO case of no passing nonzero word at any length. A black-box promise decider can err on the rare unsuccessful YES reductions. The ordinary word problem at the supplied cap has perfect NO soundness. At every good output, different subsets give distinct absolute field norms and Hermitian profiles. At least \(2^s/n\) patterns occur at one common integral grade in this narrow interval, by pigeonhole. The argument does not compute that grade.

All these witnesses are Voronoi relevant for \(I_j\). Indeed, if a word \(y\ne\pm x\) of no greater length lay in \(x+2I_j\), both \((x+y)/2,(x-y)/2\) would be nonzero words of \(I_j\) whose squared lengths sum to at most \(q_0(x)<2\mu_j\). This contradicts minimality. The standard parity-coset criterion now gives relevance. [Voronoi criterion and near-first profiles](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md)

The quasi-polynomial question for unrestricted shortest-vector search allows no tests on \(A(x)\). Formula (1) makes all prescribed subsets affordable near the minimum. Which subset an unrestricted first vector realizes is a different quantity. Positive divisibility can be imposed by taking a subideal; the simultaneous edge exclusions and cardinality threshold do not follow from that operation.

## A supplied cap on one prime ideal

For this separate variant take dyadic \(n\) between \((s+2)^5\) and \(2(s+2)^5\), put \(D_0=2^{16}\), \(X=D_0^n\), and sample a split prime \(p_0\in[X,2X]\) and a primitive root \(u_0\bmod p_0\) as above. Output the kernel of evaluation at this root. Set
\[
       B_-=\frac{58}{1000}nD_0^2,\qquad
       B=\left\lfloor\frac{103}{1000}nD_0^2\right\rfloor .
\]
Use one further panel of \(s\) primes near \(Y=2^{4s}\). Counting disjoint unit cubes centered at integer vectors in the ball of squared radius \(B_-\) bounds their number by \(V_n(\sqrt{B_-}+\sqrt n/2)^n\), where \(V_n\) is unit-ball volume. Since \(\sqrt{2\pi e}(\sqrt{.058}+1/(2D_0))<1\), this is \(X\exp(-\Omega(n))\) by Stirling. Each nonzero vector excludes only rational primes dividing its nonzero norm, of absolute value at most \(B_-^{n/2}\). It excludes \(O(\log n)\) rational primes in \([X,2X]\). Comparison with the \(\gg X/(n\log X)\) eligible primes proves \(\mu(I)>B_-\) with probability \(1-\exp(-\Omega(n))\), simultaneously for every site over the base prime.

Every panel subideal has covolume \(V\le2X(2Y)^s=X\exp(o(n))\). Its periodic sphere packing gives
\[
          \mu \le 4\,\Delta_n^{2/n} V_n^{-2/n} V^{2/n},
\]
where \(\Delta_n\) is the optimal packing density in dimension \(n\). The Kabatiansky–Levenshtein bound implies \(\Delta_n\le2^{-.598n}\) for sufficiently large \(n\). Every subset ideal therefore has minimum at most \(B\) for large \(s\), since \(4\cdot2^{-1.196}/(2\pi e)<.103\). On the good base event \(B/\mu(I)<103/58<1.8\). The held-out-prime proof of (1) applies with the public \(B=O(n)\) in place of \(n\). All masks are realized through the same supplied cap. Its validity as a near-first cap holds with high probability over the base prime. The graph exclusions reject every NO instance at every cap. [Sphere-packing bound and normalization](https://arxiv.org/abs/1212.5966) · [Related counting for canonical unitary ideals](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md)

## A first shell whose entire divisor set is empty

On the chain construction, a metric chosen using the past alone can isolate one exact first profile. In \(H=x\bar x\) let \(H_j\), \(1\le j<n/2\), be the independent nonconstant power-basis coefficients. They satisfy \(|H_j|\le q_0(x)\). Put \(b=4n+1\), \(U=\sum_{1\le j<n/2}b^{j-1}\), \(F(x)=\sum b^{j-1}H_j(x)\), omitting the trivial degrees with no nonconstant lag. For rational \(0<\delta\le \min(n^{-2},1/[10(n+1)])\) use \(q'=q_0+\delta F/U\). It is an invariant positive rational Gram of polynomial bit length, lying between \((1-\delta)q_0\) and \((1+\delta)q_0\). Since \(\mu_j\le n\), every first word of \(q'\) comes from the first grade of \(q_0\). Balanced digits distinguish every profile there, so all minimizers have one common \(H\) and one absolute norm. This norm depends on the previous panels and is independent of the current one. With probability \(1-o(1)\) all the current primes miss it. On the same draw, (1) and the metric inequalities retain every requested pattern within \(1+2n^{-1+\eta}\) of the new squared minimum, for sufficiently large \(n\). Thus even choosing among all ties at the exact first grade of this particular marked Gram cannot recover a prescribed nonempty mask. Changing the metric using the graph is still available. [Invariant positional perturbation](../../INVARIANT_SEARCH_TO_VALUE.md)

On the public-cap construction one can bound the index cost of imposing an edge exclusion on the entire ball. Take any integral sublattice \(J\subset I\), with any dependence on the panel or graph. Intersect \(J\) with the two distinguished sites over a forbidden pair \(P_i,P_k\). The intersection has covolume at most \(p_0[I:J]P_iP_k\). Since the limiting packing coefficient \(4\cdot2^{-1.196}/(2\pi e)\) is strictly below .103, some absolute \(c>0\) works as follows. If \([I:J]P_iP_k\le\exp(c n)\), the packing estimate supplies a nonzero intersection word through the public cap \(B\) for large \(n\). Its integer norm is divisible by both primes. Thus wholly removing this one forbidden pair through that cap by homogeneous membership requires index \(\exp(\Omega(n))\), as \(\log(P_iP_k)=o(n)\). This argument controls whole-cap exclusion; an index of exponential numerical size can itself have polynomial bit length.

The same first-shell separation works in the unweighted coefficient norm on an integral ideal. Put \(a=64(n+1)\), \(c=\sum_{j=1}^{n/2-1}a^j X^j\) and \(b=a^n+c\). Output \(bI_j\). Multiplication by \(b/a^n\) differs from the identity in operator norm by at most \(2a^{-n/2-1}\); hence the first grade is selected among the original \(q_0\)-minimizers and all previously realized patterns stay within \(1+2n^{-1+\eta}\) in squared length for large \(n\). On the original first grade the exact cost is
\[
 a^{2n}q_0(x)+2a^n\sum_{j=1}^{n/2-1}a^jH_j(x)+q_0(cx).
\]
The middle integer reading distinguishes every different first profile by bounded digits. The last summand lies between zero and \(4na^{n-2}<a^n\) on that grade and cannot change this ordering. All shortest words on \(bI_j\) thus have the same absolute norm. The fixed \(N(b)\) has \(O(n^2\log n)\) bits. The same prime-divisor bound excludes it, and the winning norm before multiplication, from every current prime with probability \(1-o(1)\). Witnesses \(b x_S\) retain exactly their original masks. This yields an unweighted unary ideal on which all \(2^s\) masks occur arbitrarily near the minimum while every exact minimizer has the empty mask. The ideal and the common multiplier are independent of the graph edges.

## What an additive tag can enforce at every length

Let an integer submodule of \(R_n\oplus\mathbb Z^a\) describe allowed source words and tags. Write \(K\) for its source words at tag zero. At every attained tag, the source words form one coset \(x_0+K\). If every nonzero word of even one such coset obeys all forbidden-edge tests at every length, the set of vertices \(i\) with \(K\subseteq P_iR_n\) must be a vertex cover.

Indeed, if \(K\not\subseteq P_iR_n\), complete splitting gives a site over \(P_i\) at which the additive image of \(K\) is all of the prime field. Some \(k_i\in K\) cancels \(x_0\) there. If both endpoints \(i,j\) of a forbidden edge have this property, ordinary integer CRT coefficients give \(k\in K\) equal to \(k_i\) modulo \(P_iK\) and to \(k_j\) modulo \(P_jK\). Both primes then divide \(N(x_0+k)\). Adding \(P_iP_jK\) preserves the cancellations and allows a nonzero word, a contradiction.

For full-rank \(K\), the index \([R_n:K]\) is divisible by the product of \(P_i^n\) over this vertex cover. Even one edge forces \(K\subseteq P_iR_n\) for some endpoint. If \(P_i>2\sqrt B\), each attained tag has at most one source representative of squared coefficient norm at most \(B\). From the module basis compute \(K\) and a lift of the supplied tag by integer normal form. Find a covering prime by coefficient divisibility and center the lift modulo that prime. This gives the sole candidate, whose membership and energy can be checked. Choosing a tag among many possibilities still requires a search. A quadratic score that excludes offending words only through the cap falls outside the all-length hypothesis.

## Two public prime divisors on one exact first shell

Let \(n=2048\), \(R=\mathbb Z[\zeta_{4096}]\), and take the degree-one prime ideal
\[
 I=(12289,\zeta_{4096}-1331).
\]
The unweighted coefficient minimum is exactly \(3\). The table gives a shortest word \(x=1+\zeta^a+\zeta^b\) for each pair of norm-divisibility bits at the public primes \(q=40961\) and \(r=65537\). Both primes split completely in this field. In each row \(a\) is odd and \(b\equiv ak\pmod{4096}\).

| \(q\mid N(x)\) | \(r\mid N(x)\) | \(k\) | \(a\) | \(b\) | GCD degrees modulo \(q,r\) |
|---|---|---:|---:|---:|---|
| No | No | 12 | 1211 | 2244 | \(0,0\) |
| No | Yes | 73 | 1283 | 3547 | \(0,1\) |
| Yes | No | 189 | 737 | 29 | \(1,0\) |
| Yes | Yes | 970 | 3843 | 350 | \(1,1\) |

The signed monomials \(\pm\zeta^j\), \(0\le j<n\), have distinct nonzero residues at \(I\), since \(1331\) has order \(4096\) modulo \(12289\). This excludes every nonzero coefficient word through grade \(2\). In each displayed word the three exponents are distinct modulo \(n\), so reduction by \(\zeta^n=-1\) gives grade \(3\). Direct substitution gives \(x(1331)=0\bmod12289\).

For the norm bits, the automorphism \(\zeta\mapsto\zeta^a\) carries \(1+\zeta+\zeta^k\) to \(x\). Thus \(\ell\mid N(x)\) precisely when \(X^{2048}+1\) and \(1+X+X^k\) have a nonconstant common factor modulo \(\ell\), by the resultant formula. The following PARI/GP input checks the order, all four ideal memberships and both GCD degrees per row.

~~~gp
p=12289; w=Mod(1331,p); Q=[40961,65537];
print([isprime(p),vector(2,j,isprime(Q[j])),znorder(w)]);
V=[[12,1211,2244],[73,1283,3547],[189,737,29],[970,3843,350]];
for(i=1,#V,z=V[i]; print([1+w^z[2]+w^z[3],vector(2,j,u=Mod(1,Q[j]);poldegree(gcd(u*(x^2048+1),u*(1+x+x^z[1]))))]));
~~~

For every dyadic \(N\ge2048\), embed \(R\) into \(R_N=\mathbb Z[\zeta_{2N}]\) by \(\zeta\mapsto\zeta_{2N}^{N/2048}\). The coefficient embedding inserts zeros and preserves \(q_0\). Every prime \(\mathfrak P\) of \(R_N\) above \(I\) contains the four images. In its residue field \(\zeta_{2N}^N=-1\), and odd characteristic and dyadic \(N\) force the residue to have order \(2N\). The same signed-monomial argument gives \(\mu(\mathfrak P)=3\). The absolute norms of the four images are the original absolute norms raised to \(N/2048\), preserving both bits. The base ideal upstairs can have residue degree greater than one, and the two public primes can cease to split completely. The construction preserves these two bits throughout the tower.

In any dyadic degree \(n\), the entire coefficient shell \(q_0=3\) has fewer than \(4n\) distinct absolute norms. Every word on this shell has three coefficients equal to \(\pm1\). Multiplying by a signed monomial preserves its absolute norm and puts it in the form \(1+\zeta^a+\zeta^b\), with signs absorbed using \(\zeta^n=-1\). Put \(d=\gcd(a,b,2n)\) and \(\xi=\zeta^d\). One divided exponent, say \(a/d\), is odd. Raising \(\zeta\) to an odd power inverse to \(a/d\) modulo \(2n/d\) gives a Galois conjugate \(1+\xi+\xi^k\). For fixed \(d\) there are at most \(2n/d\) choices of \(k\). Summing over the dyadic divisors \(d\mid 2n\) gives \(4n-1\) as an upper bound, even retaining the impossible divisors and repeated norms. Thus any family of \(s\) rational-prime divisibility bits realizing every mask on this exact shell satisfies \(2^s<4n\).
