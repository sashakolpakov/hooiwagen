# A split prime in a prescribed class with a prescribed dyadic transport

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(R=O_K\), \(\pi=1-\zeta_{2n}\), and \(s\ge1\). Given a fractional ideal \(A\) and a local unit residue \(\rho\bmod\pi^s\), a classical Las Vegas algorithm decides local feasibility and, whenever feasible, produces a degree-one prime \(P=xA\) with
\[
                       x/\bar x\equiv\rho\pmod{\pi^s}.
\]
The expected bit cost is polynomial in \(n,s\) and the written data. The modulus \(2^kR\) corresponds to \(s=nk\). Both \(x\) and \(p=NP\) have polynomially many bits. Multiplication by \(x/\bar x\) is an exact physical isometry from \(A/\bar A\) onto \(P/\bar P\). Choosing residue one fixes every dyadically integral source word at the requested precision.

The padded logarithmic fundamental region in the ordinary-class sampler uses an explicit subgroup of **real** units. All those units preserve the transport residue, so the same archimedean region works at every local precision. [Class-prescribed prime sampler](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

## One additive coset

First assume \(v_\pi(A)=0\). Set \(B_s=R/\pi^sR,\ G=B_s^\times,\ V=\{u\in G:u=\bar u\}\). Conjugation acts on \(B_s\) because \((\pi)\) is stable. On \(G\), \(u\mapsto u/\bar u\) has kernel \(V\). Use integer normal form to find a solution of \(b-\rho\bar b=0\bmod\pi^s,\ b=1\bmod\pi\), or certify infeasibility. The allowed residues are \(bV\), a single additive affine coset since
\[
                         V=1+(\operatorname{Fix}_{B_s}(\mathrm{conj})\cap\pi B_s).
\]
The reduction \(A^{-1}\to B_s\) is onto because \(A\) is locally a unit ideal; it can be computed by clearing an odd denominator. Thus
\[
 {\cal L}=\{x\in A^{-1}:x-\rho\bar x=0\bmod\pi^s,\ x=1\bmod\pi\}
\]
is an affine lattice. Its difference lattice has index \(2j\) in \(A^{-1}\), where \(j=[G:V]\), since half the finite ring consists of units. Compute its offset and a basis by HNF, without enumerating \(j\) residues. Their bit lengths are polynomial in \(n,s,\beta\).

For arbitrary \(v=v_\pi(A)\), take \(A'=\pi^{-v}A,\ \rho'=\rho(\pi/\bar\pi)^v\). A successful output \(P=x'A'\) gives \(x=x'\pi^{-v}\) with the requested original phase. The ratio \(\pi/\bar\pi=-\zeta_{2n}\) is explicit. This adjustment also specifies the correct feasibility test at nonzero valuation.

## The ray-class count

Quotient the ray class group modulo \((\pi^s)\) by the image of \(V\) under the local-unit map. Call the resulting group \(H\). Write \(h_K=|\mathrm{Cl}(K)|,\ U=R^\times,\ u_0=[U:\{u\in U:u\bmod\pi^s\in V\}]\). The ray class exact sequence gives
\[
                              |H|=h_K j/u_0 .
\]
Fix any \(x_0\in{\cal L}\). A prime \(P\) away from two is of the form \(xA\) for some \(x\in{\cal L}\) exactly when its class in \(H\) equals the class of \(x_0 A\): take the principal quotient with local residue in \(V\). This group and its class field are used only in the proof.

The corresponding abelian extension \(L/K\) is normal over \(\mathbb Q\). Indeed the modulus is invariant and the subgroup of fixed local units is preserved by every Galois automorphism because conjugation is central. Only two can ramify over \(\mathbb Q\). In Thorner–Zaman's Theorem 1.4 with base \(K\) and full abelian subgroup, the maximum Hecke conductor norm is at most \(2^s\), and the relevant logarithm is at most \(2n\log n+s\log 2\).

Their possible exceptional zero is a simple real zero of the full \(\zeta_L\) by Theorem 3.1. Heilbronn's Theorem 1 puts any such zero among the zeros of the zeta function of the compositum of the quadratic subfields over \(\mathbb Q\). Here those fields are contained in \(\mathbb Q(\zeta_8)\). Their finitely many nonprincipal primitive Dirichlet \(L\)-functions do not vanish at one, and the Riemann zeta function has a pole there. Thus any possible exceptional zero is bounded away from one by an absolute constant, independently of \(s\). [Heilbronn, *On real zeros of Dedekind ζ-functions*](https://doi.org/10.4153/CJM-1973-090-3) · [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf)

Taking \(\log X\) a sufficiently large polynomial in \(n,s,\beta\) and subtracting at \(2X,X\) gives \(\gg X/(|H|\log X)\) prime ideals in the specified class. There are at most \(O(n\sqrt{2X})\) prime ideals in the interval of residue degree at least two. This is negligible since \(\log |H|=O(n\log n+s)\). The same lower bound holds for degree-one primes.

## Probability of an exact, verified output

Use the ordinary sampler's padded log-shape region, with centered norm interval \(X\le |N(x)|NA\le2X\). Round in the affine lattice \({\cal L}\), by subtracting its offset and rounding in its difference basis. If \(v_0\) was the ordinary cell volume of \(A^{-1}\), the new volume is \(2j v_0\). Enlarge \(\log X\) using the bit sizes of the new basis, inverse and offset. The same core-cell margin and finite-draw coupling give probability at least a constant times \(2j v_0/V_{\rm arch}\) for every core center, with \(V_{\rm arch}\) the expanded region volume. Concretely \(C(n+s+W+2)^{10}\) suffices as a binary exponent for \(X\), for a sufficiently large absolute \(C\) and a polynomial-bit-bound parameter \(W\) as in the ordinary sampler. This also pays for the conductor and group size above.

Let \(w_K\) be the number of roots of unity and \(i_0\) the index of the ordinary sampler's explicit real-unit logs in the full unit logs. For **each** prime counted above the number of core generators giving the requested phase is \(w_K i_0/u_0\): the qualifying generators form one coset of the units reducing into \(V\), and the explicit real units preserve that coset. The half-open log cell and all angular variables give the stated multiplicity even at \(s=1\). Multiplying the prime count, the number of generators, and the cell probability cancels \(j,u_0\):
\[
  \Pr(\text{accept})\ \gg\
     \frac{X}{(h_K j/u_0)\log X}\,
     \frac{w_K i_0}{u_0}\,\frac{2j v_0}{V_{\rm arch}}
       \ \gg\ \frac{1}{\operatorname{Res}_{z=1}\zeta_K(z)\,\log X}.
\]
The polynomial bound for the residue and the finite-precision implementation are given in the ordinary sampler. Each draw uses only normal forms and polynomial-bit real arithmetic. Test \(NP\in[X,2X]\) for rational primality, recover the residue root by quotient linear algebra, and check \(P=xA\) and the phase congruence exactly. Rejection and independent retry have expected polynomial total cost. No ray class group, fundamental regulator or numerical-sized residue list is constructed. This gives control of the transport at a prescribed finite place. Exact shortest-vector selection on the binary-large prime twist remains necessary. [Original sampling and residue estimates](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md) · [Application to marked integral unimodular unary lattices](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md)
