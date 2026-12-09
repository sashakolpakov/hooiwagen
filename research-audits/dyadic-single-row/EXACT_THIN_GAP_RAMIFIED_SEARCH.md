# Exact shortest vectors from a prescribed coset at an arbitrarily thin gap

Alexander Kolpakov

Let \(L\) be a rank-\(r\) module over \(R_m=\mathbb Z[X]/(X^m+1)\), with \(m\ge2\) a power of two, integral positive squared energy \(q\), and isometric mark \(J\). Write \(\mu\) for its first squared minimum and take a positive integer incumbent \(U\ge\mu\). Clear a common Gram denominator first. Exact shortest-vector search reduces to finding a closest word in a specified nonzero class of \(P/(1-S)P\) at the same module rank and degree \(4m\). On at least one query the first squared kernel minimum \(\kappa\) and true squared coset minimum \(\nu\) have the **exact ratio**
\[
             \kappa/\nu=1+\epsilon .
\]
One may specify any rational \(0<\epsilon<\min(1,1/U)\), including values exponentially small in the input length, paying polynomial overhead in its **bit length**. This search oracle has a promise on the two actual minima. It takes no supplied numerical cap and may return any answer on other inputs. The reduction reconstructs a shortest original word. The reverse reduction needs one exact shortest-vector call at the queried rank and degree.

## A four-block filter and its first two grades

More generally take a dyadic \(\ell\ge1\), put \(d=4\ell,\ N=dm\), and use \(L'=L\otimes_{R_m}R_N\), written as \(d\) copies of \(L\). The new mark \(S\) cycles the blocks, applying \(J\) on wrap, so that \(S^d=J\). Write \(q_0(x)=\sum_i q(x_i)\), \(V=S^\ell\), and \(F=1-V+V^2\). For positive integers \(T,H\) use
\[
         Q(x)=T\big(q_0(x)+q_0(Fx)\big)+Hq_0(x),\qquad
         A=4T+H,\qquad \epsilon=H/A .
\]
For a given \(\epsilon=u/v\) in lowest terms take \(T=v-u,\ H=4u\). The positive Gram and integral mark take polynomial time to write at polynomial \(d\); the increase from the weights is polynomial in \(\log(2+u+v)\).

Let \(t\) and \(h\) count the nonzero \(L\)-blocks of \(x\) and \(Fx\). Every nonzero \(x\) satisfies \(t+h\ge4\). A singleton input gives three distinct outputs of the same grade. Two inputs in different residue classes modulo \(\ell\) have disjoint three-site supports. Two in the same class give two different three-site subsets of a four-cycle, with two singleton output sites in their symmetric difference. On those sites cancellation is impossible, also on a wrapped edge. If \(t\ge3\), then \(h\ge1\): \(1-Z+Z^2\) has only primitive sixth roots, whereas all eigenvalues of \(V\) have order a power of two. Thus the first squared grade of \(Q\) is \(A\mu\), and its complete shell consists of single blocks holding a shortest source word. Every word with at least two occupied input blocks costs at least \((A+H)\mu\).

For any source winner \(w\) in the constant block let \(y=(1+V)w\). Then \(F(1+V)=1+V^3\). Both \(y\) and \(Fy\) have two occupied blocks, each of cost \(\mu\). Consequently \(Q(y)=(A+H)\mu\). The filter arranges a tie in its first quadratic term and breaks the tie by exactly \(H\mu\) in the second.

## Ramified depth and reconstruction

Write \(\pi_m=1-J,\ \pi_N=1-S\), and let \(j_*\) be the largest exponent for which a source minimum lies in \(\pi_m^{j_*}L\). We need no procedure to know \(j_*\). It is less than \(m/2\), because \(\pi_m^{m/2}L=(1+i)L\) and multiplication by \(1+i\), with \(i=J^{m/2}\), doubles squared norms. Under scalar extension, the valuation of a single-block word is exactly \(d\) times its source valuation. Indeed \(1-S^d\) generates \((\pi_N)^d\); locally at the unique dyadic prime a basis of the torsion-free source over the discrete valuation ring reduces the assertion to scalar valuations. Away from that prime all these factors are units. Multiplication by \(S\) leaves this depth unchanged. These arguments allow nonfree source modules. [Ramified valuation conventions](SHORTEST_VALUATION_LAYERS.md)

Thus \(j_0=dj_*\) is the last layer containing a minimum of \(L'\). Choose a source minimum of this depth. The element \(1+S^\ell\) has \(\pi_N\)-valuation exactly \(\ell\), because \(1+S^\ell\) and \(1-S^\ell\) generate the same prime above two in the subring with generator \(S^\ell\). The word \(y\) constructed above belongs to \(\pi_N^{j_0+\ell}L'\). In every layer \(\pi_N^{j_0+j}L'\), \(1\le j\le\ell\), singleton source winners are excluded. All other singletons cost at least \(A(\mu+1)>(A+H)\mu\), using integral source grades and \(\epsilon U<1\). The lower bound for other words and the exhibited \(y\) give the exact squared minimum \((A+H)\mu\) throughout this interval. Every minimizer in this interval has two input blocks of source grade \(\mu\). In particular a kernel minimizer on this branch would itself reveal a source minimum.

Choose \(\ell=1\) for degree \(4m\). For each \(0\le j<m/2\) take \(P=\pi_N^{dj}L'\), keep the inherited metric, and name its \(2^r-1\) nonzero classes modulo \(\pi_N P\) by integer normal form. At \(j=j_*\) at least one named class has true minimum \(A\mu\), and its kernel has minimum \((A+H)\mu\). Run the promise procedure on the whole list, clock its work, and check class membership and physical energy of returned words. Choose a least-energy valid returned word. The correct branch attains \(A\mu\), no nonzero word can cost less, and its singleton source block gives the required answer. For a bounded-error solver it suffices that this branch succeeds with the required probability; independent retries keeping the cheapest validated output amplify it. A promised expected-time bound can be clocked at a constant multiple on the protected branch. Incorrect membership, zero, and timeouts on other branches supply no word. There are at most \((m/2)(2^r-1)\) calls. Normal forms and powers of the mark have polynomial bit cost. The computation never scans \(1/\epsilon\) grades.

Conversely, for a promised class \(t+K\) with \(\nu<\kappa\), the marked module \(K+\mathbb Zt\) has exactly two classes modulo \(K\). Every nonzero shortest word belongs to \(t+K\). Hence the thin-gap search and unrestricted shortest-vector search have the same fixed-rank quasipolynomial-time implication in both directions. This proof does not supply the numerical value of the kernel minimum to the oracle. When the complete kernel first shell is supplied, the two-block decoding in this construction already solves its protected instance. A separate cap-based reduction supplies both homogeneous shells. [Known shells and empty-kernel caps](SMART_RAMIFIED_QUERIES.md)

## Keeping coefficient norm and power-of-two congruences

Suppose the original source is written in the ordinary coefficient metric by \(D(X)x=0\bmod q_{\rm mod}\) in \(R_m^r\) with a power-of-two modulus. Its scalar extension has the same description with \(D(S^d)\), since the coefficient blocks are independent. Choose a power of two \(a>4(U+1)\) and \(t=a-1\). An arbitrarily larger binary-written \(a\) is allowed. Set \(T=t^2,\ H=a^2-t^2\). Then \(HU<4T+H\) and the preceding proof applies with the explicit ratio \(1+H/(4T+H)\le 1+1/a\).

Use two \(r\)-track variables \(u,v\) with their ordinary coefficient squared norms, and impose
\[
  u=0\bmod a,\qquad D(S^d)u=0\bmod a q_{\rm mod},\qquad
  a v-t F u=0\bmod a M .
\]
Here \(M\) is a power of two greater than \((1+3t/a)\sqrt{(4T+2H)U}\). These congruences give precisely
\[
              (u,v)=(a x,\ t F x+M z),\qquad x\in L',\quad z\in R_N^r .
\]
The map from \((x,z)\) is an injective marked module isomorphism onto its image. Through squared cap \((4T+2H)U\) one has \(z=0\): both \(\|u\|\) and \(\|v\|\) are at most the square root of that cap and \(\|F\|\le3\). With \(z=0\) the squared energy is precisely \(Q(x)\), and the layer membership of the lift is precisely that of \(x\). Therefore the two first grades and reconstruction above hold in this full module with \(2r\) coefficient tracks. The displayed congruences can be put at a common dyadic modulus by multiplying their rows by the appropriate powers of two. Each ramified sublattice is again a kernel of dyadic congruences: the displayed module contains a power of two times the whole coefficient lattice, and multiplication by \(\pi_N^j\) retains this property. Integer normal form gives the congruences and class representatives with polynomial bit length. The unweighted construction guarantees this sequence of arbitrarily thin rational ratios.

For this version use at most \((m/2)(2^{2r}-1)\) named classes. The split description even permits trying only the \(2^r-1\) nonzero source classes with auxiliary offset zero. This still contains a protected branch.

## An arbitrary prescribed ratio in three coefficient tracks per source track

For a coefficient source the following construction realizes the exact rational \(\epsilon\) specified in the first section. Put \(c=T+H\) and write \(cT=|b_1|^2+|b_2|^2\) with two Gaussian integers. This is an ordinary four-square representation of one positive integer. Pollack and Treviño's second algorithm finds it in unconditional expected polynomial bit time; verify the sum exactly. Here \(i=S^{N/2}\). Compute \(g=\gcd(c,b_1,b_2)\) in the Gaussian integers and set \(a=c/g,\ b'_j=b_j/g\). [Pollack–Treviño, Section 4](https://pollack.uga.edu/finding4squares.pdf)

Use the three-block map
\[
       E x=(a x,\ b'_1 F x,\ b'_2 F x).
\]
Its squared cost is \((c/|g|^2)Q(x)\). The factor \(F=1-V+V^2\) is an integral unit: \((1+V)F=1+V^3\), and the automorphism \(V\mapsto V^3\) of the dyadic subfield preserves absolute norm. The two nonzero factors thus have equal absolute norm, so the integral quotient \(F\) has norm one. An integral inverse is computable by integer linear algebra with polynomial bit height. Gaussian extended gcd gives \(t_0a+t_1b'_1+t_2b'_2=1\). Hence
\[
        \Psi z=t_0 z_0+F^{-1}(t_1 z_1+t_2 z_2)
\]
is an integral left inverse. With a dyadic guard \(M\), impose the source equations on \(\Psi z\) and impose \((I-E\Psi)z=0\bmod M\). This is precisely \(E L'\oplus M\ker\Psi\): an integral residual divisible by \(M\) has its integral quotient in \(\ker\Psi\). With \(D_0=(c/|g|^2)(4T+2H)U\), take \(M>(1+\|E\|\|\Psi\|)\sqrt{D_0}\). Rational upper bounds on the operator norms suffice, for example coefficient matrix Frobenius norms. The residual vanishes throughout the required cap. Layer membership on the image agrees with source layer membership by the direct sum. The construction uses \(3r\) coefficient tracks, and the primary search needs only the \(2^r-1\) source classes with zero complementary offset per layer. Its preparation is classical randomized expected polynomial time, including for a binary denominator of exponential numerical size.

## Boolean comparison at an independently supplied cutoff

There is also a truth-table reduction for a Boolean oracle that receives a cutoff and promises \(\kappa/\nu=1+\epsilon\) independently of that cutoff. Use the weighted Gram construction with \(\epsilon<1/[2(U+1)]\). For each integer source threshold \(1\le B\le U\) and branch \((K,\delta)\), write \(\nu,\kappa\) for the two branch minima. Put \(\nu_s=A(B+1/2)\) and \(\kappa_s=(A+H)(B+1/2)\). Adjoin an orthogonal lattice \(K_s=\pi_N R_N\oplus R_N\) with coefficient squared norms weighted by \(\nu_s,\kappa_s\), respectively, and take \(\eta=(1,0)\). The class \(\eta+K_s\) has minimum \(\nu_s\). Its kernel has minimum \(\kappa_s\), since \(\pi_N R_N\) consists of even coefficient-sum words and \(2\nu_s>\kappa_s\).

Take the index-two extension
\[
       \widehat K=(K\oplus K_s)+\mathbb Z(\delta,\eta)
\]
and query \((\delta,0)+\widehat K\) at \(AB\). Both component classes are nonzero, fixed by \(S\), and of order two. Thus the extension is marked and the new target class is a nonzero named class in \(\pi_N^{-1}\widehat K/\widehat K\). Its minimum and homogeneous minimum are
\[
      \widehat\nu=\min(\nu,\nu_s),\qquad
      \widehat\kappa=\min(\kappa,\kappa_s,\nu+\nu_s).
\]
For a NO source, integrality gives \(\nu,\kappa\ge A(B+1)>\kappa_s\) on every branch. Each transformed query has the prescribed exact ratio and answers NO. For a YES source, the protected branch has \(\nu=A\mu,\ \kappa=(A+H)\mu\). Both values survive the extension because \(\mu\le B\) and \(\nu_s>\epsilon\nu\). This branch answers YES at the prescribed ratio. Hence the OR is correct regardless of unpromised outputs on remaining YES branches. For bounded error, amplify each answer and union-bound across calls. Bisection gives the source minimum value. The number of extra tracks is two and there is no numerical \(1/\epsilon\) factor. On YES inputs the cutoff may exceed the homogeneous minimum. To recover a word using Boolean answers alone, compose with the existing invariant search-to-value reduction. Its deterministic tower method queries exact values at degrees at most the original degree and ranks at most \(\max(r,2)\). Apply the ratio comparison to each perturbed integral metric, choosing a common precision small enough for its polynomial-bit incumbent or a fresh such precision per call. The largest oracle rank is \(\max(r,2)+2\), and the largest queried degree is \(4m\). Thus the Boolean promise alone suffices for full search when available uniformly at the required precisions. On a protected YES query with \(\mu<B\), one has \(\widehat\kappa=A(1+\epsilon)\mu<A(\mu+1)\le AB\). A promise that also constrains the numerical cutoff requires a separate argument. [Invariant search from exact values](../../INVARIANT_SEARCH_TO_VALUE.md) · [Public-shell search under a strict cutoff](SMART_RAMIFIED_QUERIES.md)

## Exact arithmetic checks

At source degree two for the Gaussian coefficient lattice, \(T=8,H=1\) gave grades \(33,34\), with 16 ties at each grade. At degree four for the lattice of coefficient vectors all of the same parity, \(\mu=4\) gave grades \(132,136\), with 96 and 32 ties respectively. Its last winning depth was four after extension. The capped enumerations examined 576 and 66,240 nonzero source-block tuples respectively. For the coefficient-congruence form the even-sum Gaussian source, \(a=16,t=15,M=256\), gave grades 1862 and 1924, each with 16 ties among the 576 candidate nonzero first-arm tuples.

## One affine row over a power of two

Both the search and Boolean comparisons above can be implemented by a single polynomial congruence whose right side is fixed by the mark and has additive order two. This transfer takes arbitrary marked source metrics and preserves the two actual minima of each branch.

Given its kernel \(K\) and representative \(t\), use \(P'=K+\mathbb Zt\). Since \(2t,(1-S)t\in K\), the extension is marked. Its index-two quotient map \(\lambda:P'\to\mathbb F_2\) is \(R_N\)-linear with \(S\) acting as one. Compute it by integer normal form. The saturated coefficient embedding gives \(f(P')=W\cap R_N^{d'}\) and \(\|f(x)\|^2=c'q(x)\) for \(d'\le6\operatorname{rank}_{R_N}(P')\), in expected polynomial bit time at fixed rank. We use the prior method of enforcing a bounded plane by packed equations and add the quotient reading in the highest digit. [Saturated coefficient embedding](../../SATURATED_COEFFICIENT_EMBEDDING.md) · [Earlier single-row packing](../../EXACT_GRADE_ONE_CHECK.md)

Choose a squared coefficient cap \(C_*\) at least the maximum of \(\|f(t)\|^2\), the cost of one written nonzero \(f(v)\) with \(v\in K\), and the scaled decision cutoff when supplied. Saturation gives \(f(P')\cap\pi_N R_N^{d'}=\pi_N f(P')\), since division by \(\pi_N\) stays in \(W\). Thus \(\lambda\) on \(f(P')/\pi_N f(P')\) extends to a binary row on \(R_N^{d'}/\pi_N R_N^{d'}\). Solve the linear system over \(\mathbb F_2\) and lift the entries to zero or one, obtaining a ring row \(l\).

Let \(D_0,\ldots,D_{s-1}\) be integral ring rows cutting out \(W\), obtained by clearing denominators. For \(\|z\|^2\le C_*\), every coefficient of \(D_j z\) has absolute value at most \(\lceil\sqrt{C_*}\rceil\sum_i\|(D_j)_i\|_1\). Choose dyadic \(b\) exceeding twice the largest bound plus two. Put \(L_0=b^s,\ C(z)=\sum_{j<s}b^jD_j z\), using \(L_0=1,C=0\) for no rows. The single row is
\[
   H(z)=C(z)+L_0(2/\pi_N)\,l(z)
               \ \equiv\ L_0(2/\pi_N)\pmod{2L_0 R_N}.
\]
Here \(2/\pi_N=1+X+\cdots+X^{N-1}\) is integral. The same row with zero right side defines the homogeneous kernel. Modulo \(L_0\), successive coefficient reductions modulo \(b\) force every bounded digit \(D_j z\) to vanish. Hence each affordable word lies on \(W\). On that plane \(C\) vanishes identically and the high digit tests exactly \(l(z)=1\) or \(0\bmod\pi_N\), respectively. The two scaled original balls coincide with the corresponding coefficient balls through \(C_*\), including ties. Both true minima lie inside by the chosen incumbents. A shortest affine output has an exact integral inverse under \(f\). The modulus is a power of two with exponent \(1+s\log_2 b\).

For the converse put \(Q_{\rm row}=2L_0\). The homogeneous congruence \(\pi_N H(z)=0\bmod Q_{\rm row}R_N\) consists exactly of the zero-syndrome lattice and the class with syndrome \(Q_{\rm row}/\pi_N\). These are the two elements annihilated by \(\pi_N\) in the residue ring. Whenever the affine class has smaller minimum than the nonzero zero-syndrome lattice, every shortest nonzero solution of this one homogeneous row realizes its affine optimum. Thus the thin-gap equivalence applies to single-row search with ordinary coefficient norm and dyadic modulus, allowing a constant expansion of ring rank.

In the power basis the right side is \((Q_{\rm row}/2)(1+X+\cdots+X^{N-1})\). Every coefficient has only its highest bit set. For a check with two independent plane equations take \(N=2,\ f(x)=(x,2x,-ix)\), rows \(D_0=(-2,1,0),D_1=(i,0,1)\), \(l=(1,0,0)\), \(b=64\). All 12,277 integer words through squared cap 13 were tested at \(Q_{\rm row}=8192\). The affine class had four shortest words at grade 6 and the nonzero kernel had four at grade 12, precisely the images of the Gaussian odd and even first shells.

## A single coefficient-ring unknown has a closed form

Take \(Q=2^k,\ k\ge1,\ n\ge2\) dyadic, and \(h x=Q/\pi\bmod Q\) in \(R_n\), with the coefficient squared norm. If \(h=0\bmod Q\) the target is infeasible. Otherwise put \(s=v_\pi(h)<kn,\ t=kn-1-s=dn+b,\ 0\le b<n\). The equation is exactly \(v_\pi(x)=t\), since the last nonzero layer of \(R_n/QR_n\) has just one nonzero element. Its least squared norm and the least nonzero kernel squared norm are
\[
       \nu=4^d\,2^{\operatorname{popcount}(b)},\qquad
       \kappa=2^{\lceil 2(t+1)/n\rceil}.
\]
One minimizing word is \(2^d\prod_{j:\,\mathrm{bit}_j(b)=1}(1+X^{2^j})\). Dividing by \(2^d\) and reducing modulo two gives exact binary multiplicity \(b\). For \(b<n/2\) the sum of the two binary halves has multiplicity \(b\) and no greater weight. For \(b\ge n/2\) the halves are equal, and the weight is twice the weight at multiplicity \(b-n/2\) in half the length. Induction proves the attained bound. For the kernel, \(1+i\) has grade two and valuation \(n/2\), while \(2\) has grade four and valuation \(n\). In any positive layer each squared grade is even. A grade-two signed pair with distinct sites \(i,j\) has valuation \(2^{v_2(|i-j|)}\le n/2\). Scaling by powers of two proves the kernel formula. [Exact-valuation words](../../TOWER_PANEL_TRANSFER.md) · [Unary kernel](../lee-local-density/SAME_SYNDROME_FLOOR_AUDIT.md) · [Massey–Costello–Justesen, Theorem 1.1](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf#page=3)

Thus \(\nu<\kappa\) holds exactly at \(b=0,n/2\), with squared-minimum ratio exactly two. Exponent extraction and construction of a winner take polynomial bit time. Exhaustive enumeration of all nonzero binary masks at \(n=2,4,8,16\) gave precisely these two residues in every degree. The thin-gap equivalence above concerns one equation in several ring unknowns.

For an arbitrary binary matrix on ordinary integer coordinates, homogeneous \(Q=2\) also admits elementary Euclidean first-word search. Write \(C=\ker_{\mathbb F_2}A\), assigning infinite minimum distance to the zero code. The squared minimum is \(\min(4,d_{\min}(C))\). Try supports of sizes one, two and three in order, then return a doubled coordinate axis if none passes. The lattice of the length-five binary repetition code has squared minimum four.
