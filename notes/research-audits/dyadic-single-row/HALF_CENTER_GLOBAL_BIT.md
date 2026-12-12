# Exact shortest vectors from one canonical half-lattice center

Let \(R_n=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two. Start from an ordinary coefficient graph with \(m\) tracks, dyadic modulus \(Q\) and systematic basis \(G=\left(\begin{smallmatrix}I&0\\ H&Q\end{smallmatrix}\right)\). Write \(\mu=\min_{0\ne u\in R_n^m}\|Gu\|^2\). Given \(B\ge1\), construct **one** coefficient graph \(\Gamma\) with modulus \(Q'\). Give every \(w\in\Gamma\), including zero, probability proportional to \(2^{-\|w-c_0\|^2}\), at the publicly prescribed center
\[
                         c_0=(0,\ldots,0,Q'/2).
\]
The fixed physical bit is the parity of the coefficient sum \(w_1(1)\).

If \(\mu\le B\) this bit is zero with probability greater than \(0.99\). If \(\mu>B\) it is one with probability greater than \(0.99\). Every closest point has the indicated bit. In the YES case **every** closest point decodes to an original shortest vector, as does a sample with probability greater than \(0.99\). For search one may take any input basis-vector energy as \(B\). The output has \(m+3\) tracks, ring degree less than \(2mn\), and all entries of its single congruence row are \(1\bmod 2R\). Preparation and decoding take deterministic polynomial bit time at fixed rank. An arbitrary marked input may first be put in the graph form by the existing reduction. [Graph compiler](REDUCTION.md) [Centered punctured observable](GLOBAL_THETA_PARITY_BIT.md)

Goldreich, Micciancio, Safra and Seifert give an approximation-preserving deterministic ordinary SVP-to-CVP oracle reduction and a randomized many-one reduction in Theorem 4. An orthogonal product can pool search instances if one allows the rank to grow. Here the dyadic scalar action pools all coefficient tests into one ordinary half-period query at fixed ring rank. The separate direct reduction to this same thermal bit begins from a hard affine problem. [Goldreich–Micciancio–Safra–Seifert](https://cseweb.ucsd.edu/~daniele/papers/GMSS.pdf) [Direct affine hardness](HALF_CENTER_THERMAL_BIT_HARDNESS.md)

## Pooling the unknown nonzero coefficient

Take the least dyadic \(t\ge m\), put \(N=nt\), and write \(R=R_N\) with scalar \(Z\). Embed \(R_n\) by \(X=Z^t\), and denote the extended matrix by \(\widetilde G\). Expansion along \(1,Z,\ldots,Z^{t-1}\) is an orthogonal sum in coefficient norm. On each block the extended matrix acts by the original \(G\). Consequently its minimum remains \(\mu\), and every shortest parameter occupies just one block.

Use \(Au=\sum_{i=1}^m Z^{i-1}u_i\). Some coefficient of any shortest base parameter \(u^*\) is odd, since otherwise \(u^*/2\) gives a shorter word. Put \(u^*\) in block zero. The summands of \(Au^*\) have disjoint exponent classes modulo \(t\). Thus \(Au^*\bmod2R\ne0\). A signed rotation puts an odd coefficient at site zero and preserves the energy. No location of an odd coefficient or dyadic valuation is supplied.

## An actual half-period

Take \(S=2B+1,\ W=S+1\). The free coordinates are \(y\in R,\ u\in R^m,\ v_1,v_2\in R\). Put \(d=Au+y\) and let \(a=1+Z+\cdots+Z^{N-1}\). Consider
\[
 E=S\|y\|^2+2\|\widetilde G u\|^2+
      W\bigl(\|2v_1+d-a\|^2+\|2v_2+d-1\|^2\bigr).
 \tag{1}
\]
Off site zero the two residual targets are \((1,0)\) and both attainable coordinates have parity \(d_j\). For either parity their joint minimum is one, with two minimizing choices. At site zero the targets are \((1,1)\), giving minimum zero when \(d_0\) is odd and two when it is even. All site choices lift independently. Both targets are integral, so the translation in free coordinates is the half-period \(\nu=(0,0_m,a/2,1/2)\).

Set \(F=W(N-1)\). When \(y=u=0\), (1) costs at least \(F+2W>F+S\). Every \(y\ne0\) incurs at least \(S\) in its first term, and \(y=1,\ u=0\) attains \(F+S\). At \(y=0,\ u\ne0\) the second term is at least \(2\mu\); the rotation in the preceding paragraph attains \(F+2\mu\). Hence
\[
                         \min E=F+\min\{2\mu,S\}.
 \tag{2}
\]
All minimizers in the YES case have \(y=0,\ \|\widetilde G u\|^2=\mu\). All minimizers in the NO case have \(u=0,\ y=\pm1\). All costs in (1) are integral.

Putting a target \(1/2\) in one step-two residual lane would equalize parities at an ignored site at the cost of a quarter-period in its free coordinate. The two integer targets above achieve equality at a half-period. [Earlier one-row parity masking](../lee-local-density/AFFINE_HASH_AND_HOMOGENEOUS_COST.md)

## Making the physical center canonical

Let \(p=m+3\), \(D=pN\), and let \(P\) be the linear map in (1) before translation, with real row weights \(\sqrt S,\sqrt2,\sqrt W,\sqrt W\). In particular, its last two outputs are \(\sqrt W(2v_l+d)\). Set \(V=I+aE_{p-1,p}\); then \(V e_p=2\nu\), and \(V\) changes neither \(y\) nor \(u\). The determinant of \(PV\) at every embedding is \(4W\sqrt S\,2^{m/2}Q\). Write \(\sigma=(\det PV)^{-1/p}>0\). Let \(C\) add the sum of the first \(p-1\) rows to the last row. Factor \(C^{-1}\sigma PV\) into alternating upper and lower factors as in the graph compiler, using the explicit lower triangular \(C^{-1}P\) and the additional upper shear \(V\). Round the factors to the dyadic grid, starting upper and ending lower, then multiply their product on the left by \(C\). The product now approximates \(\sigma PV\). In the **cleared** factors prescribe the full strict Jordan matrices \(J_+,J_-=J_+^{\mathsf T}\) modulo \(4R\). Every coefficient can be given its prescribed residue with an error of at most two grid steps. The grid denominator is a multiple of four.

As in the compiler, the final matrix is \(M=T\widehat A\) with determinant \(Q'=T^p\). Writing \(C\) for the matrix adding the sum of the first \(p-1\) rows to the last one, the Jordan product gives
\[
                         M=C\,\operatorname{diag}(I_{p-1},0)\pmod{4R}.
\]
Thus the top-left pivot is invertible modulo \(Q'R\), the image is the single graph with last row \(H'\) solved from this pivot, and \((Mz)_1=y\bmod 2R\). In particular \(H'\) is all ones modulo \(2R\). The input to the factorization consists of rational coefficient arrays and positive scalar radicals of bounded degree at fixed rank. The logarithms of the factor norms and inverse norms and the required dyadic precision are polynomial in the input length. [Jordan rounding and graph equality](GLOBAL_THETA_PARITY_BIT.md)

The translated center initially supplied by (1) is \(c'=Me_p/2\). To identify it with \(c_0\), write \(M=\left(\begin{smallmatrix}P_0&A_1\\ R_0&S_0\end{smallmatrix}\right)\), \(R_0-H'P_0=Q'k\), \(S_0-H'A_1=Q'b\). Expanding the determinant and dividing by \(Q'\) gives
\[
              \det(P_0)b-k\,\operatorname{adj}(P_0)A_1=1.
\]
Since \(P_0=I\bmod4R,\ A_1=0\bmod4R\), it follows that \(b=1\bmod2R\). The integral vector \(f=c'-c_0\) therefore belongs to \(\Gamma\): its syndrome is \(Q'(b-1)/2\). Its first physical lane belongs to \(2R\). Translation \(w\mapsto w+f\) takes the \(c_0\) law to the \(c'\) law and preserves the measured bit exactly. In particular \(2c_0\in\Gamma,\ c_0\notin\Gamma\).

## Concentration and extraction

Put \(E_{\max}=F+S\). Choose the grid fine enough that
\[
 \|(\widehat A-\sigma PV)(\sigma PV)^{-1}\|\le\epsilon
       =\frac1{100(E_{\max}+2)},\qquad
 \lambda=T^2\sigma^2\ge 2\bigl[D\log_2(1+2\sqrt{E_{\max}+1})+8\bigr].
 \tag{3}
\]
Power-of-two ceilings or rational upper bounds suffice. Applying the operator comparison to \(z-e_p/2\) gives squared physical cost between \(\lambda(1-\epsilon)^2 E\) and \(\lambda(1+\epsilon)^2 E\), where the original integer parameter in (1) is \(Vz\). Both precision requirements hold with polynomially many written bits. Choose the written coefficients of \(H\) as centered residues modulo \(Q\), which leaves the physical graph unchanged. If \(B,Q\) are polynomially bounded numerically and \(m\) is fixed, the factor norms are polynomial, so a grid precision \(O_m(\log(n+2))\) bits suffices.

Let \(e=\min E\). Every tuple through grade \(e+j\) injects into the integer \(D\)-tuple \((y,\widetilde G u,2v_1+d-a,2v_2+d-1)\), whose squared length is at most \(e+j\). For integer \(j\ge1\), its population is at most \((1+2\sqrt{e+j})^D\le(1+2\sqrt{E_{\max}+1})^{Dj}\). By (3) a word at grade \(e+j\) costs at least \(\lambda j/2\) more than a chosen source minimizer after compilation. The ratio of total Gaussian weight at this grade to that one minimizing lift is at most \(2^{-8j}\). The sum is at most \(1/255\). Thus the sample has the correct bit and achieves the minimum of the **source** energy \(E\) with probability greater than \(0.99\). Rounding may assign different physical costs to equal source energies.

To extract a word from the canonical-center query, compute \(Vz=VM^{-1}(w+f)\). In the YES case, on the ground event, the \(u\) coordinates have one occupied base block. Applying \(G\) to this block returns an original shortest vector. A distinct source grade cannot tie after rounding. Thus every exact closest point yields the stated answer, and a full sample succeeds with probability greater than \(0.99\). Taking \(B\) from an incumbent gives the direct search reduction independently of any search-to-decision theorem.

Three 20-dimensional compilations verified the row, center translation, bit and decoding of every physical closest point. They gave bits \(0,0,1\) for input squared minima \(2,2,6\) at cutoff two. The finite check used exact enumeration. [Source and outcomes](half-center-replay/RESULTS.md)

## Exact symmetry and the price of known algorithms

For a half-lattice center \(c\) the reflection \(w\mapsto2c-w\) preserves the full distribution. If \(\chi(2c)=1\) it switches the bit, giving probability exactly \(1/2\) at every width. Our center has \(\chi(2c_0)=0\). This is the parity sign for the Riemann theta function with half-integer characteristics. In detail, for \(\eta\in\tfrac12\Gamma^\#\) and \(s>0\), Poisson summation gives
\[
 \sum_{w\in\Gamma}e^{2\pi i\langle\eta,w\rangle}e^{-\pi\|w-c\|^2/s^2}
 =\frac{s^D}{\det\Gamma}\sum_{\xi\in\Gamma^\#-\eta}
            e^{-\pi s^2\|\xi\|^2}e^{-2\pi i\langle\xi,c\rangle}.
\]
For \(2c\in\Gamma\) the phases on this dual coset differ only by sign. The reflection proves exact cancellation in the odd case. The even case can have either bias, as the construction demonstrates for the same prescribed center. [Riemann theta symmetry, DLMF §21.3(ii)](https://dlmf.nist.gov/21.3.ii) [Grushevsky–Hulek, parity convention](https://arxiv.org/pdf/1103.1857#page=10)

One can genuinely sum out the two auxiliary rows in the unrounded metric. At inverse squared-energy multiplier \(\alpha>0\), write \(e=\sum_{k\ {\rm even}}e^{-\alpha W k^2}\), \(o=\sum_{k\ {\rm odd}}e^{-\alpha W k^2}\). For each fixed \(y,u\), the auxiliary sum is exactly \((eo)^{N-1}\) times \(e^2\) if \(d_0\) is odd and \(o^2\) if it is even. The remaining calculation is a single parity-filtered Gaussian over the original graph variables together with the independent sentinel. The original constrained partition still occurs in it. The controlled rounding above preserves the grade separation without presuming that this exact factorization survives. Before compilation, the odd-coordinate minimum is the least of one ordinary index-two coset minimum per original track. Even the winning track can require exponentially many centered one-dimensional Gaussian proposals to sample its minimizing coordinate. [Winning odd-coordinate example and proof](WINNING_ODD_COORDINATE_FIBER.md)

For the simple source \(H=1,Q=4,B=1\) at increasing dyadic degree, \(W,\sigma\) stay constant. The half-center distance is at least \((1-\epsilon)T\sigma\sqrt{W(N-1)}\). The graph's full normalized determinant is \(T\), and its least normalized subdeterminant is at most \(T\). Thus the distance divided by this upper bound grows as \(\sqrt N\). Theorem B(a) promises a decoding radius at least \(\operatorname{nd}_{\min}(\Gamma)/\gamma\) for fixed \(\gamma>1\); this radius guarantee alone does not reach the center. Before rounding, the ignored sites already supply at least \(2^{N-1}\) nearest points. Rounding can split their energies. [Theorem B(a), formal statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

The requested Gaussian width in the convention \(e^{-\pi\|\cdot\|^2/s^2}\) is the constant \(s=\sqrt{\pi/\log 2}\). Every basis of the compiled lattice has a Gram–Schmidt vector of length at least \((\det\Gamma)^{1/D}=T\), by multiplying the Gram–Schmidt lengths. Even choosing the best basis leaves this width below the hypothesis of the usual arbitrary-center nearest-plane sampler. [Gentry–Peikert–Vaikuntanathan, Theorem 4.1](https://web.eecs.umich.edu/~cpeikert/pubs/trap_lattice.pdf)

The same concrete sequence quantifies the cancellation in ordinary dual sign averaging. Write \(Z_c=\sum_{w\in\Gamma}2^{-\|w-c\|^2}\). Poisson summation gives \(Z_{c_0}/Z_0=\mathbb E_{\xi\sim D_{\Gamma^\#,1/s}}(-1)^{\langle \xi,2c_0\rangle}\). Here \(Z_0\ge1\), the source ground grade \(e\) grows linearly in \(N\), and its population is at most \(2^{\lambda/2}\) by (3). The higher-grade bound therefore gives \(Z_{c_0}\le(2^{\lambda/2}+1)2^{-\lambda(1-\epsilon)^2e}=2^{-\Omega(\lambda N)}\). From independent signs alone, relative estimation of an unknown bias \(\delta\) over \(\{\delta,2\delta\}\) needs \(\Omega(\delta^{-2})\) trials, by the Bernoulli relative-entropy bound. This prices the direct relative Monte Carlo estimator. A symbolic ratio could cancel a common factor before estimation, as happens with the two auxiliary rows above.

The generic shifted discrete-Gaussian and exact CVP algorithms of Aggarwal, Dadush and Stephens-Davidowitz have exponential dependence on the ordinary dimension. Exact CVP suffices to read the bit on this protected class. A quasipolynomial sampler at the designated half-period and fixed width on every query graph would instead give quasipolynomial unrestricted dyadic shortest-vector search. The construction supplies no such sampler. [Aggarwal–Dadush–Stephens-Davidowitz](https://arxiv.org/abs/1504.01995)

## Finite check

The standard-library replay enumerates every nonzero binary input for the degree-16 graph with slope \(0{\rm x}9{\rm b}52\). Its binary distance is six. The coefficient graph has 64 signed shortest words of squared norm four and every one has even first free lane. The extended graph has 128 shortest words, of which 18 have an odd interleaved reading at site zero. Using exact local multiplicities gives \(4{,}294{,}967{,}296\) minimizing lifts at source grade 255 for \(B=3\), all with bit one, and \(38{,}654{,}705{,}664\) at grade 318 for \(B=4\), all with bit zero. These are counts for (1) before rounding. The experiment enumerates the 65,535 base inputs and uses the proved independent-site formula for the affine lift counts. [Executable replay](../../../code/research-audits/dyadic-single-row/check_half_center_pooling.py)
