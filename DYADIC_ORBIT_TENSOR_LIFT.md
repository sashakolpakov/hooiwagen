# Lifting a shortest-vector direction from an integral quadratic tensor module

Let \(L\) have rank \(N=rn\), let \(n\ge2\) be a power of two, and let the integral isometry \(J\) satisfy \(J^n=-I\). Write \(V_{\mathbb Z}=L\otimes_{\mathbb Z} L\) and \(T=J\otimes J\). Suppose an input calculation gives an integral submodule \(M\subset V_{\mathbb Z}\), stable under \(T\), with \(f\otimes f\in M\) for a sought shortest vector \(f\). An upper Gram that covers the orbit supplies one example by taking its rational range intersected with \(V_{\mathbb Z}\) and all its \(T\)-rotates. Joint integer feature relations can instead supply an integral module of full rational rank and large index. Establishing coverage and computing \(M\) are charged separately.

In a basis of \(L\) write \(V=L/2L\). Compute the following binary subspaces of \(V\otimes_{\mathbb F_2} V\) by integer normal form:
\[
 W_t = \bigl(2^{-t}(M\cap 2^t V_{\mathbb Z})\bigr)\bmod 2,\qquad
 h=\dim_{\mathbb F_2} W_0/(T+I)W_0,\qquad w_t=\dim_{\mathbb F_2} W_t .
\]
They are \(T\)-invariant. Take a verified integral frame \(A\) and incumbent \(U\) such that \(\|Ax\|_\infty\le C\) for all \(q(x)\le U\). The existing tower and dual approximation give \(C=256N^3\). Let \(t_*=\lceil\log_2(2C+1)\rceil\). [Frame construction and metric bounds](INVARIANT_METRIC_ORBIT_READOUT.md)

**Dyadic reconstruction theorem.** There is a deterministic list computation after calibration that recovers every shortest vector satisfying the module constraint. Its cost, including unsuccessful lifts, is at most
\[
 \operatorname{poly}(S)\, n\,2^{\,r+2h\lceil\log_2 n\rceil
                +(1+4\max_{1\le t<t_*} w_t/n)(t_*-1)} .
\]
Here \(S\) includes all written matrices and the bit cost of calibrated input. An empty maximum has value zero. For saturated \(M\), \(W_t=W_0\) and \(w_t\le nh\). Under this condition polylogarithmic \(h\) suffices for quasipolynomial time, even at arbitrarily large upper-Gram trace. In the integral case the bound only uses layers strictly below the last reconstruction modulus. The search uses the original integral lattice as its coordinate domain.

## Recovering the first digit

Set \(\pi=1+J\). In characteristic zero \(X^n+1\) is irreducible, so the characteristic polynomial of \(J\) is \((X^n+1)^r\) and \(|\det\pi|=2^r\). Since the interior binomial coefficients of \((1+X)^n\) are even, \(J^n=-I\) gives an integral operator \(\pi^n/2\). Its determinant has absolute value 1. Thus \(\pi^n L=2L\), and the cokernel of \(\pi\) has exponent 2 and order \(2^r\). On \(V\), the nilpotent operator \(\pi\) consequently has \(r\) Jordan blocks, each of length \(n\). These blocks identify \(V\) with \(A_n^r\) for \(A_l=\mathbb F_2[\pi]/(\pi^l)\). All tensor products in the rest of the proof use the binary scalar field, with \(T\) acting simultaneously on the two legs.

Write \(\bar f=f\bmod 2L\). Its cyclic length \(c\), the least nonnegative exponent with \(\pi^c\bar f=0\), exceeds \(n/2\). If \(\pi^{n/2}\bar f=0\), then \((I+J^{n/2})f/2\in L\). The operator \(J^{n/2}\) is skew-adjoint, since it is an isometry with square \(-I\). The displayed lattice vector therefore has squared energy \(q(f)/2>0\), contradicting minimality. This is the sole use of minimality in the list bound.

Try each \(v=n-c\) in \(0,\dots,n/2-1\). Pull \(W_0\cap(\pi^v V\otimes\pi^v V)\) back under the isomorphism \(\pi^v V\simeq A_c^r\) onto a module in \(A_c^r\otimes A_c^r\). The unknown divided vector \(x\in A_c^r\) has a unit coordinate. All projected modules used next have at most \(h\) generators over the binary algebra of \(T\). Indeed \((T+I)^n=0\), and the generator count of a nilpotent module equals both its number of Jordan blocks and its kernel dimension for \(T+I\). A submodule cannot increase this kernel dimension, and a quotient cannot increase the generator count.

Start with the \(2^r-1\) possible nonzero vectors \(x_1=x\bmod\pi\). At each known length \(l=1,2,4,\ldots<c\), set \(m=\min(2l,c)\). Project the pulled-back module to lengths \(l,m\) on the first and second legs, calling its image \(W_{l,m}\). Given \(x_l\), solve the **affine binary system**
\[
             y\bmod\pi^l=x_l,\qquad x_l\otimes y\in W_{l,m}.
\]
Here \(y\in A_m^r\). Since \(J^{2l}=1\) on both truncated modules, \(T^{2l}=1\), so \(\dim W_{l,m}\le2lh\). The first legs \(x_l,Jx_l,\dots,J^{l-1}x_l\) are independent over \(\mathbb F_2\). In a unit coordinate the corresponding polynomials \((1+\pi)^j\) form a triangular basis. If \(B_l=\{z:x_l\otimes z\in W_{l,m}\}\), the \(l\) subspaces
\[
                  J^j x_l\otimes J^j B_l\ \subset W_{l,m}
\]
have a direct sum. Hence \(\dim B_l\le 2h\), and there are at most \(2^{2h}\) possible \(y\) to enumerate. The true \(y=x\bmod\pi^m\) always passes. At length \(c\) multiply by \(\pi^v\), and check \(\bar f\otimes\bar f\in W_0\) on the resulting actual binary candidate. This costs at most \(n2^r 2^{2h\lceil\log_2 n\rceil}\) times polynomial overhead, including incorrect candidates. One may instead use the measured dimensions \(\dim W_{l,m}/l\) at the corresponding steps.

## Successive integral digits

For a surviving \(x_t\) modulo \(2^tL\), with \(t\ge1\), choose any integral lift. The next bit \(b\in V\) must satisfy
\[
 x_t^{\otimes 2}+2^t\bigl(\bar f\otimes b+b\otimes\bar f\bigr)
                         \in M+2^{t+1}V_{\mathbb Z},
 \qquad \bar f=x_t\bmod 2L.
\]
The binary derivative is used inside \(2^tV_{\mathbb Z}/2^{t+1} V_{\mathbb Z}\). The term \(2^{2t} b^{\otimes2}\) vanishes there. Intersect \(M+2^{t+1}V_{\mathbb Z}\) with \(x_t^{\otimes 2}+2^t V_{\mathbb Z}\), subtract the base, divide by \(2^t\), and reduce modulo 2. Integer normal form gives the empty set or a translate of \(W_t\). Binary elimination now gives all candidate \(b\) in an affine space with direction \(B\).

Put \(d=\dim B\) and \(g_j=J^j\bar f\) for \(0\le j<c\). These \(g_j\) are independent by the unit-coordinate argument at length \(c\). In \(V\otimes V\) let
\[
             D=\bigoplus_{j<c} g_j\otimes J^jB .
\]
It has binary dimension \(cd\), and \((1+\mathrm{swap})D\subset W_t\) by the derivative condition and \(T\)-invariance. To bound the kernel, take the same basis of \(V\) on both legs, beginning with the \(g_j\). Its kernel on \(D\) is the subspace \(K\) of symmetric matrices in \(D\). These matrices are supported on their first \(c\) rows and columns. Choose independent coordinate functionals from the upper triangle forming a basis of \(K^*\). At most \(c\) selected positions are diagonal. In each row, the selected coordinates incident to that row, using symmetry for those below the diagonal, remain linearly independent as functionals on \(K\); hence their number is at most the dimension of that row's projection, at most \(d\). Summing over rows counts each off-diagonal position twice, giving \(2\dim K-c\le cd\). It follows that
\[
                 w_t\ge cd-\dim K\ge(cd-c)/2,\qquad
                 d\le 1+2w_t/c\le1+4w_t/n .
\]
The same argument bounds every live affine branch, including spurious roots. The product of these layer bounds gives the claimed time. Directly measured affine dimensions can be smaller.

At modulus \(2^{t_*}\), compute \(A x_{t_*}\) modulo that same modulus. Coefficientwise centering recovers the only possible \(Af\) with \(\|Af\|_\infty\le C\). Apply \(A^{-1}\) over the rationals and check integrality, nonzero energy within the original cap, the residue, and any branch tests required of an output. In particular \(A\bmod2\) can be singular. If the envelope was certified for some minimum, the shortest of the verified original-lattice candidates realizes the original minimum. Using this as a decision procedure on a trial cap requires a certificate that an occupied cap is represented at the global minimum. At an unverified envelope the procedure still produces checkable candidates.

The upper bounds on \(h\) and the \(w_t\) are computable before any candidate word is known. They need not be small for a general input. For example a scalar upper Gram proportional to the identity gives the full ordered tensor space as its range. The theorem gives a terminal operation for a preserving window with small cyclic layer sizes; it leaves the proof of such a window on every unresolved input open.

## Removing the generator-count condition

In fact **each first-digit length doubling has at most \(8w_0/n\) free bits**, including for large \(h\). Consequently the preceding theorem holds with \(2h\) replaced by \(\min(2h,8w_0/n)\). A saturated rational upper range of dimension \(n\operatorname{polylog} N\) alone suffices, regardless of the number of cyclic generators or the trace. For integral \(M\) the same conclusion holds when all \(w_t\le n\operatorname{polylog} N\) for \(0\le t<t_*\).

If \(l>n/8\), use \(\dim B_l\le\dim W_{l,m}/l\le w_0/l<8w_0/n\). For \(l\le n/8\) put \(k=n/4\), a positive power of two. On each component of the divided module \(A_c^r\otimes A_c^r\) the two legs have variables \(X,Y\), with \(X^c=Y^c=0\). In the new variable \(Y'=(1+X)Y\) the ring is still the truncated polynomial ring in two variables; the ideals \((X^l,Y^m)\) and \((X^l,(Y')^m)\) agree. The operator \(T+I\) acts by multiplication by \(X+Y'\). For any tensor component \(z\) killed by \((T+I)^k=X^k+(Y')^k\), examine coefficient \((i+k,j)\) for \(0\le i<l,\ 0\le j<m\). It exists since \(i+k<c\), and the term \((Y')^k z\) contributes zero since \(j<m\le 2l\le k\). Thus the \((i,j)\) coefficient of \(z\) vanishes. The whole tensor projects to zero at lengths \(l,m\).

Decompose the pulled-back \(W_0\cap(\pi^vV\otimes\pi^vV)\) into nilpotent Jordan blocks. The preceding calculation kills the entire image of every summand of length at most \(k\). At most \(w_0/k\) longer summands remain. Each is cyclic and its projected ambient space has \(T^{2l}=I\), hence contributes at most \(2l\) dimensions. The independent-first-legs inequality gives \(\dim B_l\le(2l)(w_0/k)/l=8w_0/n\) as claimed. For \(n<8\) only the first case occurs.

## An odd minor at every shortest orbit

For any shortest \(f\), put \(u_j=(J^j f)^{\otimes2}\) and let \(P\) have these \(n\) integral columns. Then \(P\) has an odd \(n\)-row minor. In the preceding divided coordinates a component of \(u_0\bmod2\) is the product of a unit from each leg. It remains a unit after the \(Y'\) substitution. The polynomial \((X+Y')^{n-1}\) has every binomial coefficient odd. Its monomial \(X^{n/2-1}(Y')^{n/2}\) survives truncation at \(c>n/2\) on both legs. Thus \((T+I)^{n-1}u_0\ne0\bmod2\), and the \(n\) consecutive \(T\)-rotates of \(u_0\) are independent modulo 2. This applies even when the \(J\)-rotates of \(f\) have binary rank strictly below \(n\).

An exact reading of the quartic orbit Gram \(P P^{\mathsf T}\) modulo \(2^{t_*}\) consequently suffices. Over this finite ring \(P^{\mathsf T}\) is surjective by the odd minor, so the measured column module is precisely the column module of \(P\). Its integral inverse image \(M\) has \(w_t=n\) for every \(0\le t<t_*\): in integral coordinates over the local ring, the latter column module is a direct coordinate summand of rank \(n\). The dyadic theorem recovers candidates in polynomial time for fixed \(r\), even when the exact fourth moments are exponentially large or the coefficient frame is singular modulo 2.

One may query only mixed contractions \(P P^{\mathsf T}(a\otimes b)\) modulo \(2^{t_*}\). Draw \(a,b\) independently and uniformly as bit-valued integral covectors in the original basis. For each nonzero binary \(z\) of length \(n\), the ordered tensor \(Pz\bmod 2\) is a nonzero binary matrix. Therefore \(\Pr[\langle a\otimes b,Pz\rangle=1]\ge1/4\), by first requiring \(a\) to give a nonzero row and then testing uniform \(b\). After \(k\) independent pairs the failure probability to span the \(n\) coefficient directions modulo 2 is less than \(2^n(3/4)^k\). The attained binary rank \(n\) is verifiable directly on the measured output columns. At rank \(n\) those same columns generate the full image modulo \(2^{t_*}\), again by a unit minor. This is a zero-error stopping test for genuine contractions, with \(O(n)\) expected probes and no guessed orientation. The cost of acquiring the exact joint orbit residues on one common covered minimum remains a separate hypothesis.

**One successful contraction suffices.** Given the vector \(y=P P^{\mathsf T}(a\otimes b)\) modulo \(2^{t_*}\), take its \(n\) translates by \(T\). Indeed \(y=C(T)u_0\) with unknown coefficient polynomial \(C\) whose value at 1 has parity \(\langle a\otimes b,\sum_j u_j\rangle\bmod2\). The matrix \(\sum_j u_j=(1+T)^{n-1}u_0\bmod2\) is nonzero by the proof of the odd minor. Thus \(C(1)\) is odd with probability at least \(1/4\) on one random mixed mask. In this event \(C\) is a unit in the cyclic group ring modulo \(2^{t_*}\). Modulo 2 it is relatively prime to \((T+1)^n\); its inverse lifts through the nilpotent ideal generated by 2. Equivalently, the circulant change of generators has odd determinant. Hence the translates of this one \(y\) give the full orbit column module at all required digits. Testing their binary rank \(n\) detects exactly the unit event, so the expected number of vector-valued contractions is at most four. More generally one observed mixture \(\sum_j c_j u_j\) of the same orbit whose unknown weights have odd sum suffices. Each such reading is a full quadratic-feature vector modulo the stated modulus.

### Detectable cancellation in a cyclic mixture

Suppose only \(y=C(T)u_0\bmod 2^{t_*}\) is available, with arbitrary unknown \(C\); the promise that it mixes the one sought orbit is still required. Let \(n-a\) be the observed rank of the \(T\)-translates of \(y\) modulo 2. As the \(u_j\) are independent modulo 2, \(a\) is the order of \(C\bmod2\) at \(T+1\), truncated at \(n\). Work in \(R=(\mathbb Z/2^{t_*}\mathbb Z)[T]/(T^n-1)\). Then \((T+1)^a\in (C)+2R\), hence \(D=(T+1)^{a t_*}\in(C)\) by expanding the indicated power. The observed cyclic module \(H=R y\) therefore contains \(D u_0\). Pull \(H\) back under \(D\) and take its integral inverse image to obtain an orbit-preserving \(M\). This uses only the measured rank and integer normal forms.

In the integral inverse image of \(H\), every \(W_t\) for \(t<t_*\) has dimension at most \(n\), since \(H\) has at most \(n\) generators as an additive module over \(\mathbb Z/2^{t_*}\mathbb Z\). This follows also by diagonal Smith form. Thus the \(W_t\) of the new \(M\) have dimension at most \(n+\dim\ker(D\bmod 2)\): applying \(D\bmod2\) to the layer maps it into the corresponding layer of \(H\). On \(V\otimes V\), \(T\) consists of \(r^2n\) regular binary cyclic blocks of length \(n\). Indeed a cyclic \(J\)-orbit basis on each of the \(r\) summands of \(V\) gives simultaneous shift orbits of tensor basis pairs of length \(n\). Hence every layer satisfies
\[
                 w_t/n\le 1+r^2\min(n,a t_*).
\]
A polylogarithmic measured rank deficiency \(a\) therefore remains affordable at fixed \(r\), even if the observed mixture's weights always have even sum.

### Admitting an unknown additive error

The input may give a measured vector
\[
     y_{a,b}=P P^{\mathsf T}(a\otimes b)+e_{a,b}\pmod{2^{t_*}}
\]
and a computed \(T\)-stable error module \(E_{a,b}\) over \(\mathbb Z/2^{t_*}\mathbb Z\) containing \(e_{a,b}\). The error module can vary with the mixed mask. Write \(D_{a,b}\) for its minimum number of additive generators, obtainable by Smith form. Take \(M\) to be the integral inverse image of \(R y_{a,b}+E_{a,b}\). For every \(t<t_*\), \(w_t\le n+D_{a,b}\), as the whole finite module has at most that many additive generators. When \(C(1)\) is odd on the true probe, \(C(T)u_0\) belongs to \(R y_{a,b}+E_{a,b}\), hence \(u_0\) belongs to it. There is no need to identify this event or to pick an error value. Run the bounded reconstruction, then verify in the original lattice.

In particular, if the measured error ranks satisfy \(D_{a,b}\le n\operatorname{polylog} N\) on all the \(N^2\) literal mixed masks \(a=e_i,b=e_j\), at least one of those masks has odd \(C(1)\). This gives deterministic quasipolynomial recovery on a covered \(f\), with all failed probes charged. A random mixed-mask family with this same error bound for every draw gives success probability at least \(1/4\) per draw. The error vector can be an arbitrarily large sum of foreign contributions. What must be established on the physical transfer is their confinement to the indicated input-computed module and coverage of the same shortest orbit in the true part. Relative or absolute smallness of those contributions plays no role in this criterion.

### Why two linear masks gain something over one

In the rank-one original ring \(L=\mathbb Z[X]/(X^n+1)\), take \(n\ge8\), \(v=n/8\), \(Jx=Xx\), and the rational \(J\)-invariant metric \(q_v(x)=\|(1+X)^{-v}x\|_{\mathrm{coeff}}^2\). Every minimum is \(\pm (1+X)^v X^j\). To verify this, \((1+X)^{-v}L\) contains \(L\) and is contained in \(\tfrac12 L\) by the unimodular identity for \((1+X)^n/2\). For an element \(z\) of that fractional lattice, \(2z\bmod 2\) is in the binary ideal \((1+X)^{7n/8}\). The generator equals \(1+X^{n/8}+\cdots+X^{7n/8}\) modulo 2, and every multiple modulo \(X^n+1\) repeats one block eight times. Thus each nonintegral \(z\) has at least eight half-integral coordinates and squared length at least 2. The only minimizers in the scaled lattice are the signed integral coordinate units, proving the claim.

For these minima the binary cyclic length of \(\bar f\) is \(n-v=7n/8\). Every single linear mask \(a\) used as weights \(c_j=\langle a,J^j f\rangle\) has its cyclic weight sequence killed by \((1+T)^{n-v}\) modulo 2: shifting the sequence acts on \(\bar f\) by \(J\) or \(J^{-1}\), with the same nilpotent order. All corresponding observed quadratic mixtures have binary cyclic rank at most \(7n/8\). For the same full metric and the same minima, mixed masks \(c_j=\langle a,J^jf\rangle\langle b,J^jf\rangle\) still give full rank with probability at least \(1/4\). This separation follows from the minimum-shell arithmetic at every dyadic size in the family.

## A signed Hadamard window with many foreign words

The genuine part of the observation can have arbitrary integer orbit weights \(s_j\), fixed before the mixed mask is drawn. A nonzero parity profile among the \(n\) positions suffices. Indeed \(P s=\sum_j s_j u_j\) is a nonzero binary matrix by the odd minor, so \(\sum_j s_j\langle a,J^j f\rangle\langle b,J^j f\rangle\) is odd with probability at least \(1/4\). If both signs of an orientation occur, combine their signed weights first. Two equal weights on opposite signs give an even total at that position. An oriented record convention or a charged exact common division is necessary when that happens at every position.

Here is a sufficient condition under which many false records fit the preceding error module. Denote the marked quadratic feature by \(F(x)=\langle a,x\rangle\langle b,x\rangle x\otimes x\). In any signed affine cube use the full Walsh parity sign \((-1)^{d-|\epsilon|}\) at \(x+\sum_{i=1}^d\epsilon_i v_i\), with one common integer weight multiplying the whole cube. The signed sum of \(F\) is the mixed forward difference in the \(v_i\). For \(d\ge5\) it vanishes identically. For \(d=4\) it equals
\[
   \sum_{\rho\in S_4}
        \langle a,v_{\rho(1)}\rangle\,\langle b,v_{\rho(2)}\rangle
                       v_{\rho(3)}\otimes v_{\rho(4)} .
\]
Expanding the four linear factors proves the formula componentwise: a surviving term uses all four increments and therefore has no factor from the base \(x\).

In particular, suppose the signed **foreign** contribution has a sum-of-cubes decomposition with cubes of dimension at least four. The bases can range over arbitrarily many unrelated physical vectors. Suppose also that the increment directions of each four-cube lie in one of a collection of input-computed, rank-\(k_i\) integral physical modules \(H_i\), up to a common \(J\)-rotation of all the directions of that cube. A valid error module at reconstruction precision is generated by the \(T\)-translates of the \(H_i\otimes H_i\); it uses at most \(n\sum_i k_i^2\) additive generators. The higher-dimensional cubes contribute zero, even when their increments lie elsewhere. This computation never enumerates the cube bases. Additional directly certified low-rank errors can be added to the same module, charging their generators.

Consequently a signed, covered observation with one odd orbit profile and \(\sum_i k_i^2=\operatorname{polylog}N\) in the above decomposition admits a deterministic quasipolynomial mixed-mask solve (or a constant-probability randomized trial). The physical calculation must actually deliver the signed aggregate and justify the decomposition of its error, or an equally strong error-containment certificate. Decomposing the sum of *all* records into cubes that also cancel its genuine part would not establish either hypothesis.
