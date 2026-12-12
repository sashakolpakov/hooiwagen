# Recovering a graph word from a product or a local subfield ray

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb QR\), \(n\ge2\) a power of two, \(Q=2^b\ge2\), \(\pi=1-\zeta_{2n}\), and \(e=nb\). Write \(v(\pi)=1\). In the graph \(y=Hx\bmod QR\) the physical grade is \(q_0(x)+q_0(y)\), the sum of the power-basis coefficient squares. All caps are closed. Choose \(c=0\) when \(H\) is a dyadic unit and \(c=1\) otherwise, so \(U=H+c\) is a dyadic unit.

* A supplied value of \(p=x(y+cx)\), even just modulo \(Q^2R\), determines all graph words with that reading through \(B\le Q^2\) in deterministic polynomial bit time. Through \(B<Q^2/16\) each nonzero reading has at most one antipodal pair.
* Fix a supplied \(p_0\in K^\times\) and a subfield \(E\) of degree \(d\). Through \(B\le\min(Q^2,2nQ)\) one can minimize the true graph grade subject to the **local** ray condition below in \(n^{O(d+1)}(d+2)^{O(d+1)}\operatorname{poly}(\text{input bits})\) time. This requires neither a product value nor an \(E\)-scalar. A global winner with \(p\in p_0 E^\times\) suffices for recovery of a global minimum.
* For an odd-total-degree polynomial in Galois conjugates of the two arms, homogeneous separately in each pair and a unit on the graph direction, the local test gives **one** affine \(d\)-generator family at the full modulus \(Q\) per valuation. The same physical optimization bound applies. An integer group-ring test below extends the construction to certain even multidegrees.

The subfield bounds give strict \(2^{O(\log^2 n)}\operatorname{poly}(\text{input bits})\) time for \(d=O(\log n)\). The incumbent \(2nQ\) follows from Minkowski on the graph of covolume \(Q^n\). A pure axis supplies the incumbent \(Q^2\). The algorithm for affine residue families at this cap enforces the original fine graph even for families at a coarser modulus. [Small residue families](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

The joint readout section extends both the named-product and the local-ray algorithms to every fixed number of tracks. In particular it applies to the systematic graphs produced by the general marked-lattice compiler.

## One product

For \(x\notin QR\) set \(a=v(x)<e\), \(u=x/\pi^a\), \(T=e-a\). In the dyadic completion, \(y+cx\equiv Ux\bmod\pi^e\) implies
\[
 v(p)=2a,\qquad p/\pi^{2a}\equiv Uu^2\bmod\pi^T.                         \tag{1}
\]
The required product precision before division is \(e+a\le2e\). A nonzero reading modulo \(Q^2R\) reveals \(2a\). Reject odd valuation. If \(x\in QR\), both arms lie in \(QR\). Through \(Q^2\) this permits only zero or one signed \(Q\)-axis. Check these explicitly, including a nonzero first axis when \(c=1\). A zero reading modulo \(Q^2R\) can occur only in this boundary case.

For \(T>2n\), unit square roots in (1) lie in at most two residues modulo \(\pi^{T-n}\). The valuations of the factors of \(u_1^2-u_2^2\) sum to at least \(T\), and at least one is at most \(v(2u_1)=n\). Multiplication by \(\pi^a\) gives \(x\) modulo \(Q/2\), up to sign.

To find a root, start at \(u=1\bmod\pi\). For \(1\le i<n\), changing the \(\pi^i\) digit toggles the leading change at degree \(2i\), by expansion of \(2u\pi^i+\pi^{2i}\). Set it to agree with the target square there. At \(i=n\) fix the digit to zero. Negation interchanges the two choices at this digit and preserves all lower ones. For \(i=n+1,\ldots,T-n-1\), changing the digit toggles degree \(n+i\). The final check modulo \(\pi^T\) also verifies every forced intermediate bit. The residue field is binary, and higher digits cannot affect any earlier decision. Finite ideal arithmetic for these \(O(T)\) tests is polynomial in the written bits.

In the deep case take either centered residue \(x_0\bmod Q/2\) and write \(x=x_0+(Q/2)s\). After choosing \(x\), center \(Hx\bmod Q\) and write \(y=y_0+Qt\). Coordinatewise centering gives
\[
 \|s\|_1+4\|t\|_1\le\|s\|_2^2+4\|t\|_2^2\le16B/Q^2 .
\]
Enumerate at most 16 signed coordinate additions in total, then recheck graph, product and grade. For the exact product and \(x\ne0\), one may instead recover \(y=p/x-cx\) by field division. If \(T\le2n\), \(x\in(Q/4)R\) for \(Q\ge4\). Use \(x=(Q/4)s\) in the same bound. For \(Q=2\) enumerate the entire coefficient ball of squared radius at most four. These searches include all ties and cost \(O((4n+1)^{16})\) times a polynomial in the written bits. Through \(B<Q^2/16\) each centered lift is unique and the shallow case contributes only zero. [Square-root readout for two real measurements](TWO_REAL_PROFILES_ON_A_DYADIC_GRAPH.md) · [Separate arm norms](LAURENT_DECODING_OF_TWO_ARM_PROFILES.md)

## A local ray of product values

Use integral bases of \(R,O_E\) and a uniformizer \(\lambda\in E\) for the unique dyadic prime of \(E\). For a supplied embedded subfield compute \(O_E=E\cap R\) and its dyadic prime by lattice intersection. Choose a basis element of that prime outside its square. Total ramification gives \(v(\lambda)=n/d\). At \(x\notin QR\) the local condition is
\[
 p\equiv p_0 f\bmod\pi^{e+a},\qquad f\in E_\lambda^\times,\qquad v(p_0 f)=2a.       \tag{2}
\]
Here \(E_\lambda\) is the completion, with integer ring \(\widehat O_E\). Retain boundary axes separately for the unrestricted minimum.

Try \(0\le a<e\). Skip the branch if \(j=(2a-v(p_0))/(n/d)\) is not integral. Write \(f=\lambda^j\epsilon t^2\) with \(t\in\widehat O_E^\times\), taking at most \(2^{2d}\) representatives \(\epsilon\) of units modulo \(\lambda^{2d+1}\). Hensel's lemma at 1 makes every deeper principal unit a square because \(v_E(2)=d\). If \(T>2n\), solve
\[
       z^2\equiv p_0\lambda^j\epsilon/(U\pi^{2a})\bmod\pi^T .
\]
For each success include the affine family
\[
        x\in \pi^a z(1+\lambda\widehat O_E)\pmod{(Q/2)R}.                       \tag{3}
\]
The sign is absorbed in the local units, which form \(1+\lambda\widehat O_E\). Reduction of \(O_E\) gives all the finite local residues, so an integral basis supplies at most \(d\) ordinary generators. Conversely each member has valuation \(a\). After division by \(\pi^a\) its unit agrees with \(zt\) modulo \(\pi^{T-n}\) for a local \(E\)-unit \(t\). Squaring preserves precision \(T\) since \(T>2n\). This proves (2) via (1). In shallow branches enumerate the short physical candidates and test the normalized product by normal-form membership in the finite affine image of \(p_0\lambda^j(1+\lambda\widehat O_E)\).

At coarse modulus \(Q/2\) we have \(B/(Q/2)\le4n\) and \(B/(Q/2)^2\le4\). The small-family theorem prices every branch with the full graph constraint. This solves the local restriction exactly. If a global minimum has \(p\in p_0E^\times\), a least returned word is a global minimum. Filtering just the local minimizers for global equality could miss the least word obeying the stronger equality.

## Joint readout at every fixed track rank

At \(T\le2n\), a unit-square target has no root or one full class of roots modulo \(\pi^{\lceil T/2\rceil}\). If the difference of two roots had smaller valuation, their sum would have that same valuation, contradicting the required precision. Conversely any change at depth \(\lceil T/2\rceil\) preserves the square. Find the class by choosing digits \(i<\lceil T/2\rceil\) as above and verifying the final square. Thus every valuation specifies at most two first-arm classes modulo \(Q/2\). For a product ray in a shallow branch, replace the period in (3) by \(\pi^{a+\lceil T/2\rceil}\widehat R\), contained in \((Q/2)\widehat R\). This works on readings of large archimedean size.

Take \(x,y\in R^r\), \(y=Hx\bmod Q\), and \(s=Ax\) with \(A\in R^{r\times r}\) and \(v(\det A)=0\). Supply integral linear forms \(t_i(x,y)\) satisfying \(t_i\equiv U_i s_i\bmod Q\) on the graph for dyadic units \(U_i\). Verify this condition on a graph basis. Such readings exist on every input, for example \(A=I\) and \(t_i=x_i+y_i-(Hx)_i\). The coefficients of these forms may have arbitrary height.

Given \(s_i t_i\bmod Q^2\) for each \(i\), a nonzero residue reveals \(a_i=v(s_i)<e\). A zero residue means \(s_i\in QR\), since below level \(e\) both factors have valuation \(a_i\). A single zero reading only constrains its own row. The square analysis recovers the vector \(s\bmod Q/2\) in at most \(2^r\) possibilities. Invert \(A\) modulo \(Q/2\), center \(x\), and center \(Hx\bmod Q\) for each choice of input lift. The combined budget of 16 signed corrections applies in the original physical coordinates through \(B\le Q^2\). Test all readings, the graph and the grade. The cost is \(2^r(4rn+1)^{16}\operatorname{poly}(\text{input bits})\), including \(Q=2\) by direct small-ball search. This lists every tie.

For a tuple of local product rays with subfield degrees \(d_i\), each finite valuation branch and unit-square-class choice gives one fine affine condition on \(s_i\bmod Q\), with at most \(d_i\) generators after reduction modulo \(Q/2\). For each row specify whether the finite boundary predicate \(s_i=0\bmod Q\) is accepted. Acceptance places no condition on that row's product at higher precision. Transport the joint fine conditions through \(A^{-1}\) modulo \(Q\), then impose the full graph on the physical coordinates. The coarse difference module has at most \(\sum_i d_i\) ordinary generators. The total cost through \(B\le\min(Q^2,2rnQ)\) is
\[
 (e+1)^r\,2^{O(r+\sum_i d_i)}
 (rn+1)^{O(1+\sum_i d_i)}(2+\sum_i d_i)^{O(1+\sum_i d_i)}
 \operatorname{poly}(\text{input bits}).
\]
The \((e+1)^r\) factor charges the valuations and boundary sectors, so fixed \(r\) matters for the polynomial dependence on binary height. This gives the strict quasipolynomial bound when \(\sum_i d_i=O(\log n)\). If a shortest graph word satisfies the specified local predicates, the search attains its grade. The known reduction from the unrestricted marked problem supplies a systematic graph of this fixed track rank. A shortest graph word decodes to a shortest source word. The product values or winning rays needed here are additional information. [Fixed-rank graph compiler](ONE_DELAY_DYADIC_FIRST_MINIMUM.md)

Consequently there is also a two-way search reduction at the requested time bound. A supplier of at most \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) product-residue tuples containing the tuple of at least one graph minimum, at that total cost and for every compiler output, would solve the original problem: apply the polynomial decoder to each tuple and minimize the verified grade. In the reverse direction an unrestricted fixed-rank solver applies to the graph itself, of rank \(2r\), and one evaluation on its shortest word supplies a singleton tuple. This equivalence includes the work needed to form all rejected tuples.

## Odd total degree across Galois conjugates

Let \(G=\operatorname{Gal}(K/\mathbb Q)\). Supply a dyadically integral polynomial \(F\) in the pairs \((X_\sigma,Y_\sigma)\), homogeneous of degree \(m_\sigma\) in each pair. A multihomogeneous circuit with known degrees and polynomial-cost modular evaluation also suffices. Assume \(k=\sum m_\sigma\) is odd and \(\gamma=F((1,\sigma H)_\sigma)\) is a dyadic unit. For \(V=F((\sigma x,\sigma y)_\sigma)\), impose \(V\equiv p_0 f\bmod\pi^{ka+T}\) with \(v(p_0 f)=ka\). The full value and potentially large ideal power need not be written out.

Put \(D=\sum m_\sigma[\sigma]\) in the integral group ring and \(\chi_D(u)=\prod_\sigma\sigma(u)^{m_\sigma}\). Homogeneity and \(y/x\equiv H\bmod\pi^T\) give
\[
 V/\pi^{ka}\equiv\gamma_a\chi_D(u)\pmod{\pi^T},\qquad
 \gamma_a=\gamma\prod_\sigma(\sigma\pi/\pi)^{a m_\sigma}.                      \tag{4}
\]
Compute \(D'\), the inverse of \(D\) modulo \(2^T\), from the regular multiplication matrix. Its determinant is odd. The reason is that \(D\) has odd augmentation and the augmentation ideal of the binary group algebra is nilpotent because the elements \(g-1\) for cyclic generators of this abelian 2-group are commuting nilpotents. The unit group modulo \(\pi^T\) has order \(2^{T-1}\), so the two induced maps \(\chi_D,\chi_{D'}\) are inverses. Both preserve the image of \(\widehat O_E^\times\), since every subfield is Galois-stable.

Skip the branch unless \(j=(ka-v(p_0))/(n/d)\) is integral. Set
\[
 b_a=\chi_{D'}\!\left((p_0/\pi^{v(p_0)})(\lambda/\pi^{n/d})^j/\gamma_a\right)
       \bmod\pi^T .
\]
The qualifying first arms are exactly
\[
                  x\in\pi^a b_a(1+\lambda\widehat O_E)\pmod{QR}.               \tag{5}
\]
This is one affine family at the fine modulus. Powers in the algorithm are modular powers of units, even when degrees are binary-written. Negative exponents use modular inversion. Its arithmetic cost is polynomial in the written bits. For example \(F=X_{\mathrm{id}}Y_{\mathrm{conj}}^2\) gives \(D=1+2[\mathrm{conj}]\) when \(H\) is a unit. The corresponding map is \(u\mapsto u\bar u^2\).

## An exact test for certain even degrees

Let \(J=\operatorname{Gal}(K/E)\), \(N_J=\sum_{\sigma\in J}[\sigma]\), and \(S\) be the image of \(\widehat O_E^\times\) in the units modulo \(\pi^T\). With (4) and the same valuation test, write the desired condition as \(\chi_D(u)\in c_a S\). For a given integer \(v_0\ge1\), test by ordinary modular linear algebra for group-ring elements \(A,B'\) with
\[
                  AD=2^{v_0}+B'N_J\bmod 2^T.                                    \tag{6}
\]
An equality over the 2-adic integers suffices at every precision. Write \(L=2^{v_0}\). The normalized local norm \(\chi_{N_J}\) of a unit lies in \(S\), and every conjugation action here preserves \(S\). Applying \(A\) therefore implies \(u^L\in\chi_A(c_a)S\). This necessary condition will be refined before physical optimization.

If \(T>2v_0n\), split \(S/S^L\) by enumerating at most \(2^{(v_0+1)d}\) unit representatives modulo \(\lambda^{(v_0+1)d+1}\). Indeed each square root of a principal unit at depth \(l>2d\) can be taken at depth \(l-d\), by Hensel at 1, so iteration suffices. Undo \(v_0\) squares, losing \(n\) digits per step and keeping both signs. At every step the incoming precision is greater than \(2n\). Find at most \(L\) roots \(z\) per representative, at precision \(T-v_0n\). Every possible \(u\) now has the form
\[
         u=z t(1+h),\qquad t\in S,\qquad h\in I=\pi^{T-v_0n}/\pi^T.
\]
Take any unit lift of \(z\) in the finite ring. Since \(I^2=0\), putting \(D_+(h)=\sum m_\sigma\sigma(h)\), the original test on \(h\) is exactly
\[
                     1+D_+(h)\in c_a\chi_D(z)^{-1} S .
\]
The right hand side is an additive affine coset since the local \(E\)-units are \(1+\lambda\widehat O_E\). Its pullback in \(I\) is empty or an additive coset \(h_0+W\) computed by integer normal forms. Enumerate unit classes \(\tau\) in \(\widehat O_E/L\widehat O_E\), at most \(L^d\). Since \(L I=0\), the resulting **exact** choices for \(u\) modulo \(\pi^T\) form
\[
           z\big[(1+h_0)(\tau+L\widehat O_E)+\tau W\big].
\]
Both directions of this equality use \(tw=\tau w\) for \(w\in W\). Multiplication by \(\pi^a\) gives a fine affine condition on \(x\bmod Q\) whose reduction modulo \(Q/L\) has at most \(d\) ordinary generators. Retain this fine affine condition and the graph during prefix optimization. In the small-modulus branch enumerate the coarse residues and their short centered corrections and check both fine conditions. In the large-modulus branch the affine-hull argument uses only the \(d\)-generator bound on coarse differences. Compute every prefix of the full affine lattice by normal forms.

For \(T\le2v_0n\), \(x\) is divisible by \(Q/L^2\) if \(Q\ge L^2\). Its normalized coefficient squared norm is at most \(L^4\). For \(Q<L^2\) the entire input-arm squared norm is at most \(L^4\). Enumerate these first arms, center and correct the second arm, and test (4) by exact modular evaluation. This handles all shallow cases even if (6) fails there. In deep branches a missing certificate (6) means that this algorithm has no guarantee for that branch. With \(d=O(\log n)\), \(16^{v_0}=O(\log n)\), and (6) at each required deep valuation, the entire cost is \(2^{O(\log^2 n)}\operatorname{poly}(\text{input bits})\): the coarse period ratio is \(L\), the small-modulus correction exponent is \(O(L^2)\), the shallow enumeration exponent is \(O(L^4)\), and the total number of root, unit and valuation choices contributes at most \(eL\,2^{(2v_0+1)d}\). This tests the local condition on the returned physical words without assuming any global equation.

The proof allows quotients of two separately homogeneous polynomials with invertible leading units. Subtract the multidegrees and divide the known leading units. For several tests with the **same** \(E\), one can use \(\sum_i A_iD_i=2^{v_0}+B'N_J\bmod 2^T\), starting from \(u^L\in(\prod_i\chi_{A_i}(c_{a,i}))S\). Intersect all affine conditions on \(h\). Each \(\chi_{D_i}\) preserves \(S\), so \(t\) cancels throughout. For \(v_0=0\) the combined congruence yields \(u\in zS\) at full precision. Each original test is constant on that coset and may be checked on \(z\).

A ray may be given by ratios \(\sigma p/p\) for generators of \(J\). Solve \(\sigma p_0=w_\sigma p_0\) by rational linear algebra. The nonzero solutions form one \(E\)-line if they exist, since their ratios are fixed by \(J\). Unknown root-of-unity ratios in this promise cost at most \((2n)^2\) trials, since subgroups of the dyadic Galois group have at most two generators.

## Computing the index for any operator

One can remove (6) and measure the number of required families. At precision \(T\) put \(U_T=(R/\pi^T)^\times\) and \(C=\ker(U_T\xrightarrow{\chi_D}U_T/S)\). Then \(S\subseteq C\). Normal forms give either emptiness or a coset \(bC\) of all solutions. For multiple tests compute the joint kernel and affine solution. Present \(U_T\) by \(1+\pi^i\) for \(1\le i<T\). Removing successive nonzero \(\pi\)-digits multiplicatively writes each unit with binary exponents. Express every \((1+\pi^i)^2\) in later generators. These triangular relations give the full presentation since their determinant is \(2^{T-1}=|U_T|\). The analogous successive generators in \(E\) give the image \(S\). Digit removal also computes Galois actions and reduction maps. All this has polynomial bit cost.

Fix \(v_0\ge1,\ L=2^{v_0}\), and \(r=\max(1,T-v_0n)\). Compute \(\kappa(a,v_0)=[\operatorname{red}_r C:\operatorname{red}_r S]\) and enumerate this many cosets in the reduction of \(bC\), lifting representatives \(z\) to actual solutions. If \(T>2v_0n\), the group \(C\cap(1+\pi^r)\) at precision \(T\) equals \(1+W\) for an additive group \(W\), since \((\pi^r/\pi^T)^2=0\). Compute \(W\) by the additive test. The solution set is the union of \(z S(1+W)\): after removing a representative and an \(S\)-unit, the remaining unit is in \(C\cap(1+\pi^r)\). Each part is priced by the fine affine construction above.

For \(T\le2v_0n\), put \(M=2^{\lfloor a/n\rfloor}\). Divide the two arms and modulus by \(M\), which divides both arms. Now \(Q'=Q/M=2^{\lceil T/n\rceil}\le L^2\) and \(B'=B/M^2\le(Q')^2\). Each representative gives at most \(d\) additive generators for the normalized first arm modulo \(q'=\max(1,Q'/L)\), because an ambiguity modulo \(\pi^r\) disappears there after multiplication by \(\pi^a/M\). Enumerate at most \((q')^d\le L^d\) coarse labels per coset, center both arms, and enumerate corrections of total squared norm at most \(4B'/(q')^2\le4L^2\). Check both the fine graph and exact unit predicate on the resulting words. Thus \(d=O(\log n)\), \(4^{v_0}=O(\log n)\) give cost \(2^{O(\log^2 n)}\operatorname{poly}(\text{input bits})\) times \(\max_a\max(1,\kappa(a,v_0))\).

When (6) holds, \(\kappa(a,v_0)\le L\,2^{(v_0+1)d}\) also in the shallow case. At square precision \(l\le2n\), any two roots agree modulo \(\pi^{\lceil l/2\rceil}\): below that depth their sum and difference have equal valuations. At \(l>2n\) the two opposite residues suffice. Thus each square step loses at most \(n\) digits and leaves at most two classes. Iterate on each necessary \(L\)-power target through \(v_0\) steps, allowing the \(E\)-unit factor, to cover all roots modulo \(\pi^r\). This proves the sharper sufficient budget \(4^{v_0}=O(\log n)\) for the algebraic criterion. A tautological test has \(C=U_T\) and measured index \(2^{r-\lceil rd/n\rceil}\), since \(\pi^r\widehat R\cap\widehat O_E=\lambda^{\lceil rd/n\rceil}\widehat O_E\).

## The coverage question

For the odd-degree test the contribution of the chosen polynomial to (5) is its known unit on the graph direction and its multidegree. Every unit multiplier can already occur by multiplying a reading by a constant. Finding a useful local ray still requires locating a family in (5) that meets the first shell. Every output is checked against the full graph and original grade.

There is a restriction on forcing a ray by a field identity. Suppose a nonzero separately homogeneous polynomial takes values in a fixed \(p_0E\) at **all** integral graph words. The graph is a full ordinary lattice, hence Zariski dense in the two-arm coefficient space. In embedding coordinates \(\tau(F/p_0)=F/p_0\) is a polynomial identity for every \(\tau\in J\), where \(\tau\) permutes conjugate pairs and acts on coefficients. The multidegrees are constant on each \(J\)-orbit. Consequently \(D\in N_J\mathbb Z[G]\), and the total degree is divisible by \([K:E]\). For a proper subfield it is even. A bank of such identities at this \(E\) also consists of multiples of \(N_J\). For \(v_0<T\) the right side of (6) cannot lie in this ideal: within the identity \(J\)-coset its coefficients differ by \(2^{v_0}\) modulo \(2^T\). This permits polynomials chosen from the full \(H\), but requires an identity on the whole lattice. A relation specific to a minimum remains possible.

At primitive valuation the odd-degree map sends all first-arm units onto the full finite unit group. Every such arm extends to an integral graph word. A relative norm gives a guaranteed subfield value, and its operator annihilates the quotient needed by (6). For fixed global ordinary-product rays the dominant map \((x,y)\mapsto x(y+cx)\) pulls back a linear equation of a proper ray to a nonzero quadratic. The native polynomial avoidance bound supplies large-modulus graphs for which a predeclared quasipolynomial bank of these global rays misses every nonzero affordable word. This leaves acquisition from the full input at its first shell open. [Native polynomial avoidance](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md)

For the ordinary product, an independent count at \(Q=n^2\) shows that a predeclared quasipolynomial bank of **local** rays of degree \(O(\log n)\) also misses every nonzero affordable word with probability \(1-n^{-n/2+o(n)}\) over the fresh digits of \(H\). This count permits using all of \(H\) to compute and optimize each family for its declared ray. It leaves open selecting new rays using those same digits. [Fixed local product-ray banks](FIXED_LOCAL_PRODUCT_RAY_BANKS.md)

## Rays computed from the higher digits of the multiplier

There is a stronger obstruction for functions of one field variable. Let \(Q=n^2\), \(B=2nQ\) and fix \(H\bmod 4R\). Permit the algorithm to use a bank of centers \(p_0(H)=b_0 f(U)\), \(U=H+c\), where each \(b_0\in K^\times\), subfield \(E\), and rational expression \(f\) is predeclared conditional on the prefix. Write \(f=P_1/P_2\) with dyadically integral coefficients and with both \(P_i\) units on that residue disc. All the higher digits of \(H\) enter the numerical value of each center. The algorithm may choose among these centers after seeing the full input.

Set \(A_+(T)=T/f(T)\) and \(A_-(T)=T^{-1}/f(T)\). At a unit \(T\) on the disc their logarithmic derivatives are
\[
   T A_+'(T)/A_+(T)=1-Tf'(T)/f(T),\qquad
   T A_-'(T)/A_-(T)=-1-Tf'(T)/f(T).
\]
Their difference is 2. At a fixed lift of the prefix at least one derivative has valuation \(j\le n\), and the same \(j\) holds on the whole disc because the lifts agree modulo \(\pi^{2n}\). For the chosen sign and any distinct \(s,t\) on the disc,
\[
              v(A_\pm(s)-A_\pm(t))=v(s-t)+j .
\]
Indeed the Taylor remainder after the linear term lies in \((s-t)^2\widehat R\) by the unit-denominator and integrality conditions. Since \(v(s-t)\ge2n>j\), the linear term determines the valuation. A named value of \(A_\pm(U)\bmod\pi^T\) thus has at most \(2^n\) preimages **among residues modulo \(\pi^T\) in the prefix**. This also holds for \(T\le j\) by the trivial size bound.

For the plus sign, fix \(x=\pi^a u\). The product agrees with \(Ux^2\bmod\pi^{e+a}\), so a local hit requires \(A_+(U)\bmod\pi^{e-a}\) to belong to one known coset of the local \(E\)-units, determined by \(b_0,a,u\). For the minus sign fix \(z=y+cx=\pi^a u\) instead. It has the same valuation as \(x\) below \(e\), and \(xz\equiv U^{-1}z^2\bmod\pi^{e+a}\). The corresponding test uses \(A_-(U)\). Either chosen arm has grade at most \(2B\), since \(c=0\) or \(1\). Thus a fixed arm permits at most \(2^n 2^{\lceil(e-a)d/n\rceil}\) multiplier residues at the required precision.

Apply the valuation grouping of the fixed-bank estimate to this chosen arm. For \(D_0=2^{\lfloor a/n\rfloor}\le\sqrt{2B}\), its normalized coefficient count is bounded by \([C(1+\sqrt Q/D_0)]^n\). The allowance \(2^n\) is absorbed in \(C^n\), and the factor two from the cap only changes \(C\). For fixed \(d=O(\log n)\) bounds and a bank of \(2^{O(\log^2 n)}\) such functions, the probability of any local hit through \(B\) is at most \(n^{-n/2+o(n)}\). The argument holds simultaneously over every signed binary exponent in the family \(f(T)=T^m\), even if \(m\) is selected from \(H\): modulo \(Q\), every unit raised to \(n\) is 1 modulo 2 by Frobenius, then \(b-1\) further squarings give 1 modulo \(Q=2^b\). Only \(n2^{b-1}\) powers need enter the bank. Subfield units multiplying the centers make no change to the rays.

For any predeclared homogeneous polynomial of ordinary degree \(k\ge1\) in the two **unrotated** arms, its unit value on the graph direction may be included in the same calculation. With a unit regular center factor \(f(U)\), the two normalized functions are \(F(1,U-c)/f(U)\) and \(U^{-k}F(1,U-c)/f(U)\). Their logarithmic derivatives differ by \(k\). For fixed \(v_2(k)=h\), conditioning on a prefix modulo \(2^{h+1}\) if necessary gives the same estimate, up to constants depending on \(h\). The estimate concerns coefficients predeclared on the prefix and unit regular one-variable arithmetic. It gives no bound for arbitrary operations on individual coefficients of \(H\), on Galois-conjugate variables, or for a circuit built using a shortest word.

A separate multi-pivot argument extends the obstruction to regular functions of **all ordinary multiplier coefficients** on the sparse prefix. The proof permits a bank chosen after seeing additional low bits, prices every remaining physical pivot, and still leaves unrestricted full-input arithmetic available. [Coefficient-dependent ray centers](COEFFICIENT_REGULAR_PRODUCT_RAY_CENTERS.md)

## Finite arithmetic checks

At \(Q=8\) in degrees two and four, direct power-basis multiplication gives respectively 4 and 64 occupied unit-square residues. On every unit target (32 and 2048 targets), the digit decoder returned precisely the set of root residues modulo 4 found by testing all units, including the empty set.

For \(K=\mathbb Q(\zeta_8)\), \(E=\mathbb Q(i)\), \(H=1+2\zeta_8\), \(p_0=\zeta_8+2\zeta_8^3\) and \(F=x\bar y^2\), direct local membership agreed with (5) on all 69,885 nonzero first-arm residues at moduli 4, 8 and 16. There were respectively 15, 63 and 255 qualifying residues. At modulus 16 the local ray has least physical grade 78. The full graph has minimum 6, attained by \((1,H)\). Indeed through grade 6 each coefficient of \(y-(1+2\zeta_8)x\) has absolute value at most 6, so it vanishes. The grade then equals \(2q_0(x)+2q_0((1+\zeta_8)x)\). For nonzero \(x\), the element \((1+\zeta_8)x\) cannot be a signed monomial, since \(1+\zeta_8\) has field norm 2. This gives the lower bound.
