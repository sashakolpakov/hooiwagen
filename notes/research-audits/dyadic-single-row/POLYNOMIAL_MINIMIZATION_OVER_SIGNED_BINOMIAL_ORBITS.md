# Polynomial minimization over signed products of rotated binomials

Fix a nonzero word \(u\) of a rational positive marked lattice \(L\) over \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\ge2\) and an isometric root action. Let \(a,b\) be supplied nonzero coprime integers with \(\max(|a|,|b|)\ge2\). Allow multiplication and division by every \(f_j=a+b\zeta^j\) for \(j\ne0,n\bmod 2n\), as well as rotations. There is a deterministic algorithm to find the least original squared length and **every** minimizing word in this orbit intersected with \(L\). Its bit complexity is polynomial in \(n\) and the full input size, even for binary-variable \(a,b\) and arbitrarily tall \(u\).

The [raw binomial orbit proof](SHORTEST_WORDS_UNDER_SIGNED_MULTIPLICATION_BY_ROTATED_BINOMIALS.md) gives a quasipolynomial search for binary-variable coefficients and polynomial time for each fixed pair. A carry between *unequal* valuations makes the polynomial exponent uniform. The guarantee concerns the complete orbit of the supplied seed. If any global shortest word belongs to it, the algorithm finds a global shortest word.

## Odd and dyadic feasibility

On the saturated field line identify \(u\) with one, so \(S=\{s\in K:su\in L\}\) contains \(R\) and \(C_u=S^{-1}\) is integral. Its norm \(H=[S:R]\) has polynomial bit length and is computed by saturation. For mixed parity put \(d_j=f_j\). For odd \(a,b\), put \(\epsilon=\operatorname{sgn}(ab)\) and \(d_j=f_j/(1+\epsilon\zeta^j)\). The [odd-factor proof](EXACT_MINIMUM_ON_A_SIGNED_ORBIT_OF_ODD_BINOMIAL_FACTORS.md) shows that the \(d_j\) are integral, of odd norm greater than one, and have pairwise coprime ideals. In particular the residue of \(\zeta\) at an odd prime dividing \(f_j\) has order \(2n\) and its \(j\)-th power is \(-a/b\).

For each stride compute \(h_j=\max\{h:u/d_j^h\in L\}\) by membership tests through \(\lfloor\log_2H\rfloor\); likewise compute \(e=v_\pi C_u\) where \(\pi=1-\zeta\) and \(v_\pi(\pi)=1\). For \(u\prod f_j^{z_j}\), odd-place integrality is exactly \(w_j=z_j+h_j\ge0\) for all \(j\). Set \(u_0=u/\prod f_j^{h_j}\). For mixed parity all words \(u_0\prod f_j^{w_j}\) are integral and every nonreal conjugate of every \(f_j\) has modulus strictly greater than one. The rotations of \(u_0\) are precisely the minimizers.

For odd \(a,b\), the remaining integrality requirement is
\[
   \sum_j v_j w_j\ge D,\qquad v_j=\gcd(n,j),\quad
   D=\sum_j v_j h_j-e,\quad V=\max_j v_j=n/2 .
\]
Indeed \(1+\epsilon\zeta^j\) generates the prime over two in the field of \(\zeta^j\), which has ramification index \(v_j\) upon extension to \(K\). An occurrence means one copy counted in the nonnegative corrections \(w_j\). It is nontop if \(v_j<V\).

## One nontop correction suffices

Suppose two nontop occurrences are present, with \(v_{j_1}\ge v_{j_2}\). They may coincide. Remove both, then insert the stride \(j'\) given by \(-\epsilon\zeta^{j'}=\zeta^{2j_1}\). It is nonreal because \(v_{j_1}<n/2\). Adding \(n\) to \(2j_1\) if necessary does not change \(\gcd(n,2j_1)=2v_{j_1}\). The new correction is nonnegative in every coordinate and its total valuation is at least the old one.

Put \(A=\max(|a|,|b|)\), \(B=\min(|a|,|b|)\), \(\delta=A-B\ge2\). At an embedding \(\sigma\), write \(t=-\epsilon\sigma(\zeta^{j_1})\). The corresponding old modulus is \(|A-Bt|\) and the new one is \(|A-Bt^2|\), also when the larger coefficient originally multiplies the root. The identity \(|A-Bt|^2=\delta^2+AB|1-t|^2\) and the bound \(|1-t^2|\le2|1-t|\) give
\[
                     |A-Bt^2|\le2|A-Bt|.
\]
The other removed factor has modulus strictly greater than \(\delta\ge2\) at every embedding because its stride is nonreal. The replacement strictly lowers the modulus everywhere. On the field line the original energy is a positive weighted sum of squared embedding moduli, by invariance of the metric under the root action. The replacement strictly decreases that energy. Consequently **every minimizer has at most one nontop occurrence in total**.

Enumerate the \(O(n)\) choices of that stride or its absence. If its valuation contribution is \(w\), the top strides \(n/2,3n/2\) both have valuation \(V\) and constant modulus \(\sqrt{a^2+b^2}\). The optimal total top multiplicity for this choice is \(t=\max(0,\lceil(D-w)/V\rceil)\). Enumerate its \(t+1\) splits between the two top strides. Compare original costs, retain all ties and their rotations, and remove duplicates.

Each \(h_j\le\log_2H\), so \(t\le 1+(2n-2)\log_2H\). Field products, division, exact lattice membership, and grade checks have polynomial bit cost. For example multiplication in the power basis adds the coefficient bit heights and \(O(\log n)\); all exponents are polynomial in the input size and field inversion has polynomial bit complexity. The intermediate word \(u_0\) may be fractional. Only the final words must belong to \(L\). This proves the uniform polynomial bound, including enumeration of every tie.

## Several shapes with disjoint odd parts

The same polynomial algorithm applies to a written list of coefficient pairs if all the ideals \((d_{\ell,j})\) are pairwise coprime across the whole list of factors. One tests this condition by ideal sums. The maxima \(h_{\ell,j}\) then give independent odd lower bounds. A positive correction from a mixed-parity shape never occurs in a minimizer, since it strictly expands the metric and contributes zero dyadic valuation. When there are odd-coefficient shapes, the two removed nontop factors can come from different shapes. Double the one of larger valuation in its own shape. Its modulus grows by at most a factor of two at every embedding; the other modulus was strictly larger than two. Hence the whole bank again has at most one nontop occurrence at a minimum.

All eligible top corrections have valuation \(V\). Only the shape with the least top modulus can occur. Two distinct odd-coefficient shapes with equal top modulus would give identical nontrivial odd product ideals from their two conjugate top factors: in either shape this product is generated by \((a^2+b^2)/2>1\). That contradicts the tested coprimality. Thus the same two-stride tie enumeration applies. If all shapes have mixed parity, maximal odd division alone solves the problem. The work is polynomial in the entire written list and original data. Common odd factors across distinct shapes require additional constraints and fall outside this extension.
