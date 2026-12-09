# Two coefficient tracks with a common penultimate multiplier


## Recovering the affordable field line

Form the index-two extension \(E_j=\{(x,y):y-H_jx\in(Q/\pi)R_N\}\) by Hermite normal form. Increase \(Q\) in the coefficient bound by a factor \(2^N\), adding \(N\) bits. At a protected query \(\mu(E_j)\le B_*\). In ordinary dimension \(2N\) the first vector of a \(3/4\)-LLL basis has length at most \(2^{(2N-1)/2}\sqrt{B_*}\). The strengthened coefficient divisibility bound forces it onto \(K(u,v)\), where \(K=\mathbb Q(S)\). Its \(N\) scalar rotations span this line rationally. Integer intersection with \(E_j\) gives its saturated unary lattice. Every shortest word there is a true affine winner, since the kernel minimum is strictly higher. Thus the constructed instances retain arbitrary unary shortest-vector search even with their affordable field line supplied. LLL obtains that line from the output graph in polynomial bit time. The same increase in \(Q\) works for the prescribed rational ratio construction. [Rational-line recovery](../../DYADIC_GRAPH_RATIONAL_LINE.md) · [Prescribed rational ratio](TWO_TRACK_PRESCRIBED_RATIONAL_GAP.md)

## An exact check at two source depths

Take \(a=64,\ I=R_m\). In degree \(m=2\) use \(h=1\); in degree \(m=4\) use \(h=2/(1-\zeta_{2m})\). Give both the source metric \(q(z)=\|hz\|^2\). The deepest winning valuations are respectively zero and one. In the second case \(hR_4\) consists of integral words whose four coefficient parities agree. Its minimum is four, attained at \(h(1-\zeta_8)=2\). A word at depth at least two costs at least twice this minimum. Set \(D=2^{16}a w_0 h+w_0(-w_0^{-1}\bmod a)\), using the least nonnegative residue. Write \(g=(1-\zeta_{2m})^{j_*}\), so \(z=gz'\) on the protected layer. Exact enumeration of all nonzero \(z'\in R_N\) with \(\|z'\|^2\le4\) gave the following results.

| Source degree | Protected depth | \(\log_2 Q\) | Words checked | Affine minimum ties in the enumeration | Kernel minimum ties in the enumeration | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0 | 376 | 1,712 | 16 | 16 | \(16130/16003\) |
| 4 | 1 | 596 | 34,144 | 32 | 32 | \(16130/16003\) |

The calculation used the exact Gram entries of the shifts of \((ug,vg)\). It also verified the unit modular inverse, the common multiplier modulo \(Q/2\), its residue one modulo \(a\), and the affine syndrome of the first column. The proof above accounts for unrestricted coefficient heights.
Alexander Kolpakov

Let \(m\ge2\) be dyadic. Any unary marked \(R_m=\mathbb Z[\zeta_{2m}]\)-lattice with invariant integral squared norm \(q\) and integer incumbent \(U\ge\mu=\min_{z\ne0}q(z)\) reduces to at most \(m/2\) scalar graph searches at degree \(N=4m\). Clear a common Gram denominator first if needed. Each query uses two integral coefficient tracks, ordinary squared norm and the equation
\[
       y-H_jx=Q/\pi \pmod {Q R_N},\qquad \pi=1-S,\quad S=\zeta_{2N}.
\]
The modulus \(Q\) is dyadic and all multipliers coincide modulo \(Q/2\). For any dyadic integer \(a\ge32(U+1)\), they can all be required to equal one modulo \(a\). On a protected query the true squared kernel minimum divided by the true squared affine minimum is exactly \(1+\epsilon_a\), where
\[
      \epsilon_a=\frac{a^2-(a-1)^2}{a^2+3(a-1)^2}.
\]
A returned minimum recovers a shortest original word. The classical deterministic construction costs polynomially in the written source and \(\log a\). The wider compiler covers arbitrary rank and all sufficiently small rational ratios. Here the systematic graph has exactly two physical tracks, including for nonprincipal sources. [Wider thin-gap compiler](EXACT_THIN_GAP_RAMIFIED_SEARCH.md) · [Homogeneous graph compiler](../../DYADIC_GRAPH_LIFT.md)

## Preserving the ideal with two coefficients

Place the source in an integral ideal \(I\subset R_m\) with transported metric \(q(z)=\operatorname{Tr}(\alpha z\bar z)/m\), \(\alpha\) totally positive. Divide by its full power of \(1-\zeta_{2m}\) to make \(I\) prime to two, transporting the metric. Ideal normal form computes that valuation. Compute \(e\) with \((1,e)=I^{-1}\), where the pair generates a fractional ideal. [Unary membership construction](../../EXACT_TWO_TRACK_METRIC.md)

Use \(P=S^{-1}-1+S,\ t=a-1,\ W=a^2+t^2P^2\). The real element \(P\) is a unit since \(SP=(1+S^3)/(1+S)\) is integral and numerator and denominator have the same absolute norm. The integer \(w_0=|N_{\mathbb Q(S)/\mathbb Q}(W)|\) is odd and has polynomial bit length. In \(R_m\) compute the part \(\mathfrak b\) of \((w_0)\) coprime to \(I\). Its ideal gcd with a sufficiently large power of \(I\) splits off the shared primary factors, with all exponents bounded by the binary logarithm of the ideal norm. Choose \(D\in e+R_m\) satisfying
\[
       D\in\mathfrak b I^{-1},\qquad D+1\in a I^{-1}.
\]
These impose zero residue at primes of \(\mathfrak b\) and residue \(-1\bmod a\) locally at two. CRT applies since \(I,\mathfrak b,(a)\) are pairwise coprime and \(e\) is locally integral at the latter two. Integer ideal coset intersection finds a solution. Translates by \(a w_0 R_m\) retain these conditions and \((1,D)=I^{-1}\).

Put \(\delta=1/[32(U+1)]\). In this translate choose \(D\) and a positive power of two \(C\) giving
\[
       (1-\delta)C^2q(z)\le q_D(z):=\|z\|_0^2+\|Dz\|_0^2
                           \le(1+\delta)C^2q(z)
\]
on the entire base real space. Prescribe \(C\sqrt{\sigma\alpha}\) at each embedding. Subtract the initial \(D\), divide by \(a w_0\), apply inverse Fourier interpolation, and round coefficients. An estimation error at most \(1/4\) before rounding gives final embedding error at most \(ma w_0\). Taking \(C\min_\sigma\sqrt{\sigma\alpha}\ge8(1+ma w_0)/\delta\) suffices, including the constant one in the squared norm. Norm and coefficient bounds give polynomial precision, and exact rational Gram comparisons can certify both inequalities.

Form \(u=-tP+aD,\ v=a+tPD\). Then \(u\bar u+v\bar v=W(1+D\bar D)\). The integral domain of \(z\mapsto(uz,vz)\) is exactly \(I'=IR_N\). Indeed \((u,v)=(I')^{-1}\) locally everywhere. At the dyadic prime \(u\) is a unit. At odd primes dividing \(I'\), \(D\) has the full pole of \(I'\) and \(u/D\) reduces to the unit \(a\). At remaining odd primes both entries are integral. Simultaneous vanishing would force \(av-tPu=W\) to vanish there. Its contraction would be in \(\mathfrak b\), where \(v\) reduces to \(a\). Finally \(v/u\equiv-D\equiv1\bmod a\) locally at two.

## Preserving the exact gap after rounding

Identify \(I'\) with four copies of \(I\) using \(S^4=\zeta_{2m}\). For \(z=\sum_{i<4}S^i z_i\) put \(\widehat q(z)=\sum_i q_D(z_i)\). The line energy is exactly
\[
   (a^2-t^2)\widehat q(z)+t^2\big(\widehat q(z)+\widehat q(Pz)\big).
\]
Let \(j_*\) be the greatest base dyadic valuation \(v_I(z)\) among the original shortest words. It is less than \(m/2\) since \(1+i\) doubles squared energy. In \(I_*=(1-\zeta_{2m})^{j_*}I\) let \(m_*\) be the least \(q_D\)-energy among the original minimizers in this ideal. Every original nonwinner has \(q_D\)-energy at least \((1-\delta)C^2(\mu+1)>(1+\epsilon_a)m_*\), by \(\epsilon_a\le1/a,\ \mu\le U,\ m_*\le(1+\delta)C^2\mu\). Thus the least block energy in \(I_*\) equals \(m_*\), and every block attaining it has original depth exactly \(j_*\). No upper bound on \(\epsilon_a C^2 U\) is needed.

Membership in \(\pi^{4j_*}I'\) says exactly that all four blocks belong to \(I_*\). Indeed \(1-S^4\) generates \((\pi)^4\). For nonzero \(z\) the total numbers of occupied blocks of \(z\) and \(Pz\) sum to at least four. A singleton gives three outputs. Two inputs give at least two output sites with a single contributor on the four-cycle. For at least three inputs, invertibility of \(P\) suffices. Hence the minimum is \(A m_*\), \(A=a^2+3t^2\), attained exactly by singletons with block cost \(m_*\). Those singletons have relative valuation \(4j_*\). If at least two input blocks occur the cost is at least \((2a^2+2t^2)m_*\). In the next layer every singleton is an original nonwinner. The word \((1+S)z_*\) made from a singleton winner has exact valuation \(4j_*+1\), and has two equal-grade blocks before and after \(P\). Thus the true kernel grade is \((2a^2+2t^2)m_*\), giving the claimed exact ratio. Restriction to \(I_*\) accounts for rounded ties at other depths.

## Using one shared lower modulus

Take \(d=[R_m:I]\), an odd integer. Both \(du,dv\) are integral and \(du\) is invertible at every dyadic modulus. Choose a common \(Q=2^k\) divisible by \(2a\), define \(H_0^{\rm base}=(dv)/(du)\bmod Q\), and for \(0\le j<m/2\) put
\[
           H_j=H_0^{\rm base}+Q/\pi^{4j+1}\pmod Q.
\]
Because \(4j+1<N\), the additional term is in \((Q/2)R_N\). In both the homogeneous and affine row the coefficients of \((du)y-(dv)x\) are divisible by \(Q/2\). Choose \(Q/2\) strictly greater than
\[
     (\|du\|_1+\|dv\|_1)\lceil\sqrt{B_*}\rceil,\qquad
     B_*=(2a^2+2t^2)(1+\delta) C^2 U.
\]
Every solution through \(B_*\) now lies on the exact line and gives \(z\in I'\). On that line the row reading is \(- (Q/\pi^{4j+1})uz\bmod Q\). Its prescribed right side selects \(v_\pi(z)=4j\), while zero selects \(v_\pi(z)\ge4j+1\). This uses the unit \(u\) and the single nonzero residue in a successive quotient at \(\pi\). Since \(I'\) is prime to two, the tests are precisely the relative valuations in \(I'\).

Clock the search oracle on each of the \(m/2\) rows. Check a proposed word for nonzero length through \(B_*\), its syndrome and exact line membership. Recover \(z\), extract its nonzero base blocks and verify their original grades and memberships. Keep the least verified original grade. On the protected branch every shortest affine solution yields an original shortest word. Incorrect answers on other branches cannot improve on that grade. All bit lengths, including \(k\), are polynomial in the input length and \(\log a\). A bounded-error oracle needs to succeed on the protected branch.

