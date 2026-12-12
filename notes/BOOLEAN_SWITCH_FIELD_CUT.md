# A conductor cut from a frequent Boolean residual

Consider one possibly unknown minimum \(f\) of squared coefficient length \(B\) in the native prime ideal \(P=(p,X-\omega)\), with \(X^n=-1\) and \(\omega\) of order \(2n\). Let \(d\mid n\), \(Y=X^d\), \(m=n/d\ge4\), \(F=\mathbb Q(Y)\), and \(\theta=\omega^d\). Write \(f=\sum_{l<d} X^l f_l(Y)\). A nonzero digit of magnitude \(b_i\) at physical position \(l+di\) is one switch in slot \(l\). Assume all magnitudes are nonzero modulo \(p\), as on the native polynomial budgets with large split prime. Let \(S_l\) be the occupied sites in that slot, \(s_l=|S_l|\) and \(B_l=\sum_{i\in S_l}b_i^2\).

Take one off-native lower site \(\theta^r\), with \(r\) odd and \(r\not\equiv1\pmod{2m}\), and let \(\sigma(Y)=Y^r\). The premise is that for independent fair signs on these same magnitudes, some residual
\[
  \sum_{l,i}\epsilon_{li} b_i\big(\omega^l\theta^i-\lambda_l\theta^{ri}\big)
\]
has an atom of mass at least \(\eta\), at some coefficients \(\lambda_l\in\mathbb F_p\). Neither the coefficients nor the atom are part of the input. A hypothesis of this kind at the original site alone is vacuous. Put \(k=1+\lfloor\log_2(1/\eta)\rfloor\). [How the parameter and its residual values can be acquired on a supplied cube](BOOLEAN_CONDUCTOR_PROJECTIONS.md)

At every native prime, this premise gives a bounded-support native witness through \(B\), or a restriction on the support of \(f\) described below. With polylogarithmic \(d,k\) and polylogarithmically bounded magnitudes, the resulting search menus cost quasipolynomial time to construct **even if the support and magnitudes are unknown**. The lower-dimensional affine lattice problems in a surviving menu must still be solved.

## Two sparse cancellations at the original prime

In any selected \(k\) sites of one slot, two different bit subsets have the same residual: otherwise their fair contribution has maximal atom \(2^{-k}<\eta\), and independent additions cannot increase this. Subtract to obtain a nonzero word \(u\) on those sites with coefficients in \(\{0,\pm b_i\}\) and
\[
       \omega^l u(\theta)=\lambda_l u(\theta^r)\pmod p.
\]
If both evaluations vanish, \(u\) itself gives an original native witness through \(B\). In a supplied slot testing the at most \(3^k\) possible differences on the chosen sites also gives a list containing the unknown scalar or already returns a native witness.

For \(s=s_l\ge k\) choose the \(k\) cheapest sites, so \(q(u)\le k B_l/s\). Form the rational linear map on their **whole occupied slot space** \(W=\operatorname{span}_{\mathbb Q}\{Y^i:i\in S_l\}\),
\[
              \Phi(v)=u\sigma(v)-v\sigma(u).
\]
Let \(H=\operatorname{rank}_{\mathbb Q}(\Phi|_W)\). If \(H\ge k\), choose an independent basis of image columns, then its \(k\) cheapest sites. A second collision gives \(v\) supported there with \(q(v)\le k B_l/H\). Its image is nonzero by column independence and lies in the original native ideal by the two modular equations. Each product in \(\Phi(v)\) is a negacyclic convolution. Galois acts by signed permutation of coefficients, and \(\|u\|_1\le\sqrt{kq(u)}\). Thus
\[
     q(\Phi(v))\le 4k q(u)q(v)\le \frac{4k^3 B_l^2}{sH}.
\]
There are at most \(2k^2\) nonzero physical coefficients. Consequently a complete input search through the original energy \(B\) on supports of size \(2k^2\) either finds a native word or proves, for every such slot on the promised minimum,
\[
         H<\max\big(k,4k^3B_l^2/(Bs)\big). \tag{1}
\]
The support search costs \((n(1+\sqrt B))^{O(k^2)}\). It never needs either collision or the hidden signs to be handed to it. When a slot has \(k\) equal magnitudes, one may take the first collision there and divide \(u\) by that common magnitude. The scalar relation survives and \(q(u)\le k\); the bound (1) improves to \(H<\max(k,4k^3 B_l/B)\).

## Turning rank into a restriction in physical coordinates

For \(r\equiv1\pmod4\), let \(D=\operatorname{ord}(\theta^{r-1})=2m/\gcd(2m,r-1)\). The fixed field of \(\sigma\) is \(F_0=\mathbb Q(Y^D)\). Indeed, \(\sigma\) fixes this field and has order \(D\), since squaring an integer congruent to one modulo four increases the 2-adic valuation of its difference from one by exactly one. The kernel of \(\Phi\) in \(F\) is \(u F_0\). Write that line in the direct sum of the \(D\) spaces \(Y^j F_0\). Projection onto each nonzero component of the line is injective there. The kernel in \(W\) has dimension \(s-H\); its projection in class \(j\) fits into as many rational coordinates as there are occupied sites congruent to \(j\bmod D\). If \(s>2H\), at most one component of the line can be nonzero, and at most \(H\) sites lie outside that class. Otherwise marking the entire slot as exceptional costs at most \(2H\) sites.

For \(r\equiv3\pmod4\), the rank obeys
\[
                       s-\sqrt{2s}\le2H. \tag{2}
\]
To prove it, divide \(\Phi\) by \(-\sigma(u)\) and put \(a=u/\sigma(u)\). In the unitary embedding matrix on the odd exponents \(j\bmod 2m\), this gives the equations \(v_j-a_jv_{jr}\). Normalize each row by \(\sqrt{1+|a_j|^2}\); none of these scalings changes rank. Cauchy–Schwarz on the two entries and permutation of the embeddings bound the squared operator norm by two. The sum of the squared norms on the \(s\) physical basis columns \(Y^i\) is
\[
  s-\operatorname{Re}\sum_{i\in S_l}\frac1m\sum_{j\ {\rm odd}}
           \frac{2a_j}{1+|a_j|^2} (Y^j)^{(r-1)i}.
\]
The squared magnitudes of the normalized inner Fourier sums over a length-\(m\) power basis sum to at most one, by Parseval. Exponents differing by \(m\) contribute with opposite signs. Modulo \(m\), each index \((r-1)i\) occurs at most \(\gcd(r-1,m)=2\) times. Cauchy–Schwarz therefore bounds the absolute correction by \(\sqrt{2s}\). The squared Frobenius norm on these columns is at most rank times squared operator norm, proving (2). In particular \(s\le\max(7,4H)\).

## What can be searched from the prime alone

If \(b_i\le b\) throughout, \(B_l\le b^2s_l\). Summing (1) shows that in the first case the total number of sites outside one class per slot, and in the second case the entire support, is \(O(dk+k^3 b^2)\). Slots with fewer than \(k\) switches count in the \(dk\) term. One may use the explicit upper bound \(d(4k+7)+16k^3 b^2\) in either case. When every slot of size at least \(k\) has a repeated-magnitude group of size \(k\), the same bound holds with \(b^2\) replaced by one, regardless of the actual magnitudes. Every claim here is conditional on the stated frequency premise.

For arbitrary magnitudes, (1) still gives \(O(dk+k^{3/2}\sqrt B)\) exceptional sites in total. Use the smaller of \(s_l\) and its rank-based bound and the inequality \(\min(s_l,16k^3 B_l^2/(Bs_l))\le4k^{3/2}B_l/\sqrt B\), then sum. This latter bound can exceed polylogarithmic size.

For a certified exception budget \(e\) in the reflected case, enumerate the native coefficient ball on at most \(e\) sites. In the fixed-subfield case, try all \(D^d\) choices of a class \(j_l\) for each slot, all subsets of at most \(e\) sites outside their union, and all affordable digits there. After subtracting the written exceptional word, the unresolved part lies in
\[
                   \sum_{l<d}X^l Y^{j_l}\mathbb Z[Y^D].
\]
This is a rank-\(d\) module over the smaller ring with total physical dimension \(n/D\). The original native congruence becomes a named affine congruence. Its energy is the original coefficient energy with the exceptional cost subtracted, since the sites are disjoint. HNF checks each trial for integral consistency. This prices the construction of the full menu at \(D^d(n(1+\sqrt B))^{O(e+1)}\); a recursive algorithm must pay the actual costs of the surviving affine problems. One can try every off-native exponent at an extra factor at most \(m\).

## Restoring the smaller-ring symmetry after the cut

A named exception pattern also gives an **ordinary homogeneous shortest-vector problem**. Put \(Z=Y^D\), \(S=\mathbb Z[Z]\), and \(V=\bigoplus_{l<d}X^l Y^{j_l} S\). Write \(b\) for the exceptional word supported outside the retained classes. Form
\[
                   L_b=P\cap(V+Sb).
\]
A correct arm contains the planted word with multiplier one on \(b\). Every nonzero vector in \(L_b\) is an original native word, including vectors obtained with other multipliers. Thus a correct arm has original minimum \(\mu(P)\), and every vector returned through \(B\) answers the original threshold question. Taking the minimum across the menu requires no advance identification of the correct arm.

Multiplication by \(Z\) preserves every exponent class modulo \(dD\). The entire module \(Sb\) is therefore orthogonal to \(V\) in the original coefficient metric. Write \(b=\sum_a X^a b_a(Z)\) for the omitted classes. A multiplier \(u\) costs precisely \(\sum_a q_S(b_a u)\), where \(q_S\) is squared coefficient length in the lower power basis. The native check is a single congruence on the \(d\) retained scalars and \(u\), with respective weights \(\omega^{l+dj_l}\) and \(b(\omega)\), evaluated at \(Z=\omega^{dD}\). An integer kernel basis and its Gram matrix give the input for the smaller-field solver. Constructing this module costs polynomially many bit operations in the written data size. Each ordinary shortest-vector call must also be priced.

For nonzero \(b\), the physical dimension is exactly \((d+1)m/D\), since multiplication by \(b\) is injective and its image is disjoint from \(V\). It is strictly smaller than \(n=dm\) except when \(d=1,D=2\). For \(b=0\) the dimension is \(n/D\). In the equal-dimension case write \(b=X^{1-j_0}\beta(Z)\) in the complementary parity class. The index \([P:L_b]\) equals \(|N_{\mathbb Q(Z)/\mathbb Q}(\beta)|\). The ambient index of \(V+Sb\) has that value and the retained monomial alone surjects onto the residue field. A nonunit gives a proper sublattice. A unit returns \(P\), so that arm still has its affine formulation above.

If a second monomial cut is acquired on the same word, with lower ring \(S'\subset S\) and newly written exceptions \(c\in V\), use the single updated generator \(b+c\). The module \(P\cap(V'+S'(b+c))\) lies inside \(L_b\), retains the same word, and again has orthogonal summands. The rank over the current lower ring stays at most \(d+1\). The first atom alone supplies no further cut because its Galois automorphism fixes the field it selects. Following these monomial cuts all the way to \(t\) physical sites with a cumulative \(e\) exceptions would require a minimum supported on at most \(t+e\) sites. An earlier ordinary lower-field SVP can use the whole multiplier lane without this sparsity requirement. A uniform complexity proof still needs coverage and a bound on total work across the surviving calls.

At \(n=8,p=97,\omega=8,d=1,D=4\), the input search tries all retained classes and exceptional words on at most two sites outside them, through each trial energy. The lower ring is Gaussian and the nonzero-exception modules have four real dimensions. The searches at budgets one through three are empty. At four they recover all 16 distinct original minima. Every hit uses both a retained coordinate and the exceptional generator. For example \(V=S,\ b=-X^2-X^7\) gives the native word \((-1+X^4)-b\) of energy four, with \(b(8)=21\bmod97\). An independent full-ball search checked 1,713 coefficient words including zero. All winning multipliers on \(b\) in this fixture are Gaussian units, so its affordable affine translates can also recover them. [Homogeneous field-cut replay](../code/experiments/native_homogeneous_field_cut.py)

The same construction works when the menu supplies only a generator for the omitted coordinates. It suffices for their physical projection to equal \(ub\) for one unknown \(u\in S\); they may have support larger than \(b\). Given a rational projective match, one may instead compute \(P\cap((V\otimes\mathbb Q)+\mathbb Q(Z)b)\) by rational linear algebra and integer kernel computation. This has the same dimension and allows every integral vector on the resulting rational subspace. In the equal-dimension case rational saturation discards the integral index advantage above.

A second input separates these two uses of the same written exceptions. At \(n=8,p=881,\omega=767\), try all four retained Gaussian slots and one signed physical site in each of the three omitted slots. This gives 256 choices of \(V,b\) before any minimum is known. Through squared length seven, the affine translates \(V+b\) have 3,328 records and no native hit. The homogeneous modules have 23,552 nonzero records at that cap, including 64 native records representing all 16 shortest words. Every hit uses a Gaussian multiplier of norm two. For example, with \(i=X^4\), \(V=S\), and \(b=-X+X^2+X^3\), the word \(-1+(-1-i)b\) has original energy seven and residue zero. Independent original enumeration covers all 12,369 words in the ball. The three-site generators represent six-site omitted parts. A dense menu tailored to those six signs would have the same cardinality here; the comparison establishes stronger coverage from the same specified generators. [Both finite replays](../code/experiments/native_homogeneous_field_cut.py)

## Limits of repeated concentration

There is an asymptotic check on what a useful frequency theorem could say. In the hard interval \(2^{n/4}\le p<2^{1+n/4}\) at cap \(B\le.067310n\), take polylogarithmic \(k,d\). Even the arbitrary-magnitude budget above writes only \(2^{o(n)}\) exceptional-site patterns with digits. If \(D\ge8\), the unresolved support has dimension at most \(n/8\). The coefficient-ball bound gives at most \(2^{.201n}\) fillings; in the reflected case there is no free slot. Every resulting nonzero word has norm at most \(B^{n/2}\), hence accounts for \(O(\log n)\) possible primes in that interval. The same count covers the initial \(2k^2\)-site witnesses. Thus on almost every split prime there is no such concentration on a true minimum at any reflected site or at a first-kind site with \(D\ge8\). The two possible smaller off-native indices, \(D=2,4\), can yield genuine degree reductions. This proof gives no universal source for one of those reductions. [Coefficient-ball and prime counts](NATIVE_CROSS_ROW_TARGETS.md)

## An input test removing the digit-size factor

Put \(h=k-1\), \(b_0=\lfloor\sqrt B\rfloor\), \(t=h+2\). A stronger rank bound for arbitrary magnitudes is available after the following finite test in \(F\). Enumerate nonzero integral words on at most \(t^2\) sites of the lower power basis with coefficient absolute value at most
\[
             U=t^2(1+b_0)^2\,t! .
\]
Test for a zero at \(Y=\theta\bmod p\). The time is \((m(1+U))^{O(t^2)}\operatorname{poly}(\log p)\), quasipolynomial at the stated parameters. On a hit the algorithm has a sparse native word of bounded height. It can price the original energy on that support in fixed-dimensional integer quadratic optimization; the hit alone does not guarantee energy through \(B\).

If there is no hit, take any slot in a qualifying cube. After dividing its modular residuals by \(\omega^l\), a maximal dissociated subset gives a representation of each error in at most \(h\) unknown generators with coefficients \(e_{ij}\in\{0,\pm1\}\). The modular system for an unknown scalar \(a\) and generators \(g_j\) has rows of the form
\[
             b_i\theta^{ri} a+\sum_{j=1}^h e_{ij}g_j=b_i\theta^i .
\]
Lift the coefficients and right side by replacing \(\theta\) with \(Y\). Every minor of the augmented system expands as a sum of at most \(t^2\) monomials: expand first in the at most two columns containing powers of \(Y\), leaving bounded integer determinants. After reducing modulo \(Y^m+1\), each coefficient is at most \(U\) in absolute value. The input test ensures all ranks, including that of the coefficient matrix alone, agree over \(F\) and at the native residue. The actual sign pattern, fitted coefficients, locations and number of rows do not need to be enumerated for this implication. Therefore a solution exists over \(F\). The images \(Y^i-a\sigma(Y^i)\) span at most \(h\) rational dimensions: the factors \(b_i\ne0\) can be divided separately over \(\mathbb Q\). If the restricted kernel is nonzero, it is contained in a line over \(\operatorname{Fix}(\sigma)\) by division of any two nonzero kernel elements. If it is zero, \(s_l\le h\). The support arguments above now apply with rank at most \(h\) in every slot, including for unbounded ratios of digit magnitudes. In particular \(d(4h+7)\) exceptional sites suffice on this input.

There are at most quasipolynomially many possible hard primes failing this test over the entire degree for fixed polylogarithmic bounds. Each enumerated nonzero word has nonzero integer field norm of logarithm at most \(m\log(t^2U)\), and there are quasipolynomially many words. This conclusion gives a directly checkable sufficient condition on individual inputs. It does not pay the generic native continuation on a failed input.

The replay checks nonzero native determinants and fixed-field quotients on supplied first-shell signs at \(p=17,97\). The least nonzero determinant energies in these controls are six and eight, above the respective native minima three and four. It also checks the rank-to-support implications on 38,025 small support and automorphism combinations. These tests exercise the identities. [Exact replay](../code/experiments/native_switch_rank_cut.py)

For any invariant input, a dyadic divisibility argument guarantees that at least two thirds of the first shell survives a primitive-coordinate condition over the eighth-root ring. This supplies a first digit before a projected direction is selected. [Primitive dyadic pivot and its limits](DYADIC_PROJECTIVE_CONTENT.md)
