# Class information needed to locate folded values of high minima

For the quadratic half-field product \(w=b\,\tau b\) of a shortest Hermitian value, the preceding product lift is effective once the correct product occurs on a short list. The public product ideal alone can be identical on many inputs. This note quantifies the size of the actual products and the number of different product ideals a list must distinguish. The argument applies to the entire nonzero lattice, so all multiplicative moves preserving the lattice are covered simultaneously. [Product-to-word algorithm](RELATIVE_PRODUCT_VALUE_LIFT.md)

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), and write \(j\) for complex conjugation. The subgroup \(\mathcal H=(1-j)\mathrm{Cl}(K)\) has order \(n^{n/4}e^{O(n)}\). Choose one canonical unimodular representative \(I=J/\bar J\) in each class with coefficient metric. Thus \(I\bar I=O_K\), \(g=1\), the Hermitian value ideal and every folded value ideal are unit ideals, and \(\mu(I)\le n\). Representatives of polynomial input length exist. Fix a power of two \(r\ge1\), \(n\ge 2r\), and let \(F\) be the unique index-\(r\) subfield of \(K^+\), of degree \(m=n/(2r)\). For \(x\in I\setminus\{0\}\) put \(b=x\bar x\) and \(w=N_{K^+/F}(b)\). In particular \(w=b\,\tau b\) for \(r=2\). The class estimates below are unconditional consequences of the relative class-number and divisor estimates in the earlier [large-minimum theorem](IDEAL_CLASS_MINIMUM.md).

**Moment bound.** For each fixed \(r\) there are \(c_r,\eta_r>0\) such that on a fraction at least \(1-e^{-\eta_r n}\) of \(\mathcal H\), simultaneously for every \(x\ne0\) and every \(a\in O_F\setminus\{0\}\),
\[
 \operatorname{av}_F |a w|^{1/r}>c_r n^{\,1/2+1/(2r)},
 \qquad
 \operatorname{av}_F |a w|> c_r^r n^{(r+1)/2}.                 \tag{1}
\]
For quadratic folding these bounds are respectively \(\Omega(n^{3/4})\) and \(\Omega(n^{3/2})\). The multiplier may be chosen after seeing the word and can be any unit or integral nonunit. This addresses simultaneous minimization over all circular and noncircular unit moves. It also covers the minima of the metric dual, which equals the given lattice in the canonical metric.

Write \(B=(x)/I\). It is integral, represents the inverse input class, and \((b)=B\bar B\). Hence every \(z=aw\) in (1) is an integer of \(F\) whose extended principal ideal \((z)O_K\) is divisible by \(B\). This remains true when a product of factors \(b^\sigma\) includes \(b\) itself and has repetitions. We use the field degree of the outcome and the norm cap; no independence of the conjugates enters.

For any \(T>0\), the number of \(z\in O_F\) with \(\operatorname{av}|z|^{1/r}\le T\) is at most
\[
              [C_r(1+T^r/\sqrt m)]^m.                        \tag{2}
\]
For \(m>1\) use the integral basis \(1,\xi^i+\xi^{-i}\) for \(1\le i<m\), where \(\xi\) has order \(4m\). In normalized embedding coordinates \(z\mapsto(\sigma z/\sqrt m)_\sigma\) these vectors are orthogonal, with lengths \(1,\sqrt2,\dots,\sqrt2\); their cell has volume at least one and centered Euclidean radius \(O(\sqrt m)\). For \(m=1\) use the integer basis. Any cell error \(e\) has \(\operatorname{av}|\sigma e|^{1/r}\le(\operatorname{av}|\sigma e|^2)^{1/(2r)}=O(m^{1/(2r)})\). Subadditivity of \(t^{1/r}\) places the union of the target cells in the body at inflated threshold \(U=T+C_r m^{1/(2r)}\). Volume in normalized embedding coordinates is
\[
 m^{-m/2}2^m (r!)^m(mU)^{rm}/(rm)! .
\]
Indeed in each orthant use \(s_i=|\sigma z|^{1/r}\) and integrate \(\prod_i r s_i^{r-1}\) over the ordinary simplex \(\sum_i s_i\le mU\). Stirling's elementary factorial lower bound gives (2), with a constant depending on fixed \(r\).

For \(T\le n^{O_r(1)}\), a nonzero candidate has \(|N_K z|\le T^{rn}\) by AM–GM. Every odd prime ideal of \(K\) has norm at least \(2n+1\), so the total number of its odd prime factors with multiplicity is \(O_r(n)\). There is only one dyadic prime and its exponent is \(O_r(n\log n)\). Thus \((z)O_K\) has at most \(e^{O_r(n)}\) integral ideal divisors, and represents at most that many inverse input classes via \(B\). Inserting \(T=c_r n^{1/2+1/(2r)}\) into (2) gives \([C'_r c_r^r n^{r/2}]^{n/(2r)}\) for sufficiently large \(n\). Multiply by the divisor count and divide by \(|\mathcal H|\); choosing \(c_r\) sufficiently small gives the first bound in (1). Jensen yields the second. Any fixed finite collection of folding indices may be handled simultaneously by a union bound.

**A list lower bound even up to arbitrary units.** A common list of folded *principal ideals* in \(F\) which contains an ideal \((w)\) of some shortest word on a fixed positive fraction of \(\mathcal H\) needs at least
\[
                          n^{n/4}e^{-O_r(n)}
\]
entries. This holds even if the list can use the exact squared minimum as an additional input and a different list for each possible minimum. Indeed \(\mathrm{GM}(w)\le n^r\) at any shortest word by \(\operatorname{av}(b)=\mu(I)\le n\). Consequently \(N_K((w)O_K)\le n^{rn}\); discard larger list entries. The divisor bound charges \(e^{O_r(n)}\) possible classes to any one remaining ideal, regardless of generators or trace. The minimum is an integer between 1 and \(n\), so the union over separate grade lists changes the bound by at most a factor \(n\). The same counting holds for randomized lists independent of the class at fixed grade, by averaging the deterministic bound first. Conversely, as a cardinality statement, a table with one witness per chosen input representative has at most \(|\mathcal H|=n^{n/4}e^{O(n)}\) entries. This last table asserts no efficient construction.

In particular, when \(r=2\), even a procedure that receives the exact input minimum and can price each entire unit orbit of product candidates must obtain information beyond \(W=O_F\), \(g=1\) and that grade to cover these classes with quasipolynomially many candidates. If supplied \(h\) extra bits of input-dependent advice, there are at most \(2^h\) possible grade-specific shortlists. With at most \(\exp(\operatorname{polylog}n)\) entries per list, nonvanishing coverage therefore requires \(h\ge (n/4)\log_2 n-O_r(n)\). The marked Gram does contain such information, and class-sensitive arithmetic or a solver bypassing explicit product-ideal acquisition remains possible.
