# Finding a minimum's reflection from small decomposition fields

Let \(K=\mathbb Q(\zeta_{2n})\), with dyadic \(n\ge4\), \(R=O_K\), and let \(I\) be a fractional ideal with positive trace metric \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\). For a global minimum \(f\) put \(A=(f)I^{-1}\). One ideal in a small field can account for arbitrarily many unknown primes of this cofactor.

## A minimum-specific bound

Choose a dyadic cyclotomic subfield \(E\) of degree \(m\ge2\), and put \(S=O_E\). Every integral ideal \(C\subseteq S\) whose extension divides \(A\) satisfies
\[
   NC\le(2/\pi)^{m/2}\sqrt{|\operatorname{disc}E|}.                              \tag{1}
\]
Indeed \(f\in CI\), so \(tf\in I\) for all \(t\in C^{-1}\). In one complex embedding per conjugate pair the covolume of \(C^{-1}\) is \(2^{-m/2}\sqrt{|\operatorname{disc}E|}/NC\). The product of open unit discs has volume \(\pi^{m/2}\). If (1) failed, Minkowski's convex-body theorem on discs of radius slightly below one would give nonzero \(t\) with all \(|\sigma t|<1\), strictly decreasing every summand of \(q(tf)\). The same proof works for positive Hermitian module metrics whenever a global minimum \(f\) belongs to \(CL\).

Here \(|\operatorname{disc}E|=m^m\). Enumerate all integral ideals through the larger integer cap \(T=m^{m/2}\). Sieve rational primes through \(T\), factor the cyclotomic polynomial at the odd primes, and include the unique dyadic prime. Enumerate products in nondecreasing prime-ideal order, pruning at \(T\). Their number is at most \(T^2\zeta_E(2)\le T^2\zeta(2)^m\) by the Euler product. Scanning the whole prime list at each node still gives \(\exp(O(m\log(2m)))\) times polynomial bit costs.

## Which unknown primes are found

The decomposition-field degree of an unramified prime \(Q\) of \(K\) is the index of its decomposition group \(D_Q\), equivalently the number of primes above its rational prime. Given \(1\le d\le n/2\), put \(j=\lfloor\log_2 d\rfloor\) and \(E=K^{\langle s^{2^j}\rangle}\), where \(s(\zeta)=\zeta^5\). This is the dyadic cyclotomic field of degree \(m=2^{j+1}\). When the decomposition-field degree is at most \(d\), the abelian quotient by \(D_Q\) has order a power of two at most \(2^j\), so \(s^{2^j}\in D_Q\). There is one prime over \(Q\cap S\) in \(K/E\), with ramification index one. Thus \((Q\cap S)R=Q\). Any product of such prime powers dividing \(A\) extends from a single enumerated \(C\). Bound (1) applies to the product, including multiplicities.

## The input-only native cut

Take \(I=P\), the prime of evaluation at a specified root of a completely split odd prime \(p\), and use squared coefficient length. Supply \(B\ge\mu(P)\). The exponents of \((f)\) over \(p\) include the prescribed place and sum to at most \(L=\lfloor\log_p B^{n/2}\rfloor\) by AM–GM. Enumerate the nonnegative exponent vectors meeting these tests and write \(J_p\) for their ideal products. With \(p\ge 2^{n/4}\) and \(B=\operatorname{poly}(n)\) this costs \(n^{O(1+\log B)}\). For \(p<2^{n/4+1}\) the Hermite bound gives \(\mu(P)\le n p^{2/n}<4n\), so an input bound is available.

Suppose some minimum has the following property. Away from \(p\), each pair of conjugate primes with unequal exponents in \((f)\) has decomposition-field degree at most \(d\). Balanced factors of any degree and multiplicity are allowed. Take the excess exponent on the larger side of every asymmetric foreign pair. Their product divides \(A\) and equals \(CR\) for one enumerated \(C\). The dyadic prime cancels. Consequently the list includes the correct fractional ideal
\[
             (f/\bar f)=J,\qquad J=\frac{J_p}{\bar J_p}\frac{CR}{\bar C R}.      \tag{2}
\]
For every proposal \(J\bar J=R\), so \(\operatorname{Tr}(x\bar y)/n\) on \(J\) has integral Gram matrix by the power-basis trace formula. Apply the released integral norm-one algorithm. For a norm-one vector \(u\), \(u\bar u\) is a totally positive algebraic integer of mean one. Norm integrality and equality in AM–GM force \(u\bar u=1\). Then \((u)=J\) by containment and equality of ideal norms. Conversely the true \(f/\bar f\) has norm one in the correct branch. Testing both signs gives at most \(2n\) vectors per proposal. [Norm-one reconstruction](POLARIZATION_DECODING.md)

For each \(u\) compute \(P\cap\{x:x=u\bar x\}\) by rational linear algebra and saturation. Its dimension is \(n/2\) and it retains the original metric. Under the cofactor hypothesis at least one such lattice contains a global minimum. The total bounded-error cost for input length \(S_0\) is
\[
   \exp(O(m\log(2m)))\, n^{O(1+\log B)}\,2^{O(\log^2 n)}
              \operatorname{poly}(S_0,\log(1/\varepsilon)).
\]
Allocate the error \(\varepsilon\) across the computably bounded list. This gives a quasipolynomial first cut for polylogarithmic \(d\). A completely split asymmetric foreign prime has decomposition-field degree \(n\) and can escape this procedure. The retained real child still requires an optimizer or further winning cuts. [Iteration down real children](CM_REFLECTION_TARGETS.md)

## A sharper test and descent from a current word

For any nonzero current word \(a\in I\), compute \(D_a=\{t\in E:ta\in I\}\) by rational inverse image and integer linear algebra. It is a fractional \(S\)-ideal containing \(S\). Set \(C_a=D_a^{-1}\). The exponent of \(C_a\) at each lower prime is the minimum of \(\lfloor v_Q((a)I^{-1})/e(Q)\rfloor\) over the places above it, where \(e(Q)\) is the relative ramification index. Thus \(a\in C_a I\), and every \(C\) with \(a\in CI\) divides \(C_a\). The inverse image computes \(D_a\) without factoring.

On \(D_a\) the squared norm \(q(at)/q(a)\) is \(\operatorname{Tr}_E(\beta t\bar t)/m\), where \(\beta=\operatorname{Tr}_{K/E}(\alpha a\bar a)/([K:E]q(a))\) is totally positive of normalized trace one. The squared normalized determinant is \((N_E\beta)^{1/m}(NC_a)^{-2/m}\), since the unweighted power basis of \(S\) is orthonormal. Hermite's inequality and AM–GM give
\[
   \min_{0\ne t\in D_a}\frac{q(at)}{q(a)}
    \le\gamma_m (N_E\beta)^{1/m}(NC_a)^{-2/m}\le\gamma_m(NC_a)^{-2/m}.           \tag{3}
\]
Exact LLL followed by enumeration to its first vector prices the minimum in \(2^{O(m^2)}\operatorname{poly}(S_0,\operatorname{bits}(a))\). Thus \(NC_a>\gamma_m^{m/2}\) produces a strictly shorter original word. At a true minimum the left side equals one and \(NC_a\le\gamma_m^{m/2}\).

For \(m=8\), the exact Hermite constant is two, giving \(NC_a\le16\). At each odd prime of \(\mathbb Q(\zeta_{16})\) the residue field contains an element of order 16, so its norm is at least 17. Thus no odd extended prime from this field can divide the cofactor of a minimum. The same exclusion holds for its subfields when \(\mathbb Q(\zeta_{16})\subseteq K\), by extension to this degree-eight field. For larger \(m\), the cap can allow odd ideals; (1) remains usable in all degrees. [Sharp dimension-eight packing bound](https://annals.math.princeton.edu/2017/185-3/p07)

## Recovering phases when only their change under a symmetry is known

There is another way to leave many primes unlisted. Choose an automorphism \(\rho\) generating \(\operatorname{Gal}(K/E)\) for a small dyadic subfield \(E\) as above. Suppose a candidate fractional ideal \(A_0\) for the divisor of an unknown unitary \(h\) is correct up to a \(\rho\)-invariant fractional ideal. The invariant error can have arbitrary norm, support and class. Then \((\rho h/h)=\rho A_0/A_0\). Enumerate all unitary generators \(v\) of that last ideal as in (2), rejecting it unless its product with its conjugate is \(R\). The rational equation \(\rho d=v d\) has either zero solution space or a line \(dE\). Compute it by elimination. On a nonzero line, \(d\bar d\in E\) since \(v\bar v=1\).

Let \(H\) be absolute multiplicative Weil height. Given \(H_0\ge1\), all unitary \(h\in dE\) with \(H(h)\le H_0\) can be listed in quasipolynomial time when \(m,\log H_0\) are polylogarithmic in the original input. A normalization is needed because an arbitrary generator from elimination can have large height.

* For each prime \(\mathfrak q\) of \(E\), choose the integer \(k_{\mathfrak q}\) minimizing \(\sum_{Q\mid\mathfrak q} f_Q|v_Q(d)+e_Q k_{\mathfrak q}|\), using the relative residue degrees and ramification indices. Test the integers adjacent to the weighted median of \(-v_Q(d)/e_Q\) with weights \(e_Q f_Q\). Only primes under the numerator or denominator of \((d)\) need examination; include valuation-zero places in each affected fiber. Use polynomial-time quantum integer factoring, finite-field polynomial factoring and local ideal arithmetic. Form \(J_E=\prod\mathfrak q^{k_{\mathfrak q}}\). Its principality is irrelevant.
* Put \(A'=(d)J_E R\) and let \(P_1,D_1\) be the \(n\)-th roots of the absolute norms of its coprime numerator and denominator. The true \((h/d)\) is an admissible fractional \(E\)-ideal, and a unitary \(h\) has equal numerator and denominator norms \(H(h)^n\). Thus \(P_1D_1\le H_0^2\) if the line contains a desired \(h\). Reject larger values by exact integer comparison.
* In the lattice \(J_E\) use the metric \(\operatorname{Tr}_E(d\bar d\,e\bar e)/m\). Its normalized determinant in length units equals \(P_1/D_1\), by the power-basis determinant formula and extension of ideal norms. Exact LLL gives \(0\ne e\in J_E\) of length at most \(c_m P_1/D_1\) with \(c_m=2^m\). Put \(d'=de\). Since \((d')\subseteq A'\), its denominator ideal has norm at most \(D_1^n\). AM–GM bounds its archimedean height factor by \(\sqrt{1+\operatorname{Tr}_E(d\bar d\,e\bar e)/m}\). Hence
\[
      H(d')\le\sqrt{D_1^2+c_m^2 P_1^2}\le\sqrt{1+c_m^2}\,H_0^2 .
\]
* Every required \(h\) now has \(h/d'\in E\) of height at most \(\sqrt{1+c_m^2}H_0^3\). Enumerate primitive integer minimal-polynomial candidates of degrees \(j\le m\), each coefficient at most \(2^j(\sqrt{1+c_m^2}H_0^3)^j\) in absolute value by the Mahler-measure bound. Factor over the written field \(E\), retain every linear root, multiply by \(d'\) and check the phase equations and height exactly.

The enumeration costs \(\exp(O(m^2(m+\log(2H_0))))\) times polynomial bit work. Ideals in the median step have polynomial bit descriptions from the known divisor of \(d\) and its prime fibers. All inequalities can use conservative integer bounds; check the final height by the exact denominator ideal of each verified unitary element. An explicit list of divisor candidates multiplies the cost by its size. In particular, with \(h=(f/a)/\overline{(f/a)}\) for a calibrated short input anchor \(a\), the polynomial phase-height bound applies regardless of the size of the physical coefficients. The cut uses \((a/\bar a)h\). This procedure needs the changing part of the divisor. A single unidentified asymmetric prime moved by \(\rho\) can invalidate every candidate. [Short-anchor calibration](CM_REFLECTION_TARGETS.md) · [Quadratic fixed-field case](PRODUCT_PHASE_DESCENT.md)

## What happens under scalar extension

Put \(K'=\mathbb Q(\zeta_{2nt})\) for dyadic \(t\) and \(Y=X^t\). With coefficient norm, \(PO_{K'}=\bigoplus_{j<t}X^jP\) is an orthogonal sum. Its minima occupy precisely one block. Suppose an odd \(\ell\ne p\) splits completely in \(K\), and the positive excess divisor of a minimum above \(\ell\) consists of a single prime \(Q\) to positive exponent. After extension this part of the divisor has the same exponent on each place over \(Q\). Its stabilizer in \(\operatorname{Gal}(K'/\mathbb Q)\) restricts to the stabilizer of \(Q\) in \(K\), which is trivial. Conversely every automorphism fixing \(K\) fixes the extended divisor. Its smallest field of definition inside this tower therefore has degree \(n\), for every \(t\). Increasing the ambient degree can make \(Q\) inert over a proper subfield while the absolute degree needed to describe the isolated target stays the original \(n\).

In the replay with \(P=(1889,Y-31)\) of degree 16, the degree-eight catalogue contained 320 ideals through (1)'s cap 672. The sharper cutoff 16 retained five, giving a single phase class modulo torsion. Its best word cost six. Independent enumeration of 25,961 pinned words certified a minimum of five in two signed-rotation orbits. Neither orbit met the listed reflection. Both had one foreign prime above 97, which splits completely in degree 16.

After adjoining \(X\) with \(X^2=Y\), the same \(P\) extends to a single residue-degree-two prime in degree 32. A degree-16 catalogue with a chosen search budget 128 found 24 ideals, including all 16 primes above the previously unprovided 97. Its 17 phase classes and 34 symmetry-reduced prices returned five and covered both minimum orbits. The budget 128 is smaller than the universal degree-16 cap. The extension was chosen from the known base example and its orthogonal block split already solves its SVP. The replay measures which cofactor the selector acquires in the two fields. [Replay both catalogues](../code/experiments/cm_decomposition_core.py)

## Keeping a minimum when other primes are unknown

For each prime ideal \(Q\) in the lower catalogue, return \(IQR\) with the original metric. Its relative index is \((NQ)^{n/m}\). If a minimum's cofactor contains any such extension, one listed proper sublattice retains a minimum, regardless of the other factors. One can also try all \(C\) through (1), including products. The list of proper cuts can miss a minimum with no applicable divisor.

Let \(g(I)\) denote the squared normalized determinant. Then \(g(ICR)=g(I)(NC)^{2/m}\). For fixed \(1<c<\sqrt e\), run the binary-form solver on every listed child with \(B\le c\,g(ICR)\), using the original cutoff \(B\). If one such child contains an original minimum, the best returned word solves exact SVP. This adds a quasipolynomial factor for polylogarithmic \(m\) and permits arbitrary remaining prime support. [Binary-form solver and total cost](BINARY_FORM_DESCENT.md)

Consider adaptive cuts that successively absorb integral ideals extended from subfields of absolute degree at most \(d\le n/2\) inside \(K\). All these fields lie in the same dyadic field of degree \(m=2^{1+\lfloor\log_2 d\rfloor}\), because every subgroup of index at most \(d\) contains \(s^{2^{\lfloor\log_2 d\rfloor}}\). The product on a path is therefore \(CR\) for one integral ideal in the common field. If a minimum survives, (3) bounds the total gain \(g(ICR)/g(I)\) by \(\gamma_m\le m\). These cuts alone cannot bring a ratio \(\mu(I)/g(I)=\Omega(n)\) into the constant-ratio solver when \(m=o(n)\).

There is also a limit on a volume argument for the complementary branch. For a finite catalogue and expanding original lattice-coordinate boxes, \(IQR\) has density \((NQ)^{-b}\), with \(b=n/m>1\). By the union bound and the Euler product, the union of all nontrivial cuts in that catalogue has upper density at most
\[
       \sum_{Q\ {\rm prime}}(NQ)^{-b}
          \le \log\zeta_E(b)\le m\log\zeta(b)=O(m2^{-b})\qquad(b\ge2).
\]
Cuts from smaller subfields are included in this union over the common field, as any nonunit extended ideal is contained in a prime ideal there. If none hits a minimum, excluding all of them can discard only this small fraction of ambient points. This is a density statement in growing boxes. It leaves the distribution of shortest vectors open.

## Changing the minimizing representative

Unbalanced valuations of a particular \(f\) need not all be predicted. Suppose an integral ideal \(T\) divides \(A=(f)I^{-1}\) and its class is represented by a conjugation-invariant fractional ideal. Write \((\beta)=TD\) with \(D=\bar D\). The word \(g=f\bar\beta/\beta\) belongs to \(I\), has \(g\bar g=f\bar f\), and has cofactor \(A\bar T/T\).

For example, outside the input prime and the small-field catalogue, suppose every positive excess over a conjugate prime is even. Form \(T\) from half of each such excess. If this one product has the indicated ideal class, all these excesses vanish for \(g\). The first-cut theorem then applies to \(g\), even when none of the primes are known, their individual classes are nontrivial, or they split completely. The algorithm uses the same list (2) and never constructs \(T\) or \(\beta\). In a principal ideal ring this class condition is automatic. For a given conjugate pair the total multiplicity is unchanged whenever \(f\bar f\) is unchanged. In particular an isolated prime of odd total multiplicity cannot be balanced by this substitution.

## A mixed example with a fully split native prime

At degree 32, take \(p=19{,}536{,}883{,}841\) and evaluation root \(3{,}683{,}506{,}092\). The unit and dyadic cores alone gave best squared length 12. Searching the 24 degree-16 ideals of norm at most 128 produced 17 phase classes and 34 symmetry-reduced fixed-space searches. They returned squared length **10**. Independent full-lattice enumeration found 128 shortest words in two signed-rotation orbits. Every one had energy five in each half. Each orbit had normalized absolute cofactor norm \(2\cdot97^2\), with foreign factor \(X^2+51\) or \(X^2+78\) modulo 97. The catalogue received neither the prime 97 nor its orientation.

The input was chosen by constructing candidate mixed words offline and then verifying the native problem independently. The replay's selection takes only the native data and the specified catalogue budget. Its prime is above the degree-32 hard-test interval, and standard LLL also attains ten here. The strict improvement from 12 to 10 measures the contribution of the additional reflections. [Run the mixed native replay](../code/experiments/native_cm_core_search.py)

## Selecting a proper cut in the native prime interval

At \(n=128,\ p=7{,}901{,}737{,}729,\ \omega=7{,}763{,}696{,}855\), put \(Y=X^4\). List all odd degree-one primes \(Q\) of \(\mathbb Q(\zeta_{64})\) of norm at most \(2n+1\). This gives 32 roots at each of 193 and 257. Search all 64 original sublattices \(PQR\) through energy six. Each nonzero lower-field block in \(Q\) costs at least three since its root of \(Y^{32}+1\) has order 64. A word through six occupies either one block or two blocks that are both trinomials. The mixed search checks 620 signed-rotation classes of lower trinomials and makes 30,720 lookups under the native check.

Exactly one cut returned a word, for \(Q=(257,Y-67)\). Its index in the native lattice is \(257^4=4{,}362{,}470{,}401\). Independent enumeration in the original lattice proved that six is the global minimum and the word generates the only signed-rotation orbit. Its norm has three additional isolated completely split foreign factors, 11,777, 83,969 and 67,303,937. The retained divisor sufficed to find the minimum without identifying any of them.

The prime and cutoff were selected after a search over trinomial resultants. All 64 constrained searches run before the independent minimum check. Their cost here uses the numerical cutoff six; a growing cutoff need not restrict supports to two trinomials. [Run the complete degree-128 replay](../code/experiments/native_extended_divisor_cut.py)
