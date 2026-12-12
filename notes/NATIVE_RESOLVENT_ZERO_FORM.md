# Selecting a native resolvent parameter by excess valuation

Let \(K=\mathbb Q(X)\) with \(X^n=-1\) for dyadic \(n\). Set \(Z=X^k\), \(F=\mathbb Q(Z)\), \(m=n/k\), \(S=\mathbb Z[Z]\), and write \(g=\sum_{j<k}X^jg_j(Z)\). The native lattice is \(P=(p,X-\omega)\). Energies are squared coefficient lengths. The section can use a different original metric if its incumbent gives a certified coefficient cap \(B\).

Choose a written integral donor \(g\ne0\) and a signed monomial \(H\notin F\). The resolvent family consists of the full \(F\)-directions
\[
                        F\frac{g}{v-uH},\qquad (u:v)\in\mathbb P^1(F).
\]
The denominator is nonzero at every \(F\)-parameter. A native donor makes the ordinary homogeneous numerator test vanish identically at the native place. Indeed, over the split residue field its numerator at \(\omega\) is \(g(\omega)\) times the product of the other \(k-1\) eigenvalue factors of \(v-uH\). A donor with a sufficiently large relative valuation yields an independent finite list of candidate residues.

## Relative valuations force a singular parameter

For each written lower prime \(\mathfrak q\) define the local content \(c_{\mathfrak q}(g)=\min_j \nu_{\mathfrak q}(g_j)\) and the content-free relative norm exponent
\[
   b_{\mathfrak q}(g)
     = \nu_{\mathfrak q}(N_{K/F}g)-k\,c_{\mathfrak q}(g)\ge 0 .
\]
Suppose some unknown original \(f\) with \(0<q(f)\le B\) lies on the family. At a lower prime, choose a projective representative of the parameter whose coordinates are integral locally and have minimum valuation zero. If the multiplication by \(v-uH\) is invertible modulo \(\mathfrak q\), it is an integral local automorphism of the full module and preserves the property of being primitive. Normalizing \(f\) and \(g\) separately by their local content then gives
\[
 g_{\mathrm{prim}}=s(v-uH)f_{\mathrm{prim}},\qquad s\in S_{\mathfrak q}^{\times}.
\]
The scalar is a unit because both sides apart from \(s\) are primitive. The relative norm of the operator is a unit, so \(b_{\mathfrak q}(g)=b_{\mathfrak q}(f)\). No global principal generator for \(\mathfrak q\) is needed.

As \(f\) is integral, the product of \((N\mathfrak q)^{b_{\mathfrak q}(f)}\) over any distinct prime panel divides the absolute norm of \(f\). Parseval and AM–GM give \(|N_{K/\mathbb Q}(f)|\le B^{n/2}\). Therefore
\[
                   \prod_{\mathfrak q}(N\mathfrak q)^{b_{\mathfrak q}(g)}
                         > B^{n/2}
\]
forces the parameter to be singular at at least one panel prime. At such a place its reduction is a projective root of the written binary form \(N_{K/F}(V-UH)\). The form has degree \(k\) and coefficient of \(V^k\) equal to one, so it is never identically zero modulo a panel prime. Price all roots at every panel prime by finite-field polynomial factoring and the projective infinity test. The assumed panel and its norm valuations are inputs to this step. At a split native prime, the lower content and relative valuation can be computed by Hensel evaluation at the \(k\) distinct upper roots. The candidate equation then has one linear factor per upper root. A native donor from \(P^2\) with local content zero suffices when \(p^2>B^{n/2}\).

## Extraction of a bounded integral pair

Take one or more written \(S\)-linear functionals \(\alpha:S^k\to S\) with \(\alpha(g)=0\). The projective parameter of any covered word is exactly
\[
                             (\alpha(f):\alpha(Hf))
\]
whenever these two readings are not both zero. One can acquire suitable functionals by computing the kernel of the written donor with integer HNF and taking a basis or enumerating a bounded coefficient ball. For example, every row \(g_j x_i-g_i x_j\) kills the donor. Taking all such rows for a fixed nonzero pivot \(g_j\) means some pair is nonzero on every word in the family. If all those readings vanished, \(f\) and \(Hf\) would both lie in \(Fg\), which would give \(H\in F\). With a smaller set of chosen functionals, words with all readings zero are covered by the joint kernel of these written maps. As long as a nonzero row was chosen this is a proper invariant \(F\)-subspace.

For a row \(\alpha(x)=\sum_j a_j x_j\), negacyclic convolution bounds its squared operator norm by \(\sum_j\|a_j\|_1^2\). The signed monomial preserves the original coefficient metric. Hence the two entries of the extracted pair have total coefficient energy at most \(2B\sum_j\|a_j\|_1^2\). In the Gaussian case multiplication by each \(a_j\) is an ordinary similarity, and \(\|a_j\|_1^2\) can be replaced by its exact coefficient energy. A common chart uses the largest known bound \(C\) among its chosen rows.

For each singular residue \(r\) at \(\mathfrak q\), impose \(u-rv=0\bmod\mathfrak q\) in \(S^2\), or \(v=0\bmod\mathfrak q\) at infinity. The actual extracted pair satisfies this condition even if it is locally imprimitive. The lattice has determinant \(N\mathfrak q\). When \(N\mathfrak q>C^m\), its canonical filtration of slopes through \(\sqrt C\) retains every affordable pair on at most one \(F\)-line. This is the rank-two extraction used for a native polynomial root. At \(m=\operatorname{polylog}(n)\) and quasipolynomial \(C\), one can also enumerate every pair through \(C\), with cost \((1+2\lfloor\sqrt C\rfloor)^{2m}\), including all failures and repeated projective lines. For each exact parameter, intersect the original lattice with the resolvent direction by integral kernel computation and price its true squared minimum. The field line has ordinary dimension at most \(m\). A separately returned joint-kernel section requires its own recursive price. [Rank-two extraction from one residue](NATIVE_PARAMETRIC_DIRECTION_LIFT.md#lifting-one-residue-to-an-exact-parameter)

## Using every available valuation digit

At a completely split lower prime \(\mathfrak q\), write \(a_\rho\) for the valuation of the primitive local donor at each upper root \(\rho\) above it. For a true integral word \(f\), let \(b_\rho\) be its valuation there, and use a locally primitive projective representative \((u:v)\) of the parameter. In the integral local identity \(g_0=s(v-uH)f\), the content of \((v-uH)f\) across the upper places is nonnegative, so the valuation of the field scalar \(s\) is nonpositive. It follows that
\[
                 v_\rho(v-uH)\ \ge\ a_\rho-b_\rho .
\]
For \(H\) a root of unity, any prescribed depth \(h_\mathfrak q\ge1\) with \(v_\rho(v-uH)\ge h_\mathfrak q\) fixes the parameter to \((1:H(\hat\rho))\) modulo \(\mathfrak q^{h_\mathfrak q}\). Indeed \(u\) must be a unit by primitive normalization. At the associated lattice the same rank-two test can use the full index \((N\mathfrak q)^{h_\mathfrak q}\). Choose the least depth with \((N\mathfrak q)^{h_\mathfrak q}>C^m\) when this suffices for an affordable call.

Use distinct completely split lower primes. If for every upper place the claimed depth fails, then \(b_\rho\ge \max(0,a_\rho-h_\mathfrak q+1)\). Thus the input-checkable condition
\[
         \sum_{\mathfrak q}\sum_{\rho\mid\mathfrak q}
          \max(0,a_\rho-h_\mathfrak q+1)\log N\mathfrak q
                     >\frac n2\log B
\]
forces a hit. Try just the places with \(a_\rho\ge h_\mathfrak q\), retaining the true depth rather than dropping to one digit. Each gives one candidate local parameter regardless of \(N\mathfrak q\). This is a bounded paid list even when only a few deep donor valuations provide the norm excess. One can measure valuations to finite precision using the norm bit bound of the written donor, or use certified lower bounds on them in the displayed test. The result still assumes a donor whose resolvent family contains the target. [Pair search in resolvent families](NATIVE_RESOLVENT_PAIR_INTERSECTION.md)

## An input-only replay

For \(n=8,p=10193,\omega=3604\), the input-only cap from ordinary \(\delta=.99\) LLL is 11. Use \(F=\mathbb Q(i)\), \(H=X\), and all eight \(\delta=.99\) LLL rows of \(P^2\) obtained after a Hensel lift. The four roots in the fiber over \(i=\omega^4\bmod p\) are \(3604,9573,6589,620\). Enumerate the Gaussian annihilator rows through energy eight, which gives pair cap 176. Exact rank-four enumeration from the four determinant roots produces four distinct parameter directions in 244 nodes. Each root supplies one direction on this input. Across all donors there are 32 original Gaussian line tests, costing 114 enumeration nodes, plus 534 annihilator nodes. The original root alone costs eight of those line tests and 42 of those nodes, and recovers all 12 reported words. Each of the three additional roots is empty through the incumbent.

The first donor is \((-2,-6,0,1,6,8,0,0)\) of energy 141. It has fiber valuations \((2,0,0,0)\) and lower content zero. Its chart recovers \(f=(1,0,0,-1,-3,0,0,0)\) of energy 11 with valuations \((1,0,0,0)\). An acquired row is \(\alpha(x)=(1+2i)x_0-(1+i)x_1\). It evaluates to \(7-i\) on \(f\) and \(-2+i\) on \(Xf\), giving parameter \(-3-i\). The short representative of this projective parameter has coefficient energy 11. No parameter, donor row index, or shortest vector is supplied to the search.

The full replay recovers 12 of the 16 shortest vectors certified by an independent scan of the original ball. Ordinary LLL already attains the minimum on this example. The instance was selected after scanning small primes for this coverage condition. Excess valuation guarantees a short list for a covered resolvent family. A theorem supplying a covering donor at every input remains open. [Exact replay](../code/experiments/native_resolvent_zero_form.py)

If a whole saturated donor space has common finite-place valuations, its parameter can be read before choosing a donor in it. A separate search also handles sparse quotients on arbitrary supports. [Resolvent donor spaces](NATIVE_RESOLVENT_SUBSPACES.md) · [Sparse donor quotients](NATIVE_SPARSE_DONOR_COVER.md)
