# Exact prefix counts from the attained p-adic depths of a packed score

Let a finite trial space have nonnegative integer multiplicities, total multiplicity at most \(N\), and an integer score \(Y\) with \(|Y|\le H\). Suppose raw power sums on the whole space and on each physical prefix are available through requested order \(k\). For a prime \(\ell\), consider the target \(\ell^D\mid Y\), with \(D=\infty\) meaning \(Y=0\). The algorithm below learns the distinct finite attained depths below \(D\), computes the exact target count, and constructs one polynomial that reads every physical prefix count. It does not need the depths or their populations as input.

The score can be the packed graph residual \(A\), the shifted energy \(S-a\), or a score augmented by an independent interval coordinate. For \(a\le T\), the graph score \(S=a\) has one trial for each physical word on that shell. Consequently the child counts for the free-coordinate prefixes prepare the uniform state on that physical shell once the root count is positive. All bounds below concern the actual chosen trial domain. [Packed graph state and moment algorithm](PACKED_GRAPH_STATE.md)

## Reading the first surviving depth

Write \(m_j=\sum Y^j\) on any remaining subset. Choose the least positive \(\kappa\) for which \(\ell^\kappa>N\), and set

\[
 K=\max\{2,(\ell-1)(2\kappa-1)\}.
\]

If \(m_2=0\), all surviving scores are zero. Otherwise their least finite depth is exactly

\[
 t=\min_{1\le j\le K,\,m_j\ne0}
      \left\lfloor\frac{v_\ell(m_j)}{j}\right\rfloor .
\]

To prove the formula, let \(t\) initially denote the actual least depth. Every summand is a multiple of \(\ell^{jt}\). For the other inequality, use the polynomial

\[
 E_h(u)=\sum_{i=h}^{2h-1}\binom{2h-1}{i}u^i(1-u)^{2h-1-i}.
\]

If \(u\equiv0\pmod\ell\), then \(E_h(u)\equiv0\pmod{\ell^h}\). If \(u\equiv1\pmod\ell\), the complementary binomial sum gives \(E_h(u)\equiv1\pmod{\ell^h}\). These statements hold for rational \(\ell\)-integral inputs as well. Apply \(E_\kappa((Y/\ell^t)^{\ell-1})\) to count the survivors of depth exactly \(t\) modulo \(\ell^\kappa\). Its nonconstant powers of \(Y/\ell^t\) have degrees from \(\kappa(\ell-1)\) to \((2\kappa-1)(\ell-1)\), and there is no constant term. If all normalized sums \(m_j/\ell^{jt}\) were multiples of \(\ell^j\), this count would be zero modulo \(\ell^\kappa\). Its integer value lies between 1 and \(N\), a contradiction.

The first pass can normalize the common factor \(\ell^{t_0}\) out of every score by exact division of moment \(j\) by \(\ell^{jt_0}\). Throughout the rest of the calculation set \(H'=\max(1,\lfloor H/\ell^{t_0}\rfloor)\) and subtract \(t_0\) from the threshold. When the first depth already reaches the threshold, all trials pass.

## Removing depths using rational polynomials

Suppose the learned rejecting depths of the normalized score are \(t_1<\dots<t_b\), and every other attained depth is larger. Depth infinity is allowed. Use exponents

\[
 d_i=1+(\ell-1)\sum_{k>i}(t_k-t_i)d_k
 \quad (i=b,b-1,\dots,1)
\]
and form
\[
 Q(Y)=\prod_{i=1}^b\prod_{j=1}^{\ell-1}
   \left(1-\frac{Y}{j\ell^{t_i}}\right)^{d_i}.
\]

For a depth larger than \(t_b\), all factors equal one modulo \(\ell\). At depth \(t_i\), exactly one residue digit \(j\) matches the leading digit. Its factor contributes at least \(d_i\) to the valuation, unless it vanishes outright. Earlier depths cost nothing, and later depths cost at most \((\ell-1)\sum_{k>i}(t_k-t_i)d_k\). Thus \(Q\) is \(\ell\)-integral at all attained scores and recognizes the surviving set modulo \(\ell\). Its values away from the support are irrelevant.

For an integer \(L\ge1\), take \(P_L=E_L(Q)\), using \(P_L=1\) for an empty depth list. To recover the remaining signed moments through order \(K\), choose

\[
 \ell^L>2N(H')^K .
\]

Evaluate \(\sum P_L(Y)Y^j\) exactly from raw moments, cancel the full \(\ell\)-power in the common denominator, invert the unit denominator modulo \(\ell^L\), and take the balanced residue. The true remaining moment has magnitude at most \(N(H')^K\), so this returns it as a signed integer. With modular input moments instead of exact integer moments, a denominator of valuation \(v\) would require at least \(L+v\) raw digits for this division. The packed kernel supplies the exact integers. No intermediate result depends on dividing an insufficient-precision residue.

Apply the least-depth test to these recovered moments. Each iteration either terminates or appends the next actual rejecting depth. If the remaining second moment vanishes, return its count \(m_0\). For a finite threshold, also return \(m_0\) if the next surviving depth already reaches it. The same root polynomial with precision \(L=\kappa\) now reads each prefix count as the **nonnegative** residue modulo \(\ell^\kappa\). A prefix requires only a single count evaluation. This construction handles an empty target and a zero-only target without receiving an example of either.

When the score is \(S-a\) through the graph cap, the counts give classical rank/unrank, or approximate coherent preparation via the two exact conditional counts per binary prefix. One can synthesize each controlled rotation to operator error at most \(\epsilon/L_{\rm bits}\) for \(L_{\rm bits}\) output prefix bits. The preparation then has vector error at most \(\epsilon\) by telescoping. Counting the residual equation \(A=0\) alone has a different interpretation: it tests membership and still includes higher physical energies unless the source restricts them.

## Degree, numerical height and intervals

Put \(s_i=\sum_{k\ge i}d_k\). Then \(s_b=1,s_{b+1}=0\), and

\[
 s_i=[2+(\ell-1)(t_{i+1}-t_i)]s_{i+1}-s_{i+2}.
\]

Thus the base degree \(q=(\ell-1)s_1\) is bounded by
\[
  (\ell-1)\prod_{i=1}^{b-1}[2+(\ell-1)(t_{i+1}-t_i)].
\]
The largest required raw order is at most \(K+(2L-1)q\), with \(b+1\) rounds of discovery/counting and one initial common-scale normalization. The sparse case \(b=0\) requires only the first discovery. In the general case \(L=O(1+\log_\ell N+K\log_\ell H')\). The denominator of \(Q\) has bit length \(O(q[1+\log\ell+\log H'])\). Binomial expansion and common denominators for \(E_L\) have bit length polynomial in the raw order and written input bits, as do all moment and precision operations. With \(S_{\rm in}\) written input bits, \(\log H,\log N\le\operatorname{poly}(S_{\rm in})\), a fixed prime and \(b\le\operatorname{polylog}(S_{\rm in})\), the exact prefix procedure costs quasipolynomial bit time with the packed kernel. A large common initial valuation does not multiply the interpolation degree.

For an interval \([a,c]\), add one independent integer trial coordinate \(z\in[a,c]\) and use \(Y=S-z\). Each accepted original trial has exactly one such \(z\). Binomial expansion and integer interval power sums supply all required raw moments, including at physical prefixes. Update the trial-count bound by the factor \(c-a+1\). Binary search on nonemptiness of nested integer score intervals then finds the first occupied shell in at most \(O(\log(T+1))\) count queries. The stated degree bound applies separately to each augmented queried interval and to the output shell. Large intervals can introduce many depths through \(z\) itself.

As one class with many foreign scores, give each of \(Z_1,Z_2\) the independent domain \(\{0\}\cup\{1+2j:0\le j<2^h\}\). Let \(Y=2^s(Z_1+4Z_2)\). There are at least \(2^h\) distinct nonzero scores. Their depths are exactly \(s,s+2\), since a nonzero first coordinate is odd. The domain is a union of four products of arithmetic progressions. After common scaling, \(q=4\), \(K=O(h+1)\), \(L=O((h+1)^2)\), and exact counting costs polynomial in the written endpoints and \(s\). This example isolates the effect of depth sparsity from sparsity of the full scalar support.

## A limit on coordinatewise packed error boxes

Suppose a zero-error trial admits independent changes \(-1,0,1\) on each of \(d\) distinct error coordinates while all other coordinates stay fixed. Let \(\alpha_1,\dots,\alpha_d\) be their integral coefficients in any zero-faithful scalar packing. The \(2^d\) subset sums \(s_I=\sum_{j\in I}\alpha_j\) are distinct: equality of two would give a nonzero permitted ternary error packed to zero. Every pair difference is an attained error. A residue trie with \(b\) distinct branching depths and at most \(\ell\) children per node has at most \(\ell^b\) leaves. Every branching depth of these subset sums is the valuation of some pair difference. Thus the full finite rejection-depth count for equality is at least \(d/\log_2\ell\).

More strongly, if a rational polynomial \(F\) recognizes zero versus every other attained packed error modulo \(\ell\), its values on the difference grid are \(\ell\)-integral and \((F(s_I-s_J))_{I,J}\) is the identity modulo \(\ell\). This matrix has rational rank \(2^d\), while its binomial expansion has rank at most \(1+\deg F\). This gives an exponential degree requirement for that specific pointwise equality filter on the independent error box. It places no such requirement on an aggregate count exploiting other identities, or on a physical source where those independent perturbations are absent.

## Integer replay

The two-coordinate binary chart uses \(u,e\in\{0,1\}^2\), \(u\ne0\), and \(Y=2^{73}[(e_0-u_0)+4(e_1-u_1)]\). Its input oracle propagates exact integer moments with an optional additive energy state. The solver recovered rejection depths 73 and 75 and three zero-score words from 12 trials. It used discovery order 7, signed precision 21 bits after the common rescaling, and maximum raw order 171. Reusing the learned polynomial required order 28 for a prefix count. The two free-prefix counts were \((1,2)\) without an energy restriction, \((0,0)\) at energy one and \((1,1)\) at energy two. The last pair prepares equal amplitudes on the two affordable chart minima. Direct enumeration independently checked the counts. The ternary check uses signed values with vanishing odd moments and a unit population divisible by three. It recovered two zero-score trials at precision 23 trits and maximum order 550. [Pure-integer replay](../code/experiments/adaptive_padic_moment_counts.py)

The degree and preparation bounds depend on the attained depths of the selected input domain. The argument gives no all-input bound on those depths for an occupied native minimum shell or its interval search.
