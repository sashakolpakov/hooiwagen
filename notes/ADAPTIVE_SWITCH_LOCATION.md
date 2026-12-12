# Recovering hidden check positions one field at a time

A relative ideal norm remembers how many switches lie above a prime before it reveals their locations. This gives an exact shortest-vector algorithm in hidden coordinates when the possible switch positions cover a positive fraction of the code. It assumes one oriented switch in each of a collection of disjoint regions. Some regions start to split much farther down the field tower than others.

## The promise and the result

Let \(K_d=\mathbb Q(\zeta_{2d})\), \(R_d=\mathbb Z[\zeta_{2d}]\) for dyadic \(d\mid n\), embedded by \(\zeta_{2d}=\zeta_{2n}^{n/d}\). Take a prime \(p\equiv1\bmod 2n\), and put \(\ell=\lceil\log_2p\rceil\). Write \(P_d(r)=(p,\zeta_{2d}-r)\). Conjugation replaces \(r\) by \(r^{-1}\). Contracting from degree \(2d\) to \(d\) squares the root. Its relative ideal norm is also its contraction because its residue degree in this extension is one.

Start with the consecutive half-set of checks and any known switches. Each group specifies a birth degree \(a\mid n\) and a prime there. It promises exactly one further switch whose *added* top prime lies over this prime, on the eligible half of the fiber. The birth subtrees, including their conjugates, are disjoint from one another and avoid the fixed switches. Outside these groups keep the given checks. All birth primes can for example lie over one oriented degree-\(m\) root distinct from its inverse. Put \(K(d)=\#\{g:a_g<d\}\).

**Theorem.** If \(K(d)\le d/(64\ell)\) at each dyadic degree, a coefficient chart can be found from the Gram matrix and marked scalar action in bounded-error quantum time \(n^{O(\log n)}\operatorname{poly}(S)\), where \(S\) is the input bit length. The squared similarity scale may be unknown. The group data and fixed checks may be supplied or chosen by the deterministic rule below. For guarded instances at fixed lower degree the algorithm returns every shortest vector in the written basis. The rule below gives such families with \(p\le n^L\), polynomially growing normalized squared minimum, and \(\Theta(n)\) possible switch positions.

## Using the tower

Normalize the Gram by its positive determinant root \(g=(\det G)^{1/n}\). This is rational on the promise, since the normalized check ideal \(U=J/(a_0)\) satisfies \(U\bar U=R_n\), where \(a_0\bar a_0=p\) generates the consecutive half-set. The normalized metric in the coefficient chart is squared coefficient length. The orbit of any nonzero rational vector identifies the rational input with \(K_n\). The lattice becomes a fractional ideal, and the metric gives an element \(\alpha\) of the real subfield by the trace pairing. Divide this ideal by the known ideal of fixed switches. The result is \(I=zV\), where \(\alpha z\bar z=1\) and \(V\) is the product of the unknown signed factors \(P/\bar P\). Keep the original identification for the final transport.

Form \(I_d=N_{K_n/K_d}I\) and \(\alpha_d=N_{K_n/K_d}\alpha\). Write \(z_d=N_{K_n/K_d}z\) and \(V_d=N_{K_n/K_d}V\) in the proof. Then \(I_d=z_d V_d\) and \(\alpha_d z_d\bar z_d=1\). At each quadratic step multiply the two conjugate ideals and intersect with the smaller field. The product is the extension of the relative norm. After scaling the input to integral ideals, the intermediate absolute ideal norms equal the original absolute norms. Their logarithms bound the bit sizes of integral Hermite forms. Element norms can be computed as determinants of relative multiplication matrices in the tower power basis, with polynomial coefficient bit lengths. Thus the ideal and element norms have polynomial bit cost.

At the first birth degree all contributions are known. At degree \(d\) a group born at or above \(d\) contributes its known signed factor, by contracting from its birth prime. An earlier group has at most two candidate numerator primes \(P_1,P_2\) over its now known parent. In a reference ideal \(F_d\) insert the known signed factors with their multiplicities. For an ambiguous group insert \(P_1P_2\). If its true factor is \(P_i/\bar P_i\), the ratio has the two integral factors \(P_{3-i}\bar P_i\). Consequently
\[
 B_d=F_d/V_d\text{ is integral},\qquad NB_d\le p^{2K(d)}\le 2^{d/32}.
\]
After removing known contributions, the two valuations read each earlier group's choice because the relevant birth subtrees and their conjugates are disjoint.

Call the prescribed Hermitian norm routine on \(F_d^{-1}I_d=z_d B_d^{-1}\) with value \(1/\alpha_d\). Its cofactor satisfies \((NB_d)^{2/d}\le2^{1/16}<2\). Every solution is \(z_du\) with \(u\bar u=1\) and denominator ideal dividing \(B_d\). The sharp denominator inequality implies that a nonintegral word of squared norm one in degree \(d\) must have denominator norm at least \(2^{d/4}\). Hence \(u\) is integral, and the sum of its squared integral coefficients is one. It is a signed monomial. Every solution gives the *same literal ideal* \(I_d/(z_du)=V_d\). This prevents branching over the levels. Stages with no ambiguity need no search. At degree \(n\) retain the scalar producing the chart, running the same routine with unit cofactor if necessary.

Restore the fixed switch ideal and check ideal equality, the group requirements and the exact Hermitian value. The scalar transports the public shell back to the written basis. There are at most \(1+\log_2 n\) norm searches. Amplifying each to error below \(1/(10(1+\log_2 n))\) gives the stated cost and success probability. False parameter guesses can be cut off at the promised cofactor. For the canonical rule below one can try the polynomially many eligible primes, roots and lower pairs. Any finally verified chart suffices for the metric problem. [Chart lemma](HIDDEN_SIGNED_IDEAL_SVP.md) · [Prescribed Hermitian norm](DYADIC_NORM_COMPLETION.md) · [Sharp denominator inequality](SHARP_DENOMINATOR_ENERGY_GAP.md)

## A family with a linear number of possible switch positions

Fix \(L\), a dyadic \(m>8L\), one oriented degree-\(m\) root \(\beta\), and \(p\le n^L\). Let \(D=P_m(\beta)P_m(\beta^{-1})\) and \(E=\mu(D)\) in squared coefficient length. The common-shell theorem prescribes \(2E\) guard switches, \(E\) consecutive added checks in each eligible half. It proves
\[
 p^{4/m}\le E\le m\lceil p^{2/m}\rceil^2,\qquad
 \operatorname{Min}(U)=\bigcup_{0\le j<n/m}\zeta_{2n}^j\operatorname{Min}(D).
\]
The union is computable in classical polynomial time once coordinates are known. In the hidden input its squared energy is \(gE\). [Guard construction and proof](VANDERMONDE_SWITCH_SHELLS.md)

Choose a fixed \(0<c_0\le\min(1/128,1/(16m))\). At each dyadic degree \(a\) from the first dyadic integer at least \(\sqrt n\) through \(n/16\), select \(k_a=\lfloor c_0a/\ell\rfloor\) primes over \(\beta\) in distinct as yet unused subtrees. Exclude descendants of earlier selections and projections of the guard pairs, taking the first available primes in exponent order. There are \(a/m\) candidates at this degree. Earlier groups occupy a fraction at most \(mc_0\log_2 n/\ell\le1/16\). The guards exclude at most \(2E\) primes, with \(E=O_m(n^{4L/m})=o(\sqrt n)\). Thus the selection exists for sufficiently large \(n\). Disjointness holds also on the conjugate side since \(\beta\ne\beta^{-1}\). At each degree \(d\), \(K(d)\le\sum_{a<d}c_0a/\ell<c_0 d/\ell\).

Each selected prime at degree \(a\) has \(b_a=n/(2a)\ge8\) eligible locations. Adding \(n\) to a top exponent pairs two lifts of the same lower root, one on each side of the consecutive half-set. Disjointness gives \(\sum_a k_ab_a=\Theta_{m,L}(n)\) eligible locations over \(\Theta(\log n)\) degrees. The logarithm in base two of the number of masks is \(\sum_a k_a\log_2 b_a=\Theta_{m,L}(n/\ell)\). The upper bound is a convergent geometrically weighted sum after indexing downward from \(n/16\). The last degree alone gives the lower bound. The common finite shortest shell distinguishes these marked classes and proves ordinary indecomposability. [Class distinction](VANDERMONDE_SHELL_RIGIDITY.md)

For example take \(L=6,\ m=64\); Linnik's theorem supplies an eligible prime at every sufficiently large dyadic degree, and \(E\ge(2n)^{1/16}\). The case \(m=64\) is an existence theorem with fixed constants. The numerical tests below exercise the lifting calculation at smaller degrees. [Least prime in an arithmetic progression](https://arxiv.org/abs/0906.2749)

## Why guessing a short list of single pools misses this family

Fix \(A>0\). A template fixes every switch outside an arbitrary pool of at most \(An/\ell\) positions and leaves the inside free. Give our one-per-group choices the uniform product distribution. Take a fixed integer \(h>8A/c_0\) and inspect the top \(h\) birth degrees. At each such degree, for sufficiently large \(n\), the eligible union has size at least \(c_0n/(4\ell)\), and these unions are disjoint. At one degree the pool covers at most half the eligible locations. If \(t_g\) positions of group \(g\) are in the pool, at most \(t_g+1\) locations can match the fixed outside assignment. Therefore the matching probability is at most
\[
 \prod_g\frac{t_g+1}{b_a}\le
 \left(\frac12+\frac1{b_a}\right)^{k_a}\le(5/8)^{k_a}.
\]
Here \(k_a=\Omega_{A,c_0}(n/\ell)\), since this degree is only a constant number of levels below \(n/16\). A fixed menu of \(\exp((\log n)^{O(1)})\) such templates covers a vanishing fraction of the masks. The estimate concerns literal coordinate pools with fixed outside assignments.

## Exact classical checks of the tower calculation

Run `gp -q -f -s 512000000 experiments/adaptive_switch_location.gp` from the repository root. The inputs to the solver are a scrambled Gram matrix and action, the prime, and the public birth degrees and primes. Its finite norm tests use rational ellipsoid enumeration or a verified generator and the odd-denominator bound. The hidden scalar has a nontrivial rational metric scale. The script tests branch rejection outside the uniqueness range and joint lifting from two birth groups.

| Top degree | Prime | Birth exponent and successive exponents | Result |
| ---: | ---: | --- | --- |
| 32 | 193 | 5 at degree 8, then 21, then 53 | Both 5 and 21 initially pass; the next degree rejects parent 5. |
| 64 | 257 | 21 at degree 16, then 53, then 117 | Both levels have one compatible child. |
| 128 | 257 | 53 at degree 32, then 117, then 245 | Both levels satisfy the norm-search margin. A transported shortest vector has squared length \(9/2\) in the written basis. |
| 128 | 257 | 53 at degree 32 and 93 at degree 64 | The tuple \((53,29)\) lifts to \((117,93)\) and then to \((245,221)\). Exactly one of four candidate top tuples survives. |

The single-group degree-128 calculation has \(NB=257^2\) at both stages. The odd-denominator uniqueness bound \(257^2<1.23^{64}\) already holds at degree 64. The two-group fixture uses squared scale \(3/2\). At degree 64 its prescribed value is \(9/4\) in the recovered metric, with \(NB=257^2=66{,}049\) and two candidate tuples. Exact enumeration finds 128 prescribed-norm words and zero in the closed ball. At degree 128 both groups split, giving \(NB=257^4=4{,}362{,}470{,}401\) and four candidate tuples. LLL proposes a generator for the fourth tuple. After exact verification, the inequality \(257^4<(6/5)^{128}\) shows that its 256 signed rotations and zero exhaust the ball. The two-group result certifies the recovered chart. The physical shortest-vector check in the table is the separate single-group run.

These fixtures check the actual cofactor and output at their finite degrees. The group-count constants in the asymptotic packing proof are more conservative. All four runs are classical. [Exact replay](../code/experiments/adaptive_switch_location.gp) · [Odd-denominator refinement](DENOMINATOR_SHELL_REFINEMENT.md) · [A pair on which standard relative norms lose the placement information](PAIRED_SWITCH_PLACEMENT.md)

## A larger allowance if several lower charts are retained

The quasipolynomial conclusion continues to hold when
\[
             4K(d)\log_2 p\le(1-\epsilon)d
\]
at every level, for fixed \(\epsilon>0\). Keep every legal projected chart at a node. On its true branch \((NB_d)^{2/d}\le2^{1-\epsilon}<2\), so prescribed norm completion succeeds. One norm-completion call returns at most \(d^{C_\epsilon}\) scalars: its own recursion halves the degree with a constant list at each level. The same output bound can be imposed on false parents, where the cofactor test and norm verification are run before retaining an ideal. A full solution at a node unambiguously gives each legal child allocation by its ideal valuations. The number of nodes in the outer tree is at most \(\prod_{d\mid n}(1+d^{C_\epsilon})=\exp(O_\epsilon(\log^2 n))\). Paying the full quasipolynomial norm-search cost at each node preserves this order. Amplify each probabilistic call to error below the inverse of ten times the node bound; this costs only a polynomial in \(\log n\). At least one true path survives with bounded error. Exact final verification suffices even if two different coefficient models fit. The earlier \(1/64\) allowance gives just one literal chart at every step. [Norm-completion recursion and list size](DYADIC_NORM_COMPLETION.md)
