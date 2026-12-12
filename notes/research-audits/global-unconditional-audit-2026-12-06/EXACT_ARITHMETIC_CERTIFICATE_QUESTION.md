# A global arithmetic certificate question

This proposes a computable global operation: search for a bounded-degree Boolean refutation of an exact homogeneous graph threshold. It does not acquire projected seeds or enumerate coefficient candidates. The required degree bound is unproved. The certified tiny computation below is an encoding sanity check, not the unrestricted result.

## Fixed polynomial-size encoding

For a canonical coefficient graph y=Hx modulo Q, write each physical coefficient z using magnitude M=sum_j 2^j b_j and sign bit s, so z=(1-2s)M. Use enough bits to cover C=floor(sqrt(B)), and include C-M>=0. On Boolean inputs the energy is exactly the sum of physical M^2. Include 1<=energy<=B, excluding zero without an affine target. Zero has two sign encodings, which do not change satisfiability.

Introduce signed-magnitude quotient coefficients k in the exact integer equality y-Hx-Qk=0. If L_i is the sum of absolute coefficients in the corresponding multiplication-matrix row of H, then |k_i|<=floor(C(1+L_i)/Q). Retain these magnitude bounds. Graph equations and energy inequalities have degree at most two in the bits. There are no unspecified arithmetic gates and no numerical-size one-hot alphabet. The total bit count is polynomial in written input length, including log B and log Q. Cases B<1 are immediate.

## The proposed operation

At degree d introduce moments m_S for squarefree bit monomials |S|<=d, with m_empty=1. Require nonnegativity of every literal cylinder through degree d. For each graph equality f=0 require E[c f]=0 for every cylinder c through degree d-deg(f). For each magnitude or energy inequality g>=0 require E[c g]>=0 with the same degree accounting. Multilinearize using b_i^2=b_i.

This specified Sherali–Adams LP retains correlations among exact arithmetic equations and energy. A true witness supplies feasible moments. An exactly verified Farkas certificate proves emptiness. Feasible low-degree moments do not prove an integer witness exists.

With M Boolean variables its displayed size is M^O(d), with polynomial-bit coefficients. Rational LP searches this certificate family in time polynomial in that size and coefficient length. This is a standard proof system. [SA proof search and bit-size discussion](https://courses.cs.washington.edu/courses/cse599s/20au/notes/Proof_Complexity_Notes.pdf#page=31).

## A sufficient theorem, currently unproved

For each fixed ring rank r, do constants c_r,C_r exist such that every NO homogeneous threshold instance in this encoding, of written size L, has an SA refutation of degree at most C_r(log_2(L+2))^c_r?

If proved, the theorem would give deterministic quasipolynomial exact decision in L. Existing [marked search-from-values](../../INVARIANT_SEARCH_TO_VALUE.md) uses polynomially sized marked queries; it avoids assuming the degree claim for arbitrary pinned or affine CVP branches. First applying [height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md) makes the working instance and later queries polynomial in dimension, while lifting costs polynomial time in the original bits. This would give the desired degree-quasipolynomial, bit-polynomial algorithm. It would be classical, stronger than the requested quantum result.

This implication is only a research criterion. Fixed field rank, sparse companion congruences, low-rank Hermitian data and eventual SA completeness do not prove the degree bound. Proving it would supply nearly all missing content. A growing homogeneous family with superpolylogarithmic degree requirements for this precise encoding would falsify it.

## Existing boundaries do not settle this encoding

[TENSOR_CERTIFICATE_ROUTE](../../TENSOR_CERTIFICATE_ROUTE.md) already explores certificates. The [odd-dual boundary](../../ODD_DUAL_TRANSFERENCE_BOUNDARY.md) proves large degree requirements when exact oddness is weakened to real inequalities ell(x)^2>=1. The present encoding retains exact integer levels. [CONDITIONED_ODD_CODE](../../CONDITIONED_ODD_CODE.md) likewise retains exact arithmetic and leaves global search unresolved; bounded conditioning supplies no SA rank theorem.

Known linear-SA lower bounds for nearest-codeword decoding require a separate first-minimum-preserving reduction before applying here. [Ghazi–Lee](https://arxiv.org/abs/1410.4241). Generic affine or Tseitin hardness is not automatically homogeneous dyadic SVP hardness.

## Frozen exact arithmetic sanity check

The [protocol](exact-arithmetic-sa/PROTOCOL.md) fixes n=2, H=1+2X, Q=4, B=3. Every physical and quotient magnitude is at most one, giving twelve bits. The graph equations are

    y0-x0+2*x1-4*k0=0,
    y1-2*x0-x1-4*k1=0.

Energy is the sum of the four physical magnitude bits, between one and three. Independently, y=x modulo two makes energy even. Energy two would require one unit in the same position on each track, but H forces a coefficient two in the other position modulo four. Hence the threshold is empty. Energy four is attained. This is an elementary control, not an intrinsically hard prototype.

| Degree | Moments | Equality rows | Inequality rows | Exact result |
| --- | ---: | ---: | ---: | --- |
| 2 | 79 | 3 | 339 | Feasible pseudomoments |
| 3 | 299 | 51 | 2,627 | Feasible pseudomoments |
| 4 | 794 | 579 | 14,067 | Farkas refutation |

The [checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/check.py) uses floating LP only for proposals, then exact integer-system reconstruction and rational verification. Direct rational rounding failed on some proposals and was not accepted. [Sparse exact artifacts](../../../code/research-audits/global-unconditional-audit-2026-12-06/exact-arithmetic-sa/results.json) store moment masks or Farkas multipliers. Physical truth was also checked by full enumeration through squared energy four.

Thus this specific encoding needs degree at least four on this control and succeeds at four. Adding derived parity identities can lower the rank. The outcome is not a representation-independent constant-level obstruction, a polylogarithmic lower bound, or an unrestricted algorithm. No quantum routine was run.


## An arbitrary-height family has a degree-five refutation

Fix any dyadic degree n, take a=2^t with t>=1, Q=a^2 and the real scalar H=a. Ask for a nonzero graph word through B=a^2-1. This graph is an orthogonal sum of n planar lattices, with squared minimum a^2. Its written height is unrestricted.

In the specified encoding C=floor(sqrt(B))=a-1. The exact quotient bound is

    floor(C(1+a)/Q)=floor((a^2-1)/a^2)=0.

Thus quotient coefficients are identically zero and the graph equalities reduce to y_i=a*x_i. This is the encoding's arithmetic bound, not an added SVP oracle.

An SA refutation exists at degree five, independently of n and t. For any magnitude bit b of x_i, multiply y_i-a*x_i=0 by b(y_i+a*x_i). The multiplier has degree at most three and is a signed linear combination of allowed equality-localizer cylinders. Boolean multilinearization gives

    E[b M_yi^2]=a^2 E[b M_xi^2].

All magnitude squares have nonnegative coefficients. Because b is a digit of M_xi with weight at least one, b M_xi^2-b also has nonnegative coefficients. Cylinder positivity therefore gives E[b energy]>=a^2 E[b]. The energy-cap localizer b gives E[b energy]<=(a^2-1)E[b]. Hence every x-magnitude bit has first moment zero.

Cylinder positivity bounds any moment containing such a bit between zero and its first moment, so E[M_xi^2]=0. The unlocalized squared graph identity gives E[M_yi^2]=0. Thus E[energy]=0, contradicting its lower bound one. Every product used has degree at most five.

This proves an unconditional bounded-degree certificate family at arbitrary input height, with polynomial LP size in the written bits. The inputs are easy separable graphs. It is not the unrestricted theorem, and no numerical-range enumeration or new computational replay is needed for this symbolic proof.

The conjecture covering every written size is stronger than a theorem restricted to compressed queries. A future fixed-field, growing-height SA lower bound for another family could refute the stronger conjecture without ruling out a dimension-based SVP algorithm that compresses height or handles fixed dimension separately. This scalar family supplies no such lower bound.

## A uniform bound in numerical energy

The subsequent [sparse-energy theorem](SPARSE_ENERGY_SA_BOUND.md) proves degree at most `2B+4` for every empty threshold at integer energy `B>=1`, even for arbitrary rectangular integer graphs. A constant-degree positional-integrality lemma removes all dependence on quotient bit count. The proof first kills large physical magnitude supports using the energy cap, then descends through smaller supports and their physical signs. This gives unconditional global certificate coverage in time `M^{O(B)}` for `M` Boolean variables. It still leaves the proposed polylogarithmic bound unresolved, because numerical `B` can be exponentially large in written size.
