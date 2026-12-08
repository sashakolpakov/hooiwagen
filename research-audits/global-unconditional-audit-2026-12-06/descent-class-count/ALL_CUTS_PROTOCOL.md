# Stronger finite check: every proper first cut

This extension is specified after `results.json` was frozen and before computing
the new ratios. The earlier weaker result is retained without modification.

The appended chart optimization argument in the repository's
`research-audits/dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md` uses the
image of 1-tau on unitary ideal classes, where tau fixes the standard child of
degree n/2. The underlying class-group argument appears in
`SLOPE_IDEAL_DESCENT.md`. We will independently check it before accepting the
new finite interpretation.

The classical theorem that dyadic cyclotomic class numbers are odd is stated
on the first page of Hideo Yokoi, *On the class number of a relatively cyclic
number field*, Nagoya Mathematical Journal 29 (1967), 31-44:
[primary source](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/26F70340E002627B37E8274675B652DF/S0027763000024119a.pdf/div-class-title-on-the-class-number-of-a-relatively-cyclic-number-field-div.pdf).
Its statement was checked with web search. This is Weber's parity theorem,
not the conjecture that all the real class numbers are one.

Odd order and norm after extension being squaring give

    |H_n|=h_minus(n),
    |(1-tau)H_n|=h_minus(n)/h_minus(n/2).

Every passing first cut to any proper standard dyadic degree m has an integral
determinant correction D with log2 Norm D<=n/(4m)<=n/4. The corrected Steinitz
class is extended from that child, hence fixed by the same tau. Each D fixes
one value of (1-tau)s. All choices of m and chart are already covered by the
same universe of D; no separate count of cuts is needed. Using zeta_K(2)<4,
the fraction of unitary Steinitz classes passing any such first cut is at most

    4*2^(n/2)*h_minus(n/2)/h_minus(n).

For each pair of recorded top and child degrees, check exact divisibility of
their relative class numbers. Compute the largest positive integer k such that

    4*2^(n/2)*h_minus(n/2)*2^k <= h_minus(n).

Also report the previous complete-chain bound with |H_n|=h_minus(n), omitting
the earlier conservative factor 2^(n/2+1). Check each result using both integer
inequalities; use no floating logarithms. Store the new output separately in
`all_cuts_results.json` and preserve the original records. Hash the source
notes used in this extension.

This counts coverage of the specified descent inequalities only. It identifies
no failed input and supplies no complexity lower bound for general SVP or for
other reductions. The rank extension must be checked separately via local
elementary divisors. No quantum routine is run.
