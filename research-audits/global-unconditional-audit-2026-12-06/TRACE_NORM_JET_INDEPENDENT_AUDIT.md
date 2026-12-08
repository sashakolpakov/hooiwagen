# Independent audit of trace-normalized norm-jet residues

The complete saved statement in
[TRACE_NORMALIZED_NORM_JET_RESIDUES](TRACE_NORMALIZED_NORM_JET_RESIDUES.md)
checks, including mixed weights, the common residue-rank improvement,
exact first-layer acquisition and sampling mass. This audit is algebraic;
no numerical experiment or frozen artifact is changed.

## Normalized single and powered coefficients

The derivative/adjugate identity makes e divide each coefficient of the
norm derivative. For N(x+Ty)=sum A_j T^j, this gives e | j A_j and
the stated divisor e/gcd(e,j). At 0<j<e, reduction of Newton's identity
leaves only tau(y^j) when x=1: all other mixed A_j are even. Unit
homogenization is valid because x^e=1 in B/rho B for a unit x.
Symmetry handles a unit y; a common pi factor handles two nonunits.

The adjugate version does not require unit charts. Multiplication by z
on B/rho B has characteristic polynomial U^e-bar(z)^e. Its adjugate
reduces to multiplication by z^(e-1). Expanding (x+Ty)^(e-1), every
binomial coefficient is odd because e is dyadic. This proves the
coefficient-integral identity (3) of the main note, including degree e.

For powers, h=eq+r with r>0 reduces Newton's identity to
sum_(b<=q)binom(s,b) times the same trace term and residue powers.
Pascal's identity gives sum_(b<=q)binom(s,b)=binom(s-1,q) modulo two.
For r=0, write the norm as its two endpoints plus 2M. Every error term
2^w binom(s,w) has valuation at least v_2(s)+1, so it remains even
after the prescribed divisor. These prove the two powered formulas
at every input, including zero and nonunit cases.

## Mixed weights

For B(T)=product_i A_i(T)^s_i and g=gcd_i(s_i), the derivative divided
by eg is coefficient-integral. When h=eq+r with 0<r<e, the integer
h/gcd(eg,h) is odd. Reduction modulo rho therefore identifies its
left coefficient with Phi_h. All factors A_i reduce to X_i+Y_i T^e;
the only degree in 1,...,e congruent to r is r itself. Thus the right
coefficient is exactly

    sum_i (s_i/g mod 2) C_(i,q)(X,Y)
                         tau(x_i^(e-r)y_i^r).

There is no omitted contribution from a second trace index or from
degree e, and no inverse of a nonunit is used.

For h=eq, replacing every A_i by its endpoint polynomial changes its
s_i-th power by a coefficientwise multiple of 2^(v_2(s_i)+1).
Consequently the entire product error is divisible by
2^(v_2(g)+1). Division by g/gcd(g,q) still leaves an even error.
The remaining endpoint coefficient has that divisor by the weighted
Euler identity: q times each coefficient is a sum of terms divisible
by the corresponding s_i, hence by g.

It is legitimate to evaluate the endpoint quotient using zero/one
residues BEFORE reducing the quotient modulo rho. Its polynomial
coefficients are already divisible by the prescribed integer divisor.
This is not division in F_2. A bit assignment reduces the numerator
to zero or U^a(1+U)^b. Lucas parity and Kummer valuations therefore
evaluate both branches with polynomial work in the binary weights,
without materializing their large binomial coefficients. Zero
exponents and zero coefficient values must retain their stated conventions.

## Common-source Boolean degree

In B/rho B, Frobenius powers are F_2-linear. For affine local forms,
tau(x^(e-r)y^r) consequently has Boolean degree at most

    s_2(e-r)+s_2(r)=log_2(e)+1-v_2(r).

All coefficient functions C_(i,q) depend only on the ordinary residue
bits X_i,Y_i. If these come from one rank-R input, their combined
affine residue map has rank r_0<=min(2t,R). Any function on that image
is a Boolean polynomial of degree at most r_0 after substitution.
Hence one mixed jet has degree at most r_0+log_2(e)+1; its endpoint
branch has degree at most r_0.

For a product of v jets on the SAME input, products of coefficient
functions are still functions of those same R residue bits. Their
degree cost is paid once, not v times. After expanding formally only
for the degree argument, each term has at most v trace factors.
This proves the bound R+v(log_2(e)+1), or the common residue-map rank
in place of R. Numerical evaluation uses the compact formulas, so the
proof's formal expansion is not an acquisition cost.

## Exact span, probability and limits

A Boolean polynomial bank of degree at most d is completely determined
for row-span purposes by evaluations at words of support at most d.
Möbius inversion expresses each coefficient row using those values;
every other value is a sum of coefficient rows. This gives the exact
first value module, including all cross-column congruences, at the
claimed P(1+eR)^O(d) cost.

A nonzero degree-d Boolean polynomial has nonzero mass at least 2^(-d).
Fix variables outside a highest-degree monomial: its coefficient remains
nonzero for every fixing, so at least one assignment on its support
survives. The stated single-power and mixed-weight probability bounds
follow. A union bound over at most 2^P dual tests gives the claimed
sample count. Exact low-support evaluation can certify a proposed
relation; random sample consensus alone is not a zero-error proof.

The formulas price residue evaluation in binary multiplicities, not full
rational coefficient output or high-degree kernels. They apply to the
specified trace divisors. Further arbitrary divided mixtures may have
different Boolean degree, and a zero first layer is not automatically
handled by iterating this theorem. Neither residue acquisition nor its
uniform sampling mass proves a successful certificate for every lattice.

The root independently checked the mixed derivative and valuation proofs.
This second review confirms the saved formulas and the common-input
sharpening, with no required mathematical correction.
