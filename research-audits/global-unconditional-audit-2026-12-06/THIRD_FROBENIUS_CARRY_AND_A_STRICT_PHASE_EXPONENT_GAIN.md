# A third Frobenius carry in the same interpolation box

Alexander Kolpakov — Advent 2026

This note adds one explicit local carry to the reviewed second-carry construction. It proves a strictly larger fixed phase range, with the same monomial box, evaluation metric, pole bound and residue reader. It does not assert a new integer-grade cutoff, a growing-cap algorithm or unrestricted SVP.

## 1. Inherited interface and conclusion

Let K=Q(zeta_(2n)) have dyadic degree n, let U be a written nonzero fractional ideal, and set

    H_U(theta)=sum_P |v_P(theta)-v_P(U)| log Norm(P).

The inherited phase processor lists all theta with theta*bar(theta)=1 and H_U(theta)<=n log T by successive half-field quotients. At a current degree d>=8, a true phase determines an unknown quotient a. Write sigma(zeta)=zeta^3 and tau(zeta)=-zeta. The acquired data are a fractional ideal A of norm one and a totally positive h=a*bar(a) of geometric mean one. The proof also uses the candidate-dependent pole ideal D, with Norm(D)<=T^d; D is not supplied or needed to construct the coefficient module. At primes above 3, a,A,D are units, sigma is residue Frobenius, and tau fixes each prime. There are two acquired dyadic trials r, with a-r in 2AD^(-1). The valuation rounding, data acquisition, canonical-filtration algorithm and terminal prescribed-generator tests are inherited, with the precise source pins in Section 6.

For every fixed rational

    1<T<sqrt(2)*3^(2225/11664),                         (1)

the same processor, with the local module below, lists every such phase in bounded-error quantum time2^{O_T(log^2(2n))} poly(beta), where beta is the original written input length and its exponent is absolute. All root-of-unity phases and ties are retained. The exponent in (1) is

    2225/11664 = 1099/5832 + 1/432,

so this is a strict improvement over the second-carry phase range. The lower bound1/432 is sufficient; no exact evaluation of the full third-carry mean is required.

## 2. The three local differences and their capacity allocation

Fix a chain length s>=4 and a box0<=j_u<=k,0<=u<s. Put N=(k+1)^s. When d/2<s use the inherited bounded-degree terminal search. In the polynomial ring over K define

    F_u=(X_u^3-X_(u+1))/3,
    G_u=(F_u^3-F_(u+1))/3,
    H_u=(G_u^3-G_(u+1))/3.                             (2)

Their respective ranges are u<=s-2,s-3,s-4. On the same actual chain X_u=sigma^u(a), F_u is integral at every place above3 and sigma(F_u)=F_(u+1). Applying residue Frobenius successively proves the same assertions for G_u and H_u. No independent values are supplied in the different slots.

For lexicographic order X_0>X_1>...>X_(s-1), the leading terms of F_u,G_u,H_u are X_u^3/3, X_u^9/3^4, X_u^27/3^13. Their coordinate-degree bounds on successive sites are (3,1), (9,3,1), (27,9,3,1). Clearing the respective displayed powers of3 gives integral polynomials with leading coefficient one. The assertions for H follow immediately from (2): G_u^3/3 has denominator3^13, and G_(u+1)/3 has denominator3^5 dividing it.

Define

    h_u=min(floor(j_u/3), k-j_(u+1)),
    g_u=min(floor(h_u/3), k-j_(u+2)-h_(u+1)),
    r_u=min(floor(g_u/3), k-j_(u+3)-h_(u+2)-g_(u+1)), (3)

on the respective ranges in (2), and put all out-of-range allocations equal to zero. The second capacity is nonnegative by the first. The third is nonnegative by the old second-carry bound j_(u+3)+h_(u+2)+g_(u+1)<=k. Use the N columns

    B_j=product_u X_u^(j_u-3h_u)
        product_u F_u^(h_u-3g_u)
        product_u G_u^(g_u-3r_u)
        product_u H_u^r_u.                             (4)

All exponents are nonnegative. The maximum degree at site u is exactly bounded by

    j_u+h_(u-1)+g_(u-2)+r_(u-3)<=k.                    (5)

Indeed expanding the degree bounds in (4) cancels each replacement of three lower carries by one higher carry. At u>=3 the final inequality is precisely the last capacity in (3); the first three sites use the older capacities. Thus no new monomial direction or larger degree box is introduced.

The leading term of B_j is3^(-e_j)X^j, where e_j=sum_u(h_u+g_u+r_u). The denominator count is (h-3g)+4(g-3r)+13r=h+g+r. Every other index is lexicographically lower. After multiplying by3^e_j the column is integral and monic, so induction in lexicographic order shows that the new local module contains all ordinary monomials. It lies in3^(-O(sk)) times that module, and its index over it is3^(d E_k), where E_k=sum_j e_j.

## 3. A positive lower bound for the third-carry mean

After dividing the indices and allocations by k, the nested floor errors are O(1/k). Minima of the finitely many affine functions are uniformly Lipschitz. Their grid averages therefore differ from their limiting integrals by O(1/k), uniformly for each fixed local window.

Consider the window x=j_u/k in[0,1], while y=j_(u+1)/k,z=j_(u+2)/k,w=j_(u+3)/k lie in[0,1/2]. In the continuous allocations, h_u=x/3 because1-y>=1/2. Also h_(u+1)<=y/3, hence1-z-h_(u+1)>=1/3 and g_u=x/9. Finally h_(u+2)<=z/3 and g_(u+1)<=y/9, so

    1-w-h_(u+2)-g_(u+1)>=1/2-1/6-1/18=5/18.

It follows that r_u=x/27 throughout this window. Everywhere else r_u is nonnegative. The window has volume1/8 in y,z,w, and the x-integral of x/27 is1/54. Thus

    mean(r_u)/k >= 1/432 + O(1/k),                    (6)

where the O term is a possibly negative uniformly bounded error. The already proved first and second means are4k/27+O(1) and235k/5832+O(1). Linearity of the sum of means needs no independence between overlapping windows. Consequently

    E_k/N >= k[(s-1)4/27+(s-2)235/5832+(s-3)/432]-O(s). (7)

For fixed s the error is bounded as k grows. Dividing the leading bracket by s and then increasing the allowable fixed s gives the exponent in (1).

## 4. Global gluing, determinant and acquired vanishing equation

Away from3 retain the original shifted coefficient module

    M_0=direct_sum_j product_u(2 sigma^u A)^(-j_u)
                      product_u(X_u-sigma^u r)^j_u.

At3 this is the ordinary monomial module because all its coefficient ideals are local units and its translation data are integral. Replace it there by (4). The finite3-power containment from Section2 permits exact HNF/CRT gluing while preserving M_0 at every other place. Neither inclusion of the old first-carry module nor inclusion of the old second-carry module is needed.

For f=sum_j f_j X^j retain the squared metric av_K(N sum_j f_j*bar(f_j) product_u(sigma^u h)^j_u). Evaluation at the actual chain is a contraction at every embedding. At3 it is integral by (2); elsewhere the same degree box and unchanged local module put it in J_D=product_u(sigma^u D)^(-k). Every nonzero evaluated subideal has squared normalized determinant at least T^(-2sk). The coefficient module has squared normalized determinant

    Delta=N*2^(-sk)*3^(-2E_k/N).                        (8)

The ideal and archimedean norm factors are one, and the new local index accounts for the last factor. For T satisfying (1), choose fixed s with log_3(T/sqrt(2)) less than the bracket in (7) divided by s. Then choose fixed k sufficiently large. Equations (7)--(8) give Delta<T^(-2sk). These choices can be specified by finite sums and exact integer/rational-power comparisons; no such numerical search is run in this proof.

The first canonical filtration term has squared normalized determinant at most Delta. If its evaluation were nonzero, quotienting by the saturated kernel would give a rank-one image of scale at least T^(-2sk); semistability and the evaluation contraction bound that scale above by Delta. This contradiction shows that the whole acquired term vanishes on every admissible chain in the trial. Any nonzero vector in the term is a nonzero field polynomial equation.

## 5. Complete readout and original-height cost

Use the same auxiliary prime ell>k with ell congruent3 modulo2d, chosen above the inherited rank-two recovery threshold. The effective least-prime bound gives numerical ell polynomial in d at fixed T. Normalize the equation by a coefficient of least valuation at one place over ell and reduce. The substitution X_u=X^(ell^u) is injective on the box because j_u<ell, and its degree is at most k sum_(u<s)ell^u, polynomial in d for fixed s,k. List all finite-field roots, combine each with the dyadic trial, and use the inherited rank-two linear interpolant to recover or reject the unique field quotient in that residue fiber. Verify both conjugate equations and solve the exact half-field line. No new reader or separate lane selection is introduced.

The original-coordinate line refresh is unchanged. In particular 2225/11664<1/4, so the upper endpoint in (1) remains below 2. The existing B_0=(2b)^n bound, for a denominator-clearing integer b of the original U, therefore still gives covolume at most B_0^d for every true saturated degree-d line. Reject excessive covolumes and choose a short refreshed scalar by exact LLL; recompute all lower data from the original input. This keeps every false and true surviving branch at polynomial original bit height. The third carry adds only 3^O(sk) denominators and a fixed number N of columns.

At most polynomially many fixed-parameter roots and centers occur at each node, and field degree halves, giving O(log n) levels and2^{O_T(log^2(2n))} nodes. Bounded-degree terminal calls retain all prescribed generators and all root-of-unity multiples. Amplify the inherited bounded-error calls over this tree and verify original conditions on every output. All exact ideal, metric, finite-field and HNF work has an absolute polynomial exponent in original beta. The new exponent gain does not license parameters growing with n without repricing N and the reader degree.

## 6. Sources and scope

The [second-carry source](SECOND_FROBENIUS_CARRY_INTERPOLATION.md), SHA256 17d5d96357c3f463c0b4ffdc229a7a59254eba8d4f6ad8f5d7fc34704772d830, gives the first two capacities, exact mean235/5832, determinant normalization and complete inherited phase processor in Sections1--6. The underlying [phase source](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) has SHA256 b0a24b65ab54b026a5d5ca20261a2ed4d3b9107decaac3cf30a6f59f6011b844. The canonical-filtration quantum algorithm, effective Linnik bound and terminal prescribed-generator algorithm remain named imports; they are not newly reproved here.

The explicit third allocation and window lower bound preserve the same coefficient box and original reader. This result makes no new integer-grade or full-SVP claim.
