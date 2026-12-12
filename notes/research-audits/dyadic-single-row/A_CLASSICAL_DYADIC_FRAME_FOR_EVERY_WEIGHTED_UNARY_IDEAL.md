# A dyadic frame for every weighted unary ideal

Fix a power-of-two degree \(n\ge4\), the marked generator \(\zeta=\zeta_{2n}\), \(R=\mathbb Z[\zeta]\), \(K=\mathbb Q(\zeta)\), \(\pi=1-\zeta\), and \(v(\pi)=1\). Write \(\mathcal O\) for the completed dyadic ring, \(U_j=1+\pi^j\mathcal O\), and \(\mathcal T=\langle\zeta\rangle\). For any written fractional ideal \(I\), totally positive real weight \(\alpha\), and requested digit depth \(J\ge1\), one can compute a generator \(b\) of \(I\mathcal O\) up to \(\mathcal T U_J\) in deterministic classical time polynomial in \(n,J\) and the written input size. It satisfies
\[
 b(aI,\alpha/(a\bar a))=a\,b(I,\alpha)\pmod{\mathcal T U_J}
 \qquad(a\in K^\times).
\]
Congruences here compare quotients of local generators. Consequently every scalar presentation of the same weighted ideal gives the same normalized shortest-word residues up to roots of unity. In a unimodular presentation \(\alpha I\bar I=R\), the frame also obeys \(\alpha b\bar b\in U_J\). The construction reads the global ideal. It extends the canonical-unitary odd-class correction of headless round 313 and its profile and allocation interpretation to arbitrary weights and valuations. [Exact profiles from intrinsic addresses](EXACT_PROFILES_FROM_INTRINSIC_DYADIC_ADDRESSES.md)

## A phase homomorphism on all fractional ideals

Take \(h=h^-(K)\). The odd class orders, norm and extension maps give \(|\ker(\operatorname{Cl}(K)\to\operatorname{Cl}(K^+))|=h\). The class of \(B/\bar B\) lies in this kernel for every \(B\). The explicit relative class-number resultant computes \(h\) in binary with \(O(n\log n)\) bits. A principal ideal \(A\) with \(A\bar A=R\) has a generator \(z\) with \(z\bar z=1\), since every totally positive unit of the real dyadic field is a square. Two such generators differ by an element of \(\mathcal T\). Define
\[
 \Phi_N(B)=[z]^{1/h}\in \mathcal O^\times/(\mathcal T U_N),
 \qquad (z)=(B/\bar B)^h,\quad z\bar z=1 .
\]
The finite unit group is a 2-group, so the odd root exists uniquely. This homomorphism commutes with field automorphisms and with changes of precision. On a principal ideal \((a)\) its value is \([a/\bar a]\). [Class-number resultant and reduced ideal powering](DETERMINISTIC_HALF_FIELD_FACTORS.md#an-explicit-exponent) · [Real signatures and prescribed norms](NAMED_PROFILE_FIELD_REALIZATION.md#field-feasibility-and-construction)

Use binary powering with ideal reduction to track \(B^j=(a_j)D_j\). Store \(D_j\) and the local unit \(a_j/\bar a_j\bmod U_N\). To reduce a product ideal \(A\), use a nonzero trace-metric LLL vector \(c\in A^{-1}\) and replace \(A\) by \(cA\). Multiply the phase of its accumulated multiplier by \(\bar c/c\). The new integral ideal has norm at most \(2^{O(n^2)}\) by the covolume and AM–GM bounds. Reduce the starting ideal the same way. Each intermediate product, reduction multiplier and ideal quotient has polynomial written height. To evaluate the phase of a scalar with nonzero valuation, split off its power of \(\pi\) first. The quotient \(\pi/\bar\pi\) is itself a root of unity. At the last step apply the deterministic prescribed-generator algorithm to \(D_h/\bar D_h\) with requested absolute square one. Multiply its generator by the tracked phase, then invert \(h\) modulo \(2^{N-1}\) for the odd root (use a trivial group directly). The resulting residue represents \(\Phi_N(B)\). This uses \(O(\log h)\) reduced products and one prescribed-generator call on a bounded-height ideal. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## Removing the unit-square ambiguity

Set \(v_I=v(I)\), \(H=\alpha I\bar I\), and \(e=v(H)\), with either sign permitted. At depth \(N=\max(2n+1,J+n)\) form the unit class
\[
       \lambda=\pi^{e-2v_I}\Phi_N(I)/\alpha .
\]
The factor involving \(\alpha\) is the inverse of its normalized unit part. Under \(I'=aI,\ \alpha'=\alpha/(a\bar a)\), the ideal \(H\) is unchanged and \(\lambda'= (a/\pi^{v(a)})^2\lambda\) modulo \(\mathcal T U_N\).

Choose one fixed representative \(t\) of the class of \(\lambda\) modulo \(\mathcal T(\mathcal O^\times)^2\). This is effective with \(O(n)\) digits. Hensel lifting at 1 makes every element of \(U_{2n+1}\) a square. Use the ordered finite unit generators \(1+\pi^i\) at depth \(2n+1\), reduce the exponent vector by HNF modulo relations, roots and squares, and lift its canonical remainder by the same ordered generators. The identity remainder gives \(t=1\). Hence scalar-related inputs choose identical \(t\) at every requested depth. [Explicit finite unit presentation](PROJECTED_DYADIC_CHARACTER_EQUATIONS_FOR_SHORTEST_WORDS.md#exact-cardinality-before-enumeration)

Solve \(g^2=\lambda/t\pmod{\mathcal T U_N}\) for a unit by that presentation at depth \(N\). Every solution gives the same class in \(\mathcal O^\times/(\mathcal T U_J)\). Indeed, for a ratio \(s\) of solutions, \(s^2=\epsilon u\) with \(\epsilon\in\mathcal T\) and \(u\in U_N\). The latter has a local square root, hence \(\epsilon\) does also. Its square roots are in \(\mathcal T\), as adjoining a primitive \(4n\)-th root would double the dyadic field degree. For either such root \(\omega\), the sum of the valuations of \(s-\omega\) and \(s+\omega\) is at least \(N\), and their smaller valuation is at most \(n\). Thus one distance has valuation at least \(J\). Now take \(b=\pi^{v_I}g\). The transformation law for \(\lambda\) proves the stated one for \(b\). A lift of the finite digits gives a field representative when a downstream congruence uses one. The fixed marking defines the ordering and the square-class representatives.

When \(H=R\), the ideal norm of \(I\) down to the real field equals \(\alpha^{-1}O_{K^+}\). Hence \(I^h\) is principal. Its generator can be chosen with \(z\bar z=\alpha^{-h}\) by the real unit-signature result. Let \(u\) be the odd root of the unit part \(z/\pi^{h v_I}\) at the working precision. Then \([u]^2=\lambda\), because \(z^2=(z/\bar z)\alpha^{-h}\). This also gives \(\alpha\pi^{v_I}\bar\pi^{v_I}u\bar u=1\bmod U_N\) by odd-power injectivity. Thus \(t=1\) and the output \(b\) has the claimed relative norm precision. This existence argument incurs no expansion of \(\alpha^h\) or its generator. More generally two inputs with the same ideal \(H\) have the same normalized metric \(\alpha b\bar b\) up to relative precision \(U_J\). Apply the unimodular case to their quotient. Multiplicativity of \(\Phi\) makes the two square classes coincide, giving the same representative \(t\) in their construction.

## A consequence for subfield searches

Write \(\partial_\tau y=\tau y/y\) and \(\gamma\zeta=\zeta^5\). For a dyadic rational integer modulus \(M\), compute the frame at least through \(v(M)\). For any nonzero physical word \(x\) the framed address \([\partial_\gamma(x/b)]\bmod M\) is a unit up to \(\mathcal T\), even if \(v(x)>v_I\). Try a named \(\sigma=\gamma^u\) with fixed field degree \(d=2\gcd(n/2,u)\). If a shortest word's address belongs, up to torsion, to the units fixed by \(\sigma\) in the residue ring, its mixed difference \(\partial_\sigma\partial_\gamma(x/b)\bmod M\) is a root of unity. Trying the \(2n\) roots supplies an original mixed-difference hit. This also covers a squared framed address belonging, up to torsion, to the fixed units **at modulus \(2M\)** when \(M>2\). On applying \(\partial_\sigma\), the square then belongs to \(\mathcal T\) modulo \(2M\), so the preceding closest-root argument puts the unsquared mixed difference in \(\mathcal T\) modulo \(M\). Use depth at least \(2n+1\) in that argument.

At \(M>2^{(2n-1)/2}2n^3\) the two-product LLL reader has deterministic classical cost \(2^{O(d)}\operatorname{poly}(n,\beta,\log M)\) per trial and returns a shortest vector on every such input after taking the least original grade. The smaller numerical choice \(M>2n\) uses the bounded-error canonical filtration reader. Both charge false trials. No enumeration of the full residue field of the bottom subfield is needed. Degrees \(d=O(\log^2 n)\) fit strict quasipolynomial time. A bank of supplied nontrivial predicted residues in the framed chart works by the same test. The property tested is now invariant under every scalar presentation of the written weighted ideal. [Mixed-difference readers and section costs](MODULAR_SECOND_DIFFERENCES_ON_THE_ORIGINAL_UNARY_IDEAL.md)

## Detecting a small perturbation of an integral grading

The ideal $H$ also gives an input-only way to detect when regrading a complete unimodular shell suffices. Write $t_0=(NH)^{1/n}$, and suppose $H$ has a totally positive generator $\rho$ with
\[
                 |\eta\rho/t_0-1|\le 1/(8n)
\]
at every embedding $\eta$. Choose a rational $c$ within $t_0/(16n)$ of $t_0$. Search the coefficient lattice of $H$ about $c$ to radius $t_0/4$, using the complete unary shifted-ball algorithm. Its squared determinant scale is $t_0^2$, and AM–GM gives minimum distance at least $t_0$, so the list has at most one point and includes the claimed generator. Outward rational rounding of the squared cap within $(t_0/4)^2$ and $(t_0/3)^2$ leaves these conclusions intact. Test ideal equality, total positivity and the displayed embedding inequalities exactly. All operations fit the shifted decoder's bounded-error expected quasipolynomial bit budget. [Shifted unary decoding](HN_DECODING_INDEX.md)

For a passing generator set $\alpha_0=\alpha/\rho$. Then $\alpha_0 I\bar I=R$, all grades in $q_{\alpha_0}$ are integers, and $\mu_0\le n$. For every word, $q_\alpha/t_0$ is within relative error $1/(8n)$ of $q_{\alpha_0}$. The strict inequality $(1-1/(8n))(\mu_0+1)>(1+1/(8n))\mu_0$ forces the entire $\alpha$-first shell into the $\alpha_0$-first shell. Any priced full-shell solver on the latter input therefore supplies every tilted winner by exact regrading, including after an arbitrary scalar change of chart. The remaining cost is that of finding the unimodular first shell.

## An exact degree-32 test

Take \(n=32\), \(P=(193,\zeta-94)\), \(I=P/\bar P\), and the canonical coefficient norm. The ideal and its order-17 class are the input of an earlier exact Galois-relation example. [Earlier degree-32 shell](../../SHORT_GALOIS_CLASS_RELATIONS.md#bounded-powers-and-an-order-17-example)

For each \(I^j\), \(0\le j<17\), the attached calculation produces a physical upper-bound witness, then enumerates the full ball to that bound by exact rational triangular reduction. It checks the 64-element rotation orbits. A norm-one generator of \(I^{17}\), verified by ideal equality, calibrates the local phase. Here \(h^-=17\), \(v_I=e=0\) and \(\alpha=1\), so the squared framed address is \((\partial_\gamma x)^2/\partial_\gamma\Phi(I^j)\) up to roots. At modulus 256 the smallest standard cyclotomic subfield containing a residue up to a root is found by taking the gcd of the power-basis support differences with \(n\).

| Powers \(j\) | Minimum | Shortest words per power | Root orbits | Least degree before correction | Least degree after correction |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 64 | 1 | 1 | 1 |
| 1 | 3 | 1,024 | 16 | 16 | 32 |
| 2 through 16 | 3 | 1,024 | 16 | 32 | 32 |

Here “least degree” takes the minimum over all shortest words in that ideal. Thus the standard proper-subfield ansatz for the corrected squared address fails on all sixteen nonprincipal powers, already at a finite depth. Fixed units in a nonreduced residue ring can exceed the image of the integers of the fixed field. The support calculation tests the latter.

The replay also computes the stabilizer of the squared framed address inside the full group of 32 field automorphisms, modulo all 64 root rotations. At \(j=1\) the least orbit size is 16. Now keep the very same ideal and use the weight
\[
       \rho=1+\frac{8(\zeta+\zeta^{-1})}{65537}.
\]
All embeddings differ from one by at most \(16/65537\). The canonical grades are integral and \(4(1-16/65537)>3(1+16/65537)\), so its tilted first shell is obtained by regrading the 1,024 old words. Exact regrading gives grade three for all of them. Since \(\rho\in1+8\mathcal O\) is a square, the square-class representative remains 1. The new squared address is therefore the old one multiplied by \(\partial_\gamma\rho\). Every one of the 16 root orbits now has trivial stabilizer, even after identifying residues modulo 256 that differ by a root of unity. In particular none of these actual minima admits a first recursive split from a proper Galois-fixed subgroup by the squared-address criterion. This covers all three involutions and the full fixed-unit groups in the finite ring. It also holds in every scalar presentation with this frame and at every finer precision by reduction.

The canonical frame supplies input-dependent coordinates for the remaining acquisition problem. Finding an occupied address from an arbitrary Gram matrix still requires a separate argument. [PARI/GP exact census](../../../code/research-audits/dyadic-single-row/check_odd_class_corrected_addresses.gp)
