# Eliminating a whole matching of cyclotomic track discrepancies

Alexander Kolpakov

Let \(Q>1\), let \(c=(c_j)_{j<n}\) have at least one unit coordinate modulo \(Q\), and suppose the two matched integer numerator tracks have taps \(Ac,Bc\), where \(\gcd(A,B)=1\). Other coordinates \(z\) have arbitrary taps on the same nonzero scalar label \(t\bmod Q\). Native marked examples have \(c_j=c_0\xi^j\). A physical word consists of integral lifts \(x,y,z\) of the readings. Squared lengths below are in numerator units unless divided by \(Q^2\). Write \(d_h(s)=\min_{k\in\mathbb Z}|s-hk|\).

## Exact marginal and projected search

Pick \(uA+vB=1\), and set \(J=u^2+v^2,\ C=Bu-Av\). The change on each matched pair and its inverse are
\[
 s=ux+vy,\qquad d=(Bx-Ay)/Q,\qquad
 x=As+vQd,\qquad y=Bs-uQd .
\]
Then \(s\equiv tc_j\bmod Q\) and, for each such \(s\), **every** \(d\in\mathbb Z\) is admissible. The inverse gives the two original residues. Completing the square gives the exact minimum over all discrepancies simultaneously,
\[
 \mathcal E(s,z)=\|z\|^2+\frac1J\sum_j
       \big(s_j^2+d_{JQ}(C s_j)^2\big).                         \tag{1}
\]
The minimizing \(d_j\) is a nearest integer to \(Cs_j/(JQ)\). In normalized coordinates \(X=x/Q,\ Y=y/Q,\ S=uX+vY\), the discrepancy is \(BX-AY\in\mathbb Z\), and \(X=AS+vd,\ Y=BS-ud\). The pair's normalized marginal is \(S^2/J+J\,d_1(CS/J)^2\). The smallest \(J\) among these Bézout choices follows by rounding on \((u,v)+\mathbb Z(B,-A)\). On a disjoint matching these calculations also apply with different primitive slopes and \(J\)'s at different pairs, provided the kept taps still determine the common label.

One may instead use the parallel coordinate \(s'=Ax+By\). Put \(H=A^2+B^2>1\) and \(k=(s'-Hc_jt)/Q\in\mathbb Z\). Writing the original period shifts as \(a,b\), one has \(k=Aa+Bb\) and \(d=Ba-Ab\). Hence \(d\equiv B A^{-1}k\bmod H\), and all integers in that one class occur. The minimum is \((s'^2+Q^2 d_H(B A^{-1}k)^2)/H\). This uses a small correction modulus when \(H\) is small, even if \(Q,H\) share a factor. If only \(s'\) is kept, its first unit-input site leaves at most \(\gcd(H,Q)\) possible original labels. An untouched unit site determines the label directly.

Through a supplied cap \(B_0\), enumerate the ordinary projected lattice points satisfying
\[
       F(s,z)=\|s\|^2/J+\|z\|^2\le B_0,\qquad
       (s,z)\equiv t(c,a_{\rm other})\pmod Q .
\]
Price (1) and retain a cheapest nonzero label. Any actual nonzero incumbent supplies a cap for the unrestricted minimum. The projected dimension is \(D-n\), where \(D\) counts the original coordinates. A basis consists of the scaled tap row with first coordinate \(1\), and \(Qe_i\) in the other positions, after putting a unit \(c_j\) first. Multiplying the lower cost by \(J\) gives the integral embedding \((s,uz,vz)\). Exact LLL and rational Gram–Schmidt ball enumeration use polynomial binary work per visited partial coefficient assignment, including failures. The rational Gram determinants bound the bit lengths of the queue ranges by a polynomial in the input and \(\log(1+B_0)\). At composite \(Q\), a proposed primitive relation obtained by canceling a nonunit must first be checked at \(Q\).

## Pricing a terminal affine line

On a terminal line write \((s,z)=(s_0,z_0)+l(\sigma,\upsilon)\), \(l\in\mathbb Z\). Then \(F=a(l-l_*)^2+c_*\) with rational \(a>0,l_*,c_*\). The correction has velocities \(\Delta_j=C\sigma_j\bmod JQ\). On the budget interval \([L,U]\) from Gram–Schmidt one can use the cheapest of three computations.

* Directly price its \(U-L+1\) integers.
* For each of the \(P_0=\operatorname{lcm}_j JQ/\gcd(C\sigma_j,JQ)\) residues, minimize the ordinary parabola on its arithmetic progression.
* Center the velocities modulo \(JQ\). The half-period crossings split the interval into at most \(1+n+(U-L)\sum_j|\operatorname{cent}_{JQ}(\Delta_j)|/(JQ)\) quadratic segments. Round the vertex of each quadratic to the integer interval. Exact endpoints are rational and both adjoining formulas agree on ties.

The nonzero-label test on each progression excludes all its points, none, or a single congruence class. In the last case the neighbors of the clipped vertex suffice. A projected lattice direction of label zero has \(Q\mid\sigma_j\) for every \(j\), hence \(P_0\mid J\). Consecutive slopes allow \(J=2\), independent of their height. The full cost is polynomial binary work times the number of visited upper prefixes plus the sum of the smallest of the three bounds at their occupied terminal lines. The replay implements all three choices.

For an unrestricted terminal minimization one may also include the period \(q\mid Q\) of the forbidden congruence, when it exists, and set \(P=\operatorname{lcm}(P_0,q)\), taking \(q=1\) in the absence of a forbidden congruence. Discard the line if all its labels are zero. For each residue, minimizing the unwrapped parabola over all lifts gives exactly \(c_*+a\,d_P(l-l_*)^2\). Express every correction at modulus \(P\) by multiplying its tap and offset by \(P/(JQ)\) and weight by \((JQ/P)^2\). The new taps are integral. If \(l=l_0\bmod q\) is forbidden, translate by \(l_0\) and require the divisor chain to contain \(q\). Compute the ordinary messages down to \(q\), discard residue zero there, and propagate the zero exception below \(q\). Unit gauges preserve this translated exclusion. The chain search can retain only nodes comparable with \(q\), insert \(q\), and forbid edges strictly crossing it. The tap-one term has full period \(P\). This gives polynomial binary cost in the input and the measured constrained-chain charge, including failed charge trials. If the minimum passes the budget, its minimizing lift lies inside the original Gram–Schmidt interval. [Cyclic divisor envelopes](CYCLIC_DIVISOR_ENVELOPES.md)
## A rank-preserving parity test for odd modulus

Take the orthogonal sum and difference of any two tracks, with centered numerator readings \(S=[x-y]_Q,\ V=[x+y]_Q\). Their admissible lifts are exactly the pairs of equal parity. When the centered readings have equal parity the pair price is \((S^2+V^2)/2\). Otherwise the exact additional cost is
\[
                \frac{Q}{2}\bigl(Q-2\max(|S|,|V|)\bigr).
\]
Changing one lift by one period is necessary and sufficient, and its cheapest choice changes the larger absolute reading toward the opposite face. These tests act independently at every site. For taps \(4c,3c\) the new taps are \(c,7c\), the same doubled-modulus harmonic as (1) for \(u=1,v=-1\).

Let \(\mu_H\) be the cheapest nonzero label with just the centered quadratic prices and the other tracks. Then \(\mu_H\le\mu\le4\mu_H\). For the upper bound double a minimizing coarse word and reconstruct \(x=V+S,\ y=V-S\), doubling the other tracks too. Its label \(2t\) is nonzero at odd \(Q\). Thus a complete coarse list through \(4\mu_H\), or one stopped at an actual incumbent, prices all winning candidates with the site tests. For example, if the ordinary coarse lattice has a supplied width-\(w\) trellis with fixed-dimensional site letters and its squared ordinary minimum is \(\mu_H\), the existing near-minimum path algorithm needs \((D2^w)^{O(1)}\operatorname{poly}(\text{bits})\) work here. The ordinary-minimum condition matters when the coarse lattice has short label-zero vectors. A parity mismatch costs an actual transformed coordinate of absolute value at least \(Q/2\). Thus through physical cap \(B_0\) at most \(\lfloor8B_0/Q^2\rfloor\) sites can have mismatching centered parities. This bounds the defects of feasible words; identifying them among the coarse labels still costs the joint search. [Near-minimum trellis listing](DYADIC_TOWER_COARSE_TRELLIS_LIST.md)

## Why the projected ellipsoid can still be large

Use the three-track construction \(p\in[2^{n^3},2^{n^3+1}]\), \(M=\lfloor p^{2/(5n)}\rfloor\), \(A=M,\ B=M+1\), taps \(1,A/B,h\). Use **normalized** physical lengths here. On the allowed slopes \(h\), all \(n\) equations \(A X_j=B Y_j\) fail for every nonzero word through \(R_3=\sqrt{3n}\,p^{-1/(3n)}<1/2\), and some nonzero word lies through \(R_3\). Put \(H=A^2+B^2\). Each failed \(A X_j-BY_j\) is a nonzero integer, so Cauchy–Schwarz gives \(\mu\ge n/H\). [Full construction](PRIME_PIVOT_PREFIX_DENSITY.md)

The section retaining all \(n\) edges of the matching-only forest is \((Bz,Az,w)\), with \((z,w)\) on the two-track progression of taps \(B^{-1},h\). Its label-zero subgroup is the copy of \(\mathbb Z^{2n}\) in these parameters. Hence its covolume is \(H^{n/2}/p\), and Minkowski gives a nonzero length at most \(\sqrt{2n}\,H^{1/4}p^{-1/(2n)}<1/2\). All zero-label nonzero words have length at least one. Every section obtained by deleting some edges contains this section, so its shortest eligible representatives are already centered. Returning and repricing a shortest eligible representative can attain the true minimum only after all \(n\) matches are deleted. Additional cross edges would change the premise.

For (1) use \(s=X-Y,\ J=2\), so the projected taps are \(B^{-1},h\). In the metric \(\|s\|^2/2+\|w\|^2\), the projected covolume is \(2^{-n/2}/p\). A translate of the inscribed \(2n\)-cube in the ball of radius \(\sqrt\mu/2\) contains at least its volume divided by this covolume. Subtract one point. There are at least
\[
         p\,2^{n/2}\bigl(\mu/(2n)\bigr)^n
           \ \ge\ p/(\sqrt 2\,H)^n
           \ =\ p^{1/5}\exp(-O(n))
\]
projected points through the **true** cap. Since \(\sqrt2R_3<1/2\), different points have different labels, with a loss of one for zero. Every other Bézout choice \(uB+vA=1\) gives the same unweighted projected lattice and has \(J\ge2\), so all these points still pass.

In the fixed \(J=2\) metric the projected minimum length is at least \(p^{-1/n}/\sqrt2\), by the prime norm bound on the \(s\)-track and the integer bound on a label-zero difference. A single affine \(k\)-flat contains at most \((1+2\sqrt{6n}\,p^{2/(3n)})^k\) of the points by packing. Even an adaptive covering by flats of dimension at most \(n/4\) therefore needs \(p^{1/30-o(1)}\) flats if it covers the whole admitted ellipsoid. This prices searches screening only by \(F\), including one with a free terminal-line solver. The parity-refined coarse search and a joint feasibility test use additional data.
## Reproducible control

Run the linked Python file from the repository root, with SymPy. For \(n=4,Q=769,\xi=40\) the taps are the three orbits of \(4,3,116\). Independent direct label evaluation checks all costs and ties. “Passing lifts” counts unwrapped projected points after (1), and can include several lifts of one label. [Exact replay](../../experiments/matched_track_quotient.py)

| Numerator cap | Projected points including zero | Distinct nonzero labels | Passing lifts | Occupied terminal lines |
| ---: | ---: | ---: | ---: | ---: |
| 297603 (label 1) | 817 | 408 | 32 | 521 |
| 250694 | 401 | 280 | 8 | 257 |
| 250693 | 401 | 280 | 0 | 257 |

The minimum is \(250694\), at \(\pm179,\pm207,\pm239,\pm332\). All four equations \(3x_j=4y_j\) fail at each winner. For label \(179\) the unwrapped differences are \(179,239,-437,207\), with discrepancies \(1,1,-2,1\). The parity-coarse minimum is \(137651\). At the true cap 32 nonzero labels pass its lower quadratic test, and at the initial cap 176 do. Each of the eight winners has one parity mismatch, of surcharge \(80745/2\). The replay also prices a period-two line on an integer interval of length \(2\cdot10^{100}+1\) at a 202-bit modulus. Earlier sparse-tape and pair-forest algorithms optimize over specified unchanged edges or small supports. [Sparse quotient tapes](SPARSE_ROTATED_QUOTIENT_TAPES.md) · [Pair-forest implementation](../../experiments/cyclic_pair_forest.py)
