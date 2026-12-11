# Recovering canonical guarded ideals from a local rational curve

A one-parameter family of local readings recovers the complete first shell of canonical unitary ideals with a growing minimum. On a specified residue class of the parameter, every first word misses even the union of all root-of-unity multiples of the largest proper residue subfield. The written weight is identically one. The transported ideal can also have valuation zero at every prime over the prime used to construct the model. The classes and their minima come from the guarded split-ideal construction. This extends the local search for a transported first word in the Gram-derived curve note. [Guarded ideals and their neighbor minima](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md) · [Gram-derived local curve](A_GRAM_DERIVED_LOCAL_CURVE_ON_GUARDED_SPLIT_IDEALS.md) · [Original-word reader](ONE_BOUNDED_REAL_READING_OF_THE_ORIGINAL_WORD.md)

## Inputs and a finite set of readings

Put $K=\mathbf Q(\zeta)$ with $\zeta=\zeta_{2n}$, $R=O_K$, and let $F=\mathbf Q(\zeta_{2d})$ be a proper standard subfield of dyadic degree $d\ge2$. Use the norm $q_0(x)=\operatorname{Tr}(x\bar x)/n$. The written input is a fractional ideal $I$ in this field chart. Take the guard data of the first reference, with a completely split rational prime $p\ne5$, a prime $Q\mid p$ in $F$, and two disjoint runs of length $W$ in the $e=n/d$ primes $P_j$ above $Q$. The model and its complete first shell are
\[
 I_S=\prod_{j\in S}P_j/\bar P_j,\qquad
 \mathcal W=\bigcup_{0\le j<e}\zeta^j\operatorname{Min}(Q,q_0),\qquad E=\mu(Q,q_0).
\]
The mask contains one specified run and avoids the other. Check $2W\le e$, $W\ge2Ep^{2/d}$ and $p^{4/d}>2E$. The guarded-ideal theorem gives the displayed first shell for every remaining choice of bits. For fixed $d$ larger than four times an effective Linnik exponent, suitable $p\le n^L$ and guards give $2^{e-2W}=2^{\Theta_d(n)}$ distinct ordinary nonprincipal classes and $E\ge(2n+1)^{2/d}$ for all sufficiently large dyadic $n$.

Write $i=\zeta^{n/2}$, $P=(2+i)R$, $\sigma\zeta=\zeta^5$, and take the least $a$ with $5^a>8n$. The local residue degree at $P$ is $n/2$. For an element $y\ne0$ write $\partial y=\sigma y/y$. The promise in the specified chart is
\[
 I=s I_S,\qquad s=u v_t,\qquad v_t=\frac{1+t\zeta}{1+t\zeta^{-1}},\qquad
 u\bar u=1,\quad u\equiv1\pmod{P^a},\quad t\in\mathbf Q\cap\mathbf Z_5 .              \tag{1}
\]
The congruence is in the local ring. Take $n\ge8$. At both places over 5 the image of $\zeta$ has order $2n$ and lies outside $\mathbf F_5$. Thus the displayed linear factors in $v_t$ are units for all allowed $t$. The norm-one identity for $u$ gives a unit at the conjugate place too. Every model has $s\bar s=1$, $I\bar I=R$, determinant scale one and exact first shell $s\mathcal W$. In particular the ideal $I\bar I$ gives the same value for every parameter and mask.

For every $b\in\mathbf Z/5^a$ form the unit
\[
 D(b)=\frac{(1+b\zeta^5)(1+b\zeta^{-1})}{(1+b\zeta^{-5})(1+b\zeta)}\pmod{P^a} .       \tag{2}
\]
The following list of labels on the written input contains the reading of an unrotated shortest word:
\[
                 (2-i)^a\, D(b)\,\partial z\pmod{P^a},
           \qquad z\in\operatorname{Min}(Q,q_0).                                            \tag{3}
\]
Indeed $z$ is a unit at the lower prime over $2+i$, since otherwise division by $2+i$ preserves $Q$ and divides its grade by five. Also $\partial u=1\bmod P^a$ and $\partial v_t=D(t)$. The least positive rational integer $c$ such that $cI\subseteq R$ is prime to 5. Hence the integral packing $Y(x)=cx$ is a local unit coordinate and $\partial Y(x)=\partial x$. For $x=sz$ its original reading is exactly (3) at $b=t\bmod5^a$. One may alternatively substitute every lower local unit for $\partial z$ before the lower shell is available.

Compute the lower shell by exact ordinary CVP on the nonzero classes modulo $3Q$ after finding $E$. Two representatives of a single class cannot both have grade $E$ because their distance would be at least $3\sqrt E$. At most $3^d$ lower words and $5^a3^d$ label trials result. Use the original-word reader at cap $n$ on every label. For every returned word $x$ and lower first $z_0$ form $s'=x/z_0$. Read a proposed mask from the valuations of $I/s'$ above $p$, then verify the guards, $s'\bar s'=1$, and the full fractional ideal equality $I=s'I_{S'}$ by HNF. These tests certify the full shell $s'\mathcal W$ and the neighbor comparisons of the guarded theorem on any passing input. On (1) at least one trial has $s'=s$. The reader, lower solves, word lists and rejected trials together cost bounded-error expected quantum $2^{O_d(\log^2(2n))}\operatorname{poly}(\beta)$ at fixed $d$, with amplification over the full bank. The length $\beta$ includes the original fractional-ideal presentation. The same accounting permits a polynomial library of guard data, for example a deterministic scan of all $p\le n^L$, their primitive roots, and the two run starts at fixed $d,L$. The chart promise concerns the written embeddings and residue maps.

## Separation from the unadjusted lower-field readings

Suppose $t=2\bmod5$ and $n\ge64$. In the residue field $k=\mathbf F_{5^{n/2}}$ the involution $\tau=\sigma^{n/4}$ takes $\zeta$ to $-\zeta$ and fixes its maximal proper subfield $k_0$. A root-of-unity multiple of $k_0^\times$ has $\tau$-quotient in $\{1,-1\}$. Each unadjusted reading allows every such lower unit and every $2n$-th root rotation. All lower factors $\partial z$ and the fixed factor $(2-i)^a$ belong to $k_0^\times$. Rotating an original word by $\zeta^j$ contributes just $\zeta^{4j}$ to its reading.

Modulo $P$, $D(2)=v_2^4$ because $\sigma$ induces the fifth-power Frobenius. Write
\[
 R_2(Z)=\frac{(1-2Z)(Z+2)}{(Z-2)(1+2Z)}=\frac{N(Z)}{L(Z)} .
\]
Then $\tau v_2/v_2=R_2(\zeta)$. If $D(2)$ were a root times a lower unit, we would have $R_2(\zeta)^8=1$. Over $\mathbf F_5$ the numerator $N^8-L^8$ is
\[
               -Z^{15}+2Z^{11}-2Z^5+Z .
\]
It is nonzero of degree less than the residue degree $n/2$, and all denominator factors are units. This contradiction excludes **every first rotation** from the raw bank already modulo 5 and hence at any of the specified precisions. The comparison includes every proper subfield of $k$. The curve test only needs the unrotated words for (3), after which the original ideal identity certifies all ties.

The correction also has $5^{a-1}$ different values on this single parameter class. Its logarithmic derivative at $b=2\bmod5$ is $(\sigma-1)\big((\zeta^2-1)/((1+2\zeta)(\zeta+2))\big)$. The inner element is outside $\mathbf F_5$ because a quadratic polynomial identity with any scalar multiple of the denominator fails in the constant or the leading coefficient. Its Frobenius difference is nonzero. Thus $D'(2)$ is a unit. For distinct $b,b'\equiv2\bmod5$ the divided difference of (2) reduces to this unit, so the value and parameter differences have identical 5-adic valuation. This counts correction values before multiplying by the optional lower units. It makes no uniqueness assertion for the combined labels.

On the separate disc $t\equiv1\bmod5$, the $5^{a-1}$ parameter residues give **distinct cosets even after allowing every root and every unit of the largest proper unramified subfield** modulo $P^a$. Put $w=t^{-1}-t$, $A=\zeta^2-1$, and $R(w)=(w\zeta-A)/(w\zeta+A)=\tau v_t/v_t$. The quotient $\tau D(t)/D(t)$ equals $\partial R(w)$. At $w=0$ the latter is 1 and its logarithmic derivative is $(\sigma-1)(-2\zeta/(\zeta^2-1))$, a unit. Indeed the inner rational function cannot equal a scalar in $\mathbf F_5$ at a residue of degree greater than two. The map $t\mapsto w$ has unit derivative $-2$ at 1. Both maps preserve the valuation of differences on their indicated residue discs. If two correction values differ by a root times a lower unit, their $\tau$-quotients differ by a sign. Both quotients are 1 modulo 5, forcing the positive sign and hence identical parameter residues modulo $5^a$. The value at $t=1$ belongs to the raw bank since $v_1=\zeta$. All other residues on this disc therefore miss it. For any fixed mask, this proves a fixed menu of translates of the raw bank needs at least $5^{a-1}$ translates to cover these presentations. The forward search (3) pays for that parameter directly.

For a finite local calculation take $n=64$, $t=2$ and $P=(2+i)R$. Then $k=\mathbf F_5[Z]/(Z^{32}-3)$, since $Z^{32}=i=-2$ and $Z$ has residue degree 32. In increasing powers of $Z$, the first eight coefficients of $D(2)$ are $(3,0,2,4,2,2,3,3)$ and those of $(\tau D(2)/D(2))^2$ are $(0,3,2,2,4,2,2,1)$. The latter differs from one. At the actual reading precision $a=4$, the same local computation uses $(\mathbf Z/625)[Z]/(Z^{32}-443)$, where $443^2=-1\bmod625$ and $443=-2\bmod5$. Across the 125 values $t=1\bmod5$, direct substitution gives 125 distinct $\tau D(t)/D(t)$, exactly one of which is a sign. Across the 125 values $t=2\bmod5$ none is a sign. An example with a certified global minimum uses $n=4096$, $d=16$, $p=65537$, $Q=(2-\zeta^{256})$, $W=41$. Here $a=7$, $E=5$, and each of the $2^{174}$ masks has 8192 first words. For every transport (1) with $t\equiv2\bmod5$, (3) recovers this shell while the unadjusted lower-field bank misses it. [Lower shell and guards for the finite example](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md#a-degree-4096-example)

## Erasing the model valuations in the written ideal

One can enforce $I_{\mathfrak p}=R_{\mathfrak p}$ at **every** $\mathfrak p\mid p$ in (1). For each such prime set $k_{\mathfrak p}=-v_{\mathfrak p}(v_tI_S)$; then $k_{\bar{\mathfrak p}}=-k_{\mathfrak p}$. Choose $b_0\in R$ by CRT with $b_0\equiv1\bmod5^aR$, and prescribe at each $\mathfrak p\mid p$ its exact valuation $j=\max(k_{\mathfrak p},0)$ by $b_0\equiv p^j\bmod\mathfrak p^{j+1}$. Complete splitting makes these valuations exact. Set $u=b_0/\bar b_0$. The two opposite valuations give $v_{\mathfrak p}(u)=k_{\mathfrak p}$, the required local congruence at 5 holds, and arbitrary extra prime factors of $b_0$ preserve unitarity. HNF CRT and valuation calculations have polynomial bit cost in the degree and the written generation data including $t$. For instance the valuation of an integral numerator or denominator factor is bounded by the logarithm of its norm, so the binary height of the CRT modulus is polynomial in those data. The algorithm on the resulting input uses neither $t$ nor $b_0$.

This construction changes the presented ideals by principal norm-one multipliers, preserving the original ordinary classes. The separation is for the unadjusted first-difference bank in the specified chart. Other methods using the full input may recognize these same models; unrestricted coverage of canonical unitary classes remains open.
