# Lift an original native minimum from a modular fourth tensor

Let \(n\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), \(Jx=Xx\), and \(P=(p,X-\omega)\) for an odd native split prime. Use squared coefficient energy. Write \(f\) for an unknown genuine first-shell word of energy \(e\), and let
\[
                         T=\sum_{j=0}^{n-1}(J^j f)^{\otimes4}.
\]
The results below are arithmetic readouts from exact modular data of this one orbit. The data are inputs to the readout. General acquisition of those exact data still needs a transfer or another certified selector.

## Two input-native parity facts

Since \(p\) is odd, \(P\cap2R=2P\). Put \(m=n/2\) and \(\pi=1+X\). If \(f\) modulo 2 is divisible by \(\pi^m\), then \((1+X^m)f=0\bmod2R\). It follows that \((1-X^m)f/2\) is an original native word of energy \(e/2\), since the quarter turn is orthogonal to its argument. This contradicts the minimum. Thus \(t=v_\pi(f)<m\).

The parity support \(S_2=\{i:f_i\text{ odd}\}\) has no nonzero ordinary cyclic period. If shift \(d\) stabilized it, then \(f\equiv J^d f\bmod2R\). Both \((f\pm J^d f)/2\) would be native and nonzero, with average energy \(e/2\). Nonvanishing follows from irreducibility of \(X^n+1\) and the nonzero operator \(1\pm X^d\) for \(0<d<n\). This gives the same contradiction. These two arguments already apply to a tested grade \(e\) with a certified native lower bound strictly greater than \(e/2\).

The ordinary autocorrelation \(f\bar f\bmod2\) is nonzero, since conjugation preserves \(\pi\)-adic order and \(2t<n\). Thus for some lag \(a\), the *signed* correlation \(C_a=\sum_i f_i f_{i+a}\) is odd, using negacyclic subscripts. This holds also at even \(e\). The lag need not be supplied.

## Recover the exact parity from fourth data modulo four

For every pair of lags \(a,d\) with \(d\ne0\), form the integral cubic-image vector
\[
 D_{a,d}=\sum_{i=0}^{n-1}f_i\big(f_i f_{i+a}-f_{i+d}f_{i+d+a}\big)J^{-i}f .
                                                                    \tag{1}
\]
It is an integral linear contraction of the fourth tensor. Its \(r\)-th entry is \(T_{0,0,a,r}-T_{0,d,d+a,r}\), with the negacyclic sign on \(d+a\). All \(D_{a,d}\) belong to the original \(P\).

Fix an odd \(C_a\) just for the proof. The sequence \(v_i=f_i f_{i+a}\) is an ordinary cyclic vector. In \(\mathbb F_2[Y]/(Y^n-1)\), the vector \(v\) is a multiplicative unit because the ring is local at \(Y+1\) and its sum is odd. Therefore the shifts \(v-\operatorname{shift}_d v\) span the zero-sum hyperplane over \(\mathbb F_2\). The restriction of this hyperplane to the proper support \(S_2\) is surjective. On \(S_2\), multiplication by the coefficientwise factors \(f_i\) is the identity modulo two. This shows that the rotation-polynomial factors of \(f\) in (1), after all \(a,d\) are pooled, span precisely the mod-two coordinate monomials indexed by \(-S_2\).

Consequently the minimum \(\pi\)-adic order among the \(D_{a,d}\) equals \(t\). Every image is divisible by \(f\), and at least one has a unit rotation factor, since the factor span contains a monomial. Compute \(t\) using the images modulo two by substituting \(X=Y-1\). The first nonzero coefficient is the corresponding order. Then divide every image by \(\pi^t\) and reduce modulo two. This can be done on centered, nonnegative or any other integer representatives modulo four. The actual image differs by \(4R=\pi^{2n}R\). The representative therefore divides exactly by \(\pi^t\), and the quotient error vanishes modulo two because \(2n-t\ge n\). Multiplication by \(\pi^t\) has an explicit integer matrix and its inverse can be used to perform this exact rational division.

Write \(b=f/\pi^t\), a unit modulo two. The resulting binary subspace is
\[
                     W=b\,\operatorname{span}_{\mathbb F_2}
                                      \{X^{-i}:i\in S_2\}.
\]
Start with \(W'=W\). Try each shift of the original \(W\) and replace \(W'\) by its intersection with that shift whenever the intersection is nonzero and proper. Each current space is \(b\) times a coordinate span on a nonempty set of exponent slots. If two slots survive, a translate of \(S_2\) distinguishes them, because their difference is no period of \(S_2\). That translate gives a nonzero proper intersection. In at most \(n-1\) strict steps the result is a single binary line, with generator \(bX^r\) for some \(r\). Multiply it by \(\pi^t\) modulo two to recover \(J^r f\bmod2R\).

The parity result gives a native affine chart of index \(2^n\) in \(P\), by the saturation identity. For a ternary orbit it also identifies its exact coordinate support. If \(e-\operatorname{wt}(f\bmod2)\) is at most polylogarithmic, then the extra even nonzero sites and larger odd digits can be covered by a polylogarithmic exceptional-support menu, because each such deviation consumes at least four units of the excess energy.

## Direct modulo-eight lift for ternary words

If every nonzero coordinate of \(f\) is odd, then its full support equals \(S_2\). A single division of the bank (1) by \(\pi^t\) gives the full coordinate-support module \(bV_{S_2}\) modulo \(2^k\), from data modulo \(2^{k+1}\). Indeed for an odd sensor sum \(C_a\), the ordinary cyclic profile has invertible circulant matrix modulo \(2^k\). Its differences span the augmentation kernel there. Project onto the proper support and multiply by the nonzero factors \(f_i\), all units. The other sensors supply only vectors in the same module.

Apply the same greedy shifted intersections to the lifted modular modules. One implementation uses HNF of the integral preimages containing \(2^k\mathbb Z^n\). Their intersection can be computed by dual sum: multiply both dual bases by \(2^k\) to make them integral, take the HNF of their sum, and dualize while undoing the scale. On this family of modules the reduction of each intersection is exactly the intersection of its mod-two coordinate supports in the common \(b\) basis. Thus the mod-two rank still certifies the same sequence of strict cuts, ending with a full primitive modular line. Multiply by \(\pi^t\) and read out the physical word as below. In particular a ternary word uses \(k=2\), since normalization of one odd digit to \(+1\) fixes the signed orientation. This gives a complete original word from \(T\bmod8\) even at even grade, with no division by \(e\).

The same contraction argument gives a weaker certificate at precision one. The span of the undivided \(D_{a,d}\bmod2\) contains a rotation of \(f\bmod2\), because the rotation factors span every monomial on \(-S_2\). Any input-priced proper superspan \(V\) of those binary images therefore preserves a minimum in \(P\cap\{x:x\bmod2\in V\}\). This lattice has index \(2^{n-\dim V}\) in \(P\), since \(P\) maps onto \(R/2R\). This version only needs a certified superspan and may retain several orbits.

The exact \(T\bmod4\) also distinguishes native first-shell orbits up to signed rotation. It determines a parity representative. If two minima have the same parity after a rotation, their half-sum and half-difference are native and have average energy \(e/2\). One must vanish, which puts the two minima in the same signed orbit.

## Lift the entire primitive physical line

Let \(k\ge1\) and work modulo \(q=2^k\). Only two \(n\times n\) matrices need this higher precision. Use
\[
 C=\sum_j (J^j f)(J^j f)^{\mathsf T},\qquad M=T_{0,0,:,:}.
\]
If the fourth tensor alone is supplied, its trace contraction is \(eC\). Thus \(C\) modulo \(2^{k+2}\) is determined by that contraction modulo \(2^{k+2+v_2(e)}\). Divide its literal entries by the known power of two in \(e\), then invert the odd factor. Also retain \(M\) modulo \(2^{k+2}\) and the data for \(t\) from (1).

Let \(F\) be the multiplication matrix of \(f\), with columns \(J^j f\), and let \(\Pi\) be the multiplication matrix of \(\pi^t\). Put \(B_f=\Pi^{-1}F\), the multiplication matrix of \(b\). It is integral and invertible modulo \(2^k\) because \(b\) is a unit modulo two. We have
\[
 \begin{split}
 C'&=\Pi^{-1}C\Pi^{-\mathsf T}=B_fB_f^{\mathsf T},\\
 M'&=\Pi^{-1}M\Pi^{-\mathsf T}
     =B_f\,\operatorname{diag}\big((J^j f)_0^2\big)_j B_f^{\mathsf T}.
 \end{split}
\]
The normalized matrices can be computed exactly modulo \(q\) on the supplied representatives. In fact \(2\Pi^{-1}\) is integral since \(t<n\), so two divisions can lose at most two precision bits. For valid data the computed rational products are integral and agree with the true products modulo \(q\).

Form \(A=M'(C')^{-1}\bmod q\). It is conjugate by \(B_f\) to the diagonal matrix of squared coefficients in orbit order. Repeatedly square \(A\), \(k\) times. Every odd integer raised to \(2^k\) is \(1\bmod2^k\); every even integer raised to \(2^k\) is zero. Thus the result is the exact idempotent
\[
                     E=B_f\operatorname{diag}(\mathbf1_{-S_2})B_f^{-1}
                                                           \pmod q.
\]
Its range is the *full precision* coordinate-support module in the unknown \(B_f\) basis. No additional directions supported only at even precision occur.

The conjugates \(J^d E J^{-d}\) are commuting idempotents, because \(B_f\) commutes with \(J\). Their products implement the same intersections as before, now on the full modulus. Track the ranks modulo two to find a nonzero proper intersection at every step until rank one. The resulting idempotent has a column generating its primitive rank-one module. Multiply by \(\Pi\), giving the projective line of \(J^r f\) modulo \(q\). At least one ordinary physical coordinate is odd, so it supplies a unit pivot.

There are two original-word readouts.

- If the numerical height bound is affordable, take \(q>2\lfloor\sqrt e\rfloor\). Try the allowed odd integer values of the pivot and recover every other coordinate by centering its uniquely determined residue. Check original energy and native membership. Ternary words use \(q=4\) and a single pivot value up to sign.
- At arbitrary bit height take \(q>2e\). For each coordinate recover its ratio to the unit pivot by continued fractions. The reduced numerator and odd denominator both have magnitude at most \(\sqrt e\), and two different such ratios cannot have equal residue because their cross-product difference has magnitude below \(q\). If \(a/b\) is the correct reduced ratio and \(r\) its residue, write \(rb-a=k_0q\). Then \(|r/q-k_0/b|<1/(2b^2)\), so \(k_0/b\) is among the ordinary convergents. Test this finite list with the exact bounds and congruence. The ratios determine the original rational line. Intersect it with \(P\) and take its primitive generator. Since the true word has minimum energy, it is that generator up to sign.

All readouts cost polynomial time in the written tensor size and its modular bit precision, except the optional numerical pivot scan in the first version. The sufficient fourth precision is \(k+v_2(e)+2\) bits. If \(C\) is available separately, the higher-precision input is just \(C,M\bmod2^{k+2}\).

## Exact native controls

Run the companion code with Python 3 and SymPy.

~~~text
python3 experiments/cubic_modular_lift.py
~~~

The replay independently audits each original first shell and uses an audited member only to generate the supplied modular tensor. The decoder receives that modular tensor, the fixed grade, and the original lattice. It receives neither the reference member nor its support. The replay checks exact parity from modulus four separately from the full lift.

| Input | Grade | Fourth modulus for full lift | Ramified order | Primitive support ranks | Restored minima |
|---|---:|---:|---:|---|---:|
| \(n=8,p=337,\omega=191\) | 6 | 64 | 1 | \(2\to1\) | 16 |
| \(n=8,p=449,\omega=349\) | 7 | 32 | 0 | \(3\to1\) on each of two orbits | 32 |
| \(n=8,p=881,\omega=767\) | 7 | 32 | 0 | \(7\to6\to5\to4\to3\to2\to1\) | 16 |

The degree-eight \(p=449\) fixture includes the orbit of \(2-X-X^4-X^5\), whose full coordinate support has period four. The parity support has no nonzero period, so the modular idempotent readout still gives a single line. The nonzero ramified order on \(p=337\) checks exact division on arbitrary representatives. These are controls of the arithmetic decoder, with the original-price question for the modular data outside the finite replay.

The same script separately verifies the continued-fraction readout at the larger modulus. In addition, the direct \(T\bmod8\) ternary readout succeeds on \(p=353,\omega=36,e=6\), where \(t=1\) and the rank path is \(6,5,4,3,2,1\), and on \(p=881,\omega=767,e=7\), where \(t=0\) and the path starts at seven.

For a shell known to consist of one signed rotation orbit, its full signed degree-four moment sum equals \(2T\). The modular data are then supplied by the exact marked shell sum modulo one higher power of two. This avoids a high absolute precision requirement on integer shell moments. With several orbits the arithmetic readout requires a priced isolation or some other source of one orbit's own modular tensor.
