# Recovering the pure first shell of a random balanced dyadic graph

Alexander Kolpakov

Let \(n\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and \(k\ge2\) a power of two. Put \(U=R^2\) with the ordinary coefficient squared norm and simultaneous signed rotation. For \(H\) uniform in \((R/kR)^\times\) form
\[
 L_H=\{(x,y)\in U:y=Hx\bmod kR\}.
\]
There are absolute \(c,c'>0\) such that, whenever \(k\le cn\) and \(n\) is sufficiently large, with probability at least \(1-\exp(-c'n)\) the entire ball through \(k^2\) consists of zero and the \(4n\) pure signed coefficient axes of length \(k\). Thus the minimum squared grade is \(k^2\) and the squared determinant-normalized minimum is \(k\). The distribution is on the input seam. For an arbitrary fixed graph the axes are verified words of that grade, and a shorter mixed word may exist.

Even if the two tracks and the cube are hidden by an arbitrary marked isometry, truncating an input-derived discriminant search at \(O(\log^2 n)\) binary digits recovers the whole first shell on this ensemble with failure probability \(\exp(-\Omega(\log^2 n))\), apart from a separately amplifiable decoding error. A common rational rescaling of the form is allowed. The time is bounded-error expected quantum \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) for original written length \(\beta\). The integer incidence estimate and the hidden-cube search serve different purposes.

## Counting primitive words at each rational dyadic layer

If \(x\) is divisible by \(2^j\), \(j\le\log_2 k\), so is \(y\); the converse follows because \(H\) is a unit. Pairs with both arms in \(kR\) give only zero and the pure axes at the stated cap. Otherwise divide by the largest common rational power of two, writing the new modulus as \(K\ge2\). The reduced integer pair has squared cost at most \(K^2\), obeys the same graph condition modulo \(K\), and the two arms each survive modulo two. Reduction of a uniform unit is uniform in \((R/KR)^\times\).

Write \(\pi=1-X\), with \(v_\pi(2)=n\). A reduced first arm has \(v_\pi(x)<n\). The image of multiplication by \(x\) on \(R/KR\) has size \(K^n/2^{v_\pi(x)}\). Conditioning an arbitrary residue multiplier to be a unit costs a factor two. Thus a fixed pair has probability at most \(2(2/K)^n\) of lying in the graph. This holds on all \(K\)-digits, independently of the support or direction of the pair. [Exact image index at a dyadic multiplier](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md)

Packing coefficientwise unit cubes around the integer pairs in the \(2n\)-ball of radius \(K\) bounds their number by
\[
 \bigl[\sqrt{\pi e}\,(K/\sqrt n+1/\sqrt2)\bigr]^{2n}.
\]
Consequently their total incidence at one layer is at most
\[
 2\left[2\pi e\left(K/n+\sqrt{2/n}+1/(2K)\right)\right]^n .
\]
For example \(128\le K\le n/128\) gives an exponentially small upper bound for all sufficiently large \(n\).

For \(2\le K<128\), reduce the first arm modulo two. Let its Hamming weight be \(w\le K^2\) and let the binary span of its cyclic translates have dimension \(d\). A basis of \(d\) translates has union of supports equal to all \(n\) positions, since that union contains the supports of every translate. Hence \(d\ge n/w\). Uniform binary multiplication attains any prescribed output with probability at most \(2^{-d}\), or twice this after conditioning on a unit. At these bounded reduced caps the number of pairs is at most \((4n+1)^{K^2}\) by the integer \(\ell_1\) bound. The probability of a surviving pair is therefore exponentially small here as well, uniformly over the finitely many small \(K\). Sum over at most \(O(\log n)\) layers. Finally \(L_H\) has index \(k^n\) in the unit-covolume cube, giving squared determinant scale \(k\) in ordinary rank \(2n\).

## Finding the axes from the original marked Gram

First consider the unscaled model. The determinant of the ordinary Gram gives \(k=(\det G)^{1/(2n)}\). Compute the physical dual and the sum
\[
                         C=L_H+kL_H^\# .
\]
They use rational linear algebra and integer normal form in the input basis. In the hidden cube \(kL_H^\#\) has residues \((-\bar H z,z)\bmod kR\). The sum \(C\) contains \(kU\); its index in \(U\) is the order of the cokernel of the two columns \((1,H)^t,(-\bar H,1)^t\) over \(R/kR\), namely
\[
 [U:C]=|R/(k,1+H\bar H)|=2^s,\qquad
 s=\min\{n\log_2 k,v_\pi(1+H\bar H)\}.
\]
Here any integral lift of \(H\) gives the same truncated valuation. The discriminant group of \(C\) has order \(2^{2s}\). If the input gave an unknown common rational scale, first divide its Gram by the rational content of its entries. The native content divides \(k^2\), by a pure axis norm, and it equals one whenever \(1+H\bar H\ne0\bmod 2R\): some pairing of the graph lift \((1,H)\) with a rotation is then odd. This suffices on the small-discriminant event \(s<n\). With possibly unpromised data, check all integer, determinant and scale conditions and stop the search on failure.

The necessary tail estimate uses only the binary reduction. In \(\mathbb F_2[\pi]/\pi^n\), conjugation sends \(\pi\) to \(\pi/(1+\pi)\). For every odd \(j\ge3\), the product of \(1+\pi^j\) with its conjugate has first nonconstant coefficient at \(j+1\), whenever that position is below the truncation. Indeed \(\pi^j+\bar\pi^j\) starts at \(j+1\) and the product \(\pi^j\bar\pi^j\) starts strictly later. Products using different such \(j\)'s are distinct modulo \(\pi^h\) by their leading positions. The norm image of the binary unit group thus has at least \(2^{\max(0,\lfloor(h-3)/2\rfloor)}\) elements at any \(h\le n\). The norm of a uniform unit is uniform on its image, giving
\[
 \Pr(s\ge h)\le 2^{-\max(0,\lfloor(h-3)/2\rfloor)} .
\]
The same bound controls failure of the native content normalization. Taking \(h=\lceil C_1\log^2(2n)\rceil<n\) gives the announced truncation probability.

For each small measured integral discriminant, enumerate the \(J\)-stable unimodular overlattices between \(C\) and \(C^\#\). The actual cube occurs in this interval. A marked subgroup of the finite dyadic discriminant group is generated as an \(R\)-module by at most two elements: its preimage is a rank-two projective lattice and is free of rank two at the unique dyadic prime. Its local generators reduce to generators of the finite quotient, since localization does not change a finite \(\pi\)-primary module. Enumerating ordered pairs of discriminant-group elements, closing under the written mark and checking index, integrality and unimodularity by normal forms therefore costs \(2^{O(s)}\operatorname{poly}(\beta)\). It also suffices to discard an input whose measured order exceeds the cutoff before enumerating anything.

On each candidate use the integral closed unit-ball decoder and collect the vectors \(ku\in L_H\) with \(u\) of squared norm one, checking their grades in the original lattice and deduplicating. The true cube supplies all \(4n\) axes. Once the pure-shell counting event holds, every nonzero word accepted from any other candidate is also one of those axes. Amplify the bounded-error list calls over the measured number of attempts to the desired failure probability. The procedure may return inconclusive or miss the true minimum on the indicated exceptional inputs. Its original arithmetic checks alone certify the grades of returned vectors; the random-input theorem certifies their typical optimality. If the physical tracks are already visible, enumeration of the \(4n\) axes is classical and direct. [Integral unit-ball decoder contract](../global-unconditional-audit-2026-12-06/ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md)

