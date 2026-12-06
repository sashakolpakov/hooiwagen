# Pure parity on a Walsh simplex pivot fiber

For every integer \(r\ge2\), a full-rank integer lattice of dimension \(D=2^{r+1}-1\) has a fixed key under the two-pivot minimum-shell protocol at which fewer than \(2r-1\) original digit-bit pins always give an even count. Exactly \(2r-1\) pins can isolate a word. This concerns parity observations inside that one key, in the physical encoding and order specified below. The [shared-residue preparation](SINGLE_RESIDUE_STATE.md) also admits other observations, including small unsigned counts and extra checksums.

## The lattice and its minimum

Put \(N=2^r\). Index \(N\) vectors by \(s\in\mathbb F_2^r\), and index their \(N-1\) coordinates by nonzero \(i\in\mathbb F_2^r\). Set \(v_s(i)=(-1)^{s\cdot i}\). Character orthogonality gives the Gram matrix \(N I-\mathbf1\mathbf1^{\mathsf T}\). Let \(K\subset\mathbb Z^{N-1}\) have basis \(v_s-v_0\) for \(s\ne0\). The Gram formula proves independence by applying it to a coefficient vector of sum zero. Use physical coordinates \((a,k,b)\), lattice and energy

\[
 \Lambda=\{(a,k,b): k\in\mathbb Z,\ a,b\in kv_0+K\},\qquad
 q(a,k,b)=\|a\|^2+2k^2+\|b\|^2.
\]

An integral basis consists of the two independent copies of the basis of \(K\) and \((v_0,1,v_0)\). In particular the diagonal metric and finite quotient \(\mathbb Z^D/\Lambda\) are explicit inputs.

In \(kv_0+K\) write \(a=\sum_s c_s v_s\) with integer \(c_s\) of sum \(k\). Its squared norm is \(N\sum_s c_s^2-k^2\). Moving one unit between two coefficients differing by at least two strictly improves the square sum. Thus for \(j=k\bmod N\) in \([0,N-1]\), the least squared norm is \(j(N-j)\). At \(k=1\) its only minimizers are the \(N\) vectors \(v_s\). At \(k=0\) the shortest nonzero differences have squared norm \(2N\), since a nonzero integral coefficient vector of sum zero has square sum at least two.

Writing \(h=\min(j,N-j)\) gives \(|k|\ge h\). If \(h>0\), the total energy is at least \(2h(N-h)+2h^2=2Nh\). If \(h=0\) and \(k\ne0\), the central coordinate costs at least \(2N^2\). Hence \(\mu=2N\), attained, among others, by every \((v_s,1,v_u)\).

## Exact two-pivot key

Order all \(a\) coordinates first, then \(k\), then all \(b\) coordinates with \(i=e_1\) first. Set \(B=\mu\), \(\theta=2DB/(4D+1)\), and \(t=B/(4D+1)\). The key records the first coordinate where cumulative cost reaches \(\theta\), its signed value and the quotient class of the padded prefix. It also records the first later coordinate costing more than \(t\) and its signed value when present.

Here \(N-1<\theta<N\) and \(0<t<1\). For \((v_s,1,v_u)\), the entire left block costs \(N-1\), the central digit brings the cost to \(N+1\), and each right digit costs one. Therefore the pivots are \(k\) and \(b(e_1)\). All prefixes have the same quotient class since \((v_s-v_0,0,0)\in\Lambda\). Fix the pivot values to \(+1,+1\). The precise fiber consists of

\[
      (v_s,1,v_u),\qquad s,u\in\mathbb F_2^r,\quad u\cdot e_1=0.
\]

Indeed \(k=1\) forces each side to cost at least \(N-1\) and the cap forces equality. Its side grades are fixed as well. This fiber has \(2^{2r-1}\) distinct shortest words.

## What the parity queries see

Use any fixed per-coordinate integer encoding, including two’s complement. On a coordinate taking only \(\pm1\), each encoded bit is constant, the sign bit, or its complement. Each pin therefore imposes at most one affine equation on the \(2r-1\) binary parameters. With fewer pins, the satisfying set is either empty or a positive-dimensional binary affine space. Every such parity query returns zero. The same holds for any Boolean function of the selected bits, by partitioning into assignments. In the usual signed encoding, pinning the signs of \(a(e_j)\) for all \(j\) and \(b(e_j)\) for \(2\le j\le r\) fixes all parameters and realizes the bound. For example \(r=3\) gives 32 shortest words at the specified key in dimension 15. Four pins always yield even counts, while five independent sign pins select one word.

The number of required pins equals the base-two logarithm of the fiber size, attaining the general [minority-pin bound](MODULAR_FROBENIUS_FIBERS.md) for finding an isolated word. This calculation applies to a fixed bucket of a general integral lattice. It places no restriction on algorithms using its basis, other keys, different coordinate systems, or additional mixed windows.
