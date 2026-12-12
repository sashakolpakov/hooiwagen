# Synchronize Gaussian label outputs without a distinct catalogue

Consider the native coefficient lattice at a written prime \(p\) and its chosen primitive \(2n\)-th root \(\omega\). Use the fixed nonzero antipodal pivot and the two light-side energy caps. For one pivot and one grade trial, the two shifted half-label languages must have a common word. There is an exact backend for ambiguous output graphs if their output bits share an order. A direct input supplier uses binary weight spans. The supplier has a typical-width obstruction on dense native inputs.

## Use the actual emitted labels

Let \(n=2m\), \(i_p=\omega^m\), and compute a norm-\(p\) Gaussian generator \(\pi=a+bi\) of \((p,i-i_p)\). Fix any nonzero gauge \(\lambda\bmod p\). Represent a label \(r\) by the two centered integer coordinates
\[
        w(r)=\bigl(\operatorname{ctr}_p(a\lambda r),
                    \operatorname{ctr}_p(-b\lambda r)\bigr).
\]
They define an injective representation. A quarter turn of the residue quarter-turns the pair of integers. Adding a fixed scalar label adds the two corresponding coordinate shifts, with each coordinate reduced modulo \(p\). Offset the centered form by \((p-1)/2\) on each axis for an ordinary unsigned-binary output.

Suppose the two half graphs emit the two Gaussian coordinate bits synchronously, least significant bits first. The first graph represents the shifted left language and the second is rotated and shifted to its required right image. A fixed Gaussian coordinate permutation is a bit permutation at each layer. Addition or subtraction of a fixed shift, including the bounded number of possible modular wraps in each already reduced coordinate, uses ordinary binary carries. Enforce the output interval for each axis. A least-significant-first comparison to its fixed endpoint uses three states, since the current higher bit supersedes every earlier unequal comparison.

Take the product of the two output graphs, admitting a pair of edges only if both emitted bits agree. One accepted path gives actual physical half witnesses by backpointers, even if many paths emit the same label. This gives an exact existence and word readout without constructing the projected language or computing its distinct cardinality. If each physical half has a unique graph path, ordinary suffix counts in the product give the actual number of physical pairs and a uniform preparation in the fixed pivot chart. The cost is polynomial in the written graph sizes, the native bit length, any stated shift guards and the number of pivot or grade trials. A graph with many derivations still supplies correctness of existence. Its path count needs a multiplicity correction if it is used to prepare physical words uniformly.

## Compute a sufficient width directly from the coefficients

For each physical half site, form its actual pair of centered Gaussian weight readings \(w(\omega^j)=(u_j,v_j)\). Write each integer in signed binary magnitude. Let \(I_j\) be the smallest integer bit interval containing all nonzero bits of both \(u_j,v_j\), and let
\[
                         t=\max_k |\{j:k\in I_j\}|.
\]
The second half's coefficients differ by the same quarter turn, so the two components' combined bit span is unchanged. A change in the pivot adds constants and leaves every \(I_j\) unchanged.

At the first bit of \(I_j\), choose the actual physical digit in \([-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\). Charge its square to the correct energy budget at that point. Retain the choice through the last bit in \(I_j\), then forget it in the state while retaining the choice on its graph edge. Each binary row now sums at most \(n\) signed digit contributions to each Gaussian axis, plus one constant digit and the incoming integer carry. Emit the low bit and divide the rest by two. The two carries remain bounded by \(O(n\sqrt B+1)\). Fixed physical pins, exact numerical grades and additive flags can remain in the state.

For canonical reduction, guess a wrap \(k_x,k_y\) of magnitude \(O(n\sqrt B+1)\) at the start. This suffices because the raw coordinates are sums of bounded physical coefficients times centered labels. Include the constant coordinate shift minus \(k_ap\) on each axis. Stop after enough leading zero positions to cover these written constants and require the final carry to vanish. Enforce the half-open canonical coordinate intervals. Every physical record has one proper wrap and one carry path. All failed guesses are charged. The state and work bound is
\[
             (2\lfloor\sqrt B\rfloor+1)^{O(t)}
                      \operatorname{poly}(n,B,\log p)
\]
for the product graph and all numerical pivot and grade menus. The construction works for an input half consisting of the ordinary physical digit and energy constraints. An additional physical grammar must also be priced in this bit order.

One can enter the product lazily. Subtract the two coordinate equations as each matched bit is emitted, store a pair of difference carries, and enumerate the required wraps for the differences. The exact difference equations telescope to original native membership. This avoids constructing either separate half graph if many candidate states die in the product. Binary width is a sufficient work bound, and a capped measured search may do better.

## Typical width even for one exact magnitude profile

Assume \(2^{n/4}\le p<2^{n/4+1}\) in the hard split interval. For all but \(2^{n/8+o(n)}\) such primes, every gauge has at most one site in the written contiguous half whose interval \(I_j\) has length at most \(n/32\). To see this, suppose two sites \(\ell<j\) have that short a span. Their Gaussian weights can be written \(2^{h_\ell}U_\ell\) and \(2^{h_j}U_j\), with \(h_\ell,h_j=O(n)\) and each of the four ordinary coefficients of \(U_\ell,U_j\) of magnitude less than \(2^{n/32}\). Evaluation of the integral Gaussian coordinates of \(w(r)\) at \(i=i_p\) gives \((a-bi_p)\lambda r\), and the common multiplier is a unit. Thus \(p\) divides the cyclotomic norm of
\[
  2^{h_\ell}(u_\ell+v_\ell X^m)X^{j-\ell}
        -2^{h_j}(u_j+v_jX^m).
\]
The two pairs of possible positions are disjoint because \(0<j-\ell<m\). At least one integral coefficient in each Gaussian weight is nonzero, and all powers are below \(n\). Hence this polynomial is nonzero in the field. There are \(\operatorname{poly}(n)2^{n/8+O(1)}\) possible written relations, independent of the prime, root, and gauge. Their log norms are \(O(n^2)\) by the coefficient bound. Each supports only \(O(n)\) hard prime divisors. The claimed exceptional bound follows.

In particular the computed simultaneous width is linear outside an exponentially small fraction of hard primes. More is true of the literal separate bit graph. Fix any affordable magnitude profile with \(s\) nonzero sites in that half. The sum of their span lengths, over the \(O(n)\) bit positions, is \(\Omega(sn)\). Therefore some layer has \(\Omega(s)\) prescribed nonzero digits live simultaneously. Every independent sign choice on the profile is an affordable half word and has its own completed canonical output path. The graph which keeps these digit choices literally has \(2^{\Omega(s)}\) reached and co-reachable states at that layer. This also applies when the true magnitudes are supplied. An arbitrarily dense first shell places linearly many support sites in at least one half of its covered pivot chart. The estimate concerns building a separate output graph that stores the physical digits on their full spans. A joint transfer may condense different active states or exclude them before they are reached.

## Exact native control

The [independent replay](../code/experiments/gaussian_bit_sync.py) uses the input \((n,p,\omega)=(8,337,191)\), the ordinary centered Gaussian weight pairs and the fixed antipodal pivot. It runs the synchronized difference version for each cap from one through six. No half-label list is constructed. The independent original coefficient ball audit checks the minimum and every fixed-chart count.

| Energy cap | Peak states in one charged wrap arm | Local transition tests | Exact fixed-chart words |
|---:|---:|---:|---:|
| 1 | 1 | 432 | 0 |
| 2 | 2 | 5,196 | 0 |
| 3 | 13 | 56,016 | 0 |
| 4 | 37 | 175,944 | 0 |
| 5 | 109 | 712,076 | 0 |
| 6 | 132 | 1,584,876 | 4 |

The maximum per-side bit span overlap is three, and the combined overlap is six. One returned minimum is \((-2,1,0,0,1,0,0,0)\). The transition count includes all pivot and wrap trials. This finite instance checks the priced backend and gives no uniform small-width claim.
