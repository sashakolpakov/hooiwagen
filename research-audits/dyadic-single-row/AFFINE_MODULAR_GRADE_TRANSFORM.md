# Exact modular energy transforms with affine constraints at any dyadic precision

Alexander Kolpakov

Let \(P\ge2\) be a power of two, and let \(\mathcal C\) be a named affine coset in \((\mathbb Z/P)^D\), specified by generators or by a simultaneous system of affine linear congruences. An additive character \(\chi\) on its direction is evaluated relative to a specified origin, or one can restrict an ambient character. For a prescribed residue \(g\bmod 2P\), there is a deterministic polynomial-bit algorithm for
\[
       \sum_{y\in\mathcal C:\ \|y\|^2=g\bmod 2P}\chi(y).
\]
The answer is an exact sum of \(O(\log P)\) rational multiples of dyadic roots of unity of polynomial written bit length, with polynomial-time equality and zero tests. This includes arbitrary simultaneous pins of linear readings and any affine offset. The affine fiber can, for example, be all lifts at \(P\) of an old graph at modulus \(Q\mid P\), with prescribed input coordinates at finer precision. The aggregate uses the entire fiber, including every wrapped integer energy. [Homogeneous transform and its block reduction](MODULAR_GRADE_TRANSFORM_AND_FIRST_MINIMUM.md) · [Untwisted affine counts](JOINT_MODULAR_FIBER_COUNTS.md)

## One progression per multiplier scale

Smith form detects an empty coset, or writes its members \(y=y_0+Tz\bmod P\), with \(z\) free modulo \(2^K=2P\) and common multiplicity \(2^{K\dim z}/|\mathcal C|\). Squared lengths are independent of the choice of lift modulo \(2P\). After pulling back the character and removing constants, it suffices to sum
\[
 2^{-K}\sum_{t\bmod2^K}e_{2^K}((c-g)t)
       \sum_{z\bmod2^K}e_{2^K}\big(t z^{\mathsf T}A z+
                     (\ell+t d)^{\mathsf T}z\big),
 \qquad e_m(v)=\exp(2\pi i v/m).
\]
Here \(A=T^{\mathsf T}T,\ d=2T^{\mathsf T}y_0,\ c=\|y_0\|^2\). The computation also works for any integral symmetric \(A\) and arbitrary integral \(d,c,\ell\). Divide by the common multiplicity and restore any supplied character constant at the end. Moduli of pins are encoded as conditions on the finite domain. Root selection by a Euclidean cap is a different restriction.

Make one invertible coordinate change modulo \(2^K\) to the dyadic blocks \(2^eB\) with \(B\) symmetric, invertible at two and of size one or two, plus zero coordinates. Carry along both \(d\) and \(\ell\). The smallest entry valuation on the remaining block gives either a unit diagonal pivot after scaling or an invertible even-diagonal two-by-two pivot. Eliminate its cross entries and repeat. The term \(t=0\) is ordinary character orthogonality. For the other terms write \(t=2^s u,\ l=K-s\), with \(u\) odd modulo \(2^l\). In each block set \(h=K-s-e\) and \(L(u)=\ell_b+2^s u d_b\). The conditions for a surviving block are as follows.

| Block | Condition on \(u\) |
|---|---|
| Zero block or \(h\le0\) | \(L(u)=0\bmod 2^K\) |
| \(h=1\) | \(L(u)=2^{K-1}\operatorname{diag}(B)\bmod 2^K\) |
| \(h\ge2\) | \(D_b=2^{s+e+1}\) divides every entry of \(L(u)\) |

These follow by translating the inner character sum by the periods of its quadratic part and applying the binary diagonal test at the last bit. Every entry is a linear congruence in the same odd scalar \(u\). Their intersection is empty or a single progression modulo a power of two dividing \(2^l\), obtained by ordinary gcd arithmetic. Also subdivide by \(u\bmod2^{\min(3,l)}\), at most four choices, to fix all Gauss amplitudes. The constant amplitudes and period factors have polynomial bit length, using \(G_j(B)=2^{\dim B}G_{j-2}(B)\) from precision \(j\ge4\) and the explicit small blocks. This is the fixed-multiplier part of the calculation. [Quadratic exponential sums, Cai, Chen, Lipton and Lu](https://arxiv.org/abs/1005.2632)

For \(h\ge2\) choose an integral symmetric lift \(V_b\) of \(B^{-1}\bmod 2^h\). Completing the square supplies the phase
\[
 e_{2^h}\!\left(-u^{-1}(L(u)/D_b)^{\mathsf T}V_b(L(u)/D_b)\right)
 =
 e_{2^h D_b^2}\!\left(-u^{-1}L(u)^{\mathsf T}V_b L(u)\right).
\]
Use the inverse of the odd integer \(u\) in the indicated ring. Choose \(J\) as the maximum of \(l\) and all \(h+2(s+e+1)\) here. Since \(h\ge2\), \(J\le2K\). Expanding each quadratic numerator and incorporating \(e_{2^l}((c-g)u)\) gives on the admissible progression
\[
                         e_{2^J}(A' u+B'/u+C')
\]
for three effectively computed integers. This step permits affine offsets whose linear terms cannot initially be removed by an integral square completion.

The original phase on the progression has period \(2^l\). Indeed \(L(u)/D_b\) changes by \(2^{h-1}d_b\) under that increment, whose cross and square terms vanish modulo \(2^h\) in the inner quadratic value. Also \(u\) is fixed modulo \(2^h\). Therefore sum the expanded phase over the same progression modulo \(2^J\), dividing by \(2^{J-l}\).

## Counting and pricing all surviving multiples

Factor out the constant \(e_{2^J}(C')\). Write \(v=\min(v_2(A'),v_2(B'),J)\), taking the valuation of zero as infinity. The remaining conductor is \(2^b\), \(b=J-v\). At \(b=0\) use the size of the progression. If the original pin on \(u\) has depth \(r\), reduce it to depth \(r'=\min(b,r)\) modulo \(2^b\), with multiplicity \(2^{J-\max(b,r)}\). On the reduced progression the phase is \(e_{2^b}(a u+b_0/u)\), with at least one of \(a,b_0\) odd.

For \(b\le5\) sum directly. Otherwise put \(j=\lceil b/2\rceil\). If \(r'\ge j\), write \(u=u_0+2^{r'}z\) about the prescribed representative. The phase is linear in \(z\), since \(2^{2r'}=0\bmod2^b\). Orthogonality gives either zero or the number of lifts times the phase at \(u_0\). If \(r'<j\), first fix \(u_0\bmod2^j\). Summing its lifts leaves only \(a u_0^2=b_0\bmod2^{b-j}\), with the prescribed low bits of \(u_0\). There are no solutions of opposite parity. With two odd coefficients a unit square equation has at most four roots modulo \(2^{b-j}\), obtainable by bit lifting. There are at most eight lifts to test modulo \(2^j\). Include each surviving phase with multiplicity \(2^{b-j}\). This prices all multiplier classes even when their numeric order is exponential.

A constant number of root terms suffices per multiplier scale. Products of the small Gauss constants are expanded in the four-dimensional ring generated by an eighth root of unity. Use a common root of order \(2^{\max(3,J_{\max})}\) for the final output. Reducing exponents by its cyclotomic polynomial and collecting equal monomials gives exact comparisons without writing the full cyclotomic basis. This also handles a single-point affine fiber and a zero quadratic form.

## What a tower of lifted histograms determines

Fix a dyadic \(Q\ge4\), \(P/Q=m\) dyadic, and a coarse output residue \(y_0\) with an odd coordinate. Every output lift has the form \(y=y_0+Qz\bmod P\), \(z\bmod m\), and
\[
       \frac{\|y\|^2-\|y_0\|^2}{2Q}
         =\langle y_0,z\rangle+(Q/2)\|z\|^2 \pmod m .
\]
Fix all but one coordinate with odd coefficient \((y_0)_i\). The difference of the right-hand values at two values of \(z_i\) equals their difference times the odd number \((y_0)_i+(Q/2)(z_i+z_i')\). This preserves the dyadic valuation of differences, so the one-coordinate function permutes \(\mathbb Z/m\). Each lift of the compatible output grade from \(2Q\) to \(2P\) therefore occurs exactly \(m^{D_y-1}\) times for \(D_y\) output coordinates. Fixing the entire fine input \(x\bmod P\) just shifts these grades by \(\|x\|^2\).

In particular take the negacyclic identity multiplier and \(U=1+(Q/2)i\), \(i=X^{n/2}\), for \(n\ge2\) dyadic and \(Q\ge8\). For every fine input \(x\), the two output residues modulo \(Q\) agree on even inputs and have odd coordinates and identical grades modulo \(2Q\) on all other inputs. Thus, **at every \(P\), every fine input has the identical entire histogram of total energies modulo \(2P\)** in the two graphs. Their actual first squared lengths are 2 and 8. The histograms agree under all weights on the fine input alone. The earlier genus calculation allowed local changes of both lattice coordinates. [Pointwise modular energy and local equivalences](MODULAR_PHASE_READOUT_AUDIT.md) · [Elementary pair and genuine norm gap](MODULAR_GRADE_TRANSFORM_AND_FIRST_MINIMUM.md)

There is even a compatible bijection across all levels. Set \(t=Q/4\), \(V=(1-t^2+2ti)/(1+t^2)\). Then \(\bar V V=1\), its denominator is odd, and \(V=U\bmod Q\). Here \(2t^2\) is divisible by \(Q\) and \(2t=Q/2\). For each \(P\) leave \(x\) fixed and multiply \(y\) by \(V\bmod P\). This exchanges the two allowed output fibers bijectively and commutes with all reductions. Computing \(V\bmod2P\) shows that it preserves the output grade modulo \(2P\) as well. At \(Q=8\), \(V=(-3+4i)/5\). Taking \(x=1\) and the compatible residues of \(V\) gives total energy \(2\bmod2P\) at every level, while the twisted graph has no integral word of energy two. This calculation uses an expanding set of possible integer representatives as \(P\) grows.

A mixed affine reading can distinguish the graphs with the proved polynomial-bit operation. In Gaussian degree two fix \(x=1\bmod P\), impose \(\operatorname{Re}(y)=1\bmod P\), and take \(P=Q^2/2\). Grade \(2\bmod2P\) requires \(\operatorname{Im}(y)^2=0\bmod Q^2\), hence \(\operatorname{Im}(y)=0\bmod Q\). Slope one permits this fiber, while slope \(U\) requires \(\operatorname{Im}(y)=Q/2\bmod Q\). The affine coefficient separates these particular inputs. In higher dimension sums of squares in the remaining coordinates can cancel modulo powers of two. A uniform acquisition rule selecting mixed readings that identify a physical minimizer remains open.
