# Two unit-related shortest orbits survive every homogeneous test together

For all sufficiently large dyadic degrees \(n\), there are integral unimodular marked lattices of fixed ring rank with precisely two signed rotation orbits on their first shell. The two generators differ by an explicitly given cyclotomic unit. In every submodule of the written lattice, the number of signed rotation orbits at that original grade is even. This includes adaptive choices of submodules, arbitrary ideal denominators, and dyadic as well as odd congruences. A single additional lag in the original metric distinguishes the two orbits.

Write \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\), and \(q_0\) for squared coefficient length. On \(y\in\pi R\) use the physical form
\[
             Q(y)=3q_0(y)+q_0(cy),\qquad c=1+\zeta+\zeta^3+\zeta^4 .
\]
The sum of coefficients of \(y\) is even. Hence nonzero \(q_0(y)\) equals two or is at least four. The latter costs at least twelve. Every squared-length-two coefficient word is a signed rotation of \(v_l=1-\zeta^l\) for precisely one \(1\le l<n\). For \(n\ge16\), the signed autocorrelation \(\langle c,\zeta^lc\rangle\) at positive lags \(1,2,3,4\) is \(2,1,2,1\), respectively. At lags \(n-j\) it is the negative of that at \(j\), with all other lags zero. Thus
\[
              Q(v_l)=6+2(4-\langle c,\zeta^lc\rangle).
\]
The minimum is ten and only \(l=1,3\) attain it. Multiplication by \(u=1+\zeta+\zeta^2\) exchanges their generators in the direction \(uv_1=v_3\). The norm of \(u\) is one since \(1-\zeta^3\) and \(1-\zeta\) are conjugate. It is an integral unit. The two generators belong to distinct rotation orbits by their different signed coefficient supports.

To obtain the promised unimodular inputs, take four unweighted cubic tracks and impose the actual graph \((y,y,y,cy)\) through grade ten. Impose \(y\in\pi R\) by \((1+\zeta)^{n-1}y=0\bmod 2R\). The one-copy dyadic and split construction with a tall equality place preserves exactly this physical ball at fixed ring rank, with probability \(1-\exp(-\Omega(n))\) for large \(n\). It gives both existence and a bounded-error polynomial-bit sampler. For any \(R\)-submodule \(T\), membership in \(T\) is unchanged by multiplication by \(u\), its inverse and signed roots. Thus either all \(4n\) original first words are in \(T\), or none are. Orthogonally inducing two copies to the next cyclotomic field leaves two lower-field lines; on each line the same argument applies to all lower-field submodules separately. [One-site exact graph](AN_EXACT_GRAPH_AT_ONE_SPLIT_PLACE_ON_THE_ORIGINAL_CAP.md) · [One-copy congruence balls](ONE_COPY_MARKED_COMPLETION_OF_DYADIC_CONGRUENCE_BALLS.md)

The marked readings \(Q((1+\zeta)v_l)\) for \(l=1,3\) are respectively 12 and 24. Indeed the coefficients at lags \(0,1,2,3,4\) of \(a=3+c\bar c\) are \(7,2,1,2,1\). The lag-one coefficient of \(a(2-\zeta^l-\zeta^{-l})\) is therefore \(-4\) or \(2\). This reading gives a way to break the tie while retaining an original first. The even counts above concern the original metric and homogeneous submodules.
