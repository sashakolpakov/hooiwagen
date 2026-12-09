# An order-two coset with a strict homogeneous gap from bounded-distance decoding

Alexander Kolpakov

With growing module rank, exact Euclidean decision for one shift-fixed order-two coset is NP-hard under randomized reductions even when the squared minimum of the homogeneous partner is at least \((2-\epsilon)\) times the supplied squared cutoff, for any fixed \(\epsilon>0\). This holds already over the Gaussian integers, and at any dyadic degree of polynomial output size. On every successful YES instance there is one signed rotation orbit through the cutoff. Its distinct antipodal directions are orthogonal, and the homogeneous minimum equals **twice the actual coset minimum**.

The deterministic construction also takes a bounded-distance decoding instance already marked over the same dyadic ring to a strict-gap instance with just one extra module coordinate. In this version, equality at twice the actual minimum has an exact criterion on the closest-point residual. The unconditional hardness result uses ordinary BDD as its source and has growing module rank.

## The threshold and the marked construction

Write \(R=\mathbb Z[X]/(X^n+1)\), with \(n\ge2\) dyadic and \(\pi=1-X\). Let \(\Lambda\) be an \(R\)-lattice of module rank \(r\), with squared norm \(q\) invariant under its shift \(J\), target \(T\), and radius \(s>0\). Fix an integer \(m\ge2\) and assume the threshold BDD promise
\[
                   3ms<\lambda_1(\Lambda).
\]
The source decision asks whether \(\operatorname{dist}(T,\Lambda)\le s\); its NO instances still satisfy the displayed threshold promise. Put \(C=ms\). Adjoin a coefficient-metric copy of \(R\), orthogonal to the original space, and form
\[
 L=(2/\pi)(\Lambda,0)+R\,\delta,\qquad
 \delta=(-2T,2C),\qquad K=\pi L,\qquad b=4(C^2+s^2).
\]
The target class \(\delta+K\) has order two and is fixed by \(J\), since \(2\in\pi R\) and \(X\equiv1\bmod\pi\). The module rank is \(r+1\). A basis for the horizontal part follows by applying \(2/\pi=1+J+\cdots+J^{n-1}\) to the supplied basis; adjoining the rotations of \(\delta\) gives an ordinary basis. Rational data can be cleared by a common positive scaling, with the squared threshold scaled accordingly. Construction and verification use polynomial bit time.

The words of the target class are exactly
\[
        \bigl(2(x-zT),\,2Cz\bigr),\qquad x\in\Lambda,\quad z\in1+\pi R.
\]
The words of \(K\) have the same expression with \(z\in\pi R\). Through squared cap \(b\), every target tag \(z\) has coefficient norm squared one, since \(C^2>s^2\) and \(z\ne0\). These tags are the \(2n\) signed monomials. Each gives the same source decision by rotation. From an accepted word \((u,v)\), the tag is \(z=v/(2C)\), and \(T+z^{-1}u/2\) is a source point within \(s\). At most one such source point exists by the BDD promise. Thus a YES instance has exactly one signed orbit through \(b\).

Every nonzero kernel tag has even coefficient grade and hence costs at least \(8C^2\) in the last coordinate. A nonzero horizontal kernel word costs at least \(4\lambda_1(\Lambda)^2>8C^2\). On both promised sides this proves
\[
                    \frac{\lambda_1(K)^2}{b}\ \ge\
                    \frac{2m^2}{m^2+1}>1 .
\]
Taking \(m\) sufficiently large gives the stated factor \(2-\epsilon\).

For the strict-gap decision transfer alone, any fixed BDD ratio \(s<\rho\lambda_1(\Lambda)\) with \(\rho<1/\sqrt2\) suffices, including ratios above the unique-decoding radius. Choose a fixed rational \(1<c<\sqrt{\rho^{-2}-1}\) and use \(C=cs\). Then both \(2C^2\) and \(\lambda_1(\Lambda)^2\) exceed \(C^2+s^2\), and only root tags can meet the target cutoff. This conclusion permits multiple source points. The sharper promise above yields uniqueness and the following exact formula.

## The actual gap on YES instances

Let \(x_*\) be the source point within \(s\), let \(e=T-x_*\), and put \(d=q(e)\). The squared coset minimum is \(\nu=4(C^2+d)\). Any kernel tag of coefficient grade two equals a signed rotation of \(1\pm X^j\) with \(1\le j<n\). For each such \(z\), \(\|ze\|\le2s<\lambda_1(\Lambda)/2\). Thus \(zx_*\) is the unique closest point in \(\Lambda\) to \(zT\). The identity \(q((1\pm J^j)e)=2d\pm2\langle e,J^je\rangle\) gives the exact homogeneous squared minimum
\[
       \lambda_1(K)^2
          =8\left(C^2+d-\max_{1\le j<n}|\langle e,J^je\rangle|\right).
\]
Indeed, grade-two tags attain the right side; larger kernel tags have even grade at least four, and the horizontal lower bound also exceeds \(8(C^2+d)\). In any shift-fixed order-two class, a shortest word \(w\) and \(iw\), where \(i=J^{n/2}\), have difference in the homogeneous lattice and squared distance \(2\|w\|^2\). Therefore \(2\nu\) is the maximal possible homogeneous minimum.

Equality holds precisely when every displayed correlation vanishes. At \(n=2\), \(J^*=-J\) gives it for every source residual. In larger degree the correlations matter even for a unique closest point: with \(\Lambda=D R\) in the coefficient metric, \(T=1+X\), \(s=2\), and \(D>6m\), the unique closest word is zero, and \(\langle T,XT\rangle=1\) for \(n\ge4\). The strict threshold gap still holds.

## From ordinary BDD and the rank cost

Start with an ordinary integer BDD lattice \(\Lambda_0\) of dimension \(D\) and integral target \(a\). In \(R^D\) take \(\Lambda=\Lambda_0\otimes_{\mathbb Z}R\) and place \(T=a\) in the constant coefficient slot. The \(n\) coefficient slots are orthogonal copies of \(\Lambda_0\), so the source minimum and target distance are exactly preserved. On YES, the closest residual is confined to one slot. All its nontrivial shift correlations in the formula above vanish, giving \(\lambda_1(K)^2=2\nu\) and mutually orthogonal antipodal directions in the accepted shell.

Kudria and Luo give randomized polynomial-time many-one reductions from CircuitSAT to ordinary Euclidean threshold BDD for every fixed positive \(\rho<1/2\). Use \(\rho=1/(3m)\). Every random seed on an unsatisfiable input gives a promised NO instance. A satisfiable input gives a promised YES instance with inverse-polynomial probability; other seeds on that input are unrestricted. The deterministic map above preserves those guarantees. Polynomial repetition gives the usual bounded-error oracle consequence. The output has module rank \(D+1\) and ordinary dimension \(n(D+1)\). Taking \(n=2\) already yields the hardness assertion. For a source BDD theorem at fixed rank over \(R\), the direct construction would instead preserve fixed rank up to the extra track. No such unconditional Euclidean hardness source is supplied here. [Kudria–Luo, Definitions 1.1–1.2 and Theorem 1.3(i)](https://arxiv.org/html/2611.09497v2#S1.SS2) · [An unpromised fixed-rank reduction with a cheaper homogeneous word](RAMIFIED_AFFINE_CVP_COMPLEXITY.md)
