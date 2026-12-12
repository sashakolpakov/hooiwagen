# Selecting two closest-vector targets by an affine conductor reflection

The fixed affine involution \(A(x)=\sigma x+X\), with \(\sigma X=-X\), selects a shortest vector on two small native inputs. Its center \(X/2\) lies outside the integral coefficient lattice. It also starts a sequence of degree-halving, optimum-preserving affine restrictions for every ideal \((2-X)\mathbb Z[X]\) in the dyadic tower. All child targets in these examples are determined by the input.

## The targets in the original metric

Let \(n=2m\ge4\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(Y=X^2\), and \(q\) the sum of squares of the integral coefficients. Let \(N>1\) be odd and \(\omega^n=-1\bmod N\). Write \(P=\{x\in R:x(\omega)=0\bmod N\}\) and \(\eta=\omega^2\bmod N\). In the two lower-field coordinates, the involution acts by
\[
 A(a(Y)+Xb(Y))=a(Y)+X(1-b(Y)).
\]
Its admissible affine class \(C=P\cap A(P)\) consists of the simultaneous solutions of \(a(\eta)+\omega b(\eta)=0\) and \(a(\eta)+\omega(1-b(\eta))=0\bmod N\). Equivalently,
\[
        a(\eta)=-\omega/2,\qquad b(\eta)=1/2\pmod N.
\]
In particular \(0\notin C\). Since \(q(a+Xb)=q(a)+q(b)\), solving the two ordinary affine closest-vector problems at these residues gives the minimum original energy in \(C\). Keeping the artificial symmetry and averaging the endpoint energies instead gives \(q(a)+q(b-1/2)+1/4\). The replay also solves that centered odd problem and tests both reflected orientations in the original metric.

## Two prime-index inputs

The same prescribed \(A\) is used in both rows. The fourth column gives the squared costs of the two ordinary child CVPs. The fifth is four times the squared distance to \(1/2\) in the odd child.

| \(n,p,\omega\) | \(\eta\) | Even, odd targets modulo \(p\) | Child costs | \(4\min q(b-1/2)\) | Original minimum, reflected cost |
|---|---:|---:|---:|---:|---:|
| \(4,17,2\) | 4 | \(16,9\) | \(1,4\) | 17 | \(5,6\) |
| \(8,17,3\) | 9 | \(7,9\) | \(2,1\) | 5 | \(3,4\) |

At degree four the ordinary child solutions are \(a=-1\), \(b=-2Y\). The centered odd problem also admits \(1+2Y\). They give \(f=-1-2X^3\) and \(A(f)=-1+X+2X^3\). At degree eight the even minimizers are \(-1-Y\) and \(Y+Y^3\), and the ordinary odd minimizer is \(Y\). Its reflected centered partner is \(1-Y\). One lifted pair is \(f=-1-X^2+X^3\), \(A(f)=-1+X-X^2-X^3\).

After finding the lifts from the two child CVPs, the replay independently exhausts original physical grades through the acquired cost. It finds native counts \(0,0,0,0,8\) at degree four and \(0,0,32\) at degree eight. These inputs were identified by checking small split primes. Neither the CVPs nor the global check takes a shortest word as input.

## Repeating the affine cut on \((2-X)R\)

Set \(N=2^n+1\), \(\omega=2\). Evaluation at 2 identifies \(R/(2-X)R\) with \(\mathbb Z/N\), so \(P=(2-X)R\). For nonzero integral \(v\),
\[
 q((2-X)v)=q(v)+2q((1-X)v)\ \ge\ 1+2\cdot2=5.
\]
Indeed \(X\) acts isometrically, and \(q((1-X)v)\) is positive and even. The latter parity follows by reducing the sum of its coefficients modulo two. Taking \(v=1\) gives the global minimum five.

The first reflection selects the target \(-1\) in the even child and \(1/2=-2\cdot4^{m-1}\bmod N\) in the odd child. Their ordinary costs are 1 and 4. The following input rule recursively computes lifts for both.

Write a current child as \(\mathbb Z[T]/(T^h+1)\) at base \(s\ge4\) with \(s^h+1=N\). For \(h>1\), write \(w=w_0(Z)+Tw_1(Z)\), \(Z=T^2\), and \(\tau T=-T\). The physical cost is \(q(w_0)+q(w_1)\).

* On the target \(r=-1\), intersect the class with its \(\tau\)-image. The resulting targets are \(w_0(s^2)=r\) and \(w_1(s^2)=0\bmod N\). Choose \(w_1=0\) and recurse on the even child. The nonzero target costs at least one and the constant \(-1\) attains one before and after the cut.
* On the target \(r=-2s^{h-1}\bmod N\), intersect the class with its \(-\tau\)-image. The targets are \(w_0(s^2)=0\) and \(w_1(s^2)=s^{-1}r=-2(s^2)^{h/2-1}\bmod N\). Choose \(w_0=0\) and recurse on the odd child. The centered absolute value of \(r\) is \(2s^{h-1}\), since \(s\ge4\). Any word of cost at most three has only digits \(0,\pm1\), with at most three nonzero digits. Its integer evaluation has absolute value at most \(\sum_{j=0}^{h-1}s^j<2s^{h-1}\). This excludes costs below four. The odd-axis lift \(-2T^{h-1}\) has cost four. The same lower bound and lift apply at the next base.

At \(h=1\) use the least absolute integral representative of each target. Thus the source uses two paths of \(\log_2 m\) further cuts. Modular squaring, modular inversion and zero insertion have polynomial bit cost in \(n+\log N\). The resulting original words are
\[
 f=-1-2X^{n-1},\qquad A(f)=-1+X+2X^{n-1},
 \qquad q(f)=5,\quad q(A(f))=6.
\]
The degree-halving rules preserve the ordinary CVP minimum at every occupied edge. The first coset and both axis rules were chosen for this family. Its prime-index examples include \(n=4,8,16\). The argument also applies when \(N\) is composite and makes no assumption about further Fermat primes.

The standalone replay uses the Python standard library and checks the family through degree 128. [Run the exact replay](../code/experiments/translated_conductor_examples.py)
