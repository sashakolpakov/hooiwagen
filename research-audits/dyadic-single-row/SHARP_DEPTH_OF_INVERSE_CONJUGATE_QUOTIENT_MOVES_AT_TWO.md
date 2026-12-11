# Sharp depth of inverse conjugate-quotient moves at two

Let \(n\ge4\) be a power of two, \(\zeta=\zeta_{2n}\), \(F=\mathbb Q_2(\zeta)\), \(O=\mathbb Z_2[\zeta]\), and \(\pi=1-\zeta\). Write \(v(\pi)=1,\ v(2)=n\) and let \(\sigma\zeta=\zeta^5\). The map \(\delta z=\sigma z/z\) induces an endomorphism of
\[
 G_a=F^\times/\bigl(\mathbb Q_2^\times(1+2^aO)\bigr),\qquad a\ge1.
\]
The depth of a class is the least \(d\ge0\) with \(\delta^d[z]=1\), equivalently the fewest inverse moves starting at the identity. Put \(D=na/4\). The [universal inverse-move construction](UNIVERSAL_INVERSE_CONJUGATE_QUOTIENT_MOVES_AND_THEIR_REQUIRED_DEPTH.md) gives the upper bound \(D+1\) and a polynomial-bit Smith algorithm to compute arbitrary endpoint cosets. Here the maximum is exactly \(D+1\), and the maximum on unit classes is exactly \(D\). In fact every class of odd valuation has depth \(D+1\), and no class of even valuation does. Valuation parity is well-defined since \(v(\mathbb Q_2^\times)=n\mathbb Z\). In degree two \(\sigma\) is the identity, so all nonidentity classes have depth one.

## The two leading digits

Set \(U_j=1+\pi^jO\). The identity
\[
 \theta=\frac{\sigma\pi}{\pi}=5-10\pi+10\pi^2-5\pi^3+\pi^4
                  \equiv 1+\pi^3+\pi^4\pmod{\pi^5}
\]
holds also at \(n=4\). For a positive odd integer \(l\), binomial expansion gives \(\theta^l-1\equiv\pi^3+\pi^4\bmod\pi^5\). For positive even \(l\), \(\theta^l-1\in\pi^6O\): the linear term gains at least \(n+3\) digits and all higher terms gain at least six. Each element of \(O\) has a convergent \(\pi\)-expansion with digits in \(\{0,1\}\), and \(\sigma\) fixes those digits. Thus \((\sigma-1)O\subseteq\pi^4O\); termwise on a monomial the difference is \(\pi^l(\theta^l-1)\).

For \(j\ge2\) even and \(z=1+A\pi^j+B\pi^{j+1}+O(\pi^{j+2})\), with \(A,B\in\{0,1\}\), the two leading possible digits after a move are
\[
       \delta z\equiv 1+B\pi^{j+4}+B\pi^{j+5}\pmod{\pi^{j+6}}.       \tag{1}
\]
Indeed the even powers \(j\) and \(j+2\) cannot contribute before \(j+6\); the odd power \(j+1\) gives the displayed pair. All larger powers start too late. Dividing \(\sigma z-z\) by \(z\) preserves the two digits since \(j\ge2\). Every unit is in \(U_1\), and its first difference belongs to \(U_4\). Iterating (1) gives \(\delta^t(O^\times)\subseteq U_{4t}\) for \(t\ge1\). In particular \(\delta^D\) kills every unit even before projectivizing.

Now \(\delta\pi=\theta\). Its term of order three gives both digits in \(\delta^2\pi\equiv1+\pi^6+\pi^7\bmod\pi^8\); its term of order four gains at least six and the denominator is \(1\bmod\pi^3\). Induction with (1) yields
\[
        \delta^t\pi\equiv1+\pi^{4t-2}+\pi^{4t-1}\pmod{\pi^{4t}},
                         \qquad t\ge2.                                \tag{2}
\]
For \(D\ge2\), the order of \(\delta^D\pi-1\) is \(na-2\), which is smaller than \(na\) and is not a multiple of \(n\). No rational unit can have that order after subtracting one. Thus \(\delta^D[\pi]\ne1\), while (2) at \(t=D+1\) gives the identity modulo \(2^aO\). For \(D=1\) use \(v(\theta-1)=3<4\) and the formula for \(\delta^2\pi\). The class of \(\delta^D\pi\) has order two: its square is one modulo \(2^aO\), by expanding the square using the displayed valuation (also when \(D=1\)). Writing an arbitrary element as \(\pi^e u\) with \(u\) a unit proves the parity assertion and the full maximum. The explicit unit \(\theta=\delta\pi\) has depth exactly \(D\), since otherwise \([\pi]\) would die before \(D+1\).

## Attainment on an actual shortest shell

For \(n\ge16\), every signed rotation of \(\theta\) has the same depth \(D\). Indeed \(\delta^j(\zeta^k)=\zeta^{4^j k}\), and \(4^{D-1}\) is divisible by \(2n\) already at \(a=1\). Thus rotations cannot cancel the surviving class at step \(D-1\). In the written field chart of \(\theta R\), \(R=\mathbb Z[\zeta]\), with squared metric \(q_0(x/\theta)\), these rotations are precisely the firsts; the chart is integral and invertible at two. Here \(q_0(z)=\operatorname{Tr}(z\bar z)/n\). More generally take the [binomial tower](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md) \(gR\) with coefficient norm and firsts exactly the rotations of \(g\), and transport by \(\theta/g\). On the same \(\theta R\) the metric becomes \(q_0(gx/\theta)\), the maximizing addresses remain the full first shell, and the normalized squared minimum is that of the growing tower. These are depths in this fixed field chart. They do not bound the cost of processing an entire endpoint by its equations, or of choosing a different chart from the input.
