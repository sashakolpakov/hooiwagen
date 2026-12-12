# Carry states at the optimum of the signed integer cycle

**Even a centered two-track weight can force every state of every minimizing cycle to be arbitrarily large, including the best possible choice of seam.** This already occurs at degree two with provably composite modulus. A second family exhibits the same behavior on the positive separated weights of the rounded-graph reduction itself. The examples admit short algebraic solutions, so the conclusion concerns bounding the literal state integers. An independent finite replay compares full physical balls with all cycle images and measures an exact half-word optimizer whose work can stay small when those integers are large. [Cycle theorem](../../../HOMOGENEOUS_INTEGER_CYCLE.md) · [Frozen results](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/result.json)

## What the cycle state records

Put $Q=t^n+1$ and $S=(t^n+1)/(t-X)=\sum_{i=0}^{n-1}t^{n-1-i}X^i$ in the dyadic ring $R$. For any accepted $z$, write $z=(t-X)u$. The state at the last site is evaluated by the integer equality $u_{n-1}=z(t)/Q$ when $z(t)$ uses the degree-below-$n$ representative. All earlier entries follow from $u_{i-1}=tu_i-z_i$ for $i=n-1,\ldots,1$. The first site checks $z_0=tu_0+u_{n-1}$. Thus every accepted input word gives exactly one signed cycle. At cost at most $T$, the coefficient norm of $z$ is at most $\sqrt{(1+h^2)T}$, and $\|z\|_2\ge(t-1)\|u\|_2$. The resulting radius $R_T=\lfloor\sqrt{(1+h^2)T}/(t-1)\rfloor$ is a safe finite interval and costs only polynomially many bits to write. Its cardinality can be exponential in those bits.

## Centered weights with no small state on an optimal cycle

Fix any dyadic $n\ge2$. Choose an odd integer $b\ge5$, $c=(b-1)/2$, and $t=b^3$. Then $Q=t^n+1$ is even and greater than two, $Q\equiv1\bmod b$, and
$$
 h=-t-c(Q-1)/b,\qquad T=2b^2+c^2.
$$
This $h$ is already the centered representative modulo $Q$. Indeed $Q/2-|h|=Q/(2b)+c/b-t>0$. Its residue satisfies $bh\equiv c-bt\bmod Q$.

Suppose $(x,y)$ satisfies the physical parity equation through $T$. Then $g=bx-(bX-c)y$ lies in $(t-X)R$. It has norm at most $\sqrt{b^2+(b+c)^2}\sqrt{2b^2+c^2}<3b^2<t-1$. Every nonzero member of $(t-X)R$ has norm at least $t-1$, so $g=0$. Since $\gcd(b,c)=1$, coefficientwise reduction modulo $b$ gives $y=bv$, $x=(bX-c)v$. Their cost is at least $(b^2+(b-c)^2)q(v)$. Twice this last coefficient exceeds $T$ because $2(b-c)^2>c^2$. A signed monomial $v$ attains $T$ exactly. These $2n$ words exhaust the nonzero physical ball through $T$. Their projected polynomials and cycles are
$$
 z=-\big(b(t-X)+cQ\big)v,\qquad u=-(b+cS)v.
$$
In particular $z\notin QR$ because its adjacent coefficient has magnitude $b<Q$. Every optimum satisfies
$$
 \min_j |u_j|=c,\qquad \max_j|u_j|=b+ct^{n-1}.
$$
Thus neither a constant bound on all state magnitudes nor the assumption that a rotated optimum has a constant-size starting state covers even all centered inputs. The total cap grows in this seam example. The following fixed-cap family separately shows the failure of a uniformly small interval even at energy nine.

For even $t\ge12$ take $h=(Q+1)/2-t$ and $T=9$. Now $2x-(2X-1)y\in(t-X)R$ has norm at most $\sqrt{117}<t-1$. It vanishes, so $y=2v$ and $x=(2X-1)v$. Their cost is at least $5q(v)$ and equals nine for signed monomials. The cycles of all $2n$ minima are $(S-2)v$, with maximum state $t^{n-1}-2$. Their images have an adjacent coefficient of magnitude two and lie outside $QR$. The selected $t$ values in the frozen replay ensure composite $Q$. These are mathematical families of cycle inputs; an explicit reduction output follows next.

## A separated weight from the actual rounded-graph construction

At rank one take any odd $d\ge3$, the legitimate coefficient presentation $U=(1+X)/d$, and cutoff $B=d^2$. Multiplication by $1+X$ is invertible modulo $d$ because its field norm is 2, so the parent module $\{x:Ux\in R\}$ is exactly $dR$. Use the construction's $a=16n(B+2)$ and $T=(1+a^2)(B+1/2)$. Choose its permissible multiple $t$ of $d$ strictly above $V=d(1+a+n)\lceil\sqrt T\rceil$. An odd multiple makes the modulus visibly composite. Since $Q\equiv1\bmod d$ and $d\ge3$, the rounded coefficient polynomial is $H=a+((Q-1)/d)(1+X)$. Its second slope $-H(t)$ has centered representative
$$
 h_0=-a-(Q-1)/d+t/d .
$$
For large $d$, $h_0\in(-Q/2,0)$ and the construction's smallest allowed positive representative is $h=Q+h_0$, which exceeds $2\lfloor\sqrt T\rfloor$. These assertions follow from $t>V$, $Q\ge t^2+1$ and $a\ge16n d^2$.

This family's entire low ball can also be checked directly. For every physical word $(e,x)$ through $T$, the congruence implies $g=de+(1+X-ad)x\in(t-X)R$. Its norm is at most $\sqrt{d^2+(ad+2)^2}\sqrt T<t-1$ by the choice of $V$. Hence $g=0$, giving $x=dv$ and $e=(ad-1-X)v$. The energy is at least $(d^2+(ad-2)^2)q(v)$, and twice its coefficient exceeds $T$ for $d\ge3$ and the stated $a$. Every signed monomial gives energy $d^2+(ad-1)^2+1<T$. Thus these are exactly the nonzero words through the cap. For the actual positive separated weight their images and carry strings are
$$
 z=((d-1)Q+t-X)v,\qquad u=((d-1)S+1)v .
$$
The least magnitude on every minimizing cycle is $d-1$, which is unbounded even for fixed $n$. The largest is $(d-1)t^{n-1}+1$. This example takes a valid written coefficient check as input to the rounding stage. Different generators for the same parent module can produce different presentations, and this proof imposes no restriction on an algorithm that changes the presentation. [Rounded-graph parameters](../../../SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Composite-modulus specialization](../../../HOMOGENEOUS_INTEGER_CYCLE.md)

## A priced alternative to scanning the state interval

Generate the local alphabet $A_T=\{x+hy:x^2+y^2\le T\}$ from the integer disk in $O(1+T)$ trials and keep the least cost for each integer. At one boundary state $v$, possible successor states are $(v+z)/t$ for $z\in A_T$ that make the quotient integral. This gives an explicit affordable-edge construction. It still charges each possible starting state if used to initialize an interval transfer.

Alternatively split $n=2m$. List the $N_m(T)$ affordable half-words $v\in A_T^m$ at their true costs. For each right-half residue $-t^m v(t)\bmod Q$ and a nonzero flag retain its cheapest representative. A left half probes its own residue and permits the zero right flag only if the left half is nonzero. A matching pair of cost at most $T$ is a complete word, and the best pair reconstructs a minimizing cycle by the exact division above. This is an exact feasibility or minimum-through-cap algorithm. With a known feasible cap it gives the unrestricted minimum.

Deterministic sorting and binary search cost $O(N_m(T)\log(2N_m(T)))$ residue comparisons. Computing and generating the half-words also costs at most $O(mN_m(T)|A_T|)$ elementary local trials, by noting that each affordable prefix extends with zeros. Each arithmetic operation and residue comparison has polynomial bit cost in the input and the length of the current word. The memory can be bounded by $O(mN_m(T))$ word entries. This buys independence from the length of the carry interval and the numerical $Q$, while retaining an explicit dependence on $T$ and on how many half-words occur. For binary unrestricted $T$ that list can be very large. Complete-shell enumeration separately charges every matching pair; the optimizer itself stores only one cheapest completion per residue and flag. [Implementation](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/replay.py)

## Finite results

The source and all eight inputs were frozen before the new run. The manifest SHA-256 is `7fc41166ce7b92f12abf8681ec0d3b32f435e9c4080e5ad00a3ac9b55312b7ee`. Every accepted physical word in the direct full Euclidean ball was evaluated. The minimum cost for **every** projected word, including zero, agreed with independent half-word pricing, and each recovered signed cycle satisfied its local differences. Six cases also ran the signed transfer. The two larger intervals exceeded the preregistered radius limit of 128; both have complete physical and half-word references. [Frozen protocol and parameters](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/protocol.json) · [Detailed work counters](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/result.json)

| $n,t,h,T$ | Cycle minimum | Max state on every minimizer | Interval size | Half-words per side | Optimizer right lookups | Signed transfer relaxations |
|---|---:|---:|---:|---:|---:|---:|
| 2, 3, 1, 6 | 6 | 1 | 3 | 7 | 13 | 24 |
| 2, 4, 5, 5 | 3 | 1 | 7 | 21 | 41 | 252 |
| 4, 3, 10, 5 | 3 | 3 | 23 | 137 | 273 | 4,949 |
| 4, 5, −3, 7 | 6 | 1 | 5 | 189 | 377 | 180 |
| 2, 12, 61, 9 | 9 | 10 | 33 | 29 | 57 | 314 |
| 2, 22, 221, 9 | 9 | 20 | 63 | 29 | 57 | 288 |
| 4, 36, 839,773, 9 | 9 | 46,654 | 143,961 | 425 | 849 | skipped |
| 4, 70, 12,004,931, 9 | 9 | 342,998 | 1,043,907 | 425 | 849 | skipped |

At $n=4,t=70$ the direct physical comparison examined 33,809 words. There were nine accepted cycles including zero, and eight minima. The optimizer kept 316 right residue-and-flag entries, and 15 of its 849 lookups found a match before the total-cost test. The separate full-ball check examined 21 matching half-pairs before its total-cost test. At $n=2,t=3,h=1$ the zero fiber contains an ordinary physical word of cost two; the smallest physical energy giving a **nonzero** cycle is six. Replacing the signed seam by a periodic one incorrectly gives four. These are classical exact calculations; they establish finite work and failure of the proposed state bounds. [Replay](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/replay.py) · [Source hashes](../../../../code/research-audits/original-target-2026-12-05/continuation/integer-cycle-replay/manifest.json)
