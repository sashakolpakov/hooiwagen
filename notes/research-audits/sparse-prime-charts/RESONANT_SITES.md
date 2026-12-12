# Finite verification of the exceptional-prime rule

For each dyadic $n$ from 4 through 256 the replay enumerates every $0<a<b<n$ with $\gcd(a,b,n)=1$ admitting a nonzero relation $ua+vb=0\pmod n$ of hexagonal length $\max(|u|,|v|,|u+v|)\le8$. For each of the four signs it computes the exact integer resultant of $f=1\pm X^a\pm X^b$ with $X^n+1$, factors its absolute value and proves primality of the factors. At each such prime $p$ it separately computes and factors $\gcd(f,X^n+1)\bmod p$. The sum of the factor degrees counts geometric roots because $X^n+1$ is separable there. The replay checks that the sum is bounded by the shortest tested relation, that the factors have the appropriate residue degree one or two, and that the resultant valuation covers their degrees. [Executable](../../../code/research-audits/sparse-prime-charts/resonant_sites.py) · [Exact output](../../../code/research-audits/sparse-prime-charts/resonant_sites.out)

Put $P=\lfloor n^{3/2}\rfloor$ throughout. Write $D$ for the squarefree product of the ideal factors of $(f)$ above $p\le P$, and $D_{\rm all}$ for the same product over all $p$. The last column counts the probes for which $(ND)^{2/n}\le3/2$ holds. All repeated probes arising from a signed rotation are charged.

| Degree | Resonant signed probes | Pairs $(f,p)$ | Nonsplit pairs | Largest geometric root count at one prime | Probes passing the $D$ gate |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 12 | 6 | 6 | 2 | 6 |
| 8 | 72 | 60 | 12 | 2 | 12 |
| 16 | 336 | 312 | 24 | 2 | 312 |
| 32 | 1,440 | 1,584 | 48 | 2 | 1,440 |
| 64 | 5,952 | 9,600 | 96 | 2 | 5,952 |
| 128 | 13,440 | 29,952 | 192 | 3 | 13,440 |
| 256 | 26,880 | 70,656 | 384 | 2 | 26,880 |

For $n=128$, $f=1-X-X^{26}$, the relation $-2+5\cdot26=128$ has length five. At $p=257$ the common factor is $(X+20)(X+214)(X+238)$. Here $ND=257^3=16{,}974{,}593$, while $ND_{\rm all}=|Nf|=257^3\cdot691939300609=11{,}745{,}388{,}008{,}542{,}427{,}137$. For $n=64$, $f=1+X-X^2$, the prime 1087 contributes one degree-two site and 4481 contributes two degree-one sites. Here $ND=1$ and $ND_{\rm all}=|Nf|=1087^2\cdot4481^2=23{,}725{,}150{,}497{,}409$.

At $n=65{,}536$ the same quadratic has a 45,498-bit resultant. Among $p\le n^{3/2}=16{,}777{,}216$, the four eligible residue classes give 66 primes and 2,818,048 prime ideals before the probe is used. Direct modular powering of $X$ modulo $X^2-X-1$ and an independent Lucas recurrence agree that none divides this probe, giving $ND=1$. Indeed the roots $\alpha,\beta$ of $X^2-X-1$ satisfy $\alpha\beta=-1$, and $|(1+\alpha^n)(1+\beta^n)|=L_n+2=L_{n/2}^2$ for $4\mid n$, where $L_i=\alpha^i+\beta^i$. No complete factorization of this large resultant is asserted.

The primitivity assumption can be tested on a genuine failure. Substitute $X^{512}$ into the degree-128 three-root example to obtain $1-X^{512}-X^{13312}$ in degree 65,536. The common polynomial at 257 is $(X^{512}+20)(X^{512}+214)(X^{512}+238)$, with 1,536 distinct geometric roots, by direct gcd or substitution into the base Bézout identity. Since 257 has order 512 modulo $2n$, these are three prime ideals of residue degree 512.

In small degrees the $D$ gate can fail. The full table counts these failures. The theorem's asymptotic cutoff or a separate finite solver is needed there. The exhaustive maximum of three through degree 256 supplies a finite measurement of the uniform eight-root bound. [Exception theorem](../../TRINOMIAL_WITNESSES_IN_HIDDEN_IDEALS.md)
