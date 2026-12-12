# Recovering a systematic chart from matched pairs

The input to [solve.py](../../../../code/research-audits/two-pass-chart/blind/solve.py) consists of a \(4\times4\) positive integral Gram \(G\), its marking \(J\), and the systematic marking \(J_0=\operatorname{diag}(i,i)\) in ordinary Gaussian-integer coordinates. The program tested three two-pass presentations. It recovered a valid chart on each and verified every point of the resulting ball by independent exact enumeration on \(G\). The fixture generator also checked that all four columns of each concealed basis change had terms on *both* systematic tracks. The protocol fixed the fixtures and search rules before measuring candidate costs. [Protocol](PROTOCOL.md) · [Public input generation](../../../../code/research-audits/two-pass-chart/blind/fixtures.py) · [Fixture checks](../../../../code/research-audits/two-pass-chart/blind/fixture-check.json)

| Public input | First passing one-norm cap | Planted / recovered modulus | Determinant-matched candidates | Unimodular candidates | Words in certified ball | Search and verification time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| mixed2 | 3 | 2 / 3 | 3,488 | 3,200 | 65 | 0.282 s |
| mixed5 | 3 | 5 / 5 | 18,992 | 15,408 | 137 | 0.560 s |
| seed14693 | 2 | 5 / 5 | 2,176 | 1,472 | 137 | 0.282 s |

The counts cover every batch processed, including its entries past the first accepted candidate. All cap-one trials failed. All cap-two trials on the first two inputs also failed, with 1,632 determinant matches and 1,472 integral maps in that depth alone. The three inputs each had eight signed shortest vectors of squared norm one. In mixed2 the recovered chart had a different modulus from the planted chart, and direct enumeration still confirmed the full ball through three. Squared shell multiplicities through five on the other two inputs were \(1,8,24,32,24,48\), starting with zero. The log includes the successful pairs, chart matrices, failing depths and SHA-256 digests of the signed point lists in written coordinates. [Machine-readable results](../../../../code/research-audits/two-pass-chart/blind/results.json)

## Chart and verification

At each common cap \(1,2,3\), enumerate primitive written and systematic vectors of bounded one-norm. A proposed match differs by simultaneous sign without changing the constraint. One representative of each signed written vector suffices. The first systematic vector can also have canonical sign because negating the entire recovered chart preserves its Gram. Impose that the two written representatives differ and try both orders of systematic assignments. For two matches \((w_1,a_1),(w_2,a_2)\), form
\[
 U=[w_1,Jw_1,w_2,Jw_2],\qquad A=[a_1,J_0a_1,a_2,J_0a_2].
\]
Reject singular matrices and unequal absolute determinants. Test \(B=UA^{-1}\) for integrality by adjugate divisibility. Every remaining \(B\) is unimodular and intertwines the two markings. Grouping systematic pairs by \(|\det A|\) lets one test many candidates at once with exact integer matrices. The implementation bounds intermediate products before using signed 64-bit arithmetic and rechecks each accepted isometry equation using unbounded integers.

Let \(H=B^TGB\), partitioned into two ordinary \(2\times2\) blocks per index. Read \(m=H_{33}\) in one-based coordinates and test \(2\le m\le5\), \(H_{bb}=mI\). Set \(F=H_{bt}\). Check \(Fi=iF\) and \(mH_{tt}=I+F^TF\). Thus for any systematic coordinate pair \((x,z)\), its physical coefficient coordinates are \((x,y)=(x,Fx+mz)\), and
\[
 q_G\big(B(x,z)\big)=(\|x\|^2+\|y\|^2)/m .
\]
The unitary congruence and physical distance are determined by the recovered matrices. Enumerate all \((x,y)\in\mathbb Z^4\) with \(\|x\|^2+\|y\|^2\le m^2\), filter by \(y-Fx\in m\mathbb Z^2\), and transport to written coordinates. Independently use a rational \(LDL^T\) decomposition of the original \(G\) and descend integer coordinates with exact squared-radius tests. The program requires equality of the two complete sets. The small cap and fixed modulus range make this a finite acquisition test. They give no universal cap for arbitrary presentations.

## Replay

From this directory with NumPy and SymPy installed, run

~~~sh
python3 -B solve.py mixed2.public.json mixed5.public.json seed14693.public.json
~~~

The command reads only public fixtures. To reproduce them separately run `python3 -B fixtures.py`.
