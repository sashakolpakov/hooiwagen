# Acquire a wide-carry trajectory from aggregate donor counts

Consider independently priced scalar replicas from [terminal sampling](REPLICA_TERMINAL_SAMPLING.md). The arithmetic trajectory starts at \(d_0=0\) and has
\[
             d_{j+1}=k_jd_j+e_j,\qquad -E_j\le e_j\le E_j .
\]
Each record retains its actual physical parent, grade, scalar score and source constraints. The first row at zero gives an original native word. The remaining rows may be foreign. Give each donor replica \(j\) a certified uniform upper bound \(C_j\ge1\) on the number of its records at any one scalar, and give the terminal source an analogous bound \(C_T\). The named first row at zero can be checked once. This method uses exact interval counts in the other donor sources and exact terminal counts with the current carry prefix. It requires no written list of their occupied scalar labels.

## A lower count using only interval deficits

For a cell \(P\), fix an initial sequence of carry digits and restrict the next digit to a contiguous integer interval. Larger suffixes remain free in their written digit alphabets. The cell may also retain all static physical guards. Let \(T(P)\) be its exact terminal mass. At ancestor \(j\), take any prescribed scalar hull \(J_j(P)\) containing the projections of the cell. In the descent below use the interval between their minimal and maximal values. Let \(A_j(P)\) count the actual donor records in this hull. Its capacity deficit is
\[
               \Delta_j(P)=C_j|J_j(P)|-A_j(P).
\]
Every absent scalar consumes \(C_j\) of the deficit. So at most \(\lfloor\Delta_j(P)/C_j\rfloor\) scalars of that hull are absent.

For any fixed ancestor key, the possible terminal scores use only the suffix digits of the trajectory. Each key therefore accounts for at most
\[
                 W_j=C_T\prod_{i\ge j}(2E_i+1)
\]
terminal records. This cap is valid even when some proper trajectories fail their intermediate source guards. A union bound gives the certified lower count
\[
              L(P)=T(P)-\sum_j W_j\left\lfloor\frac{\Delta_j(P)}{C_j}\right\rfloor
\]
for full available trajectories. Exact counts that rule out all terminal records, or all ancestor records in a necessary hull, certify an empty cell. A nonpositive lower count on a cell with nonempty marginals leaves that cell unresolved. Tighter caps from a written smaller suffix alphabet can replace the global \(W_j\) while keeping them fixed during that descent.

## A positive count pays a complete path

Assume the carries obey \(2E_i<k_i\). Split the earliest digit whose interval has more than one value. For every ancestor that uses this digit, the two sibling hulls are disjoint. A difference of one in the split digit contributes the following radix product, while all possible differences in later digits contribute at most that product minus one, by \(2E_i\le k_i-1\). Both hulls lie in the parent hull and can be clipped by the exterior caps. Capacity deficits of disjoint subintervals add, and every pointwise deficit is nonnegative. The two rounded missing-key bounds therefore sum to at most the parent missing-key bound.

Earlier ancestors have a scalar fixed in both siblings. If any of their keys were absent, its penalty \(W_j\) would already dominate \(T(P)\), so a positive parent has every such key occupied. Their charges are zero throughout the split. Terminal cells partition the actual terminal population by reverse uniqueness, giving \(T(P)=T(P_L)+T(P_R)\). Combining these facts gives
\[
                   L(P_L)+L(P_R)\ge L(P).
\]
At least one sibling of a positive parent is positive. Price children until one succeeds. Continuing through midpoint digit splits uses at most two tested cells per bit of carry rank. At a terminal singleton every ancestor is occupied, since an absent key would force a nonpositive count. One exact rank draw among the records at the selected terminal scalar gives its physical lift. Query the selected ancestor keys for one physical record each. The result is an actual complete trajectory found without programming a donor availability cover. The draw is normalized on the selected scalar, and the algorithm finds one trajectory.

The only new terminal restriction at a split is a quotient interval for the earliest nonfixed digit. With the lower digits' carry remainder guard, this is a numerical interval on the final score. For common radix this is the interval rule in [width-free terminal sampling](REPLICA_TERMINAL_SAMPLING.md#wide-carry-windows-as-an-orthogonal-range-query). For varying radices use the corresponding product and signed remainder bound. All static modular indexes can be reused. Later donor hull counts are individual exact scalar-window calls. Numeric interval width affects bit arithmetic and the number of splits, independent of the numerical number of terminal labels.

## Acquire a useful view before the key is known

One concrete way to get a small cap is to choose a fixed actual left half and take at most one right physical record per scalar in its window. When the arm supports are separated, keeping a designated right representative preserves presence in that left view. More general support guards must be applied before designating the representative. Sorted actual right keys then price any interval on the resulting donor discrepancy, with capacity one. This does not require listing a wide root sumset. A static terminal range index can price all candidate left rows in its current tile, and the acquisition can stop at the first row whose aggregate count exceeds the missing-donor charge. Every failed view or indexed tile remains charged.

The method works with larger proven integer capacities. On an unambiguous fixed-parity chart at the first cap with one sign orientation, the scalar can be injective without explicitly suppressing repeated root labels. The cap must hold throughout the tested hull. An unsupported assumption of injectivity cannot justify capacity deficits. An actual overfull interval at a first-cap test can itself provide a collision certificate, by splitting the interval by exact counts down to one overfull scalar and recovering two distinct parents.

## Exact control

Run `python3 experiments/replica_capacity_descent.py`. The input is \(n=16,p=1153,\omega=194\). Use common radix nine, carry error two and exterior score cap 50. The first physical cohort has grade four and the later two have grade eight, with literal separation of their occupied coordinate lanes. The middle stage tests actual view footprints in input order and finds, on its second trial, a fixed-left view having four of its five possible donor keys. It uses the count and keeps the identity of the missing key unqueried. The terminal stage indexes one actual tile and selects its first left row with enough exact terminal mass. The cap-one terminal slice has 14 records, and the initial loss charge for one possible missing donor is five. Thus the root lower mass is nine.

Seven charged digit-prefix cells and six aggregate middle interval counts descend to \((0,-2,-20)\). One terminal rank and one named middle read give the actual trajectory. Its first word is \(1+X-X^6+X^{13}\), which has original energy four and zero native checksum. The later parents have energy eight. The independent audit later sees the actual occupied middle keys \(-2,-1,1,2\). It takes no part in choosing or pricing the path. Only one terminal tile is indexed, at 1,371 index memberships, 849 range-node visits and 33 signed range queries. The replay also charges 2,130 physical half records and 3,250 placements. The prior whole-source width-free setup on these tapes built 56,852 index memberships. The selected-chart search here finds one trajectory and therefore pays for a smaller output than that whole-source normalization.

The replay checks the mixed-radix lower-count descent independently on 180 explicit random finite tables, with nonunit integer capacities, zero donor keys and variable radix lengths. It certifies 117 positive sources and checks all 683 of their paid splits. The remaining 63 sources are left unresolved. The exact arithmetic conditions still leave a coverage question on arbitrary dense inputs. Positive compound count, affordable actual interval prices and certified local capacities are the sufficient conditions proved here.
