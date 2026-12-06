"""Count and unrank budgeted F9 rotation arrays on a specified dependence class."""
from functools import cache
from itertools import product

from ternary_projective_window import ADD, MUL, INV, TRACE


@cache
def extend(basis, vector):
    """Return the unique reduced row basis after adjoining a column vector."""
    row = list(vector)
    pivots = [next(i for i, x in enumerate(v) if x) for v in basis]
    for pivot, other in zip(pivots, basis):
        coeff = MUL[2][row[pivot]]
        row = [ADD[x][MUL[coeff][y]] for x, y in zip(row, other)]
    if not any(row):
        return basis
    j = next(i for i, x in enumerate(row) if x)
    row = tuple(MUL[x][INV[row[j]]] for x in row)
    reduced = [
        tuple(ADD[x][MUL[MUL[2][other[j]]][y]] for x, y in zip(other, row))
        for other in basis
    ]
    reduced.append(row)
    reduced.sort(key=lambda v: next(i for i, x in enumerate(v) if x))
    return tuple(reduced)


class RotationArrayState:
    def __init__(self, symbols, price, blocks, cap, resolution):
        if blocks < 0 or cap < 0 or resolution < 1:
            raise ValueError('invalid array size, energy cap or resolution')
        self.blocks = blocks
        self.budget = resolution if cap else 0
        self.span = ()
        self.options = []
        for z in sorted(set(symbols)):
            self.span = extend(self.span, z)
            if price[z] <= cap:
                self.options.append((z, (resolution*price[z])//cap if cap else 0))
        self.ways = cache(self._ways)

    def _ways(self, length, remaining, basis):
        if len(self.span)-len(basis) > length:
            return 0
        if not length:
            return int(basis == self.span)
        return sum(self.ways(length-1, remaining-cost, extend(basis,z))
                   for z,cost in self.options if cost <= remaining)

    def count(self):
        return self.ways(self.blocks, self.budget, ())

    def unrank(self, index):
        if not 0 <= index < self.count():
            raise IndexError(index)
        basis, remaining = (), self.budget
        result = []
        for length in range(self.blocks,0,-1):
            for z,cost in self.options:
                if cost > remaining:
                    continue
                new_basis = extend(basis,z)
                n = self.ways(length-1, remaining-cost, new_basis)
                if index < n:
                    result.append(z)
                    basis, remaining = new_basis, remaining-cost
                    break
                index -= n
        return tuple(result)


def demo():
    # Exact coupled projected energies on integer pairs with given trits.
    # x²+xy+y² ≥ (x²+y²)/2 and the centered lifts give cost ≤3.
    d = {}
    for delta in product(range(3), repeat=2):
        d[delta] = min(x*x+x*y+y*y for x,y in product(range(-2,3), repeat=2)
                       if (x%3, y%3)==delta)
    symbols = list(product(range(9), repeat=2))
    price = {z:sum(d[tuple(TRACE[MUL[t][x]] for x in z)] for t in range(1,9))
             for z in symbols}
    for cap, res in ((0,7),(10,16),(18,4),(18,16),(25,64)):
        state = RotationArrayState(symbols, price, 2, cap, res)
        # Independent enumerator uses the two-by-two determinant for spanning.
        direct = []
        for u,v in product(symbols, repeat=2):
            if MUL[u[0]][v[1]] == MUL[u[1]][v[0]]:
                continue
            if max(price[u],price[v]) > cap or not cap:
                continue
            if res*price[u]//cap + res*price[v]//cap <= res:
                direct.append((u,v))
        assert state.count()==len(direct)
        assert all(state.unrank(i)==word for i,word in enumerate(direct))
        print(f'cost cap {cap}, resolution {res}, normalized support {len(direct)}')
    # The DP counts a longer array family without enumerating all 81^16 tuples.
    state = RotationArrayState(symbols, price, 16, 42, 42)
    count = state.count()
    for index in (0,count//2,count-1):
        assert sum(price[z] for z in state.unrank(index)) <= 42
    print(f'16 blocks, exact cost 42: {count} spanning arrays; {state.ways.cache_info().currsize} count states')


if __name__ == '__main__':
    demo()
