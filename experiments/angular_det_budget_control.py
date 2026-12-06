"""Exact inverse-trace commit choices for a full determinant target."""

from collections import Counter

from flint import arb, fmpq, fmpq_mat
from normalized_spectral_prefix_source import chart_fits
from overflow_vector_source import trace
from spectral_chart_priority import InputCharts


def run():
    n, p, omega, e, cap = 8, 337, 191, 6, 45
    raw = InputCharts(n, p, omega, e, cap, 1, 1)
    rich = InputCharts(n, p, omega, e, cap, 2, 2)
    work = Counter()
    small = {row[3:6]: row[-1] for row in chart_fits(raw, set(), work)}
    large = {row[3:6]: row[-1] for row in chart_fits(rich, set(), work)}
    assert small.keys() == large.keys()
    drops = {k: matrix - large[k] for k, matrix in small.items() if matrix != large[k]}
    current = sum(small.values(), fmpq_mat(n, n))
    good = sum(large.values(), fmpq_mat(n, n))
    target = p * p * (fmpq(3) ** n)
    assert current.det() > target > good.det()
    print(
        f"paid menu={dict(work)}, usable options={len(drops)}, "
        f"initial det-root={((arb(current.det() / p**2).log() / n).exp()).str(12)}, "
        f"target det-root=3, full-choice det-root={((arb(good.det() / p**2).log() / n).exp()).str(12)}"
    )
    commits = []
    for budget in (1, 2, 4, 8):
        while current.det() > target:
            need = 1 - target / current.det()
            metric = current.inv()
            ordered = sorted(((-trace(metric * d), k) for k, d in drops.items()))
            chosen = ordered[:budget]
            gain = -sum(x for x, k in chosen)
            if gain < need:
                print(
                    f"budget={budget} exact failure: gain={float(gain):.8f}, need={float(need):.8f}"
                )
                break
            for _, key in chosen:
                commits.append(key)
                current -= drops.pop(key)
            print(
                f"budget={budget}, cumulative commits={len(commits)}, gain={float(gain):.8f}, "
                f"det-root={(arb(current.det() / p**2).log() / n).exp().str(12)}"
            )
        if current.det() <= target:
            break
    assert current.det() <= target


if __name__ == "__main__":
    run()
