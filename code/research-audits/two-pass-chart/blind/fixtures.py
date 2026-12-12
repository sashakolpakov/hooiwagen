"""Create the three fixed public Grams. This module is not used by the solver."""
import json
import random
from pathlib import Path

from sympy import Matrix, diag, eye, zeros

ROOT = Path(__file__).resolve().parent
i = Matrix([[0, -1], [1, 0]])
J0 = diag(i, i)


def change(steps):
    S = eye(4)
    for order in steps:
        for target, donor, sign in order:
            S[:, target] += sign * S[:, donor]
    return S


def prepare(name, m, a, b, steps):
    F = a * eye(2) + b * i
    physical = eye(2).row_join(zeros(2)).col_join(F.row_join(m * eye(2)))
    H = physical.T * physical / m
    S = change(steps)
    G = S.T * H * S
    J = S.inv() * J0 * S
    matrices = {"G": G, "J": J, "J0": J0}
    public = {k: [[int(x) for x in row] for row in v.tolist()]
              for k, v in matrices.items()}
    (ROOT / (name + ".public.json")).write_text(json.dumps(public, indent=2) + "\n")
    singleton = sum(sum(abs(x) for x in S[:, j]) == 1 for j in range(4))
    pure = sum(any(all(x == 0 for x in S[2*k:2*k+2, j]) for k in (0, 1))
               for j in range(4))
    return {"fixture": name, "native_singleton_matches": singleton,
            "raw_columns_on_one_systematic_track": pure}


def main():
    order = [(j, j ^ 2, 1) for j in (0, 2, 3, 1)]
    fixed = [order, order]
    rng = random.Random(14693)
    random_steps = []
    for _ in range(2):
        targets = list(range(4))
        rng.shuffle(targets)
        random_steps.append([(j, rng.choice([k for k in range(4) if k != j]),
                              rng.choice((-1, 1))) for j in targets])
    rows = [prepare("mixed2", 2, 1, 2, fixed), prepare("mixed5", 5, 2, 5, fixed),
            prepare("seed14693", 5, 2, 5, random_steps)]
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
