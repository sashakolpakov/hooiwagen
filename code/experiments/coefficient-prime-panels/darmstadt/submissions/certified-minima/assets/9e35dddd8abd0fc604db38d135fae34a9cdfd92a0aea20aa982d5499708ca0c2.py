"""Small exact reference for a cursor compatible with released closed_ball.cpp."""

from dataclasses import dataclass
from hashlib import sha256
from math import isqrt
import json


ORDER = "closed-ball-nearest-plus-minus-v1"
EOF = None
ROOT = ()


@dataclass(frozen=True)
class Geometry:
    scale: int
    cap: int
    weights: tuple
    upper: tuple

    def __post_init__(self):
        if self.scale <= 0 or self.cap <= 0 or not 1 <= self.n <= 256:
            raise ValueError("invalid dimensions, scale, or cap")
        if len(self.upper) != self.n or any(w <= 0 for w in self.weights):
            raise ValueError("invalid weights or triangle")
        if any(len(r) != self.n - i or r[0] != self.scale
               for i, r in enumerate(self.upper)):
            raise ValueError("invalid triangle")

    @property
    def n(self):
        return len(self.weights)

    @property
    def budget(self):
        return self.cap * self.scale**2

    def wire(self, limit):
        return "".join(
            " ".join(map(str, row)) + "\n" for row in
            ((self.n, self.scale, self.cap, limit), self.weights, *self.upper)
        ).encode()

    def digest(self):
        return sha256(ORDER.encode() + b"\n" + self.wire(0)).hexdigest()

    def center(self, path):
        i = self.n - len(path) - 1
        offset = sum(a*b for a, b in zip(self.upper[i][1:], reversed(path)))
        nearest = (-offset + self.scale//2)//self.scale
        return i, offset, nearest

    def state(self, path):
        if not isinstance(path, tuple) or len(path) > self.n:
            raise ValueError("invalid cursor")
        remaining = self.budget
        signed = False
        for depth, coeff in enumerate(path):
            if type(coeff) is not int or (not signed and coeff < 0):
                raise ValueError("invalid half-tree cursor")
            i, offset, _ = self.center(path[:depth])
            remaining -= (self.scale*coeff + offset)**2 * self.weights[i]
            if remaining < 0:
                raise ValueError("cursor outside exact lower-form ball")
            signed |= coeff != 0
        return remaining, signed

    def key(self, path):
        if path is EOF:
            return ((3, 0),)
        self.state(path)
        keys = []
        for depth, coeff in enumerate(path):
            nearest = self.center(path[:depth])[2]
            d = coeff - nearest
            keys.append((1, d) if d > 0 else (2, -d) if d < 0 else (0, 0))
        return tuple(keys)

    def after_subtree(self, cursor):
        """The first node to the right of the complete subtree at cursor."""
        self.state(cursor)
        for depth in reversed(range(len(cursor))):
            parent = cursor[:depth]
            remaining, signed = self.state(parent)
            i, offset, nearest = self.center(parent)
            radius = isqrt(remaining // self.weights[i])
            # ceil((-radius-offset)/scale) equals -floor((radius+offset)/scale).
            lo = -((radius + offset)//self.scale)
            hi = (radius - offset)//self.scale
            coeff = cursor[depth]
            if nearest <= coeff < hi:
                return parent + (coeff + 1,)
            if signed and coeff >= nearest and nearest > lo:
                return parent + (nearest - 1,)
            if signed and coeff < nearest and coeff > lo:
                return parent + (coeff - 1,)
        return EOF


@dataclass(frozen=True)
class Receipt:
    geometry: str
    begin: tuple
    requested_end: tuple | None
    next_cursor: tuple | None
    nodes: int
    leaves: tuple
    status: str


class _Stop(Exception):
    def __init__(self, next_cursor, status):
        self.next_cursor = next_cursor
        self.status = status


def segment(geometry, begin=ROOT, until=EOF, limit=None):
    """Walk [begin, until), stopping before the first uncharged visit."""
    if begin is EOF or geometry.key(begin) >= geometry.key(until):
        raise ValueError("expected a nonempty forward cursor range")
    if limit is not None and limit <= 0:
        raise ValueError("visit limit must be positive")

    nodes = 0
    leaves = []

    def walk(path, remaining, signed, resuming, bounded_right):
        nonlocal nodes
        depth = len(path)
        # The requested end takes precedence when it coincides with the guard.
        if bounded_right and depth == len(until):
            raise _Stop(path, "end")
        resuming = resuming and depth < len(begin)
        if not resuming:
            if nodes == limit:
                raise _Stop(path, "guard")
            nodes += 1
            if depth == geometry.n:
                leaves.append(path[::-1])
                return

        i, offset, nearest = geometry.center(path)
        positive = negative = 1

        def child(coeff, resume=False):
            cost = (geometry.scale*coeff + offset)**2 * geometry.weights[i]
            if cost > remaining:
                return False
            if signed or coeff >= 0:
                walk(path + (coeff,), remaining - cost, signed or coeff != 0,
                     resume, bounded_right and coeff == until[depth])
            return True

        if resuming:
            saved = begin[depth]
            child(saved, True)
            if saved > nearest:
                positive = saved - nearest + 1
            elif saved < nearest:
                positive = None
                negative = nearest - saved + 1
        elif not child(nearest):
            return

        if positive is not None:
            while child(nearest + positive):
                positive += 1
        if signed:
            while child(nearest - negative):
                negative += 1

    stop, status = EOF, "end"
    try:
        walk(ROOT, geometry.budget, False, bool(begin), until is not EOF)
    except _Stop as exc:
        stop, status = exc.next_cursor, exc.status
    if status == "end" and stop != until:
        raise AssertionError("a validated right boundary was missed")
    return Receipt(geometry.digest(), begin, until, stop, nodes, tuple(leaves), status)


def leaves_digest(leaves):
    payload = json.dumps(leaves, separators=(",", ":")).encode()
    return sha256(payload).hexdigest()
