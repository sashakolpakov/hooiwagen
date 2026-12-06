"""Finite additive boxes for conductor joins. Each axis includes both endpoints."""

from dataclasses import dataclass


@dataclass(frozen=True)
class ModularBox:
    start: int
    axes: tuple[tuple[int, int], ...]

    @classmethod
    def make(cls, p, start=0, axes=()):
        """Normalize signed steps and combine parallel axes without changing the set."""
        lengths = {}
        for step, width in axes:
            if width < 0:
                raise ValueError("box widths must be nonnegative")
            step %= p
            if step == 0 or width == 0:
                continue
            if step > p // 2:
                start += step * width
                step = p - step
            lengths[step] = lengths.get(step, 0) + width
        if any(width >= p - 1 for width in lengths.values()):
            return cls(0, ((1, p - 1),))
        return cls(start % p, tuple(sorted(lengths.items())))

    def shifted(self, p, offset):
        return ModularBox.make(p, self.start + offset, self.axes)

    def minus_progression(self, p, start, step, width):
        return ModularBox.make(p, self.start - start, (*self.axes, (-step, width)))

    def representation(self, p, residue):
        """Find coordinates in the normalized box, or certify that the residue is absent."""
        delta = (residue - self.start) % p
        if delta == 0:
            return (0,) * len(self.axes)
        if not self.axes:
            return None
        if len(self.axes) == 1:
            step, width = self.axes[0]
            coordinate = delta * pow(step, -1, p) % p
            return (coordinate,) if coordinate <= width else None
        if len(self.axes) == 2:
            coordinates = self._two_coordinates(p, delta)
        elif len(self.axes) == 3:
            coordinates = self._three_coordinates(p, delta)
        else:
            coordinates = self._integer_coordinates(p, delta)
        if coordinates is not None:
            total = sum(x * step for x, (step, _) in zip(coordinates, self.axes))
            if total % p != delta or any(x < 0 or x > width for x, (_, width) in zip(coordinates, self.axes)):
                raise AssertionError("incorrect modular box coordinates")
        return coordinates

    def _two_coordinates(self, p, delta):
        (step, width), (other_step, other_width) = self.axes
        inverse = pow(other_step, -1, p)
        slope = -step * inverse % p
        offset = delta * inverse % p
        # Given coordinate i, the other coordinate is (slope*i + offset) mod p.
        # Adding p-1-other_width crosses a multiple of p exactly on a miss.
        def hits(length):
            misses = (_floor_sum(length, p, slope, offset + p - 1 - other_width)
                      - _floor_sum(length, p, slope, offset))
            return length - misses

        if hits(width + 1) == 0:
            return None
        low, high = 0, width
        while low < high:
            middle = (low + high) // 2
            if hits(middle + 1):
                high = middle
            else:
                low = middle + 1
        return low, (slope * low + offset) % p

    def _three_coordinates(self, p, delta):
        # First price two-dimensional slices. A narrow axis can be exhausted;
        # on a wide axis the three initial probes only supply positive witnesses.
        pivot = min(range(3), key=lambda i: self.axes[i][1])
        step, width = self.axes[pivot]
        pair = ModularBox(0, self.axes[:pivot] + self.axes[pivot + 1:])
        narrow = width <= 16
        probes = range(width + 1) if narrow else (0, width // 2, width)
        for value in probes:
            result = pair._two_coordinates(p, (delta - step * value) % p)
            if result is not None:
                return result[:pivot] + (value,) + result[pivot:]
        if narrow:
            return None
        return self._integer_coordinates(p, delta)

    def _integer_coordinates(self, p, delta):
        try:
            import z3
        except ImportError as error:
            raise RuntimeError("install z3-solver to query modular boxes of rank three or higher") from error
        solver = z3.SolverFor("QF_LIA")
        coords = [z3.Int(f"box_x{i}") for i in range(len(self.axes))]
        quotient = z3.Int("box_quotient")
        total = sum(x * step for x, (step, _) in zip(coords, self.axes))
        max_total = sum(step * width for step, width in self.axes)
        solver.add(total == delta + p * quotient, quotient >= 0, quotient <= max_total // p)
        for x, (_, width) in zip(coords, self.axes):
            solver.add(x >= 0, x <= width)
        verdict = solver.check()
        if verdict == z3.unsat:
            return None
        if verdict != z3.sat:
            raise RuntimeError(f"undecided integer box query: {solver.reason_unknown()}")
        model = solver.model()
        return tuple(model[x].as_long() for x in coords)


def _floor_sum(length, modulus, slope, offset):
    """Sum floor((slope*i+offset)/modulus) over 0 <= i < length."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += quotient * length * (length - 1) // 2
        quotient, offset = divmod(offset, modulus)
        total += quotient * length
        height = slope * length + offset
        if height < modulus:
            return total
        length, offset = divmod(height, modulus)
        modulus, slope = slope, modulus
