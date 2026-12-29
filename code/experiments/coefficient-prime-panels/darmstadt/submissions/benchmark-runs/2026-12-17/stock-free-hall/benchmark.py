"""Produce a signed Hooiwagen benchmark receipt from a literal organizer HNF."""
import argparse
from contextlib import nullcontext
from hashlib import sha256
import json
import os
from math import factorial
from pathlib import Path
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from hall_assessment import PI_DIGITS, svp_limit
from verification import Basis, cyclotomic, parse_vector, vector_text, wire_bytes


def cpu_time():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime


def digest(data):
    return sha256(data).hexdigest()


def sources(wide_rows=False, wide_search=False, gmp_rows=False):
    native = HERE / "rank320-425-0-certified-head"
    preparer = "gram_gmp_rows.cpp" if gmp_rows else "gram_fast_wide_rows.cpp" if wide_rows else "gram_fast.cpp"
    observer = HERE / "observed_tours_wide_rows.cpp" if wide_search else native / "observed_rect.cpp"
    included = HERE / "gram_fast_wide_rows.cpp" if wide_search else native / "gram_rect.cpp"
    programs = {"prepare": HERE / preparer, "observe": observer}
    paths = [*programs.values(), included]
    return programs, {path.name: digest(path.read_bytes()) for path in paths}


_COL_PERM = None
_COL_INV = None

def set_col_perm(perm):
    global _COL_PERM, _COL_INV
    if perm is None:
        _COL_PERM, _COL_INV = None, None
        return
    _COL_PERM = list(perm)
    _COL_INV = [0]*len(perm)
    for i,p in enumerate(_COL_PERM): _COL_INV[p]=i

def _permute_rows(rows):
    if _COL_PERM is None: return rows
    return [[row[_COL_PERM[c]] for c in range(len(row))] for row in rows]

def _unpermute_rows(rows):
    if _COL_INV is None: return rows
    return [[row[_COL_INV[c]] for c in range(len(row))] for row in rows]

def frame_text(rows):
    return ("".join(" ".join(map(str, row)) + "\n" for row in _permute_rows(rows))).encode()


def verified_frame(raw, basis, support):
    rows = _unpermute_rows([list(map(int, line.split())) for line in raw.splitlines()])
    if len(rows) != support or any(len(row) != support for row in rows):
        raise ValueError("Worker returned an incomplete physical basis")
    if abs(fmpz_mat(rows).det()) != basis.column[0]:
        raise ValueError("Returned basis has the wrong determinant")
    for row in rows:
        basis.verify(row + [0]*(basis.rank-support))
    return rows


def execute(command, deadline, payload=None, trace_path=None):
    start, wall = cpu_time(), time.monotonic()
    remaining = deadline - wall
    if remaining <= 0:
        if trace_path is not None:
            trace_path.touch()
        return None, b"", b"", 0.0, 0.0
    trace = trace_path.open("wb") if trace_path is not None else nullcontext(subprocess.PIPE)
    try:
        with trace as sink:
            proc = subprocess.run(command, input=payload, stdout=subprocess.PIPE, stderr=sink, timeout=remaining)
            status, stdout, stderr = proc.returncode, proc.stdout, proc.stderr
    except subprocess.TimeoutExpired as error:
        status, stdout, stderr = None, error.stdout or b"", error.stderr or b""
    except OSError as error:
        status, stdout, stderr = 127, b"", str(error).encode()
        if trace_path is not None:
            trace_path.write_bytes(stderr)
    if trace_path is not None:
        stderr = trace_path.read_bytes()
    return status, stdout, stderr, cpu_time() - start, time.monotonic() - wall


def lift(rows, old, new):
    lifted = []
    for head, *tail in rows:
        scalar, remainder = divmod(head - sum(a*x for a, x in zip(old[1:], tail)), old[0])
        if remainder:
            raise ValueError("Saved precision stage failed auxiliary HNF membership")
        first = scalar * new[0] + sum(a*x for a, x in zip(new[1:], tail))
        lifted.append([first, *tail])
    return lifted


def prepare(basis, support, worker, deadline, metric=0, progress=False, resume=None):
    """Keep integral HNF addresses while revealing more modulus bits."""
    n, bits = support, basis.column[0].bit_length()
    original = basis.column[:n]
    shift = max(bits - 25, 0)
    column = [x >> shift for x in original]
    rows = [[value, *(int(j == i) for j in range(1, n))] for i, value in enumerate(column)]
    header = f"{n} 3 4 {metric} 0 500000\n".encode()
    accepted, trials = None, []
    step, consecutive = int(os.environ.get("BENCH_PREP_STEP", "25") or 25), 0
    prep_step_max = int(os.environ.get("BENCH_PREP_STEP_MAX", "25") or 25)
    if resume is not None:
        accepted, step = resume
        previous_shift, previous_column, previous_rows = accepted
        shift = max(0, previous_shift-step)
        column = [x >> shift for x in original]
        rows = lift(previous_rows, previous_column, column)
    while True:
        status, stdout, stderr, cpu, wall = execute([str(worker)], deadline, header + frame_text(rows))
        trials.append(dict(bits=bits-shift, status=status, cpu=cpu, wall=wall,
                           diagnostic=stderr.decode(errors="replace").strip()))
        if progress:
            print(json.dumps(dict(stage="preparation", **trials[-1])), file=sys.stderr, flush=True)
        if status is None:
            return None, trials, "wall limit during basis preparation", accepted
        if status != 0:
            if accepted is None or accepted[0] - shift <= 1:
                return None, trials, "arithmetic guard during basis preparation", accepted
            previous_shift, previous_column, previous_rows = accepted
            step = max(1, (previous_shift - shift) // 2)
            consecutive = 0
            shift = previous_shift - step
            column = [x >> shift for x in original]
            rows = lift(previous_rows, previous_column, column)
            continue
        rows = _unpermute_rows([list(map(int, line.split())) for line in stdout.splitlines()])
        if len(rows) != n or any(len(row) != n for row in rows):
            raise ValueError("Precision worker returned malformed rows")
        if shift == 0:
            # Search runs in natural coordinates; the permutation (if any)
            # affected only the preparation reduction order above.
            return ("".join(" ".join(map(str, row)) + "\n" for row in rows)).encode(), trials, None, None
        accepted = shift, column, rows
        consecutive += 1
        if consecutive == 8:
            step, consecutive = min(prep_step_max, step + max(1, step // 4)), 0
        shift = max(0, shift - step)
        new = [x >> shift for x in original]
        rows = lift(rows, column, new)
        column = new


def save_auxiliary_checkpoint(output, accepted):
    shift, column, rows = accepted
    det = abs(fmpz_mat(rows).det())
    if det != column[0]:
        raise ValueError("Precision checkpoint has the wrong determinant")
    lift(rows, column, column)
    frame = frame_text(rows)
    (output/"precision-checkpoint.basis").write_bytes(frame)
    return dict(shift=shift, modulus_bits=column[0].bit_length(), sha256=digest(frame))


def load_auxiliary_checkpoint(result_path, basis, support, metric):
    wire = result_path.read_bytes()
    receipt = json.loads(wire)
    checkpoint = receipt["auxiliary_checkpoint"]
    if (receipt["input_sha256"], receipt["support"], receipt["metric"]) != (basis.sha, support, metric):
        raise ValueError("Precision checkpoint came from a different input, support or metric")
    shift = checkpoint["shift"]
    if type(shift) is not int or not 0 < shift < basis.column[0].bit_length():
        raise ValueError("Invalid precision checkpoint shift")
    frame = (result_path.parent/"precision-checkpoint.basis").read_bytes()
    if digest(frame) != checkpoint["sha256"]:
        raise ValueError("Precision checkpoint SHA mismatch")
    rows = [list(map(int, line.split())) for line in frame.splitlines()]
    if len(rows) != support or any(len(row) != support for row in rows):
        raise ValueError("Invalid precision checkpoint dimensions")
    column = [x >> shift for x in basis.column[:support]]
    if column[0].bit_length() != checkpoint["modulus_bits"] or abs(fmpz_mat(rows).det()) != column[0]:
        raise ValueError("Precision checkpoint has the wrong determinant or precision")
    lift(rows, column, column)
    missing = receipt["preparation"][-1]["bits"] - column[0].bit_length()
    return ((shift, column, rows), min(25, max(1, missing))), digest(wire)


def native_events(trace, basis, columns):
    events = []
    for raw in trace.splitlines(keepends=True):
        if not raw.endswith(b"\n"):
            continue
        parts = raw.split()
        if not parts:
            continue
        if parts[0] == b"phase":
            q, cpu, wall = int(parts[4]), float(parts[5]), float(parts[6])
            row, turn, coordinates = int(parts[7]), int(parts[8]), parts[11:]
        elif parts[0] == b"physical":
            q, cpu, wall = int(parts[5]), float(parts[6]), float(parts[7])
            row, turn, coordinates = int(parts[8]), 0, parts[9:]
        else:
            continue
        word = list(map(int, coordinates))
        expected = basis.rank if parts[0] == b"phase" else columns
        if len(word) != expected:
            raise ValueError("Observed word has the wrong number of physical coordinates")
        if _COL_PERM is not None and len(word) == len(_COL_PERM):
            word = _unpermute_rows([word])[0]
        word.extend([0]*(basis.rank-expected))
        q, t0 = basis.verify(word, q)
        events.append(dict(q=q, t0=t0, word=word, cpu=cpu, wall=wall, row=row,
                           rotation=turn, tour=int(parts[1]), window=int(parts[2]),
                           kind=parts[0].decode()))
    return events


def priced_prefix(basis, cap, margin):
    """Use Blichfeldt's Hermite bound on the literal even-coordinate prefixes."""
    pi, scale = int(PI_DIGITS), 10**(len(PI_DIGITS)-1)
    top = basis.rank//2
    square = basis.column[0]**2

    def sufficient(half_rank):
        even_rank = 2*half_rank
        return (pi*cap)**even_rank > (2*scale)**even_rank * factorial(half_rank+1)**2 * square

    # The ratio between consecutive tests increases the left-to-right quotient
    # by (pi*cap/(2*scale*(half_rank+2)))**2.
    if pi*cap <= 2*scale*(top+2) or not sufficient(top):
        return basis.rank, None
    left, right = 1, top
    while left < right:
        middle = (left+right)//2
        if sufficient(middle):
            right = middle
        else:
            left = middle+1
    first = 2*left
    return min(basis.rank, first+margin), first


def phase_grades(word, coefficients, order):
    """Yield each grade and the current coefficient buffer for immediate readout."""
    sparse = [(i, c) for i, c in enumerate(coefficients) if c]
    rank = len(word)
    current = word
    if 2*len(sparse) > rank:
        for _ in range(order):
            yield sum(c*c for c in current), 0, current
            tail = current[-1]
            current = [x-tail*c for x, c in zip([0, *current[:-1]], coefficients)]
        if current != word:
            raise ValueError("Organizer cyclotomic phase did not close")
        return

    current = word[:]
    origin = 0
    q = sum(c*c for c in word)
    for _ in range(order):
        yield q, origin, current
        origin = origin-1 if origin else rank-1
        tail = current[origin]
        if not tail:
            continue
        q -= tail*tail
        current[origin] = 0
        for index, coefficient in sparse:
            position = origin+index
            if position >= rank:
                position -= rank
            before = current[position]
            change = -tail*coefficient
            q += change*(2*before+change)
            current[position] = before+change
    if current[origin:]+current[:origin] != word:
        raise ValueError("Organizer cyclotomic phase did not close")


def read_phases(donor, polynomial, basis, bands):
    caps = {name: (low, cap) for name, (low, cap) in bands.items() if low < cap}
    best = {}
    if not caps:
        return best
    word = donor["word"]
    period = len(polynomial)
    prime = basis.index == period and all(c == 1 for c in polynomial)
    twice_prime = basis.index == 2*period and all(c == (-1)**i for i, c in enumerate(polynomial))
    cyclic = prime or twice_prime
    if cyclic:
        cycle = list(word)
        if twice_prime:
            cycle[1::2] = [-c for c in cycle[1::2]]
        cycle.append(0)
        total, square = sum(cycle), sum(c*c for c in cycle)
        # Rotating the redundant coefficient cycle is a permutation. Subtracting
        # its last coefficient chooses the physical representative of degree < p-1.
        # For the doubled conductor the remaining phases repeat with opposite sign.
        observations = ((square - 2*total*last + period*last*last, last, cycle)
                        for last in reversed(cycle))
    else:
        observations = phase_grades(word, polynomial[:-1], basis.index)
    for turn, (q, origin, physical) in enumerate(observations):
        improved = [name for name, (low, cap) in caps.items() if low < q <= cap]
        if not improved:
            continue
        if cyclic:
            omitted = origin
            current = [physical[(i-turn) % period] - omitted for i in range(len(word))]
            if twice_prime:
                current = [-c if (i+turn) % 2 else c for i, c in enumerate(current)]
        else:
            current = physical[origin:]+physical[:origin]
        _, t0 = basis.verify(current, q)
        picked = dict(q=q, t0=t0, word=current, rotation=turn, kind="exact phase",
                      donor_q=donor["q"], donor_row=donor["row"],
                      tour=donor["tour"], window=donor["window"])
        for name in improved:
            best[name] = picked
            caps[name] = (caps[name][0], q-1)
    return best


def live_phase_layout(index, polynomial):
    """Return the signed cycle length and omitted-block width."""
    twice = index % 2 == 0
    cycle = index//2 if twice else index
    stride = cycle-len(polynomial)+1
    if not 0 < stride < cycle or cycle % stride or cycle//stride < 3:
        return None
    for i, coefficient in enumerate(polynomial):
        expected = 0 if i % stride else (-1 if twice and (i//stride) % 2 else 1)
        if coefficient != expected:
            return None
    return (-cycle if twice else cycle), stride


def search(args, original, polynomial, frame, worker, deadline, report, other_target=None,
           observe_caps=None):
    n = original.rank
    support = args.support
    low, cap = report["target"]
    if cap <= low:
        return "empty requested norm band"
    cycle = original.index if cyclotomic(original.index) == (1,)*original.index else 0
    live_layout = None
    if args.wide_search and getattr(args, "live_prime_phase", False):
        live_layout = live_phase_layout(original.index, polynomial)
    window_order = getattr(args, "window_order", "ascending")
    if args.wide_search:
        cycle = 0
    columns = support if args.wide_search else n
    shared = observe_caps is not None
    native_caps = observe_caps if shared else (low, cap)
    best = None
    ramp = getattr(args, "delta_ramp_values", None)
    for stage_i, width in enumerate(dict.fromkeys(min(w, support) for w in args.widths)):
        if time.monotonic() >= deadline:
            return "wall limit before next search stage"
        stage = args.output/f"width-{width}"
        stage.mkdir()
        delta_num = ramp[min(stage_i, len(ramp) - 1)] if ramp else 995
        settings = [delta_num, 1000, args.native_metric, width, args.tours, args.nodes, *native_caps]
        if args.wide_search:
            parameters = [support, *settings]
            physical = frame
        else:
            parameters = [support, n, *settings, cycle]
            padded = [list(map(int, line.split())) + [0]*(n-support) for line in frame.splitlines()]
            physical = frame_text(padded)
        payload = (" ".join(map(str, parameters)) + "\n").encode() + physical
        command = [str(worker), str(stage.resolve())]
        if args.centered_cycle is not None or live_layout:
            command.append(str(args.centered_cycle or 0))
        if live_layout:
            command.extend(map(str, live_layout))
        if window_order in ("spread", "bitrev"):
            command.append(window_order)
        code, terminal, trace, cpu, wall = execute(command, deadline,
                                                  payload, stage/"trace.log")

        check_cpu, check_wall = cpu_time(), time.monotonic()
        events = native_events(trace, original, columns)
        chosen = report["qualifier"] if shared else None
        target_cap = min(cap, chosen["q"]-1) if chosen is not None else cap
        raw = min((event for event in events if low < event["q"] <= target_cap),
                  key=lambda event: event["q"], default=None)
        if raw is not None:
            chosen = dict(raw, width=width)
        if events:
            observed = min(events, key=lambda event: event["q"])
            if best is None or observed["q"] < best["q"]:
                best = observed
            donor = min((event for event in events if event["kind"] == "physical"),
                        key=lambda event: event["q"], default=observed)
            bands = {"target": (low, chosen["q"]-1 if chosen else cap)}
            previous_phase = report.get("best_phase", best)
            bands["best"] = (0, min(best["q"], previous_phase["q"])-1)
            cross = None
            if other_target is not None:
                lower, upper = other_target
                cross = report.get("cross_qualifier")
                if cross is not None:
                    upper = min(upper, cross["q"]-1)
                improved_cross = min((event for event in events if lower < event["q"] <= upper),
                                     key=lambda event: event["q"], default=None)
                if improved_cross is not None:
                    cross = dict(improved_cross, width=width)
                    upper = cross["q"]-1
                bands["cross"] = (lower, upper)
            priced = read_phases(donor, polynomial, original, bands)
            if "target" in priced:
                chosen = dict(priced["target"], width=width)
            if "best" in priced:
                report["best_phase"] = dict(priced["best"], width=width)
            if "cross" in priced:
                cross = dict(priced["cross"], width=width)
            if cross is not None:
                report["cross_qualifier"] = cross
        if chosen is not None:
            report["qualifier"] = chosen
        finished = chosen is not None and (not shared or report.get("cross_qualifier") is not None)
        item = dict(width=width, status=code, cpu=cpu, wall=wall, parameters=parameters,
                    input_sha256=digest(payload), trace_sha256=digest(trace), events=len(events))
        if live_layout:
            item["live_prime_cycle"], item["live_phase_stride"] = live_layout
        if window_order in ("spread", "bitrev"):
            item["window_order"] = window_order
        if not finished and code == 0:
            rows = [list(map(int, line.split())) for line in terminal.splitlines()]
            if len(rows) != support or any(len(row) != columns or any(row[support:]) for row in rows):
                raise ValueError("Returned basis left the chosen physical prefix")
            if _COL_PERM is not None and columns == len(_COL_PERM):
                rows = _unpermute_rows(rows)
            frame = frame_text([row[:support] for row in rows])
            verified_frame(frame, original, support)
            (stage/"terminal.basis").write_bytes(frame)
            item["terminal_basis_sha256"] = digest(frame)
        if code != 0 and args.wide_search:
            checkpoints = []
            for path in stage.glob("tour-*.basis"):
                suffix = path.stem.removeprefix("tour-")
                if suffix.isascii() and suffix.isdecimal() and path.is_file():
                    tour = int(suffix)
                    if 0 < tour <= args.tours:
                        checkpoints.append((tour, path))
            if checkpoints:
                tour, checkpoint = max(checkpoints)
                raw_checkpoint = checkpoint.read_bytes()
                verified_frame(raw_checkpoint, original, support)
                item["guard_checkpoint"] = dict(tour=tour, file=checkpoint.name,
                                               sha256=digest(raw_checkpoint))
        item["verification_and_phase_cpu"] = cpu_time()-check_cpu
        item["verification_and_phase_wall"] = time.monotonic()-check_wall
        report["stages"].append(item)
        if args.progress:
            print(json.dumps(dict(stage="search", target=report["target"], **item)), file=sys.stderr, flush=True)
        report["best_native"] = best
        if finished:
            return "verified qualifiers in both halls" if shared else "verified qualifier"
        if code is None:
            return "wall limit during search"
        if code != 0:
            return "native arithmetic guard during search"
    return "completed finite schedule"


def finish(out, report, started, wall):
    report.update(total_cpu=cpu_time()-started, total_wall=time.monotonic()-wall)
    qualifiers = {}
    if report.get("qualifier") is not None:
        qualifiers[report["hall"]] = report["qualifier"]["q"]
        (out/"vector.txt").write_text(vector_text(report["qualifier"]["word"]))
    for label, subreport in report.get("halls", {}).items():
        word = subreport["qualifier"]
        if word is not None:
            qualifiers[label] = word["q"]
            (out/label/"vector.txt").write_text(vector_text(word["word"]))
    staged = out/"result.tmp"
    staged.write_text(json.dumps(report, indent=2) + "\n")
    staged.replace(out/"result.json")
    print(json.dumps(dict(outcome=report["outcome"], rank=report["rank"],
                          squared_norms=qualifiers, cpu=report["total_cpu"], wall=report["total_wall"])))
    return 0 if qualifiers else 1


def search_both_wide(args, basis, polynomial, frame, worker, deadline, report):
    targets = report["targets"]
    common = dict(target=targets["approx"], stages=[], qualifier=None)
    started, wall = cpu_time(), time.monotonic()
    root = args.output
    args.output = root/"shared"
    args.output.mkdir()
    observe_caps = report["organizer_svp_q_max"], min(basis.cutoff, (1 << 62)-1)
    common["outcome"] = search(args, basis, polynomial, frame, worker, deadline, common,
                               other_target=targets["svp"], observe_caps=observe_caps)
    common.update(total_cpu=cpu_time()-started, total_wall=time.monotonic()-wall)
    args.output = root
    report["shared_search"] = common
    report["halls"] = {}
    for label, field in (("svp", "cross_qualifier"), ("approx", "qualifier")):
        (root/label).mkdir()
        winner = common.get(field)
        report["halls"][label] = dict(target=targets[label],
                                      outcome="verified qualifier" if winner else common["outcome"],
                                      qualifier=dict(winner, observed_during="shared") if winner else None,
                                      stages=[], total_cpu=None, total_wall=None)
    for field in ("best_native", "best_phase"):
        if field in common:
            report["halls"]["approx"][field] = common[field]
    report["outcome"] = "see shared search and individual hall outcomes"


def benchmark(args):
    from platform import machine, system
    started, wall = cpu_time(), time.monotonic()
    deadline = wall + args.seconds
    wire = wire_bytes(args.fixture)
    basis = Basis.read(wire)
    if args.expect_sha256 and basis.sha != args.expect_sha256:
        raise ValueError("The literal HNF differs from the requested SHA-256")
    small = svp_limit(basis.rank, basis.column[0])
    if small is None:
        raise ValueError("Could not isolate the organizer's SVP cutoff")
    targets = {"svp": (0, small), "approx": (small, basis.cutoff)}
    labels = tuple(targets) if args.hall == "both" else (args.hall,)
    for label, limit in (("svp", args.svp_q_max), ("approx", args.approx_q_max)):
        if limit is not None:
            low, cap = targets[label]
            targets[label] = low, min(cap, limit)
    if args.q_max is not None:
        if args.hall == "both":
            raise ValueError("A tightened cutoff requires one named hall")
        low, cap = targets[args.hall]
        targets[args.hall] = low, min(cap, args.q_max)
    if any(not 0 <= cap < 2**62 for _, cap in (targets[label] for label in labels)):
        raise ValueError("Cutoff outside the worker's integer range")
    price = None
    if args.prefix_margin is not None:
        low, cap = targets[labels[-1]]
        price_cpu, price_wall = cpu_time(), time.monotonic()
        priced_cap = cap // args.prefix_headroom
        args.support, first = priced_prefix(basis, priced_cap, args.prefix_margin)
        price = dict(hall=labels[-1], cap=cap, priced_cap=priced_cap, first_sufficient_even_rank=first,
                     band_existence_certified=first is not None and 4*low <= cap,
                     cpu=cpu_time()-price_cpu, wall=time.monotonic()-price_wall)
    if args.support is None:
        args.support = (json.loads(args.resume_precision.read_bytes())["support"]
                        if args.resume_precision else basis.rank)
    if not 2 <= args.support <= basis.rank:
        raise ValueError("The prefix support must be between two and the original rank")
    polynomial = parse_vector(wire.strip().splitlines()[-1].decode())
    args.native_metric = 0
    args.centered_cycle = None
    if (getattr(args, 'tower_order', False) or getattr(args, 'tower_step', None) is not None) and args.basis is None:
        if getattr(args, 'resume_precision', None) is not None:
            raise ValueError("Tower order with resumed precision is not supported")
        tail = tower_perm_coords(args.support - 1, getattr(args, 'tower_step', None))
        if tail:
            full = [0] + [1+tail[i] for i in range(len(tail))]
            set_col_perm(full)
            print(json.dumps(dict(stage='tower_order', index=basis.index, n=len(full), tail_grid=True,
                                  step=getattr(args, 'tower_step', None))), file=sys.stderr, flush=True)
    if args.metric == "centered":
        if args.support != basis.rank:
            if not args.wide_search or args.basis is None:
                raise ValueError("Centered prefix search requires a verified frame and the wide observer")
            args.centered_cycle = basis.rank+1
        if all(c == 1 for c in polynomial):
            args.native_metric = 1
        elif all(c == (-1)**i for i, c in enumerate(polynomial)):
            args.native_metric = 2
        else:
            raise ValueError("The centered metric requires a prime or twice-prime conductor")
    args.output.mkdir(parents=True)
    report = dict(rank=basis.rank, index=basis.index, seed=basis.seed, input_sha256=basis.sha,
                  platform=dict(system=system(), machine=machine()), hall=args.hall,
                  organizer_svp_q_max=small, organizer_approx_q_max=basis.cutoff,
                  support=args.support, metric=args.metric, budget_seconds=args.seconds, widths=args.widths,
                  tours=args.tours, nodes_per_window=args.nodes, basis_source="provided" if args.basis else "cold HNF",
                  compiler=[], preparation=[], stages=[], qualifier=None)
    report["targets"] = {label: targets[label] for label in labels}
    report["delta_ramp"] = args.delta_ramp_values
    report["runner_sha256"] = digest(Path(__file__).read_bytes())
    if args.centered_cycle is not None:
        report["ambient_centered_cycle"] = args.centered_cycle
    report["preparation_row_bits"] = "gmp" if args.gmp_rows else 128 if args.wide_rows else 64
    if price is not None:
        report["prefix_price"] = price
    resume = None
    if args.resume_precision:
        resume, report["resumed_preparation_sha256"] = load_auxiliary_checkpoint(
            args.resume_precision, basis, args.support, args.metric)
        report["basis_source"] = "resumed precision"
    programs, report["source_sha256"] = sources(args.wide_rows, args.wide_search, args.gmp_rows)
    report["search_row_bits"] = 128 if args.wide_search else 64
    with TemporaryDirectory(prefix="hooiwagen-benchmark-") as tmp:
        workers = {}
        build = None
        if args.workers is not None:
            build_wire = (args.workers/"build.json").read_bytes()
            build = json.loads(build_wire)
            if build["source_sha256"] != report["source_sha256"]:
                raise ValueError("Precompiled worker receipt does not match the Hooiwagen sources")
            report["shared_build_sha256"] = digest(build_wire)
        for key, path in programs.items():
            if key == "prepare" and args.basis is not None:
                continue
            if build is not None:
                binary = (args.workers/key).resolve()
                if digest(binary.read_bytes()) != build["binary_sha256"][key]:
                    raise ValueError("Precompiled worker differs from its build receipt")
                workers[key] = binary
                continue
            binary = Path(tmp)/key
            command = [args.compiler, "-O3", "-march=native", "-ffast-math", "-std=c++17"]
            if os.environ.get("BENCH_PARALLEL"):
                command.append("-fopenmp")
            import sys as _sys
            if _sys.platform == "darwin":
                command += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
            command += [str(path), "-o", str(binary), "-lgmpxx", "-lgmp"]
            code, _, info, cpu, elapsed = execute(command, deadline)
            report["compiler"].append(dict(worker=key, status=code, cpu=cpu, wall=elapsed,
                                           diagnostic=info.decode(errors="replace")))
            if code != 0:
                report["outcome"] = "compiler wall limit" if code is None else "compiler error"
                return finish(args.output, report, started, wall)
            workers[key] = binary

        prep_cpu, prep_wall = cpu_time(), time.monotonic()
        if args.basis is None:
            frame, stages, why, accepted = prepare(basis, args.support, workers["prepare"], deadline,
                                                   args.native_metric, args.progress, resume)
            report["preparation"] = stages
            if accepted is not None:
                report["auxiliary_checkpoint"] = save_auxiliary_checkpoint(args.output, accepted)
        else:
            frame, why = wire_bytes(args.basis), None
        set_col_perm(None)  # preparation-only permutation; search is natural
        if frame is not None:
            verified_frame(frame, basis, args.support)
        report["preparation_cpu"] = cpu_time()-prep_cpu
        report["preparation_wall"] = time.monotonic()-prep_wall
        if frame is None:
            report["outcome"] = why
        else:
            report["initial_basis_sha256"] = digest(frame)
            (args.output/"initial.basis").write_bytes(frame)
            if len(labels) == 1:
                report["target"] = targets[labels[0]]
                report["outcome"] = search(args, basis, polynomial, frame, workers["observe"], deadline, report)
            elif args.shared_search and all(targets[label][0] < targets[label][1] for label in labels):
                search_both_wide(args, basis, polynomial, frame, workers["observe"], deadline, report)
            else:
                root = args.output
                report["halls"] = {}
                for position, label in enumerate(labels):
                    other = labels[1-position]
                    sub = dict(target=targets[label], stages=[], qualifier=None)
                    sub_start, sub_wall = cpu_time(), time.monotonic()
                    remaining = max(0, deadline - sub_wall)
                    args.output = root/label
                    args.output.mkdir()
                    sub_deadline = sub_wall + remaining/(len(labels)-position)
                    sub["outcome"] = search(args, basis, polynomial, frame, workers["observe"], sub_deadline,
                                            sub, other_target=targets[other])
                    sub.update(total_cpu=cpu_time()-sub_start, total_wall=time.monotonic()-sub_wall)
                    report["halls"][label] = sub
                args.output = root
                for position, label in enumerate(labels):
                    own, other = report["halls"][label], labels[1-position]
                    cross = report["halls"][other].get("cross_qualifier")
                    if own["qualifier"] is not None:
                        own["qualifier"]["observed_during"] = label
                    if cross is not None and (own["qualifier"] is None or cross["q"] < own["qualifier"]["q"]):
                        own["qualifier"] = dict(cross, observed_during=other)
                report["outcome"] = "see individual hall outcomes"
    return finish(args.output, report, started, wall)


def tower_perm_coords(nphi, step=None):
    # Tail grid: factor (nphi) into a grid; keeps column 0 fixed in caller.
    # With an explicit step, use that grid step (ragged last row allowed),
    # reading rows u=0..d-1 of positions j=u+k*d in order.
    if step is not None:
        if not 2 <= step < nphi:
            raise ValueError("Tower step must be between 2 and the tail size")
        d = step
        cols = (nphi + d - 1) // d
        perm = []
        for u in range(d):
            for k in range(cols):
                j = u + k*d
                if j < nphi:
                    perm.append(j)
        return perm
    d = None
    for k in range(2, int(nphi**0.5)+1):
        if nphi % k == 0:
            d = k; break
    if d is None: return None
    cols = nphi // d
    perm = [0]*nphi
    for u in range(d):
        for k in range(cols):
            j = u + k*d
            perm[k + u*cols] = j
    return perm

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--hall", choices=("svp", "approx", "both"), default="svp")
    parser.add_argument("--q-max", type=int, help="Tighten the organizer squared cutoff")
    parser.add_argument("--svp-q-max", type=int, help="Tighten the squared SVP cutoff")
    parser.add_argument("--approx-q-max", type=int, help="Tighten the squared Approx-SVP cutoff")
    parser.add_argument("--expect-sha256", help="Require this SHA-256 of the uncompressed organizer HNF")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--basis", type=Path, help="Use a verified full basis paid for before this run")
    source.add_argument("--resume-precision", type=Path, help="Continue from the checked checkpoint in this receipt")
    parser.add_argument("--metric", choices=("physical", "centered"), default="physical")
    prefix = parser.add_mutually_exclusive_group()
    prefix.add_argument("--support", type=int, help="Use an initial coordinate prefix of this rank")
    prefix.add_argument("--prefix-margin", type=int, help="Add coordinates to an exact sufficient even prefix")
    parser.add_argument("--prefix-headroom", type=int, default=1,
                        help="Price the prefix at the hall cutoff divided by this factor")
    parser.add_argument("--widths", type=int, nargs="+", default=[30, 42, 52, 64, 80, 92])
    parser.add_argument("--tours", type=int, default=3)
    parser.add_argument("--nodes", type=int, default=2500000)
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--compiler", default="c++")
    parser.add_argument("--workers", type=Path, help="Reuse workers with a verified shared build receipt")
    parser.add_argument("--wide-rows", action="store_true", help="Use checked 128-bit integers in preparation")
    parser.add_argument("--gmp-rows", action="store_true", help="Use GMP arbitrary-precision integers in preparation")
    parser.add_argument("--wide-search", action="store_true", help="Use checked 128-bit integers in the search frame")
    parser.add_argument("--shared-search", action="store_true", help="Observe both halls in one wide search")
    parser.add_argument("--live-prime-phase", action="store_true",
                        help="Grade observed phases on conductors with exactly one odd prime factor")
    parser.add_argument("--window-order", choices=("ascending", "spread", "bitrev"), default="ascending",
                        help="Search the head and tail before bisecting gaps between windows")
    parser.add_argument("--progress", action="store_true", help="Write completed stage reports to stderr")
    parser.add_argument("--tower-order", action="store_true",
                        help="Preparation-only tail-grid coordinate order (step = smallest factor of support-1); search stays in natural coordinates")
    parser.add_argument("--tower-step", type=int, default=None,
                        help="Preparation tail-grid step (e.g. a conductor relative degree); implies --tower-order")
    parser.add_argument("--delta-ramp", default=None,
                        help="Comma list of LLL delta numerators (denominator 1000) by width stage, "
                             "e.g. 990,995,999 (progressive BKZ economy); the last value repeats. "
                             "Default: constant 995")
    args = parser.parse_args()
    if min(args.widths) < 2 or args.tours < 1 or args.nodes < 1 or args.seconds <= 0:
        parser.error("Use positive budgets and projected widths of at least two")
    if args.prefix_margin is not None and args.prefix_margin < 0:
        parser.error("Prefix margin must be nonnegative")
    if args.prefix_headroom < 1 or (args.prefix_headroom != 1 and args.prefix_margin is None):
        parser.error("Prefix headroom requires --prefix-margin and a factor of at least one")
    if args.shared_search and (args.hall != "both" or not args.wide_search):
        parser.error("Shared search requires --hall both and --wide-search")
    if args.live_prime_phase and not args.wide_search:
        parser.error("Live prime phase pricing requires --wide-search")
    if args.delta_ramp is not None:
        try:
            vals = [int(x) for x in args.delta_ramp.split(",") if x.strip()]
        except ValueError:
            parser.error("--delta-ramp expects comma-separated integers")
        if not vals or any(not (250 < v < 1000) for v in vals):
            parser.error("--delta-ramp values must lie in (250, 1000)")
        args.delta_ramp_values = vals
    else:
        args.delta_ramp_values = None
    if args.window_order in ("spread", "bitrev") and not args.wide_search:
        parser.error("Spread window order requires --wide-search")
    return benchmark(args)


if __name__ == "__main__":
    raise SystemExit(main())
