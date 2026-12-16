"""Run one fresh public CVP trial with a 35-CPU-second budget on POSIX."""
import argparse
import json
import math
import resource
import signal
import subprocess
import sys
import time
from pathlib import Path

from verify import HERE, prepare


def children_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed', type=int, choices=(0,1))
    parser.add_argument('--binary', type=Path, default=HERE/'public')
    parser.add_argument('--prefix-codes', type=Path, default=HERE.parent/'prefix-codes')
    parser.add_argument('--head-timing', type=Path, default=HERE.parent/'head-timing')
    args = parser.parse_args()
    wall = time.monotonic()
    start = time.process_time()
    packet = prepare(args.seed, args.prefix_codes, args.head_timing)[3]
    formation = time.process_time() - start
    left = 35 - formation - 0.03
    if left <= 0:
        print(json.dumps({'seed':args.seed,'status':'formation guard','formation_cpu':formation}), file=sys.stderr)
        return

    def limits():
        resource.setrlimit(resource.RLIMIT_CPU, (math.ceil(left), math.ceil(left)))
        signal.setitimer(signal.ITIMER_PROF, left)

    prior = children_cpu()
    try:
        child = subprocess.run([args.binary.resolve()], input=packet, preexec_fn=limits, timeout=120)
        code = child.returncode
        if code == 0:
            status = 'stopped on a qualifying result or completed all targets'
        elif code in (-signal.SIGPROF, -signal.SIGKILL, -signal.SIGXCPU):
            status = 'CPU guard'
        else:
            status = 'backend error'
    except subprocess.TimeoutExpired:
        code, status = None, 'wall guard'
    print(json.dumps({'seed':args.seed, 'status':status, 'returncode':code,
                      'formation_cpu':formation, 'native_cpu':children_cpu()-prior,
                      'wall':time.monotonic()-wall}), file=sys.stderr)
    if status == 'backend error':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
