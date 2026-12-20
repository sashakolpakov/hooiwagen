"""Measurement child for measure_summary.py. Only run the read-only summary."""
import json
import sys
import time

import registry
import registry_summary


def main():
    count, store, *flags = sys.argv[1:]
    sys.argv = [registry.__file__, '--store', store, 'summary', *flags]
    summary = registry_summary.registry_summary
    requests = []

    def timed_summary(*args, **kwargs):
        # The process CPU clock starts at process creation. On subsequent
        # calls charge only dispatch since the previous request finished.
        dispatch = time.process_time() - start_cpu
        result = summary(*args, **kwargs)
        requests.append(dict(dispatch_cpu_s=dispatch))
        return result

    registry_summary.registry_summary = timed_summary
    start_cpu = 0
    for _ in range(int(count)):
        start = time.perf_counter()
        registry.main()
        sys.stdout.flush()
        end_cpu = time.process_time()
        requests[-1].update(cpu_s=end_cpu - start_cpu, cli_elapsed_s=time.perf_counter() - start,
                            end_byte=sys.stdout.buffer.tell())
        start_cpu = end_cpu
    # Delimit metadata from the exact bytes flushed after each invocation.
    sys.stdout.buffer.write(b'\0' + json.dumps(requests).encode())


if __name__ == '__main__':
    main()
