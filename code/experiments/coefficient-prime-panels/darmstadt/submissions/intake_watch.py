"""Process finished inbox manifests while the watcher is running."""
import sys
import time

from registry import documents, exclusive, ingest, refresh


def watch(home, interval):
    if interval < 1:
        raise ValueError('the poll interval must be at least one second')
    inbox = home/'inbox'
    inbox.mkdir(parents=True, exist_ok=True)
    previous = {}
    last_error = None
    while True:
        try:
            files = sorted(p for p in inbox.iterdir() if p.suffix in ('.json','.jsonl'))
            current = {p:(p.stat().st_mtime_ns,p.stat().st_size) for p in files}
            changed = [p for p in files if current[p]!=previous.get(p)]
            if changed:
                with exclusive(home):
                    added,observations = ingest(home,documents(changed))
                    refresh(home)
                print(f'{added} new vectors, {observations} new observations.',flush=True)
            previous = current
            last_error = None
        except (OSError,KeyError,TypeError,ValueError) as exc:
            if str(exc)!=last_error:
                print(f'Inbox batch pending: {exc}',file=sys.stderr,flush=True)
            last_error = str(exc)
        time.sleep(interval)
