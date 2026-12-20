"""Process finished inbox manifests while the watcher is running."""
import sys
import time
from sqlite3 import OperationalError

from registry import LEDGER, documents, exclusive, ingest, refresh


def import_manifests(home, paths):
    """Keep valid batches together and isolate failures at manifest boundaries."""
    try:
        added, observations = ingest(home, documents(paths))
    except (KeyError, TypeError, ValueError, FileNotFoundError, IsADirectoryError, PermissionError) as exc:
        if len(paths) == 1:
            yield paths, 0, 0, str(exc)
        else:
            middle = len(paths) // 2
            yield from import_manifests(home, paths[:middle])
            yield from import_manifests(home, paths[middle:])
    else:
        yield paths, added, observations, None


def watch(home, interval):
    if interval < 1:
        raise ValueError('the poll interval must be at least one second')
    inbox = home/'inbox'
    inbox.mkdir(parents=True, exist_ok=True)
    imported = {}
    errors = {}
    pending_refresh = (home / LEDGER).is_file()
    last_poll_error = None
    while True:
        try:
            current = {}
            for path in sorted(inbox.iterdir()):
                if path.suffix in ('.json', '.jsonl') and path.is_file():
                    stat = path.stat()
                    current[path] = (stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
            imported = {p: stamp for p, stamp in imported.items() if p in current}
            errors = {p: message for p, message in errors.items() if p in current}
            changed = [p for p in current if current[p] != imported.get(p)]
            if changed or pending_refresh:
                with exclusive(home):
                    if changed:
                        for paths, added, observations, error in import_manifests(home, changed):
                            if error is not None:
                                path = paths[0]
                                if errors.get(path) != error:
                                    print(f'Pending {path.name}: {error}', file=sys.stderr, flush=True)
                                errors[path] = error
                            else:
                                for path in paths:
                                    imported[path] = current[path]
                                    errors.pop(path, None)
                                pending_refresh = True
                                print(f'{added} new vectors, {observations} new observations.', flush=True)
                    if pending_refresh:
                        refresh(home)
                        pending_refresh = False
            last_poll_error = None
        except (OSError, KeyError, TypeError, ValueError, OperationalError) as exc:
            if str(exc) != last_poll_error:
                print(f'Inbox update pending: {exc}', file=sys.stderr, flush=True)
            last_poll_error = str(exc)
        time.sleep(interval)
