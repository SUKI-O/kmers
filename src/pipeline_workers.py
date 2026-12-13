"""Bounded process scheduling for the counting pipeline."""

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import resource
import sys


def peak_rss_mib():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024 ** 2 if sys.platform == "darwin" else 1024)


def run_tasks(function, tasks, workers):
    """Yield completed results with at most one outstanding task per worker."""
    if workers < 1:
        raise ValueError("workers must be positive")
    if workers == 1:
        yield from map(function, tasks)
        return

    tasks = iter(tasks)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = set()
        for _ in range(workers):
            args = next(tasks, None)
            if args is None:
                break
            pending.add(pool.submit(function, args))
        try:
            while pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                while done:
                    yield done.pop().result()
                    args = next(tasks, None)
                    if args is not None:
                        pending.add(pool.submit(function, args))
        finally:
            for future in pending:
                future.cancel()
