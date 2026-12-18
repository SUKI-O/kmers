"""Bounded process scheduling for the counting pipeline."""

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import resource
import sys


def format_duration(seconds):
    """Format a duration for compact progress messages."""
    seconds = max(0, round(seconds))
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    if hours:
        return f"{hours:d}h {minutes:02d}m {seconds:02d}s"
    if minutes:
        return f"{minutes:d}m {seconds:02d}s"
    return f"{seconds:d}s"


def progress_summary(completed, total, elapsed):
    """Return percentage, elapsed time, and ETA for completed work units."""
    if completed <= 0 or total <= 0:
        return f"elapsed {format_duration(elapsed)} | ETA unavailable"
    fraction = min(completed / total, 1.0)
    eta = elapsed * max(total - completed, 0) / completed
    return (
        f"{fraction:.1%} | elapsed {format_duration(elapsed)} | "
        f"ETA {format_duration(eta)}"
    )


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
