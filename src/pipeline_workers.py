"""Bounded process scheduling for the counting pipeline."""

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from multiprocessing import get_context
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


def run_tasks(function, tasks, workers, *, max_tasks_per_worker=None, label="worker",
              process_start_method=None):
    """Yield results from a bounded pool, optionally recycling its processes.

    Recycling is performed by closing and recreating the entire executor after
    ``workers * max_tasks_per_worker`` submissions. This works on Python
    versions that predate ProcessPoolExecutor's max_tasks_per_child option and
    ensures retained worker heaps are returned to the operating system.
    """
    if workers < 1:
        raise ValueError("workers must be positive")
    if max_tasks_per_worker is not None and max_tasks_per_worker < 1:
        raise ValueError("max_tasks_per_worker must be positive or None")
    if workers == 1 and max_tasks_per_worker is None:
        yield from map(function, tasks)
        return

    tasks = iter(tasks)
    process_context = (
        get_context(process_start_method) if process_start_method is not None else None
    )
    sentinel = object()
    generation = 0
    while True:
        generation += 1
        submitted = 0
        exhausted = False
        generation_limit = (
            workers * max_tasks_per_worker
            if max_tasks_per_worker is not None else None
        )
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=process_context
        ) as pool:
            pending = set()

            def submit_next():
                nonlocal submitted, exhausted
                if generation_limit is not None and submitted >= generation_limit:
                    return False
                args = next(tasks, sentinel)
                if args is sentinel:
                    exhausted = True
                    return False
                pending.add(pool.submit(function, args))
                submitted += 1
                return True

            for _ in range(workers):
                if not submit_next():
                    break
            if not pending:
                return
            try:
                while pending:
                    done, pending = wait(pending, return_when=FIRST_COMPLETED)
                    while done:
                        yield done.pop().result()
                        submit_next()
            finally:
                for future in pending:
                    future.cancel()

        if exhausted:
            return
        print(
            f"Recycling {label} pool after generation {generation} "
            f"({submitted:,} completed tasks)",
            flush=True,
        )
