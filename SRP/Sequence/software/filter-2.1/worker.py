"""One host, one bidirectional pipe and a persistent process pool."""
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
import os
import sys
import threading
import traceback

import catalogue
import engine
import wire


def init_child():
    engine.init_worker()
    # Keep native libraries and any Python diagnostics off the protocol pipe.
    os.dup2(2, 1)


def main():
    output = sys.stdout.buffer
    sys.stdout = sys.stderr
    lock = threading.Lock()

    def write(data):
        with lock:
            view = memoryview(data)
            while view:
                view = view[output.write(view):]
            output.flush()

    def finish(future):
        if future.cancelled():
            return
        try:
            reply = future.result()
        except BaseException:
            reply = wire.frame(dict(error=traceback.format_exc()))
        try:
            write(reply)
        except BrokenPipeError:
            pass

    limit = int(sys.argv[1])
    cores = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
    count = min(cores, limit) if limit else cores
    runtime = catalogue.runtime()
    import numpy, scipy, clarabel, flint  # fail the host check before assigning it work
    for stage in engine.STAGES:
        engine.prewarm(stage)
    pool = ProcessPoolExecutor(count, mp_context=mp.get_context('spawn'),
                               initializer=init_child)
    try:
        write(wire.frame(dict(ready=True, workers=count, runtime=runtime,
                              files=catalogue.sources(), version=catalogue.VERSION)))
        for packet in sys.stdin.buffer:
            pool.submit(wire.compute, packet).add_done_callback(finish)
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


if __name__ == '__main__':
    main()
