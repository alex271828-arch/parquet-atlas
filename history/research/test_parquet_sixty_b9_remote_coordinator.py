import contextlib
import io
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

import parquet_sixty_b9_remote_coordinator as coordinator
from parquet_sixty_b9_batch_store import unpack
from parquet_sixty_b9_remote_store import CloudStore


class CoordinatorTest(unittest.TestCase):
    def test_lease_recovery_and_actual_cloud_protocol(self):
        endpoint = Path(coordinator.__file__).with_name("parquet_sixty_b9_remote_executor.py")
        key = "a:7:0:1.2"
        output = io.StringIO()
        with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(output):
            store = CloudStore(Path(directory), layers=())
            self.addCleanup(store.db.close)
            store.angular(key, 7, False, (1, 2), key, "pro")
            # Drop the first session immediately after the endpoint receives its work.
            # The second session runs the same leased item with the real executor.
            drop = """
import sys
sys.path.insert(0, sys.argv[1])
from parquet_sixty_b9_batch import frame, read_frame
hello = read_frame(sys.stdin.buffer)
sys.stdout.buffer.write(frame({'ready': True, 'signature': hello['signature'],
                              'workers': hello['jobs']}))
sys.stdout.buffer.flush()
assert read_frame(sys.stdin.buffer)['items'][0]['key'] == 'a:7:0:1.2'
"""
            commands = iter([[sys.executable, "-c", drop, str(endpoint.parent)],
                             [sys.executable, str(endpoint)]])
            connect = coordinator.connection
            def open_session(_command, jobs):
                return connect(next(commands), jobs)
            with patch.object(coordinator, "connection", open_session), \
                    patch.object(coordinator, "time") as clock:
                clock.monotonic = time.monotonic
                coordinator.run(store, 1)
            clock.sleep.assert_called_once_with(10)
            row = store.db.execute("SELECT state, result FROM tasks WHERE key=?", (key,)).fetchone()
            self.assertEqual(row["state"], "done")
            self.assertEqual(unpack(row["result"])["counts"], {"nodes": 20})
            self.assertEqual(tuple(coordinator.idle_state(store)), (0, 0, 0))
        self.assertIn(f"Cloud committed key={key} committed=1", output.getvalue())
        self.assertIn("Sweep complete.", output.getvalue())


if __name__ == "__main__":
    unittest.main()
