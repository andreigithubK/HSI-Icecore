# Optional r6 logging patch (pre-r7)
Apply from the r6 project root, not from the archived source tree. This changes
only the derived v15 wrapper and its unit tests. The v13 and v15 archived
source hashes remain unchanged.

```bash
unzip -o ~/ICE_RC4_r6_logging_patch.zip
"$RC4_PYTHON" -m unittest discover -s tests -p test_portable_v15.py -v
```

The staged runtime filters only pandas PerformanceWarning with the message
"DataFrame is highly fragmented" originating from bubble_area. Every other
warning remains enabled. Heartbeat wait is 10 seconds; pending jobs and
worker slots replace the misleading sequential ETA. ETA is explicitly
pending while parallel jobs are active. No detector or routing changes.
Local staging, warning scope and frozen source checksum tests passed.
Measured rerun of this patch is pending. Do not interrupt an active pilot.
