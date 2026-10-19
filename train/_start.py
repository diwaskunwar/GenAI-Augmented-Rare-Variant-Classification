"""Start the uploaded pipeline detached on the VM and return immediately.

`colab exec` is synchronous with a 30 s default timeout, so it cannot hold a run that
takes hours; detaching also means the job survives a dropped connection.
"""

import subprocess

log = open("/content/pipeline.log", "wb")  # noqa: SIM115 -- outlives this scope;
# the detached child writes to it after this script exits, so it must not be closed.
subprocess.Popen(
    ["python", "-u", "/content/runner.py"],
    stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
)
print("pipeline started detached -> /content/pipeline.log")
