"""Print the remote pipeline log plus a status marker. Executed on the VM each poll.

Kept as its own file rather than an inline heredoc: nesting a heredoc inside a command
substitution inside a shell script is where quoting goes to die.
"""

import pathlib

log = pathlib.Path("/content/pipeline.log")
print(log.read_text(errors="replace") if log.exists() else "", end="")

if pathlib.Path("/content/PIPELINE_DONE").exists():
    print("@@DONE@@")
elif pathlib.Path("/content/PIPELINE_FAILED").exists():
    print(pathlib.Path("/content/PIPELINE_FAILED").read_text())
    print("@@FAILED@@")
