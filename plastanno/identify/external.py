"""One way to run a search program: a failure stops the annotation.

hmmsearch and Exonerate used to be run without a look at their exit status. When either was
broken, the genome was annotated without its evidence and the run ended with "Done": the user
could not tell that half of the search had never happened.
"""
import re
import subprocess


class ToolError(RuntimeError):
    """A program that the annotation depends on failed or did not finish."""


def run_tool(cmd, timeout=None):
    """Run `cmd` and return the finished process. subprocess.TimeoutExpired is the caller's to handle."""
    name = str(cmd[0]).rsplit("/", 1)[-1]
    try:
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, timeout=timeout)
    except FileNotFoundError:
        raise ToolError("%s was not found; it must be installed and on PATH" % name) from None
    if r.returncode != 0:
        lines = [x for x in (r.stderr or r.stdout or "").strip().splitlines() if x.strip()]
        # Exonerate names the reason first and closes with "exiting ..."
        lines = [x for x in lines if re.search("fatal|error", x, re.I)][:1] or lines
        raise ToolError("%s failed (exit status %d): %s"
                        % (name, r.returncode,
                           lines[-1][:300] if lines else "no message"))
    return r
