#!/usr/bin/env python3
"""A timed-out IR self-BLASTN must not end the run with a traceback.

On two plastomes (NC_053551.1, NC_084419.1) the self-BLASTN of step 2 exceeded its
300 s limit; `subprocess.TimeoutExpired` was not caught and the run wrote nothing.
The search now raises `IRSearchTimeout`, the pipeline annotates the genome as
single-copy, and the report says the IR search was not completed (and does not
claim that no IR exists).
"""
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastanno.identify import ir_detector                    # noqa: E402
from plastanno.output.writers import write_report             # noqa: E402

RUN, FAIL = [0], []


def check(label, got, want):
    RUN[0] += 1
    ok = got == want
    print("  %s %s" % ("ok  " if ok else "FAIL", label))
    if not ok:
        FAIL.append("%s: got %r want %r" % (label, got, want))


real_run = subprocess.run


def timing_out(cmd, *a, **k):
    raise subprocess.TimeoutExpired(cmd, k.get("timeout", 0))


print("the search raises IRSearchTimeout, not subprocess.TimeoutExpired")
subprocess.run = timing_out
try:
    try:
        ir_detector.detect_ir_boundaries("ACGT" * 100)
        raised = None
    except ir_detector.IRSearchTimeout:
        raised = "IRSearchTimeout"
    except subprocess.TimeoutExpired:
        raised = "TimeoutExpired"
finally:
    subprocess.run = real_run
check("exception type", raised, "IRSearchTimeout")
check("the time limit is unchanged", ir_detector._BLAST_TIMEOUT, 300)

print("\na timeout at word size 11 is retried once at word size 28")
calls = []


def first_times_out(cmd, *a, **k):
    calls.append(cmd[cmd.index("-word_size") + 1])
    if len(calls) == 1:
        raise subprocess.TimeoutExpired(cmd, k.get("timeout", 0))
    return real_run(["true"], capture_output=True, text=True)


subprocess.run = first_times_out
try:
    try:
        got = ir_detector.detect_ir_boundaries("ACGT" * 100)
        raised = None
    except Exception as e:                                    # noqa: BLE001
        raised = type(e).__name__
finally:
    subprocess.run = real_run
check("word sizes tried, in order", calls, ["11", "28"])
check("no exception when the retry finishes", raised, None)

print("\nthe report states the unfinished search and not 'no IR detected'")
with tempfile.TemporaryDirectory() as tmp:
    p = os.path.join(tmp, "r.report")
    w = ["IR search not completed (the IR self-BLASTN did not finish within 300 s); genome "
         "annotated as single-copy. Genes of the inverted repeat may be annotated in one copy only."]
    write_report([], "X", 150000, {"LSC": (0, 150000)}, [], 1.0, p, run_warnings=w)
    t = open(p).read()
    check("the warning is written", "IR search not completed" in t, True)
    check("'No inverted repeat detected' is not written", "No inverted repeat detected" in t, False)
    write_report([], "X", 150000, {"LSC": (0, 150000)}, [], 1.0, p)
    t = open(p).read()
    check("control: without the warning, a genome with no IR is still reported as such",
          "No inverted repeat detected" in t, True)

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
for f in FAIL:
    print("  " + f)
sys.exit(1 if FAIL else 0)
