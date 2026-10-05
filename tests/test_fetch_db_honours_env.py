#!/usr/bin/env python3
"""`plastanno fetch-db` must install where `plastanno run` will look.

`paths.db_root` reads `$PLASTANNO_DB` first. `fetch_db` ignored it and always wrote to
the user-data directory, so a user who set the variable to choose the location got
the database elsewhere, was told by `run` that it was missing, and was told by
`fetch-db` that it was present. The download is replaced here by a small local
archive with the real layout (top directory `database/`).
"""
import hashlib
import io
import os
import sys
import tarfile
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastanno import fetch_db, paths                          # noqa: E402

RUN, FAIL = [0], []


def check(label, got, want):
    RUN[0] += 1
    ok = got == want
    print("  %s %s" % ("ok  " if ok else "FAIL", label))
    if not ok:
        FAIL.append("%s: got %r want %r" % (label, got, want))


def archive(path):
    with tarfile.open(path, "w:gz") as t:
        for name in ("database/blast_db/genus_reps.nsq", "database/gene_catalog.json"):
            data = b"x"
            info = tarfile.TarInfo(name)
            info.size = len(data)
            t.addfile(info, io.BytesIO(data))
    return hashlib.md5(open(path, "rb").read()).hexdigest()


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    src = tmp / "src.tar.gz"
    fetch_db.MD5 = archive(src)
    fetch_db.URL = src.as_uri()
    saved = {k: os.environ.get(k) for k in ("PLASTANNO_DB", "XDG_DATA_HOME")}
    try:
        os.environ["XDG_DATA_HOME"] = str(tmp / "xdg")

        print("with $PLASTANNO_DB set, fetch-db installs there")
        target = tmp / "chosen" / "mydb"
        os.environ["PLASTANNO_DB"] = str(target)
        got = fetch_db.fetch_db()
        check("returned directory is $PLASTANNO_DB", got, target)
        check("blast_db is inside it", (target / "blast_db" / "genus_reps.nsq").exists(), True)
        check("nothing was written to the user-data directory", (tmp / "xdg").exists(), False)
        check("db_root finds what fetch-db installed", paths.db_root(), target)
        check("no archive or staging directory is left beside it",
              sorted(p.name for p in target.parent.iterdir()), ["mydb"])

        print("\na second call reports it present; --force replaces it")
        (target / "marker").write_text("old")
        fetch_db.fetch_db()
        check("without --force the directory is untouched", (target / "marker").exists(), True)
        fetch_db.fetch_db(force=True)
        check("with --force it is replaced", (target / "marker").exists(), False)

        print("\nwithout the variable, the user-data directory is used (control)")
        del os.environ["PLASTANNO_DB"]
        got = fetch_db.fetch_db()
        check("installed under the user-data directory", got, paths.user_data_parent() / "database")
        check("db_root finds it", paths.db_root(), got)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
for f in FAIL:
    print("  " + f)
sys.exit(1 if FAIL else 0)
