"""Download and install the Plastanno reference database from Zenodo.

The database (~266 MB compressed, ~700 MB extracted) is not shipped with the
package. ``plastanno fetch-db`` downloads it into the platform user-data dir, where
:func:`plastanno.paths.db_root` then finds it automatically. With ``$PLASTANNO_DB``
set, it is installed there instead, which is also where ``db_root`` looks first.
"""
import hashlib
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

# Zenodo concept DOI 10.5281/zenodo.20807994 -> version record 22960386
# Both constants must change together: fetch_db verifies the MD5 after the
# download and exits on a mismatch, so a new URL with a stale MD5 fails for
# every user even though the file is correct.
URL = "https://zenodo.org/records/22960386/files/plastanno-database.tar.gz"
MD5 = "68656c3071c294c2ad32f454af87fc71"


def _data_parent() -> Path:
    """Directory whose ``database/`` subdir db_root() resolves to.

    Delegates to ``paths.user_data_parent`` rather than repeating the logic: the
    two copies previously disagreed when platformdirs was absent, so fetch-db
    installed where db_root would never look.
    """
    from .paths import user_data_parent
    return user_data_parent()


def _progress(blocks, bsize, total):
    # The '\r' redraw only works on a terminal. When stdout is redirected (nohup,
    # batch schedulers, CI) it does not overwrite, so an unguarded call floods the
    # log with tens of thousands of percentages; print a few milestones instead.
    if total <= 0:
        return
    pct = min(100, blocks * bsize * 100 // total)
    if sys.stdout.isatty():
        sys.stdout.write(f"\r      {pct}%")
        sys.stdout.flush()
    elif pct >= _progress.next_milestone:
        print(f"      {pct}%", flush=True)
        _progress.next_milestone = pct + 25


_progress.next_milestone = 0


# What the archive unpacks to. A directory holding any of these is a database (whole,
# or left partial by an interrupted extraction of an older release) and may be replaced.
_DB_PARTS = ("blast_db", "protein_db", "hmm_db", "trna_db", "rrna_db", "exon_db",
             "boundary_db", "gene_catalog.json", "exon_templates.json")


def _holds_database(d: Path) -> bool:
    return any((d / name).exists() for name in _DB_PARTS)


def fetch_db(force: bool = False) -> Path:
    from .paths import db_install_dir
    dbdir = db_install_dir()
    parent = dbdir.parent
    if (dbdir / "blast_db").exists() and not force:
        print(f"Database already present at {dbdir} (use --force to re-download).")
        return dbdir

    # The target is replaced as a whole further down, and $PLASTANNO_DB can name any
    # directory. One that holds something else is refused here, before the download:
    # a mistyped variable must not cost the user a directory.
    if dbdir.exists() and not dbdir.is_dir():
        sys.exit(f"ERROR: {dbdir} exists and is not a directory.")
    if dbdir.is_dir() and any(dbdir.iterdir()) and not _holds_database(dbdir):
        sys.exit(f"ERROR: {dbdir} is not empty and does not hold a Plastanno database.\n"
                 f"fetch-db replaces the whole directory, so it will not write there.\n"
                 f"Point $PLASTANNO_DB at a new or empty directory.")

    parent.mkdir(parents=True, exist_ok=True)
    tar = parent / "plastanno-database.tar.gz"

    print(f"[1/3] Downloading reference database (~266 MB) from Zenodo ...")
    urllib.request.urlretrieve(URL, tar, _progress)
    print()

    print("[2/3] Verifying checksum ...")
    h = hashlib.md5()
    with open(tar, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    if h.hexdigest() != MD5:
        tar.unlink()
        sys.exit(f"ERROR: checksum mismatch ({h.hexdigest()} != {MD5})")

    print(f"[3/3] Extracting into {dbdir} ...")
    # The archive's top directory is "database". It is unpacked beside the target
    # and then moved onto it, so a target with another name ($PLASTANNO_DB) works.
    stage = Path(tempfile.mkdtemp(prefix="plastanno-db-", dir=parent))
    try:
        with tarfile.open(tar) as t:
            try:
                t.extractall(stage, filter="data")   # Python >= 3.12
            except TypeError:
                t.extractall(stage)
        if dbdir.exists():
            shutil.rmtree(dbdir)        # empty, or a database being replaced (checked above)
        os.replace(stage / "database", dbdir)
    finally:
        shutil.rmtree(stage, ignore_errors=True)
    tar.unlink()
    print(f"Done. Database installed at {dbdir}")
    return dbdir
