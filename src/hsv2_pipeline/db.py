"""SQLite access helpers.

The database lives at db/hsv2.db and is the single source of truth for the
project. Sequences themselves stay as FASTA files under data/raw; only
metadata and scores are stored in SQLite.
"""

from __future__ import annotations

import json
import sqlite3
from contextlib import contextmanager
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DB_PATH = PROJECT_ROOT / "db" / "hsv2.db"
SCHEMA_PATH = PROJECT_ROOT / "db" / "schema.sql"


def init_db(db_path: Path = DB_PATH) -> Path:
    """Create the database and apply the schema. Safe to re-run."""
    db_path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_path) as conn:
        conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
    return db_path


@contextmanager
def connect(db_path: Path = DB_PATH):
    """Yield a connection with foreign keys on and dict-like rows."""
    if not db_path.exists():
        init_db(db_path)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    try:
        yield conn
        conn.commit()
    finally:
        conn.close()


def start_run(conn: sqlite3.Connection, phase: int, script: str, params: dict) -> int:
    """Record a pipeline run; returns the run id for later completion."""
    cur = conn.execute(
        "INSERT INTO runs (phase, script, params) VALUES (?, ?, ?)",
        (phase, script, json.dumps(params)),
    )
    return int(cur.lastrowid)


def finish_run(conn: sqlite3.Connection, run_id: int, ok: bool, log: str = "") -> None:
    conn.execute(
        "UPDATE runs SET finished_at = datetime('now'), status = ?, log = ? WHERE id = ?",
        ("ok" if ok else "failed", log, run_id),
    )
