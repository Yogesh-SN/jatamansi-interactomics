#!/usr/bin/env python3
"""Append one entry to activity_log.csv (in this script's directory).

Usage (from the interactomics root):
    python3 log_activity.py --stage phytochemical_database \
        --task "Ran phytochemical pipeline" --description "..." \
        --inputs "path/a.csv" --outputs "path/b.csv" --rows 335 \
        --verification "checked row count" --notes "optional"

Entry_ID is assigned automatically (next sequential integer).
DateTime defaults to now (local, ISO 8601 with timezone); override
with --datetime for backfilled entries. Use --dry-run to preview.

After writing the row, the script auto-commits (and pushes) inside a
git repo: it stages only activity_log.csv plus the files named in
--inputs/--outputs (never `git add -A`), commits as
"log NNN: <stage> - <task>", then pushes. Use --no-push to commit
locally only, or --no-commit to skip git entirely. --dry-run never
touches git.
"""

import argparse
import csv
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

MAX_FILE_BYTES = 90 * 1024 * 1024  # stay safely under GitHub's 100 MB/file limit

FIELDNAMES = [
    "Entry_ID",
    "DateTime",
    "Stage",
    "Task",
    "Description",
    "Input_Files",
    "Output_Files",
    "Rows_Affected",
    "Status",
    "Verification",
    "Notes",
]

STAGES = [
    "setup",
    "phytochemical_database",
    "deduplication",
    "admet",
    "disease_genes",
    "network_string",
    "cytoscape",
    "documentation",
    "other",
]

STATUSES = ["completed", "failed", "in_progress", "superseded"]


def next_entry_id(log_path: Path) -> str:
    max_id = 0
    if log_path.exists() and log_path.stat().st_size > 0:
        with log_path.open(newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                try:
                    max_id = max(max_id, int(row.get("Entry_ID") or 0))
                except ValueError:
                    continue
    return f"{max_id + 1:03d}"


def _run_git(repo: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", "-C", str(repo), *args],
        capture_output=True,
        text=True,
    )


def _parse_file_list(value: str) -> list[str]:
    return [p.strip() for p in value.split(";") if p.strip()]


def _is_secret_or_venv(rel: Path) -> bool:
    if ".venv" in rel.parts:
        return True
    return rel.name == ".env" or (
        rel.name.startswith(".env.") and rel.name != ".env.example"
    )


def auto_commit_push(repo: Path, row: dict, push: bool) -> int:
    """Stage only activity_log.csv + the row's input/output files, commit, push.

    Returns 0 on success (or when not in a git repo: logging still succeeded),
    1 when a commit/push was attempted and failed.
    """
    inside = _run_git(repo, "rev-parse", "--is-inside-work-tree")
    if inside.returncode != 0 or inside.stdout.strip() != "true":
        print(f"WARNING: {repo} is not a git repo; skipping auto-commit")
        return 0

    candidates: list[str] = ["activity_log.csv"]
    candidates += _parse_file_list(row["Input_Files"])
    candidates += _parse_file_list(row["Output_Files"])

    staged_paths: list[str] = []
    for cand in candidates:
        raw = Path(cand)
        path = raw if raw.is_absolute() else repo / raw
        try:
            rel = path.resolve().relative_to(repo.resolve())
        except ValueError:
            print(f"WARNING: skipping path outside repo: {cand}")
            continue
        if _is_secret_or_venv(rel):
            print(f"WARNING: skipping secret/venv path: {rel}")
            continue
        if path.is_dir():
            print(f"WARNING: skipping directory (list files individually): {rel}")
            continue
        if path.exists():
            if path.stat().st_size > MAX_FILE_BYTES:
                print(f"WARNING: skipping file over {MAX_FILE_BYTES // (1024 * 1024)} MB: {rel}")
                continue
        elif _run_git(repo, "ls-files", "--error-unmatch", "--", str(rel)).returncode != 0:
            print(f"WARNING: skipping missing file: {rel}")
            continue
        if _run_git(repo, "check-ignore", "-q", "--", str(rel)).returncode == 0:
            print(f"WARNING: skipping gitignored path: {rel}")
            continue
        staged_paths.append(str(rel))

    if _run_git(repo, "add", "--", *staged_paths).returncode != 0:
        print("WARNING: git add failed; log entry NOT committed", file=sys.stderr)
        return 1
    if _run_git(repo, "diff", "--cached", "--quiet", "--", *staged_paths).returncode == 0:
        print("No changes to logged files; nothing to commit")
        return 0

    subject = f"log {row['Entry_ID']}: {row['Stage']} - {row['Task']}"
    committed = _run_git(repo, "commit", "-m", subject, "--", *staged_paths)
    if committed.returncode != 0:
        print(f"WARNING: git commit failed; log entry NOT committed\n{committed.stderr.strip()}", file=sys.stderr)
        return 1
    short = _run_git(repo, "rev-parse", "--short", "HEAD").stdout.strip()
    print(f"Committed {short}: {subject}")

    if not push:
        print("Not pushed (--no-push); commit is local only")
        return 0
    has_upstream = _run_git(repo, "rev-parse", "--abbrev-ref", "@{upstream}").returncode == 0
    push_args = ("push",) if has_upstream else ("push", "-u", "origin", "HEAD")
    pushed = _run_git(repo, *push_args)
    if pushed.returncode != 0:
        print(f"WARNING: git push failed; commit {short} is local only\n{pushed.stderr.strip()}", file=sys.stderr)
        return 1
    print(f"Pushed {short} to origin")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--stage", required=True, choices=STAGES, help="workflow stage")
    parser.add_argument("--task", required=True, help="short task name")
    parser.add_argument("--description", default="", help="what was done / key parameters")
    parser.add_argument("--inputs", default="", help="input files, '; '-separated, relative to interactomics/")
    parser.add_argument("--outputs", default="", help="output files, '; '-separated, relative to interactomics/")
    parser.add_argument("--rows", default="", help="rows affected / output row count, or NA")
    parser.add_argument("--status", default="completed", choices=STATUSES)
    parser.add_argument("--verification", default="", help="how the result was checked")
    parser.add_argument("--notes", default="")
    parser.add_argument("--datetime", default="", help="ISO 8601 timestamp (default: now)")
    parser.add_argument("--dry-run", action="store_true", help="print the row without writing")
    parser.add_argument("--no-commit", action="store_true", help="do not auto-commit after logging (default: commit)")
    parser.add_argument("--no-push", action="store_true", help="auto-commit but do not push (default: push)")
    args = parser.parse_args()

    log_path = Path(__file__).resolve().parent / "activity_log.csv"
    stamp = args.datetime or datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")

    row = {
        "Entry_ID": next_entry_id(log_path),
        "DateTime": stamp,
        "Stage": args.stage,
        "Task": args.task,
        "Description": args.description,
        "Input_Files": args.inputs,
        "Output_Files": args.outputs,
        "Rows_Affected": args.rows,
        "Status": args.status,
        "Verification": args.verification,
        "Notes": args.notes,
    }

    if args.dry_run:
        for key in FIELDNAMES:
            print(f"{key}: {row[key]}")
        return 0

    write_header = not log_path.exists() or log_path.stat().st_size == 0
    with log_path.open("a", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if write_header:
            writer.writeheader()
        writer.writerow(row)

    print(f"Logged entry {row['Entry_ID']} -> {log_path}")
    if args.no_commit:
        print("Skipping auto-commit (--no-commit)")
        return 0
    return auto_commit_push(log_path.parent, row, push=not args.no_push)


if __name__ == "__main__":
    sys.exit(main())
