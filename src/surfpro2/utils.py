import os
import shutil
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
LOG_FILE = REPO_ROOT / "crash_log.txt"


def biblio_by_doi(bib_database):
    bibliography = {}
    for e in bib_database.entries:
        entry_doi = e.get("doi", "")
        entry_isbn = e.get("isbn")
        if entry_doi:
            bibliography[entry_doi] = e
        elif entry_isbn:
            bibliography[entry_isbn] = e

    return bibliography


def biblio_by_key(bib_database):
    bibliography = {}
    for e in bib_database.entries:
        entry_key = e.get("ID", "")
        if entry_key:
            bibliography[entry_key] = e
    return bibliography


def get_current_git_commit(short: bool = False):
    if short:
        command = ["git", "rev-parse", "--short", "HEAD"]
    else:
        command = ["git", "rev-parse", "HEAD"]

    try:
        return subprocess.check_output(command, text=True).strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unknown"


def create_git_archive(ref, output_name):
    subprocess.run(
        [
            "git",
            "archive",
            "--format=zip",
            f"--output={output_name}",
            ref,
        ],
        check=True,
    )


def create_build_archive(version, output_name):
    target_dir = REPO_ROOT / "target"

    archive = shutil.make_archive(
        output_name,
        "zip",
        root_dir=target_dir,
    )

    return archive


def check_clean_git_tree():
    result = subprocess.run(
        ["git", "status", "--porcelain"],
        capture_output=True,
        text=True,
        check=False,
    )

    if result.stdout.strip():
        raise RuntimeError("Working tree is not clean. Commit changes first.")


def log_crash(message):
    with open(LOG_FILE, "a") as f:
        f.write(message + "\n")


def run_process_in_subdirs(root_dir):
    # Clear previous log
    open(LOG_FILE, "w").close()

    for dirpath, dirnames, filenames in os.walk(root_dir):
        if dirpath == root_dir:
            continue

        script_path = os.path.join(dirpath, "process_data.py")

        if os.path.isfile(script_path):
            print(f"Running in: {dirpath}")

            try:
                result = subprocess.run(
                    ["uv", "run", "process_data.py"],
                    cwd=dirpath,
                    capture_output=True,
                    text=True,
                    check=False,
                )

                # Non-zero exit code means crash
                if result.returncode != 0:
                    msg = f"[CRASH] {dirpath}\nExit code: {result.returncode}\n{result.stderr}"
                    log_crash(msg)

            except Exception as e:
                msg = f"[EXCEPTION] {dirpath}: {e}"
                log_crash(msg)
