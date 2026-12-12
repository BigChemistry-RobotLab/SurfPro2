from pathlib import Path

from surfpro2.utils import run_process_in_subdirs

REPO_ROOT = Path(__file__).resolve().parents[1]

if __name__ == "__main__":
    root_directory = REPO_ROOT / "data" / "sources"
    run_process_in_subdirs(root_directory)
