"""
Procedures to build the SurfPro2 SQLite database.
"""

import csv
import toml
import shutil
import bibtexparser
from pathlib import Path

from surfpro2.utils import biblio_by_doi
from surfpro2.utils import biblio_by_key
from surfpro2.utils import get_current_git_commit
from surfpro2.utils import create_git_archive
from surfpro2.utils import create_build_archive
from surfpro2.utils import check_clean_git_tree

from surfpro2.db_logic import (
    create_database,
    ingest_file,
    ingest_notes,
    ingest_flag_annotations,
    add_surfactant_types,
    update_metadata,
    validate_database,
)
from surfpro2.config import load_config


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = REPO_ROOT / "config.toml"
PROPERTY_INFO_PATH = REPO_ROOT / "data/property_info.toml"
PROPERTY_INFO = toml.loads(Path(PROPERTY_INFO_PATH).read_text())

def database_release():
    config = load_config(DEFAULT_CONFIG_PATH)

    db_file = Path(config["DB_PATH"])

    if db_file.exists():
        print(f"Deleting {db_file} for fresh build.")
        db_file.unlink(missing_ok=True)

    initialise_database()
    validate_database(db_file)


def initialise_database():
    config = load_config(DEFAULT_CONFIG_PATH)
    version_info = toml.loads(Path("version.toml").read_text())

    db_file = Path(config["DB_PATH"])
    data_root = config["DATA_ROOT"]
    lit_database = config["LIT_DATABASE"]

    version = version_info["version"]
    date = version_info["release_date"]
    schema_file = config["SCHEMA_FILE"]
    commit = get_current_git_commit(short=True)

    bibtex_string = Path(lit_database).read_text(encoding="utf-8")
    bib_database = bibtexparser.loads(bibtex_string)
    bib_by_doi = biblio_by_doi(bib_database)
    bib_by_key = biblio_by_key(bib_database)

    literature_to_omit = []
    with open("./data/omitted_literature.csv", "r") as file:
        reader = csv.DictReader(file)
        for r in reader:
            entry = bib_by_doi.get(r["DOI"])
            if entry:
                key = entry["ID"]
                literature_to_omit.append(key)

    db_file.parent.mkdir(exist_ok=True)
    create_database(db_file, schema_file)

    source = Path(f"{data_root}/sources")
    for dir in sorted(source.iterdir()):
        processed_source = dir / "processed_data"

        if dir.name in literature_to_omit:
            continue

        if not processed_source.is_dir():
            continue

        for file in sorted(processed_source.iterdir()):
            if file.name.startswith("._"):
                continue
            elif file.suffix == ".csv":
                print("Ingesting", file.name)
                ingest_file(file, db_file, bib_by_doi)

        ingest_notes(dir.name, db_file, dir, bib_by_key)

    add_surfactant_types(db_file)

    ingest_flag_annotations(db_file, Path(data_root))

    update_metadata(db_file, version, date, commit)

    print("Database build complete.")
    print(f"Version: {version}")
    print(f"Git commit: {commit}")
    print(f"Output: {db_file}")


def build_release():
    version_info = toml.loads(Path("version.toml").read_text())

    version = version_info["version"]
    release_dir = Path("release")
    release_dir.mkdir(exist_ok=True)

    # Clean up previous releases
    if release_dir.exists():
        shutil.rmtree(release_dir)

    release_dir.mkdir()

    print("Checking repository state...")
    check_clean_git_tree()

    print("Building database...")
    database_release()

    if not Path("target/surfpro2.db").is_file():
        raise RuntimeError("Database was not generated.")

    print("Creating repository archive...")
    create_git_archive(
        "HEAD",
        release_dir / f"SurfPro2-{version}-source.zip",
    )
    print("Creating target archive...")
    create_build_archive(
        version,
        release_dir / f"SurfPro2-{version}-build",
    )
    print("Release artefacts generated successfully.")


def main():
    initialise_database()


if __name__ == "__main__":
    main()
