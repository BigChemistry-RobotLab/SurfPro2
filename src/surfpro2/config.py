import toml
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = REPO_ROOT / "config.toml"

def load_config(config_path: Path = DEFAULT_CONFIG_PATH) -> dict:
    """Load and parse the project TOML configuration."""
    if not config_path.exists():
        raise FileNotFoundError(f"Configuration file not found at: {config_path}")

    config = toml.loads(config_path.read_text())

    return config
