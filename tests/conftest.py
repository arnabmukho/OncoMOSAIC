"""Keep pytest's temporary files inside the project (.work/pytest), never in the system temp folder."""
from pathlib import Path


def pytest_configure(config):
    if config.option.basetemp is None:
        base = Path(__file__).resolve().parents[1] / ".work" / "pytest"
        base.parent.mkdir(parents=True, exist_ok=True)   # pytest creates base itself, but not its parent
        config.option.basetemp = str(base)
