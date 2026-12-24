"""Shim so every script can `from config_import import cfg` regardless of cwd."""
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "cfg", Path(__file__).resolve().parent / "00_config.py")
cfg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cfg)
