"""Shared synthetic SQLite3 v4.0 `.sample5` and `.study5` fixtures."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from types import ModuleType

import pytest

EXAMPLES_DIR = Path(__file__).resolve().parent.parent / "examples"


def _load_example_module(filename: str) -> ModuleType:
    path = EXAMPLES_DIR / filename
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def builder_module() -> ModuleType:
    return _load_example_module("06_build_synthetic_files.py")


@pytest.fixture(scope="session")
def pyarrow_example_module() -> ModuleType:
    return _load_example_module("04_minimal_pyarrow_reader.py")


@pytest.fixture()
def dda_sample5(tmp_path: Path, builder_module: ModuleType) -> Path:
    return builder_module.build_dda_sample5(tmp_path / "demo_dda.sample5")


@pytest.fixture()
def dia_sample5(tmp_path: Path, builder_module: ModuleType) -> Path:
    return builder_module.build_dia_sample5(tmp_path / "demo_dia.sample5")


@pytest.fixture()
def demo_study5(tmp_path: Path, builder_module: ModuleType) -> Path:
    return builder_module.build_study5(tmp_path / "demo.study5")


@pytest.fixture()
def demo_lib3(tmp_path: Path, builder_module: ModuleType) -> Path:
    return builder_module.build_lib3(tmp_path / "demo.lib3", include_msn=True)


@pytest.fixture()
def demo_lib3_ms2_only(tmp_path: Path, builder_module: ModuleType) -> Path:
    return builder_module.build_lib3(tmp_path / "demo_ms2.lib3", include_msn=False)
