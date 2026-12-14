# -*- coding: utf-8 -*-
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#    A copy of the GNU General Public License is available at
#    http://www.gnu.org/licenses/gpl-3.0.html

"""Test meteor workflow (Nextflow launcher)"""

import re
from pathlib import Path

import pytest

from ..workflow import Workflow


def _fake_nextflow(bin_dir: Path, status: int = 0) -> Path:
    """A nextflow executable that writes its arguments, one per line"""
    bin_dir.mkdir()
    args_file = bin_dir / "args.txt"
    nextflow = bin_dir / "nextflow"
    nextflow.write_text(f'#!/bin/sh\nprintf "%s\\n" "$@" > "{args_file}"\nexit {status}\n')
    nextflow.chmod(0o755)
    return args_file


def test_workflow_file_is_shipped() -> None:
    """nf-meteor.nf is in the package, without a pinned meteor version"""
    workflow = Workflow.workflow_file()
    assert workflow.is_file()
    text = workflow.read_text()
    assert "process meteor_mapping" in text
    # every process runs the meteor of the environment that launched it
    assert not re.search(r"^\s*conda\s", text, flags=re.M)


def test_command_download(tmp_path: Path) -> None:
    workflow = Workflow(
        tmp_path / "fastq",
        tmp_path / "out",
        catalogue_name="hs_10_4_gut",
        threads=8,
        taxonomy=True,
        check_md5=True,
    )
    assert workflow.command("nextflow", Path("nf-meteor.nf")) == [
        "nextflow",
        "run",
        "nf-meteor.nf",
        "--in",
        str(tmp_path / "fastq"),
        "--out",
        str(tmp_path / "out"),
        "--cpus",
        "8",
        "--catalogue_name",
        "hs_10_4_gut",
        "--fast",
        "--check_catalogue",
    ]


def test_command_catalogue_dir(tmp_path: Path) -> None:
    workflow = Workflow(
        tmp_path / "fastq",
        tmp_path / "out",
        ref_dir=tmp_path / "hs_10_4_gut",
        resistance=True,
        trees=True,
        work_dir=tmp_path / "work",
        config=tmp_path / "slurm.config",
        resume=True,
    )
    # -c is an option of nextflow itself: before run
    assert workflow.command("nextflow", Path("nf-meteor.nf")) == [
        "nextflow",
        "-c",
        str(tmp_path / "slurm.config"),
        "run",
        "nf-meteor.nf",
        "--in",
        str(tmp_path / "fastq"),
        "--out",
        str(tmp_path / "out"),
        "--cpus",
        str(Workflow.DEFAULT_NUM_THREADS),
        "--catalogue",
        str(tmp_path / "hs_10_4_gut"),
        "--resistance",
        "--resistance_trees",
        "-w",
        str(tmp_path / "work"),
        "-resume",
    ]


def test_one_catalogue(tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        Workflow(tmp_path, tmp_path)
    with pytest.raises(ValueError):
        Workflow(tmp_path, tmp_path, ref_dir=tmp_path, catalogue_name="hs_10_4_gut")


def test_execute(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    args_file = _fake_nextflow(tmp_path / "bin")
    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    Workflow(tmp_path, tmp_path / "out", ref_dir=tmp_path).execute()
    args = args_file.read_text().splitlines()
    assert args[0] == "run"
    # the workflow of the installed meteor
    assert Path(args[1]).name == "nf-meteor.nf" and Path(args[1]).is_file()
    assert args[2:4] == ["--in", str(tmp_path)]


def test_execute_failure(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _fake_nextflow(tmp_path / "bin", status=3)
    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    with pytest.raises(SystemExit) as error:
        Workflow(tmp_path, tmp_path / "out", ref_dir=tmp_path).execute()
    assert error.value.code == 3


def test_execute_without_nextflow(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(SystemExit) as error:
        Workflow(tmp_path, tmp_path / "out", ref_dir=tmp_path).execute()
    assert error.value.code == 1
