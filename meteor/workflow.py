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

"""Run the whole meteor workflow with Nextflow"""

import importlib.resources
import logging
import shutil
import subprocess
import sys
from dataclasses import dataclass
from importlib.resources.abc import Traversable
from pathlib import Path
from typing import ClassVar


@dataclass
class Workflow:
    """Launch nf-meteor.nf, shipped in the meteor package, with Nextflow.

    The processes run the meteor of the current environment, so the workflow
    always has the version of the installed meteor.
    """

    NEXTFLOW: ClassVar[str] = "nextflow"
    WORKFLOW_FILE: ClassVar[tuple[str, ...]] = ("nf", "nf-meteor.nf")
    DEFAULT_NUM_THREADS: ClassVar[int] = 4

    fastq_dir: Path
    output_dir: Path
    ref_dir: Path | None = None
    catalogue_name: str | None = None
    threads: int = DEFAULT_NUM_THREADS
    taxonomy: bool = False
    check_md5: bool = False
    resistance: bool = False
    trees: bool = False
    work_dir: Path | None = None
    config: Path | None = None
    resume: bool = False

    def __post_init__(self) -> None:
        if (self.ref_dir is None) == (self.catalogue_name is None):
            raise ValueError("Give either a catalogue directory or a catalogue name")

    @classmethod
    def workflow_file(cls) -> Traversable:
        """The Nextflow workflow of the installed meteor"""
        return importlib.resources.files("meteor").joinpath(*cls.WORKFLOW_FILE)

    def command(self, nextflow: str, workflow: Path) -> list[str]:
        """Nextflow command line of the workflow

        :param nextflow: (str) Path to the nextflow executable
        :param workflow: (Path) Path to nf-meteor.nf
        :return: (list) The command line
        """
        cmd = [nextflow]
        if self.config:
            # configuration file of Nextflow (executor, queue...): a main option
            cmd += ["-c", str(self.config)]
        cmd += [
            "run",
            str(workflow),
            "--in",
            str(self.fastq_dir),
            "--out",
            str(self.output_dir),
            "--cpus",
            str(self.threads),
        ]
        if self.catalogue_name:
            cmd += ["--catalogue_name", self.catalogue_name]
        else:
            cmd += ["--catalogue", str(self.ref_dir)]
        if self.taxonomy:
            cmd.append("--fast")
        if self.check_md5:
            cmd.append("--check_catalogue")
        if self.resistance:
            cmd.append("--resistance")
        if self.trees:
            cmd.append("--resistance_trees")
        if self.work_dir:
            cmd += ["-w", str(self.work_dir)]
        if self.resume:
            cmd.append("-resume")
        return cmd

    def execute(self) -> None:
        """Run the workflow, exit with the status of Nextflow when it fails"""
        nextflow = shutil.which(self.NEXTFLOW)
        if nextflow is None:
            logging.error(
                "nextflow is not installed: install it with "
                "conda install -c conda-forge -c bioconda nextflow"
            )
            sys.exit(1)
        with importlib.resources.as_file(self.workflow_file()) as workflow:
            cmd = self.command(nextflow, workflow)
            logging.info("Launch %s", " ".join(cmd))
            status = subprocess.run(cmd, check=False).returncode
        if status != 0:
            logging.error("The workflow failed (nextflow exit status %d)", status)
            sys.exit(status)
        logging.info("Results of the workflow in %s", self.output_dir)
