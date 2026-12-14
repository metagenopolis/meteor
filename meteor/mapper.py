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

"""Effective mapping"""

from subprocess import run, Popen, PIPE
from dataclasses import dataclass
from pathlib import Path
from datetime import datetime
from packaging.version import parse
from re import findall
from meteor.session import Session, Component
from time import perf_counter
from typing import ClassVar, Callable, Any
from tempfile import TemporaryFile

import pysam
import logging
import sys

# HTSlib >= 1.25 can leave out the UR tag (path of the reference FASTA) of the
# @SQ lines when it writes a CRAM. With a large catalogue, the UR tags push the
# CRAM header past the HTSlib size limit (#100). meteor passes the reference to
# every reader of its CRAM files, so the UR tag is not needed.
CRAM_FORMAT_OPTIONS: list[str] = (
    ["remove_ur=1"]
    if parse(pysam.version.__htslib_version__) >= parse("1.25")
    else []
)


@dataclass
class Mapper(Session):
    """Run the bowtie"""

    DEFAULT_NUM_THREADS: ClassVar[int] = 1
    MAPPING_TYPES: ClassVar[list[str]] = ["end-to-end", "local"]
    DEFAULT_MAPPING_TYPE: ClassVar[str] = "end-to-end"
    DEFAULT_TRIM: ClassVar[int] = 80
    NO_TRIM: ClassVar[int] = 0
    DEFAULT_ALIGNMENT_NUMBER: ClassVar[int] = 100

    meteor: type[Component]
    census: dict
    fastq_list: list[str]
    mapping_type: str
    trim: int
    alignment_number: int
    # Write bowtie2 output to <sample>_raw.cram (needed for --ka / re-counting).
    keep_raw: bool = True
    # Optional factory called with the bowtie2 SAM header; the returned object
    # receives every alignment through .feed(), while bowtie2 is still running.
    consumer_factory: Callable[[pysam.AlignmentHeader], Any] | None = None

    def __post_init__(self) -> None:
        if self.mapping_type not in Mapper.MAPPING_TYPES:
            raise ValueError(f"{self.mapping_type} is not a valid mapping type")

    def set_mapping_config(
        self,
        cram_file: Path,
        bowtie_version: str,
        mapping_data: list[int],
    ) -> dict:  # pragma: no cover
        """Define the census 1 configuration

        :param cmd: A string of the specific parameters
        :param cram_file: A path to the raw cram file
        :return: (Dict) A dict object with the census 1 config
        """
        del self.census["census"]["sample_info"]["full_sample_name"]
        config = {
            "meteor_version": self.meteor.version,
            "sample_info": self.census["census"]["sample_info"],
            "mapping": {
                "mapping_meteor_version": self.meteor.version,
                "mapping_tool": "bowtie2",
                "mapping_tool_version": bowtie_version,
                "mapping_date": datetime.now().strftime("%Y-%m-%d"),
                "reference_name": self.census["reference"]["reference_info"][
                    "reference_name"
                ],
                "reference_date": self.census["reference"]["reference_info"][
                    "reference_date"
                ],
                "database_type": self.census["reference"]["reference_info"][
                    "database_type"
                ],
                "trim": str(self.trim),
                "alignment_number": self.alignment_number,
                "mapping_type": self.mapping_type,
                "total_read_count": mapping_data[0],
                #"mapped_reads": mapping_data[2] + mapping_data[3],
                #"overall_alignment_rate": round(
                #    (mapping_data[2] + mapping_data[3]) / mapping_data[0] * 100, 2
                #),
                "fastq_files": self.fastq_list,
                "mapping_file": cram_file.name,
            },
        }
        return config

    # @profile(stream=fp)
    def execute(self) -> None:
        """Map reads"""
        cram_file = (
            self.census["directory"]
            / f"{self.census['census']['sample_info']['sample_name']}_raw.cram"
        )
        reference = (
            self.meteor.ref_dir
            / self.census["reference"]["reference_file"]["fasta_dir"]
            / self.census["reference"]["reference_file"]["fasta_filename"]
        )
        bowtie_index = (
            self.meteor.ref_dir
            / self.census["reference"]["reference_file"]["fasta_dir"]
            / self.census["reference"]["reference_info"]["reference_name"]
        )
        # bowtie2 parameters
        if self.mapping_type == "local":
            parameters = f"-p {self.meteor.threads} --local --sensitive-local "
        else:
            parameters = f"-p {self.meteor.threads} --end-to-end --sensitive "
        if self.trim > Mapper.NO_TRIM:
            parameters += f"--trim-to {self.trim} "
        if self.alignment_number > 1:
            parameters += f"-k {self.alignment_number} "
        # Check the bowtie2 version
        bowtie_exec = run(["bowtie2", "--version"], check=False, capture_output=True)
        if bowtie_exec.returncode != 0:
            logging.error(
                "Checking bowtie2 version failed:\n%s",
                bowtie_exec.stderr.decode("utf-8"),
            )
            sys.exit(1)
        bowtie_version = (
            str(bowtie_exec.stdout).split("\\n", maxsplit=1)[0].split(" ")[2]
        )
        if parse(bowtie_version) < self.meteor.MIN_BOWTIE2_VERSION:
            logging.error(
                "The bowtie2 version %s is outdated for meteor. Please update bowtie2 to >= %s.",
                bowtie_version,
                self.meteor.MIN_BOWTIE2_VERSION,
            )
            sys.exit(1)
        # Start mapping
        start = perf_counter()
        # bowtie2 stderr goes to a file: a PIPE that is only read after stdout
        # is exhausted deadlocks as soon as bowtie2 writes > 64 KiB of warnings.
        with TemporaryFile() as bowtie_stderr, Popen(
            [
                "bowtie2",
                *parameters.split(),
                "--mm",
                "--no-unal",
                "-x",
                str(bowtie_index.resolve()),
                "-U",
                ",".join(self.fastq_list),
            ],
            stdout=PIPE,
            stderr=bowtie_stderr,
        ) as mapping_exec:
            assert mapping_exec.stdout is not None
            with pysam.AlignmentFile(
                mapping_exec.stdout, "r", threads=self.meteor.threads
            ) as samdesc:
                consumer = (
                    self.consumer_factory(samdesc.header)
                    if self.consumer_factory is not None
                    else None
                )
                cram = (
                    pysam.AlignmentFile(
                        str(cram_file.resolve()),
                        "wc",
                        template=samdesc,
                        reference_filename=str(reference.resolve()),
                        format_options=CRAM_FORMAT_OPTIONS,
                        threads=self.meteor.threads,
                    )
                    if self.keep_raw
                    else None
                )
                try:
                    if cram is not None and consumer is not None:
                        feed = consumer.feed
                        write = cram.write
                        for element in samdesc:
                            write(element)
                            feed(element)
                    elif consumer is not None:
                        feed = consumer.feed
                        for element in samdesc:
                            feed(element)
                    elif cram is not None:
                        write = cram.write
                        for element in samdesc:
                            write(element)
                    else:
                        for _ in samdesc:
                            pass
                finally:
                    if cram is not None:
                        cram.close()
            # Wait for the process to finish and get the exit code
            exit_code = mapping_exec.wait()
            bowtie_stderr.seek(0)
            mapping_result = bowtie_stderr.read().decode("utf-8")
            # Check for errors and print the error output if necessary
            if exit_code != 0:
                logging.error("bowtie2 failed:\n%s", mapping_result)
                sys.exit(1)
            try:
                mapping_log = findall(r"([0-9]+)\s+\(", mapping_result)
                assert len(mapping_log) == 4
                mapping_data = [int(i) for i in mapping_log]
            except AssertionError:
                logging.error("Could not access the mapping result from bowtie2")
                sys.exit(1)
        logging.info("Completed mapping creation in %f seconds", perf_counter() - start)
        config = self.set_mapping_config(cram_file, bowtie_version, mapping_data)
        self.save_config(config, self.census["Stage1FileName"])
