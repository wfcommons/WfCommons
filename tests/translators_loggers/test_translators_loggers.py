#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright (c) 2021-2026 The WfCommons Team.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

import pathlib
import pytest
import shutil
import sys
import json
import time
import re
import os

from tests.test_helpers import _recursive_chmod
from tests.test_helpers import _create_fresh_local_dir
from tests.test_helpers import _remove_local_dir_if_it_exists
from tests.test_helpers import _start_docker_container
from tests.test_helpers import _shutdown_docker_container_and_remove_image
from tests.test_helpers import _compare_workflows

from wfcommons import BlastRecipe, EpigenomicsRecipe, BwaRecipe, CyclesRecipe, GenomeRecipe, MontageRecipe, \
    RnaseqRecipe, SeismologyRecipe, SoykbRecipe, SrasearchRecipe
from wfcommons.common import Workflow, Task
from wfcommons.wfbench import WorkflowBenchmark
from wfcommons.wfbench import DaskTranslator
from wfcommons.wfbench import ParslTranslator
from wfcommons.wfbench import PyCompssTranslator
from wfcommons.wfbench import NextflowTranslator
from wfcommons.wfbench import AirflowTranslator
from wfcommons.wfbench import BashTranslator
from wfcommons.wfbench import TaskVineTranslator
from wfcommons.wfbench import MakeflowTranslator
from wfcommons.wfbench import SnakemakeTranslator
from wfcommons.wfbench import CWLTranslator
from wfcommons.wfbench import StreamflowTranslator
from wfcommons.wfbench import PegasusTranslator
from wfcommons.wfbench import SwiftTTranslator

from wfcommons.wfinstances import PegasusLogsParser, NextflowLogsParser
from wfcommons.wfinstances.logs import TaskVineLogsParser, StreamflowLogsParser
from wfcommons.wfinstances.logs import MakeflowLogsParser
from wfcommons.wfinstances.logs import ROCrateLogsParser
from wfcommons.wfinstances.logs import SnakemakeLogsParser


def _create_workflow_benchmark() -> (WorkflowBenchmark, int):
    # Create a workflow benchmark object to generate specifications based on a recipe (in /tmp/, whatever)
    desired_num_tasks = 45
    benchmark_full_path = f"/tmp/blast-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/epigenomics-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/bwa-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/cycles-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/genome-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/montage-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/rnaseq-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/seismology-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/soykb-benchmark-{desired_num_tasks}.json"
    # benchmark_full_path = f"/tmp/srasearch-benchmark-{desired_num_tasks}.json"
    shutil.rmtree(benchmark_full_path, ignore_errors=True)
    benchmark = WorkflowBenchmark(recipe=BlastRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=EpigenomicsRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=BwaRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=CyclesRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=GenomeRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=MontageRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=RnaseqRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=SeismologyRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=SoykbRecipe, num_tasks=desired_num_tasks)
    # benchmark = WorkflowBenchmark(recipe=SrasearchRecipe, num_tasks=desired_num_tasks)
    benchmark.create_benchmark(pathlib.Path("/tmp/"), cpu_work=10, data=10, percent_cpu=0.6)
    with open(benchmark_full_path, "r") as f:
        generated_json = json.load(f)
        num_tasks = len(generated_json["workflow"]["specification"]["tasks"])
    return benchmark, num_tasks

#############################################################################
## Methods to perform additional setup required by the backend
#############################################################################

def noop(container):
    pass

def _additional_setup_taskvine(container):
    # Create the poncho package
    exit_code, output = container.exec_run(cmd=["bash", "-c",
                                                "source ~/conda/etc/profile.d/conda.sh && conda activate && poncho_package_create taskvine_poncho.json taskvine_poncho.tar.gz"],
                                           user="wfcommons",
                                           stdout=True, stderr=True)
    if exit_code != 0:
        raise Exception("Failed to setup TaskVine: cannot create poncho package")
    # Start a vine worker in the background
    exit_code, output = container.exec_run(
        cmd=["bash", "-c", "source ~/conda/etc/profile.d/conda.sh && conda activate && vine_worker localhost 9123"],
        detach=True, stdout=True, stderr=True)
   # Note that exit_code will always be None because of detach=True. So hopefully this works.
   # TODO?: check that the vine_worker is running (so as to abort early)

def _additional_setup_pegasus(container):
    # Start Condor (condor_master starts all the daemons: images built before Dockerfile.pegasus was fixed also
    # start a second collector and a second startd, whose jobs would share a cgroup with (and get killed by)
    # the jobs of the first startd, so these lines are removed from the script first)
    exit_code, output = container.exec_run(cmd=["bash", "-c",
                                                "sed -i -e '/sudo condor_collector/d' -e '/sudo condor_startd/d' "
                                                "/home/wfcommons/start_condor.sh && "
                                                "bash /home/wfcommons/start_condor.sh"],
                                           user="wfcommons",
                                           stdout=True, stderr=True)
    if exit_code != 0:
        raise Exception("Failed to setup Pegasus: cannot start HTCondor")
    # Run pegasus script
    exit_code, output = container.exec_run(cmd=["bash", "-c",
                                                "python3 ./pegasus_workflow.py"],
                                           user="wfcommons",
                                           stdout=True, stderr=True)
    if exit_code != 0:
        raise Exception("Failed to setup Pegasus: error while running the pegasus_workflow.py script")

def _additional_setup_swiftt(container):
    # Start a redis server in the background
    exit_code, output = container.exec_run(
        cmd=["bash", "-c", "redis-server"], user="wfcommons", detach=True, stdout=True, stderr=True)
    # Note that exit_code will always be None because of detach=True.

    # Give redis time to start!
    time.sleep(1)

    # Check that the redis-server is up
    exit_code, output = container.exec_run(
        cmd=["bash", "-c", "redis-cli ping"], user="wfcommons", stdout=True, stderr=True)
    if output.decode().strip() != 'PONG':
        raise Exception("Failed to start redis-server...")

additional_setup_methods = {
    "dask": noop,
    "parsl": noop,
    "pycompss": noop,
    "nextflow": noop,
    "airflow": noop,
    "bash": noop,
    "taskvine": _additional_setup_taskvine,
    "makeflow": noop,
    "snakemake": noop,
    "cwl": noop,
    "streamflow": noop,
    "pegasus": _additional_setup_pegasus,
    "swiftt": _additional_setup_swiftt,
}

#############################################################################
## Methods to run the various workflows, kill the container, and check sanity
#############################################################################

def run_workflow_dask(container, num_tasks, str_dirpath):
    exit_code, output = container.exec_run("python ./dask_workflow.py", user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (output.decode().count("benchmark completed")  == num_tasks)
    # TODO: Look at the (I think) generated run.json file on the container?

def run_workflow_parsl(container, num_tasks, str_dirpath):
    exit_code, output = container.exec_run("python ./parsl_workflow.py", user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    output = output.decode("utf-8", errors="replace")
    assert exit_code == 0, output
    assert f"Workflow completed successfully: {num_tasks} tasks" in output, output

def run_workflow_pycompss(container, num_tasks, str_dirpath):
    # A login shell loads /etc/profile.d/compss.sh. Keep the job logs in the mounted directory.
    exit_code, output = container.exec_run(
        cmd=["bash", "-lc",
             'export WFBENCH_BIN="$PWD/bin" WFBENCH_DATA="$PWD/data" && '
             'exec runcompss --lang=python --cpu_affinity=disabled --summary --log_dir="$PWD" pycompss_workflow.py'],
        user="wfcommons", stdout=True, stderr=True)
    output = output.decode("utf-8", errors="replace")
    assert exit_code == 0, output
    assert re.search(rf"Total executed tasks: {num_tasks}\b", output), output

def run_workflow_nextflow(container, num_tasks, str_dirpath):
    # Run the workflow!
    exit_code, output = container.exec_run(f"nextflow run ./workflow.nf --pwd . -c ./nextflow-wfcommons.config", user="wfcommons", stdout=True, stderr=True)
    ignored, task_exit_codes = container.exec_run("find . -name .exitcode -exec cat {} \\;", user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (task_exit_codes.decode() == num_tasks * "0")

def run_workflow_airflow(container, num_tasks, str_dirpath):
    # Run the workflow! (use a specific working directory)
    # TODO: Remove the hardcoded Blast-Benchmark as it's ugly
    exit_code, output = container.exec_run(cmd=["sh", "-c", "cd /home/wfcommons/ && sudo /bin/bash /run_a_workflow.sh Blast-Benchmark"],
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (output.decode().count("completed") == num_tasks * 2)

def run_workflow_bash(container, num_tasks, str_dirpath):
    # Run the workflow!
    exit_code, output = container.exec_run(cmd="/bin/bash ./run_workflow.sh", user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (output.decode().count("benchmark completed") == num_tasks)

def run_workflow_taskvine(container, num_tasks, str_dirpath):
    # Run the workflow!
    exit_code, output = container.exec_run(cmd=["bash", "-c", "source ~/conda/etc/profile.d/conda.sh && conda activate && python3 ./taskvine_workflow.py"],
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (output.decode().count("completed") == num_tasks)

def run_workflow_makeflow(container, num_tasks, str_dirpath):
    # Run the workflow (with full logging)
    exit_code, output = container.exec_run(cmd=["bash", "-c", "source ~/conda/etc/profile.d/conda.sh && conda activate && makeflow --log-verbose  --monitor=./monitor_data/ ./workflow.makeflow"],
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    num_completed_jobs = len(re.findall(r'job \d+ completed', output.decode()))
    assert (num_completed_jobs == num_tasks)

def run_workflow_snakemake(container, num_tasks, str_dirpath):
    # Run the workflow (with full logging)
    exit_code, output = container.exec_run(cmd=["bash", "-c", "snakemake -s ./workflow.smk --cores 1 --logger snkmt --logger-snkmt-db ./snkmt.sqlite --no-temp "],
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    num_completed_jobs = len(re.findall(r'Finished jobid: \d+', output.decode()))
    assert (num_completed_jobs - 1 == num_tasks) # Discounting the "all_tasks" rule

def run_workflow_cwl(container, num_tasks, str_dirpath):
    # Run the workflow!
    # Note that the input file is hardcoded and Blast-specific
    exit_code, output = container.exec_run(cmd="cwltool ./main.cwl --split_fasta_00000001_input ./data/workflow_infile_0001 ",
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
        # this below is ugly (the 3 is for "workflow", "compile_output_files" and "compile_log_files",
    # and there is a 2* because there is a message for the job and for the step)
    assert (output.decode().count("completed success") == 3 + 2 *num_tasks)

def run_workflow_streamflow(container, num_tasks, str_dirpath):
    import zipfile

    def run_checked(cmd):
        exit_code, output = container.exec_run(
            cmd=cmd,
            user="wfcommons",
            stdout=True,
            stderr=True,
        )
        output = output.decode("utf-8", errors="replace")
        assert exit_code == 0, f"Command failed: {cmd}\n{output}"
        return output

    # Run the workflow
    workflow_name = "wfcommons-test"

    output = run_checked([
        "streamflow", "run",
        "--name", workflow_name,
        "./streamflow.yml",
    ])

    # Two additional steps for compiling output and log files
    assert output.count("COMPLETED Step") == num_tasks + 2, output

    # Generate the RO-Crate
    output = run_checked([
        "streamflow", "prov", workflow_name,
    ])

    # Locate the provenance archive
    directory = pathlib.Path(str_dirpath)
    archives = list(directory.glob("*.zip"))

    assert len(archives) == 1, (
        f"Expected one provenance archive, found {archives}\n"
        f"StreamFlow output:\n{output}\n"
        f"Directory contents: {list(directory.iterdir())}"
    )

    # Extract the RO-Crate
    crate_dir = directory / "RO-Crate"

    with zipfile.ZipFile(archives[0]) as archive:
        archive.extractall(crate_dir)

    # Check that the metadata file exists
    assert (crate_dir / "ro-crate-metadata.json").is_file(), (
        f"Missing RO-Crate metadata.\n"
        f"Extracted files: {list(crate_dir.rglob('*'))}"
    )

def run_workflow_pegasus(container, num_tasks, str_dirpath):
    # Run the workflow!
    exit_code, output = container.exec_run(cmd="bash /home/wfcommons/run_workflow.sh",
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert("success" in output.decode())

def run_workflow_swiftt(container, num_tasks, str_dirpath):
    # Run the workflow!
    exit_code, output = container.exec_run(cmd="swift-t workflow.swift",
                                           user="wfcommons", stdout=True, stderr=True)
    # Check sanity
    assert exit_code == 0, output.decode("utf-8", errors="replace")
    assert (output.decode().count("completed!") == num_tasks)

run_workflow_methods = {
    "dask": run_workflow_dask,
    "parsl": run_workflow_parsl,
    "pycompss": run_workflow_pycompss,
    "nextflow": run_workflow_nextflow,
    "airflow": run_workflow_airflow,
    "bash": run_workflow_bash,
    "taskvine": run_workflow_taskvine,
    "makeflow": run_workflow_makeflow,
    "snakemake": run_workflow_snakemake,
    "cwl": run_workflow_cwl,
    "streamflow": run_workflow_streamflow,
    "pegasus": run_workflow_pegasus,
    "swiftt": run_workflow_swiftt,
}

translator_classes = {
    "dask": DaskTranslator,
    "parsl": ParslTranslator,
    "pycompss": PyCompssTranslator,
    "nextflow": NextflowTranslator,
    "airflow": AirflowTranslator,
    "bash": BashTranslator,
    "taskvine": TaskVineTranslator,
    "makeflow": MakeflowTranslator,
    "snakemake": SnakemakeTranslator,
    "cwl": CWLTranslator,
    "streamflow": StreamflowTranslator,
    "pegasus": PegasusTranslator,
    "swiftt": SwiftTTranslator,
}


class TestTranslators:

    @pytest.mark.parametrize(
        "backend",
        [
          "swiftt",
          "dask",
          "parsl",
          "pycompss",
          "nextflow",
          "airflow",
          "bash",
          "taskvine",
          "makeflow",
          "snakemake",
          "cwl",
          "streamflow",
          "pegasus",
        ])
    @pytest.mark.unit
    # @pytest.mark.skip(reason="tmp")
    def test_translator(self, backend) -> None:
        # Create workflow benchmark
        benchmark, num_tasks = _create_workflow_benchmark()

        # Create a local translation directory
        str_dirpath = "/tmp/" + backend + "_translated_workflow/"
        dirpath = pathlib.Path(str_dirpath)
        # dirpath = _create_fresh_local_dir(str_dirpath)
        _remove_local_dir_if_it_exists(str_dirpath)

        # Perform the translation
        sys.stderr.write(f"\n[{backend}] Translating workflow...\n")
        translator = translator_classes[backend](benchmark.workflow)
        translator.translate(output_folder=dirpath)

        # Make the directory that holds the translation world-writable,
        # so that we don't have any permission shenanigans
        _recursive_chmod(dirpath, 0o777)

        # Start the Docker container
        container = _start_docker_container(backend, str_dirpath, str_dirpath, str_dirpath + "bin/")

        # Do whatever necessary setup
        additional_setup_methods[backend](container)

        # Run the workflow
        sys.stderr.write(f"[{backend}] Running workflow...\n")
        start_time = time.time()
        run_workflow_methods[backend](container, num_tasks, str_dirpath)
        sys.stderr.write(f"[{backend}] Workflow ran in %.2f seconds\n" % (time.time() - start_time))

        # Make the whole content world-writable/readable
        # so that we don't have any permission shenanigans for loggers below
        exit_code, output = container.exec_run(cmd=["bash", "-c", "chmod -R 0777 ."],
                                               user="wfcommons",
                                               stdout=True, stderr=True)

        # Run the log parser if any
        parser = None
        if backend == "pegasus":
            parser = PegasusLogsParser(dirpath / "work/wfcommons/pegasus/Blast-Benchmark/run0001/")
        elif backend == "taskvine":
            parser = TaskVineLogsParser(dirpath / "vine-run-info/most-recent/vine-logs", filenames_to_ignore=["stress-ng", "wfbench"])
        elif backend == "makeflow":
            parser = MakeflowLogsParser(execution_dir = dirpath, resource_monitor_logs_dir = dirpath / "monitor_data/")
        elif backend == "streamflow":
            parser = StreamflowLogsParser(dirpath / "RO-Crate",
                                       streamflow_version="whatever",
                                       steps_to_ignore=["main.cwl#compile_output_files", "main.cwl#compile_log_files"],
                                       file_extensions_to_ignore=[".out", ".err"],
                                       instruments_to_ignore=["shell.cwl"])
        elif backend == "nextflow":
            parser = NextflowLogsParser(dirpath, nextflow_version="whatever")
        elif backend == "snakemake":
            parser = SnakemakeLogsParser(dirpath, snkmt_db=dirpath / "snkmt.sqlite", rules_to_ignore=["all_wfbench_tasks"])


        if parser is not None:
            sys.stderr.write(f"[{backend}] Parsing the logs...\n")
            reconstructed_workflow : Workflow = parser.build_workflow(f"reconstructed_workflow_{backend}")
            reconstructed_workflow.write_json(pathlib.Path("/tmp/reconstructed_workflow.json"))
            original_workflow : Workflow = benchmark.workflow

            _compare_workflows(original_workflow, reconstructed_workflow)

        # sys.stderr.write("** SLEEPING INFINITY FOR DEBUGGING PURPOSES **\n")
        # time.sleep(1000000)

        # Shutdown the container (weirdly, container is already shutdown by now... not sure how)
        _shutdown_docker_container_and_remove_image(container)

        # Remove the created local directory
        _remove_local_dir_if_it_exists(str_dirpath)

