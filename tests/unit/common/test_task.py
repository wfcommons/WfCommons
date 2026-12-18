#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright (c) 2024-2025 The WfCommons Team.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

import pytest

from wfcommons.common import Task, TaskType, File, Machine, MachineSystem


task_name = "Task Test"
task_id = "task_test_1"
input_files = [File(file_id="file_in_1", size=10), File(file_id="file_in_2", size=20)]
output_files = [File(file_id="file_out_1", size=30), File(file_id="file_out_2", size=40)]


class TestTask:
   
    @pytest.fixture
    def task(self) -> Task:
        return Task(
            name=task_name,
            task_id=task_id,
            runtime=123.45,
            cores=2.0,
            input_files=input_files,
            output_files=output_files,
            category="task_test",
            machines=[Machine(name="machine_1", cpu = {"coreCount": 48, "speedInMHz": 1200, "vendor": "Vendor Name"})],
            program="program",
            args=["arg_1", "arg_2"],
            avg_cpu=0.5,
            bytes_read=12345,
            bytes_written=54321,
            memory=10,
            energy=100,
            avg_power=1.0,
            priority=100,
            executed_at="2024-09-15T08:59:33.699321-04:00",
            task_type=TaskType.COMPUTE,
            launch_dir="/tmp",
        )

    @pytest.mark.unit
    def test_task_specification(self, task: Task) -> None:

        task_specification = {
            "name": task_name,
            "id": task_id,
            "parents": [],
            "children": [],
            "inputFiles": [str(f) for f in input_files],
            "outputFiles": [str(f) for f in output_files]
        }

        assert(task_specification == task.specification_as_dict())

    @pytest.mark.unit
    def test_task_execution(self, task: Task) -> None:

        task_execution = {
            "id": task_id,
            "runtimeInSeconds": 123.45,
            "command": {
                "program": "program",
                "arguments": ["arg_1", "arg_2"]
            },
            "coreCount": 2.0,
            "avgCPU": 0.5,
            "readBytes": 12345,
            "writtenBytes": 54321,
            "memoryInBytes": 10,
            "energyInKWh": 100,
            "avgPowerInW": 1.0,
            "priority": 100,
            "machines": ["machine_1"],
            "executedAt": "2024-09-15T08:59:33.699321-04:00",
            "category": "task_test",
            "launchDir": "/tmp"
        }

        assert(task_execution == task.execution_as_dict())

    @pytest.mark.unit
    def test_optional_runtime(self) -> None:
        task = Task(name=task_name, task_id=task_id)
        assert task.runtime is None
        assert task.execution_as_dict() is None

        for runtime in (0, 0.0, 0.000001):
            task.runtime = runtime
            assert task.execution_as_dict()["runtimeInSeconds"] == runtime

        task.runtime = None
        assert task.execution_as_dict() is None

    @pytest.mark.unit
    def test_task_str(self, task: Task) -> None:
        assert(task_id == str(task))
