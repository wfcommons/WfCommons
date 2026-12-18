#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright (c) 2025 The WfCommons Team.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

import json
import pathlib
import sys
import pytest

from wfcommons.common import File, Task, Workflow
from wfcommons.wfchef.chef import analyzer_summary, create_recipe, main
from wfcommons.wfinstances import Instance, InstanceAnalyzer, InstanceElement


def _write_instance(path: pathlib.Path, tasks: list[tuple[str, float | None]]) -> None:
    workflow = Workflow(name=path.stem)
    for i, (name, runtime) in enumerate(tasks):
        workflow.add_task(Task(name, f"t{i}", runtime, input_files=[File(f"in{i}.txt", i + 1)],
                               output_files=[File(f"out{i}.bin", i + 1)]))
    workflow.write_json(path)


class TestInstanceAnalyzer:

    @pytest.mark.unit
    def test_partial_runtimes(self, tmp_path: pathlib.Path) -> None:
        path = tmp_path / "partial.json"
        _write_instance(path, [("split", 0.0), ("split", None), ("split", 2.5), ("merge", None)])
        analyzer = InstanceAnalyzer()
        analyzer.append_instance(Instance(path))
        summary = analyzer.build_summary(["split", "merge"])

        assert summary["split"]["runtime"]["data"] == [0.0, 2.5]
        assert summary["split"]["input"][".txt"]["data"] == [1, 2, 3]
        assert summary["merge"]["runtime"] == {"min": None, "max": None, "distribution": None, "data": []}
        assert summary["merge"]["output"][".bin"]["data"] == [4]

    @pytest.mark.unit
    def test_rebuild_after_recording_zero(self, tmp_path: pathlib.Path) -> None:
        path = tmp_path / "partial.json"
        _write_instance(path, [("split", None), ("split", 0.0), ("split", None)])
        instance = Instance(path)
        analyzer = InstanceAnalyzer()
        analyzer.append_instance(instance)
        original = analyzer.build_summary(["split"])
        instance.workflow.tasks["t0"].runtime = 0.0
        updated = analyzer.build_summary(["split"])
        assert original["split"]["runtime"]["data"] == [0.0]
        assert updated["split"]["runtime"]["data"] == [0.0, 0.0]
        analyzer.generate_fit_plots(InstanceElement.RUNTIME, str(tmp_path / "plot"))
        assert not list(tmp_path.glob("*.png"))

    @pytest.mark.unit
    def test_no_runtimes(self, tmp_path: pathlib.Path) -> None:
        path = tmp_path / "plan.json"
        _write_instance(path, [("split", None)])
        analyzer = InstanceAnalyzer()
        analyzer.append_instance(Instance(path))
        summary = analyzer.build_summary(["split"], include_raw_data=False)
        assert summary["split"]["runtime"] == {"min": None, "max": None, "distribution": None}
        analyzer.generate_fit_plots(InstanceElement.RUNTIME, str(tmp_path / "plot"))
        assert not list(tmp_path.glob("*.png"))

    @pytest.mark.unit
    def test_recipe_runtime_coverage(self, tmp_path: pathlib.Path) -> None:
        _write_instance(tmp_path / "partial.json", [("split", 1.0), ("merge", None)])
        _write_instance(tmp_path / "plan.json", [("sort", None)])
        output = tmp_path / "recipe"
        with pytest.raises(ValueError, match="No runtime observations.*merge.*sort"):
            create_recipe(tmp_path, output, "example")
        assert not output.exists()

        # A separate run can supply missing observations, including a genuine zero.
        _write_instance(tmp_path / "extra.json", [("merge", 0.0), ("sort", 3.0)])
        summary = analyzer_summary(tmp_path)
        assert summary["merge"]["runtime"]["max"] == 0.0
        assert summary["sort"]["runtime"]["min"] == 3.0

    @pytest.mark.unit
    def test_default_runtime_only_fills_missing_samples(self, tmp_path: pathlib.Path) -> None:
        path = tmp_path / "mixed.json"
        _write_instance(path, [("split", 0.0), ("split", None), ("split", 1.5), ("split", None)])
        instance = Instance(path)
        analyzer = InstanceAnalyzer()
        analyzer.append_instance(instance)
        summary = analyzer.build_summary(["split"], default_runtime=2.5)
        assert summary["split"]["runtime"]["data"] == [0.0, 2.5, 1.5, 2.5]
        assert summary["split"]["runtime"]["distribution"] is not None
        assert instance.workflow.tasks["t1"].runtime is None
        measured = analyzer.build_summary(["split"])
        assert measured["split"]["runtime"]["data"] == [0.0, 1.5]

    @pytest.mark.unit
    @pytest.mark.parametrize("seconds", [0.0, 2.5])
    def test_recipe_default_runtime(self, tmp_path: pathlib.Path, monkeypatch, capsys, seconds: float) -> None:
        path = tmp_path / "plan.json"
        _write_instance(path, [("split", None), ("split", None)])
        original = path.read_bytes()
        output = tmp_path / "recipe"
        args = ["wfchef", "create", str(tmp_path), "-o", str(output), "-n", "example", "--no-install"]
        monkeypatch.setattr(sys, "argv", args)
        with pytest.raises(SystemExit) as exc:
            main()
        assert exc.value.code == 2
        assert "--default-runtime" in capsys.readouterr().err
        assert not output.exists()

        monkeypatch.setattr(sys, "argv", args + ["--default-runtime", str(seconds)])
        main()
        stats = json.loads((output / "wfchef_recipe_example" / "task_type_stats.json").read_text())
        assert stats["split"]["runtime"] == {"min": seconds, "max": seconds, "distribution": None}
        assert path.read_bytes() == original

    @pytest.mark.unit
    @pytest.mark.parametrize("seconds", [-1.0, float("nan"), float("inf"), False])
    def test_invalid_default_runtime(self, tmp_path: pathlib.Path, seconds: float) -> None:
        _write_instance(tmp_path / "plan.json", [("split", None)])
        output = tmp_path / "recipe"
        with pytest.raises(ValueError, match="finite, non-negative"):
            create_recipe(tmp_path, output, "example", default_runtime=seconds)
        assert not output.exists()

    @pytest.mark.unit
    def test_recipe_cutoff(self, tmp_path: pathlib.Path) -> None:
        _write_instance(tmp_path / "small.json", [("split", None)])
        _write_instance(tmp_path / "large.json", [("split", 2.5), ("merge", None)])
        # Only the first graph fits the cutoff, which includes the source and sink.
        summary = analyzer_summary(tmp_path, cutoff=3)
        assert set(summary) == {"split"}
        assert summary["split"]["runtime"]["min"] == 2.5

    @pytest.fixture
    def instance(self) -> pathlib.Path:
        instance = {
            "name": "workflow_test",
            "description": "Instance generate for WfCommons Test",
            "createdAt": "2020-12-30T02:19:01.238077",
            "schemaVersion": "1.6",
            "author": {
                "name": "wfcommons",
                "email": "support@wfcommons.org"
            },
            "workflow": {
                "specification": {
                    "tasks": [
                        {
                            "name": "task_01",
                            "id": "task_01",
                            "children": [],
                            "inputFiles": ["input_01.txt", "input_02.txt"],
                            "outputFiles": ["output_01.txt"],
                            "parents": []
                        }
                    ],
                    "files": [
                        {"id": "input_01.txt", "sizeInBytes": 10}, {"id": "input_02.txt", "sizeInBytes": 20},
                        {"id": "output_01.txt", "sizeInBytes": 15}
                    ]
                },
                "execution": {
                    "makespanInSeconds": 111.5,
                    "executedAt": "2024-11-30T03:25:55+00:00",
                    "tasks": [
                        {
                            "id": "task_01",
                            "runtimeInSeconds": 0.052203,
                            "command": {
                                "program": "program_1",
                                "arguments": ["a", "b"]
                            },
                            "coreCount": 1,
                            "avgCPU": 90.123,
                            "readBytes": 150,
                            "writtenBytes": 200,
                            "memoryInBytes": 300,
                            "machines": ["worker-1"]
                        }
                    ],
                    "machines": [
                        {"nodeName": "worker-1", "cpu": {"coreCount": 24}}
                    ]
                }
            },
            "runtimeSystem": {"name": "wfcommons", "version": "1.0", "url": "https://wfcommons.org"}
        }
        instance_path = pathlib.Path("/tmp/wfcommons_test_workflow.json")
        instance_path.write_text(json.dumps(instance))
        return instance_path

    @pytest.mark.unit
    def test_instance_analyzer_summary(self, instance : pathlib.Path) -> None:
        instance = Instance(instance)
        analyzer = InstanceAnalyzer()
        analyzer.append_instance(instance)
        workflow_tasks = ['task_01']
        summary = analyzer.build_summary(workflow_tasks, include_raw_data=False)
        assert(summary == {'task_01': {'runtime': {'min': 0.052203, 'max': 0.052203, 'distribution': {'name': 'dweibull', 'params': [0.19451622991431783, 4.155260197271249e-34, 1.161132255170155]}}, 'input': {'.txt': {'distribution': {'name': 'rdist', 'params': [1.5504806356651624, 0.0013236200991527764, 0.0013236200991527767]}, 'min': 10, 'max': 20}}, 'output': {'.txt': {'distribution': None, 'min': 15, 'max': 15}}}})
