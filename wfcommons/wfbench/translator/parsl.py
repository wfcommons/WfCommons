#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright (c) 2024 The WfCommons Team.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

import keyword
import logging
from typing import Union, Optional
from collections import defaultdict, deque
import pathlib
import json
import ast
from ...common import Workflow
from .abstract_translator import Translator

this_dir = pathlib.Path(__file__).resolve().parent


class ParslTranslator(Translator):
    """
    A WfFormat parser for creating Parsl workflow benchmarks.

    :param workflow: Workflow benchmark object or path to the workflow benchmark JSON instance.
    :type workflow: Union[Workflow, pathlib.Path],
    :param logger: The logger where to log information/warning or errors (optional).
    :type logger: Logger
    """
    def __init__(self,
                 workflow: Union[Workflow, pathlib.Path],
                 logger: Optional[logging.Logger] = None) -> None:
        super().__init__(workflow, logger)
        self.parsl_script = []
        self.task_level_map = defaultdict(lambda: [])

        indegree = {}

        for task in self.tasks.values():
            indegree[task.task_id] = len(self.task_parents[task.task_id])
        queue = deque(self.root_task_names)
        top_sort = []

        while queue:
            task_name = queue.popleft()
            top_sort.append(task_name)

            for child in self.task_children[task_name]:
                indegree[child] -= 1
                if indegree[child] == 0:
                    queue.append(child)

        assert (len(top_sort) == len(self.tasks)), "Error: The workflow contains a cycle"

        levels = {task_name: 0 for task_name in top_sort}

        for task_name in top_sort:
            for child in self.task_children[task_name]:
                levels[child] = max(levels[child], levels[task_name] + 1)

        for task_name, level in levels.items():
            self.task_level_map[level].append(task_name)

        # task IDs are used as Python variable names in the generated code, which must not
        # shadow the names used by the generated code itself
        reserved = set(keyword.kwlist) | {"parsl", "generic_shell_app", "get_parsl_files", "file_map",
                                          "current_workdir", "File", "Path", "task_arr", "print",
                                          "Exception"}
        self.task_varnames = self._unique_identifiers({task_id: task_id for task_id in self.tasks},
                                                      reserved=reserved)

    def translate(self, output_folder: pathlib.Path) -> None:
        """
        Translate a workflow benchmark description (WfFormat) into an actual workflow application.

        :param output_folder: The path to the folder in which the workflow benchmark will be generated.
        :type output_folder: pathlib.Path
        """
        # Parsing each of the WfFormat Tasks as bash apps in Parsl
        codelines = self._parsl_wftasks_codelines()

        wf_codelines = "\n".join(codelines)

        # Opening the parsl template file
        with open(this_dir.joinpath("templates/parsl_template.py"), encoding="utf-8") as fp:
            run_workflow_code = fp.read()
        run_workflow_code = run_workflow_code.replace("# Generated code goes here", wf_codelines)

        # generate Flowcept code
        if self.workflow.workflow_id is not None:
            run_workflow_code = run_workflow_code.replace("# FLOWCEPT_INIT",
                                                          self._flowcept_init_python(self.workflow.workflow_id,
                                                                                     self.workflow.name))
            run_workflow_code = run_workflow_code.replace("# FLOWCEPT_END", self._flowcept_stop_python())

        # Writing the generated parsl code to a file
        output_folder.mkdir(parents=True)
        with open(output_folder.joinpath("parsl_workflow.py"), "w", encoding="utf-8") as fp:
            fp.write(run_workflow_code)

        # Additional files
        self._copy_binary_files(output_folder)
        self._generate_input_files(output_folder)

        # README file
        self._write_readme_file(output_folder)

    def _parsl_wftasks_codelines(self) -> list[str]:
        codelines = ["task_arr = []\n"]

        # Parsing each steps by Workflow levels
        for level in sorted(self.task_level_map.keys()):
            # Parsing each task within a Workflow level
            for task_name in self.task_level_map[level]:
                # Getting the task object
                task = self.tasks[task_name]

                args = []
                for a in task.args:
                    if a.startswith("--output-files"):
                        flag, output_files_dict = a.split(" ", 1)
                        output_files_dict = json.dumps(ast.literal_eval(output_files_dict)).replace('"', '\\"')
                        a = f"{flag} '{output_files_dict}'"

                    if a.startswith("--input-files"):
                        flag, input_files_arr = a.split(" ", 1)
                        input_files_arr = json.dumps(ast.literal_eval(input_files_arr)).replace('"', '\\"')
                        a = f"{flag} '{input_files_arr}'"
                    args.append(self._shell_safe_argument(a))

                args = " ".join(args)

                varname = self.task_varnames[task.task_id]
                input_files = [f"{i.file_id}" for i in task.input_files]
                # a parent without output files is a dependency through its app future
                dependency = [f"{self.task_varnames[p]}.outputs" if self.tasks[p].output_files
                              else f"[{self.task_varnames[p]}]" for p in self.task_parents[task.task_id]]
                if len(dependency) == 0:
                    dependency.append(f"get_parsl_files({input_files})")
                dependency = " + ".join(dependency)
                output_files = [f"{o.file_id}" for o in task.output_files]

                code = [
                    f"{varname} = generic_shell_app(\"bin/{task.program} {args}\",",
                    f"                                 inputs={dependency},",
                    f"                                 outputs=get_parsl_files({output_files},",
                     "                                                         True),",
                    f"                                 stdout=\"logs/{varname}_stdout.txt\",",
                    f"                                 stderr=\"logs/{varname}_stderr.txt\")",
                    f"task_arr.append({varname})\n",
                ]

                codelines.extend(code)

        cleanup_code = [
            "# FLOWCEPT_INIT",
            "try:",
            "    for task in task_arr:",
            "        task.result()",
            "except Exception as e:",
            "    print(f'A task failed to complete: {e}')",
            "    print(f'Find more details in {task.stdout} and {task.stderr}')",
            "    raise e",
            "else:",
            "    print(f'Workflow completed successfully: {len(task_arr)} tasks')",
            "finally:",
            "    # Releasing all resources, and shutting down all executors and workers",
            "    parsl.dfk().cleanup()",
            "    parsl.clear()",
            "    # FLOWCEPT_END",
        ]

        codelines.extend(cleanup_code)

        return codelines

    def _write_readme_file(self, output_folder: pathlib.Path) -> None:
        """
        Write the README  file.

        :param output_folder: The path of the output folder.
        :type output_folder: pathlib.Path
        """
        readme_file_path = output_folder.joinpath("README")
        with open(readme_file_path, "w") as out:
            out.write(f"Simply run: python3 ./parsl_workflow.py\n")