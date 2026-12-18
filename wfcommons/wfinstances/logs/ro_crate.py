#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright (c) 2021 The WfCommons Team.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

import json
import itertools
import math
import os
import glob
import pathlib
import csv

from datetime import datetime, timezone, timedelta
from logging import Logger
from typing import List, Mapping, Optional

from .abstract_logs_parser import LogsParser
from ...common.file import File
from ...common.machine import Machine
from ...common.task import Task, TaskType
from ...common.workflow import Workflow
from ...utils import sanitize_wfformat_id


class ROCrateLogsParser(LogsParser):
    """
    Parse RO Crate directory to generate workflow instance. This parser has some limitations when it comes to non-file
    dependencies between tasks. It determines these via ParameterConnection type objects in the ro-crate-metadata.json,
    which contain the "instrument" (the cwl file they execute) of the parent and child task. However, since tasks
    can share an "instrument", the parser creates dependencies between every task pair matching the parent and child
    "instrument"s, assuming they're all related.

    :param crate_dir: RO crate directory (contains ro-crate-metadata.json).
    :type crate_dir: pathlib.Path
    :param description: Workflow instance description.
    :type description: Optional[str]
    :param logger: The logger where to log information/warning or errors (optional).
    :type logger: Optional[Logger]
    :param steps_to_ignore: Names of CWL steps that should be ignored in the translation
    :type steps_to_ignore: Optional[list[str]]
    :param file_extensions_to_ignore: File extensions that should be ignored in the translation
    :type file_extensions_to_ignore: Optional[list[str]]
    :param instruments_to_ignore: Names of instruments that should be ignored in the translation
    :type instruments_to_ignore: Optional[list[str]]
    :param task_runtimes: Fallback start and end times keyed by task name. The end can be None.
    :type task_runtimes: Optional[Mapping[str, tuple[str, Optional[str]]]]
    :param file_sizes: A dictionary of file sizes, keyed by file name (this can be passed in when the ro-crate-metadata.json
                          file does not record file sizes)
    """

    def __init__(self,
                 crate_dir: pathlib.Path,
                 wms_name: str,
                 wms_version: Optional[str] = "unknown",
                 wms_url: Optional[str] = None,
                 description: Optional[str] = None,
                 logger: Optional[Logger] = None,
                 steps_to_ignore: Optional[list[str]] = None,
                 file_extensions_to_ignore: Optional[list[str]] = None,
                 instruments_to_ignore: Optional[list[str]] = None,
                 task_runtimes: Optional[Mapping[str, tuple[str, Optional[str]]]] = None,
                 file_sizes: Optional[dict[str, int]] = None,
                 ) -> None:
        """Create an object of the RO crate parser."""

        super().__init__(wms_name=wms_name, wms_version=wms_version, wms_url=wms_url, description=description, logger=logger)

        # Sanity check
        if not crate_dir.is_dir():
            raise OSError(f'The provided path does not exist or is not a folder: {crate_dir}')
        self.crate_dir: pathlib.Path = crate_dir

        # Find the metadata file
        metadata: pathlib.Path = crate_dir / 'ro-crate-metadata.json'
        if not metadata.is_file():
            raise OSError(f'Unable to find ro-crate-metadata.json file in: {self.crate_dir}')
        self.metadata = metadata

        self.file_objects = {}

        self.task_id_name_map: dict[str, str] = {}
        self.data_file_id_name_map: dict[str, str] = {}

        self.steps_to_ignore : list[str] = steps_to_ignore or []
        self.file_extensions_to_ignore : list[str] = file_extensions_to_ignore or []
        self.instruments_to_ignore : list[str] = instruments_to_ignore or []
        self.task_runtimes = task_runtimes or {}
        self.file_sizes : dict[str, int] = file_sizes or {}
        self._self_connected_instruments : set[str] = set()


    def build_workflow(self, workflow_name: Optional[str] = None) -> Workflow:
        """
        Create workflow instance based on the workflow execution logs.

        :param workflow_name: The workflow name.
        :type workflow_name: Optional[str]

        :return: A workflow instance object.
        :rtype: Workflow
        """
        self.workflow_name = workflow_name

        # create base workflow instance object
        self.workflow = Workflow(name=self.workflow_name,
                                 description=self.description,
                                 runtime_system_name=self.wms_name,
                                 runtime_system_version=self.wms_version,
                                 runtime_system_url=self.wms_url)

        with open(self.metadata, 'r') as f:
            self.data = json.load(f)
        self.graph_data = self.data.get('@graph', [])

        # Dictionary of ro-crate objects by "@id"
        self.lookup = {item["@id"]: item for item in self.graph_data}

        # Dictionary of application data files
        self._construct_data_file_id_name_map()

        # In Nextflow-generated RO-Crates, special #publish tasks much be used to find
        # out file sizes
        self.nextflow_publish_map = {}
        for item in self.graph_data:
            if item.get('@type') == 'CreateAction' and item['@id'].startswith('#publish/'):
                obj = item['object']
                res = item['result']
                obj_id = obj['@id'] if isinstance(obj, dict) else obj[0]['@id']
                res_id = res['@id'] if isinstance(res, dict) else res[0]['@id']
                self.nextflow_publish_map[obj_id] = res_id

        # Find id of the main workflow
        overview = self.lookup.get("./")
        main_workflow_id = overview.get("mainEntity").get("@id")

        create_actions = list(filter((lambda x: x.get('@type') == "CreateAction"), self.graph_data))
        self._create_tasks(create_actions, main_workflow_id)

        return self.workflow


    def _construct_data_file_id_name_map(self):
        for item in self.graph_data:
            if item["@type"] != "File" and item["@type"] != "CreativeWork":
                continue
            id = item["@id"]
            #if "alternateName" not in item:
            #    continue
            #alternate_name = item["alternateName"]
            alternate_name = item.get("alternateName", id)
            self.data_file_id_name_map[id] = alternate_name

    def _create_tasks(self, create_actions, main_workflow_id):
        # Object to track dependencies between tasks based on files
        files = {}
        # Object to track task's "instrument" for further dependencies
        instruments = {}

        task_idx = 1
        for create_action in create_actions:
            # Handle overall workflow create_action then skip
            if create_action["name"] == f"Run of workflow/{main_workflow_id}":
                # Streamflow-generated RO-Crate
                self._process_main_workflow(create_action)
                continue
            elif "Nextflow workflow run" in create_action["name"]:
                # Nextflow-generated RO-Crate
                self._process_main_workflow(create_action)
                continue

            # Ignore all (Nextflow-generated) publish tasks if any
            if create_action['@id'].startswith('#publish/'):
                continue

            # The prefix is "streamflow specific"
            create_action['name'] = create_action['name'].removeprefix("Run of workflow/")
            # print("***************************************")
            # print("DEALING WITH TASK:", create_action['name'])

            # Below would remove the "file.cwl#" tag, which runs the risk
            # of non-uniqueness of action names perhaps
            # create_action['name'] = create_action['name'].split('#', 1)[-1]

            # Check if we should ignore this step
            if create_action["name"] in self.steps_to_ignore:
                continue

            # Get all input & output for the create_action (a single object may not be in a list)
            input = [obj['@id'] if isinstance(obj, dict) else obj for obj in self._as_list(create_action.get('object'))]
            output = [obj['@id'] if isinstance(obj, dict) else obj for obj in self._as_list(create_action.get('result'))]

            # Filter for actual files
            input_files = self._filter_file_ids(input)
            output_files = self._filter_file_ids(output)

            # Figure out start/end times for the task
            start_time = create_action.get('startTime')
            runtime = self._time_diff(start_time, create_action.get('endTime'))
            if runtime is None and create_action['name'] in self.task_runtimes:
                # Use a pair from a single source. Keep a known start even without a duration.
                trace_start, trace_end = self.task_runtimes[create_action['name']]
                runtime = self._time_diff(trace_start, trace_end)
                if runtime is not None or not start_time:
                    start_time = trace_start

            # task_id = self._sanitize_task_id(create_action['name'] + "_" + create_action['@id'])
            # Using this name/id scheme below is WfChef-friendly
            task_name = self._sanitize_task_id(create_action['name'] + f"_ID{task_idx:07d}")
            task_id = task_name
            task_idx += 1

            task = Task(#name=create_action['name'],
                        name=task_name,
                        # task_id=create_action['name'],
                        task_id=task_id,
                        task_type=TaskType.COMPUTE,
                        runtime=runtime,
                        executed_at=start_time,
                        input_files=self._get_file_objects(input_files),
                        output_files=self._get_file_objects(output_files),
                        logger=self.logger)

            self.workflow.add_task(task)
            # self.task_id_name_map[create_action['@id']] = create_action['name']
            self.task_id_name_map[create_action['@id']] = task_id

            # For each file, track which task(s) it is in/output for
            for infile in input_files:
                if infile not in files:
                    files[infile] = {}
                if 'in' not in files[infile]:
                    files[infile]['in'] = []

                files[infile]['in'].append(create_action['@id'])

            for outfile in output_files:
                if outfile not in files:
                    files[outfile] = {}
                if 'out' not in files[outfile]:
                    files[outfile]['out'] = []

                files[outfile]['out'].append(create_action['@id'])

            # For each task, track which 'instrument' it uses
            if create_action.get('instrument'):
                instrument = create_action['instrument']['@id']
                if instrument not in instruments:
                    instruments[instrument] = []
                instruments[instrument].append(create_action['@id'])

        self._add_dependencies(files, instruments)

    def _add_dependencies(self, files, instruments):

        # File dependencies
        for file in files.values():
            for parent in file.get('out', []):
                for child in file.get('in', []):
                    # a task that reads and writes the same file does not depend on itself
                    if parent != child:
                        self.workflow.add_dependency(self.task_id_name_map[parent], self.task_id_name_map[child])

        parameter_connections = list(filter((lambda x: x.get('@type') == "ParameterConnection"), self.graph_data))
        for parameter_connection in parameter_connections:
            # parameter_connection["sourceParameter"] is either a single dict or a list of dicts,
            # which is bad design but whatever
            source_parameters = parameter_connection["sourceParameter"]
            if not isinstance(source_parameters, list):
                source_parameters = [source_parameters]
            for item in source_parameters:
                source = item["@id"]
                source = source.rsplit("#", 1)[0]   # Trim to get instrument

                target = parameter_connection["targetParameter"]["@id"]
                target = target.rsplit("#", 1)[0]   # Trim to get instrument

                if self._ignore_instrument(source) or self._ignore_instrument(target):
                    continue
                # print("source", source, "----> target", target)

                # A connection between two parameters of the same instrument does not tell which of
                # the tasks that use this instrument depend on each other, and linking all of them
                # would create cycles
                if source == target:
                    if source not in self._self_connected_instruments:
                        self._self_connected_instruments.add(source)
                        self.logger.warning(f"Ignoring the parameter connections of instrument '{source}' to "
                                            f"itself (consider adding it to the instruments to ignore).")
                    continue

                for parent in instruments.get(source, []):
                    for child in instruments.get(target, []):
                        parent_id = self.task_id_name_map[parent]
                        child_id = self.task_id_name_map[child]
                        # skip dependencies that would create a self-loop or a 2-cycle
                        if parent_id == child_id or self.workflow.has_edge(child_id, parent_id):
                            continue
                        self.workflow.add_dependency(parent_id, child_id)

    def _ignore_instrument(self, instrument: str) -> bool:
        """
        Whether an instrument should be ignored, matching the instruments to ignore either by
        their exact name or by their base name (e.g., "shell.cwl" matches "file:///wf/shell.cwl").

        :param instrument: The instrument "@id".
        :type instrument: str

        :return: True if the instrument should be ignored.
        :rtype: bool
        """
        return instrument in self.instruments_to_ignore or \
            instrument.rstrip('/').rsplit('/', 1)[-1] in self.instruments_to_ignore

    @staticmethod
    def _as_list(value) -> list:
        """Return a JSON-LD value as a list (a single value may not be in a list)."""
        if value is None:
            return []
        return value if isinstance(value, list) else [value]

    def _time_diff(self, start_time: Optional[str], end_time: Optional[str]) -> Optional[float]:
        if not start_time or not end_time:
            return None
        try:
            diff = datetime.fromisoformat(end_time) - datetime.fromisoformat(start_time)
        except (ValueError, TypeError) as e:
            self.logger.warning(f"Unable to compute the time difference between {start_time} and {end_time}: {e}")
            return None
        return diff.total_seconds()

    def _get_file_objects(self, files):
        # Given a list of "@id"s, returns the File objs.
        output = []
        for file in files:
            if file not in self.file_objects:
                if file not in self.data_file_id_name_map:
                    # File is referenced but not in the map — use its @id as the name
                    self.logger.warning(f"File not in data_file_id_name_map, using @id as name: {file}") if self.logger else None
                    file_name = file
                else:
                    file_name = self.data_file_id_name_map[file]

                # Figure out the file size:

                # Straight from the RO-Crate?
                try:
                    obj = self.lookup.get(file, {})
                    size = int(obj.get('contentSize', 0))
                except (OSError, ValueError):
                    size = 0


                # If this was Nextflow-generated, we may still get lucky
                # if not size and len(self.nextflow_publish_map) != 0:
                if not size:
                    size = self._determine_nextflow_file_size(file)

                # Create the file object (two distinct crate files may share the same name, so
                # the file ID is unique per crate "@id")
                self.file_objects[file] = File(file_id=self._make_file_id(file_name, key=file),
                                            size=size,
                                            logger=self.logger)
            output.append(self.file_objects[file])
        return output


    def _determine_nextflow_file_size(self, file):
        resolved = self.nextflow_publish_map.get(file, file)
        try:
            size = os.path.getsize(self.crate_dir / resolved)
        except (OSError, ValueError):
            work_path = self._resolve_nextflow_task_file_path(file)
            size = os.path.getsize(work_path) if work_path else 0

        # Perhaps a (Nextflow-specific) absolute path?
        if not size:
            if file.startswith('file://'):
                abs_path = pathlib.Path(file[len('file://'):])
                try:
                    size = os.path.getsize(abs_path)
                except (OSError, ValueError):
                    size = 0
        return size


    def _filter_file_ids(self, ids):
        file_ids = list(filter(lambda x: (self.lookup.get(x) or {}).get('@type') in ('File','CreativeWork'), ids))
        # Ignore the files that start with http:// or https://
        file_ids = [x for x in file_ids if not x.startswith("http://")]
        file_ids = [x for x in file_ids if not x.startswith("https://")]
        property_value_ids = list(filter(lambda x: (self.lookup.get(x) or {}).get('@type') == 'PropertyValue', ids))
        for property_value_id in property_value_ids:
            property_values = self.lookup.get(property_value_id)['value']
            # If the lookup fails, ignore
            if not property_values:
                    continue
            if not isinstance(property_values, (dict, list)):
                continue
            if isinstance(property_values, dict):
                property_values = [property_values]

            # Filter out values without "@id"s (i.e. int values, etc.)
            pv_contained_ids = list(filter(lambda x: isinstance(x, dict) and "@id" in x, property_values))
            pv_contained_ids = [obj["@id"] for obj in pv_contained_ids]

            # Recurse to verify everything's a file
            pv_filtered_ids = self._filter_file_ids(pv_contained_ids)

            # Collect nested file references; deduplicate before returning.
            file_ids.extend(pv_filtered_ids)

        # Removing files based on file extensions
        to_return = []
        for file_id in file_ids:
            to_ignore = False
            for suffix in self.file_extensions_to_ignore:
                if self.data_file_id_name_map.get(file_id, file_id).endswith(suffix):
                    to_ignore = True
                    break
            if not to_ignore:
                to_return.append(file_id)

        return list(dict.fromkeys(to_return))

    
    def _resolve_nextflow_task_file_path(self, file_id: str) -> Optional[pathlib.Path]:
        """Resolve a #task/<hash>/<filename> id to its work/ directory path."""
        if not file_id.startswith('#task/'):
            return None
        # Strip '#task/'
        rest = file_id[len('#task/'):]
        # rest is now '<hash>/<filename>'
        hash_and_name = rest.split('/', 1)
        if len(hash_and_name) != 2:
            return None
        task_hash, filename = hash_and_name
        # Nextflow work dir structure: work/<first2chars>/<rest>/
        work_path = self.crate_dir / 'work' / task_hash[:2] / task_hash[2:] / filename
        if work_path.exists():
            return work_path
        return None

    @staticmethod
    def _sanitize_task_id(task_id: str) -> str:
        """Replace characters not allowed in WfCommons task IDs."""
        return sanitize_wfformat_id(task_id)


    def _process_main_workflow(self, main_workflow):
        makespan = self._time_diff(main_workflow.get('startTime'), main_workflow.get('endTime'))
        if makespan is not None:
            self.workflow.makespan = makespan
        if main_workflow.get('startTime'):
            self.workflow.executed_at = main_workflow['startTime']
