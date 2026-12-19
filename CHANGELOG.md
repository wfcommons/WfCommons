# WfCommons changelog

## 1.7-dev (unreleased)

### Breaking changes

- `Task.runtime` now defaults to `None`. For tasks without an execution record,
  the instance loader previously supplied zero. Check for `None` before doing
  arithmetic so measured zeros still count.

  ```python
  total = sum(t.runtime for t in workflow.tasks.values() if t.runtime is not None)
  ```

- When converting a workflow to a benchmark, WfBench requires positive
  `cpu_work` or `gpu_work` for tasks with missing or zero runtimes.

### Added

- WfChef accepts `--default-runtime SECONDS` on the command line and
  `default_runtime` in Python to fill missing runtimes before fitting a recipe.
  Without a default, each required task type needs at least one measurement.
- Added Python 3.15 support.

### Fixed

- The Snakemake parser now treats timestamps without a time zone as UTC and
  counts files in subdirectories when computing directory sizes.
- A missing Nextflow duration no longer overwrites an earlier measurement
  for the same task name.

## [1.6](https://github.com/wfcommons/WfCommons/releases/tag/v1.6) (2026-10-19)

- Adopted WfFormat 1.6, including metrics for workflow specifications and
  executions.
- Updated `SchemaValidator` to fetch and cache the matching schema. For offline
  validation, pass `schema_file_path`.
- Updated translators to handle arbitrary task IDs and workflows without files.
- Preserved optional fields when loading and saving instances, including those
  with no execution section.

## [1.5](https://github.com/wfcommons/WfCommons/releases/tag/v1.5) (2026-07-27)

- Added translators and log parsers for Snakemake and StreamFlow, plus a general
  RO-Crate parser.
- Added AMD GPU support through HIP.
- Updated WfBench to overlap I/O and computation in chunks and use `stress-ng`
  for CPU and memory workloads.
- Made subworkflows the default for the Nextflow translator.

## [1.4](https://github.com/wfcommons/WfCommons/releases/tag/v1.4) (2026-02-01)

- Added Windows support and installation with `uv`.
- Added a Makeflow translator and support for Nextflow subworkflows.
- Improved recipe installation and removal in WfChef.

## [1.3](https://github.com/wfcommons/WfCommons/releases/tag/v1.3) (2025-11-29)

- Added a TaskVine parser that reconstructs workflows from the `vine-logs`
  directory.
- Integrated Flowcept with the Dask and Parsl translators.
- Fixed Airflow DAG generation for task IDs that are invalid Python variable
  names.

## [1.2](https://github.com/wfcommons/WfCommons/releases/tag/v1.2) (2025-07-04)

- Added WfBench translators for Airflow, Bash, CWL, Parsl, PyCOMPSs and
  TaskVine.
- Added optional Flowcept instrumentation to the TaskVine translator.
- Added an RNA-Seq workflow recipe.

## [1.1](https://github.com/wfcommons/WfCommons/releases/tag/v1.1) (2024-09-19)

- Adopted WfFormat 1.5.
- Removed the need to launch `stress-ng` for CPU-only benchmarks.
- Fixed WfBench so it creates declared output files even when their size is
  zero.

## [1.0](https://github.com/wfcommons/WfCommons/releases/tag/v1.0) (2024-03-19)

- Introduced WfBench to turn synthetic workflows into runnable benchmarks while
  preserving task dependencies.
- Made CPU work, memory use and I/O configurable in generated benchmarks.
- Adopted WfFormat 1.4.

## [0.8](https://github.com/wfcommons/WfCommons/releases/tag/v0.8) (2022-02-16)

- Added a Nextflow log parser.
- Adopted WfFormat 1.3.
- Made Graphviz optional.

## [0.7](https://github.com/wfcommons/WfCommons/releases/tag/v0.7) (2021-08-23)

- Adopted WfFormat 1.2.
- Fixed how the generator connects task outputs to downstream inputs.

## [0.6](https://github.com/wfcommons/WfCommons/releases/tag/v0.6) (2021-06-02)

- Integrated WfChef to create and install recipes from workflow instances.
- Added support in WfGen for generating workflows from a recipe and a target
  number of tasks.

## [0.5](https://github.com/wfcommons/WfCommons/releases/tag/v0.5) (2021-04-25)

- Renamed the Python package from `workflowhub` to `wfcommons`.
- Fixed how the Pegasus log parser locates the workflow YAML file.

## [0.4](https://github.com/wfcommons/WfCommons/releases/tag/v0.4) (2021-01-02)

- Added log parsers for Pegasus and Makeflow.
- Added recipes for BLAST, BWA and SRA Search.
- Added scaling factors for task runtimes and file sizes in generated workflows.

## [0.3](https://github.com/wfcommons/WfCommons/releases/tag/v0.3) (2020-08-30)

- Fixed Montage generation so each `mDiffFit` task uses inputs from two distinct
  `mProject` tasks.
- Updated generated traces to conform to the workflow schema.

## [0.2](https://github.com/wfcommons/WfCommons/releases/tag/v0.2) (2020-08-19)

- Provided tools to analyze workflow execution traces and generate synthetic
  workflows under the original WorkflowHub name.
- Included six recipes for 1000 Genomes, Cycles, Epigenomics, Montage,
  Seismology and SoyKB.
