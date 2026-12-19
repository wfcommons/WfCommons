#!/bin/bash

set -e

for backend in "snakemake" "dask" "parsl" "pycompss" "nextflow" "airflow" "bash" "taskvine" "makeflow" "cwl" "pegasus" "swiftt" "streamflow"; do
  echo "Building $backend Docker image..."
  docker build --platform linux/amd64 -t wfcommons/wfcommons-testing-$backend -f Dockerfile.$backend .
done
