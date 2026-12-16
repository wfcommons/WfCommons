params.simulate = false
params.pwd = null
params.help = false

def printUsage(error_msg, exit_code) {
    def usage_string = """
Usage: nextflow run workflow.nf --pwd /path/to/directory [--simulate] [--help]

    Required parameters:
      --pwd         Working directory (where the workflow.nf file is located)

    Optional parameters:
      --help        Show this message and exit.
      --simulate    Use a "sleep 1" for all tasks instead of the WfBench benchmark.
"""
    if (error_msg) {
        log.error("Error: ${error_msg}")
    }
    log.info(usage_string)
    exit(exit_code)
}

def validateParams(helpRequested, workDirArg) {
    if (helpRequested) {
        printUsage("", 0)
    }
    if (workDirArg == null) {
        printUsage("Missing required parameter: --pwd", 1)
    }
    def root = file(workDirArg).toAbsolutePath()
    if (!root.isDirectory()) {
        printUsage("Directory not found: ${root}", 1)
    }
    return root.toString()
}

# Generated code goes here
