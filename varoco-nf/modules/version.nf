// First line of every task script: records the build the task ran in .command.err, without failing
// a task whose binary predates --version.
def report_version(bin) {
    "${bin} --version >&2 || echo '${bin}: built before --version reporting' >&2"
}
