# Run from this repository's root with the data in the sibling Zenodo directory.
render <- function(jobs) {
    if (!file.exists("run.py")) stop("Change to the repository root before running this script.")
    python <- Sys.getenv("CHM_PYTHON", if (.Platform$OS.type == "windows") "python" else "python3")
    if (!nzchar(Sys.getenv("RSCRIPT"))) {
        exe <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
        script <- file.path(R.home("bin"), exe)
        if (file.exists(script)) Sys.setenv(RSCRIPT = script)
    }
    status <- system2(python, c("-B", "run.py", "--mode", "figures", "--only", jobs))
    if (status != 0L) stop("Rendering or comparison failed; see the new Runs directory.")
}
