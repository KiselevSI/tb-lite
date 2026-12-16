# Preserved Nextflow pipeline

The original DSL2 application, configuration, vendored modules and Groovy
helpers live here. Its scientific commands and publication contracts remain
available for compatibility verification. No pipeline execution is needed by
the new Python implementation in `engine/scientific/`.

Shared `bin/`, `assets/` and `containers/` are symbolic links to the repository
root. Container configuration mounts that root read-only so these links also
work inside Docker/Singularity. Data, caches and existing results were not moved.

From the repository root:

```bash
./nextflow-legacy.sh main --input samples.csv --outdir legacy-results -profile docker
./nextflow-legacy.sh reports --outdir legacy-results -profile docker
./nextflow-legacy.sh matrix --vcf_input vcfs.csv --outdir legacy-matrix -profile docker
./nextflow-legacy.sh batches --pipeline "$PWD" --input samples.csv --outdir legacy-results
```

Direct `nextflow run legacy/nextflow/main.nf` also selects this project's config.
Run old and new implementations into **different** result directories.
The root `run_batches.sh` has been removed. The explicit `nextflow-legacy.sh batches`
entry preserves the old arguments, including translating a repository-root --pipeline
to legacy/nextflow. New runs use `tb-lite.sh --workflow wgs --batch-size N`.

The full old user guide is [USER_GUIDE.md](USER_GUIDE.md); its scientific and
technical description is [DOCUMENTATION.md](DOCUMENTATION.md).
