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
./run_batches.sh --pipeline "$PWD" --input samples.csv --outdir legacy-results
```

Direct `nextflow run legacy/nextflow/main.nf` also selects this project's config.
Run old and new implementations into **different** result directories.
Root `run_batches.sh` is a compatibility wrapper for this legacy batch launcher;
new scientific runs use `tb-lite.sh --workflow wgs`.
