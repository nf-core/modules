# Statically typed ports (reference branch)

This branch overlays statically typed Nextflow ports onto nf-core/modules so people migrating a module or subworkflow can see a worked example. It is **not mergeable as-is**.

## What is here
- 2,040 modules and 116 subworkflows. For each, `main.nf` is replaced by a typed port (`nextflow.enable.types = true`).
- 88 `scripts/` files, which replace `template '...'` calls: the port stages the script file and adjusts the Groovy-template escapes. The original `templates/` directories are left in place for comparison.
- Include paths follow nf-core conventions (`../../../modules/nf-core/<tool>/<sub>/main`, `../<subworkflow>/main`).
- Everything else (`meta.yml`, `environment.yml`, `tests/`, `.conda-lock/`, ...) is untouched upstream content.

## How the ports differ from upstream
- Inputs and outputs are records, not tuples. There is no `meta` map: records carry `id` plus named fields.
- No `task.ext`: arguments and prefixes are explicit inputs (`<tool>_args`, `output_prefix`).
- No tool-version outputs.
- Because of these, `meta.yml` and `tests/` no longer match the typed interfaces, and nothing here has been run through `nf-core` linting or nf-test.

## Checks run
`nextflow lint` (26.10.7) passes on all but one file: `subworkflows/nf-core/fastq_preprocess_seqkit/main.nf:81` indexes a `Bag` with `items[0]`. Stub runs of `bam_sort_stats_samtools` and `affy/justrma` complete.

## Upstream drift
The ports were made from an earlier nf-core/modules snapshot. Some modules have changed upstream since, and the typed ports do not include those newer upstream edits. To see what changed for a given module, diff its `main.nf` against the upstream history.
