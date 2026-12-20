# Инвентаризация миграции · 16 декабря 2026

Исходные пути Nextflow ниже относятся к [архиву на момент сравнения](https://github.com/KiselevSI/tb-lite/tree/073bed016d62542dccb3c1302b95313ecc010f6f/legacy/nextflow).
Текущий граф находится в `engine/scientific/`.
Фактические проверки отделены от наличия адаптеров в [validation.md](validation.md).

После первого пользовательского запуска политика ошибок нового приложения
изменена по явному запросу: все научные этапы имеют две попытки всего, затем
останавливают запуск с ошибкой. Вложенные повторы SRA удалены. Это отличие
от прежнего Nextflow, а не изменение научных фильтров или публикаций.

После сравнения пользовательских результатов согласованы новые отличия от legacy:

- IS6110: `is6110/<sample>/<files>` без `paired/`, повторного sample и IS6110-подпапки.
- WGS разбивается на последовательные батчи при положительном `--batch-size N`;
  без настройки разбиения нет. После успешного батча очищаются private cache/work
  с сохранением проверяемой контрольной точки и публикаций. Resume сохраняет размер
  прежнего запуска.
- `Reports/tb-platform/snp/` финализируется также в обычном WGS, если не отключён.
- SNP-матрица WGS требует `--snp-matrix`; MultiQC независимо управляется своим флагом.
- `--publish-intermediates sra bam` выбирает SRA и/или итоговый dedup BAM с индексом
  и BAM ISMapper. Без выбора SRA/BAM не публикуются; основные пути — `sra/S/` и `bam/S/`.
- RD SQLite исключён, IS6110-таблицы ссылаются на публичные файлы, versions.txt
  сохраняет двухколоночный TSV. DR Excel сохраняет типы исходного workbook.

Дерево ниже описывает исторический запуск Nextflow; новые исключения перечислены здесь.

Историческая исходная точка первого задания: ветка `codex/batch-reports`, HEAD `c47f8db`, перед началом — два
локальных коммита (`c88aa76`, `c47f8db`). Их diff: 17 файлов, 1741 добавление,
100 удалений. Рабочие правки пользователя сохранены; научные настройки не менялись.

Базовая проверка: `python -m unittest discover -s tests` вернула 127 (нет
`python` в PATH). `/home/zerg/miniconda3/bin/python -m unittest discover -s tests`:
86 тестов за 58.781 s, 83 успешных, 3 PostgreSQL-теста отключены, exit 0.
Сводка приложения Б подтверждена. Системный Python 3.12.3 имеет PyYAML/Rich;
Conda Python имеет окружение отчётов, но исходно не имеет PyYAML.

Для текущего движка уточнён контракт TB-Profiler. У каждого успешно
обработанного профайлером образца есть `vcf/<sample>.targets.vcf.gz` внутри
`tb-profiler/drug-resist/<sample>/`. Нативный файл имеет приоритет. В режиме BAM
TB-Profiler 7.0.1 движок сохраняет целевой VCF, который использовал сам профайлер.
[Описание публикации](scientific.md#выход-tb-profiler-для-каждого-прошедшего-образца).

## Входы и режимы

| Вход / режим | Данные и настройки | Публикация | Новый движок / проверка |
|---|---|---|---|
| `main.nf` FASTQ → `workflows/tblite.nf` | `--input`/`--samples`, CSV sample,fastq_1,fastq_2; gzip, SE/PE | WGS дерево ниже | `--workflow wgs`: реализован, сквозной искусственный тест команд/публикаций |
| `main.nf` SRA | `--sra_ids`, dedup/comments; layout detector | WGS + unsupported layout list | `wgs --input-mode sra`: пользовательский Conda WGS завершён для двух образцов; новый контракт публикации/очистки проверен искусственными SE/PE/skip/error/retry. У всех этапов две попытки, затем ошибка; полный паритет ещё не подтверждён |
| `main.nf --vcf_annotation_only` | `--vcf_list` sample,vcf; один sample на VCF | annotate_vcf + versions.txt | `--workflow annotation`: реальные bcftools/SnpEff Docker на искусственном VCF, exit 0 |
| `batch_reports.nf` | Готовый `--outdir`, фиксированные glob/checkIfExists | Reports, MultiQC, SNP DB final; fallback shards | `--workflow reports`: функции таблиц проверены против standalone; MultiQC — искусственный контракт |
| `batch_reports.nf -entry SNP_DB_ONLY` | shards, иначе annotate_vcf | Reports/tb-platform/snp, fallback rebuilt shards | `--workflow snp-db`: финализация и fallback реализованы |
| `snp_matrix.nf` | `--vcf_input` sample,vcf; ≥2 образцов с count <5000 | Reports/snp_matrix | `--workflow matrix`: 8 реальных Docker-задач на двух искусственных VCF, exit 0 |
| `run_batches.sh` | input/pipeline/input-mode auto,fastq,sra; batch-size; resume-from | WGS батчей + standalone reports; filter lists | `tb-lite.sh --batch-size N`: один DAG, последовательность, SNP/final reports, validated resume-from; сквозной тест 3 батчей |
| `run_batch_reports.sh` | `--input-dir` источник, `--outdir` назначение | general/, tb-platform/ | Проверен синтетическими тестами; без MultiQC и матрицы |
| `tb-lite.sh --reports-only` | Все прежние аргументы сборщика | Как run_batch_reports.sh | Совместимый делегирующий вход |
| `make_samplesheet.py` | `-i DIR -o CSV` | FASTQ samplesheet | Сохранён |
| `make_snp_matrix_csv.py` | `-i DIR... -o CSV`, sample-source header/filename, jobs, no-recursive, sanitize-sample-ids | VCF CSV | Сохранён |
| `bin/merge_snp_shards.sh` + `write_import_snp_sql.py` | shard-dir/out-dir/threads/sort-mem | gzip TSV + manifest + SQL | Существующие unit tests |
| `bin/add_unclassified.sh` | Bracken TSV + Kraken report | TSV с Unclassified | Сохранён |
| `build-docker-images.sh`, `build-containers.sh` | Рецепты образов | Docker/SIF | Не запускались |

## Параметры старого интерфейса

Источники: `nextflow.config` (значения), `lib/WorkflowMain.groovy` (валидация),
`nextflow_schema.json` (описание), `run_batches.sh`, `bin/batch_reports.py`.

| Группа | Имена и существенные значения |
|---|---|
| Вход/выход NF | input, samples, sra_ids, vcf_list, vcf_annotation_only=false, batch_tag, outdir=./results2, mode=copy, help=false |
| Ветви NF | skip_reports, skip_multiqc, skip_final_reports, skip_snp_matrix, skip_snp_db, skip_qc, skip_kraken — false |
| Kraken | kraken2_db, kraken2_db_label, kraken2_db_2, kraken2_db_label_2 |
| Ресурсы/аннотация | reference, rd_db, is6110, spoldb4, chr_name, levels, multiqc (deprecated), multiqc_config, snpeff_db=h37rv_custom, snpeff_data_dir, gbk, h37rv_feature_table |
| Научные пороги | min_align_pct=90, min_median=30; не меняются |
| Отдельная матрица | vcf_input |
| NF окружения | docker, singularity, conda; Docker включён по умолчанию. k8s.config — отдельный executor config |
| Batch | input, pipeline, input-mode=auto, batch-size=500, profile=conda, outdir=./results, workdir=./work, resume-from=1, resume (отчёты), with-kraken, настройки Kraken/отчётов/панели/бенчмарка |
| Отчёты: режим | check, status, dry-run, watch, resume, input-dir, outdir, log-dir, report-tmpdir |
| Отчёты: ресурсы | report-jobs=3, scan-threads, report-threads=4, general-threads=8, profiler-jobs=2, snp-threads=4, snp-sort-mem=2G |
| Отчёты: поиск | report-layout=auto (также scan, standard, registry); batch wrapper принимает только auto/scan/standard |
| Панель/метрики | progress=auto (compact/detailed), no-progress, no-color, benchmark=false, benchmark-interval=5 |

## Дерево публикаций Nextflow

Это дерево **по коду**, не снимок реально исполненного WGS. S — sample,
D — label базы, T — batch/shard tag. Опциональные файлы зависят от флагов
и реальных выходов инструментов. Наличие файла в work не равно публикации.

```text
OUT/
├── fastp/S/*.fastp.json
├── fastqc/S/*.{html,zip}
├── stats/
│   ├── picard/{wgs,alignment}/S/*
│   ├── samtools/{stats,flagstat}/S/*
│   ├── bcftools/S.bcftools_stats.txt
│   └── mosdepth/S/*
├── tb-mix/S.mix.tsv
├── vcf/S/S.vcf.gz[.tbi]
├── annotate_vcf/S/*.{ann.vcf,csv,html,genes.txt}
├── lineage/S.lg.tsv
├── spotyping/S/{S,S.*}
├── rd/S/{S.rd.tsv,S.rd.tsv.errors.tsv}
├── tb-profiler/drug-resist/S/{vcf/,results/S.results.json}
├── is6110/paired/S/<published results trees>/
├── kraken2/
│   ├── kraken2/D/S/*.report.txt
│   ├── bracken/D/S/{S.tsv,S.kraken2.report_bracken.txt,S.bracken.add_Unclassified.tsv}
│   └── combined/D.all_samples.txt
├── snp_db/shards/{sites,alleles,vcfrows,samples,counts}.T.*
├── multiqc/{*.html,*_data/,*_plots/}
├── Reports/
│   ├── general/{FINAL_TABLE.xlsx,drug_resist.xlsx,bad_reads_*.txt,unsupported_sra_layout.txt}
│   ├── snp_matrix/{cohort.*,ANNOTATION_TABLE.tsv,FINAL_ANNOTATION_TABLE.tsv}
│   └── tb-platform/{10 files,is6110/<10 TSV>,snp/<6 files>}
├── batch_reports/{filter/*.<batch_tag>.txt,logs/*}
└── versions.txt
```

`snp/` final создаётся дополнительной финализацией, не обычным main.nf.
`batch_reports/` относится к batch запуску. `--skip-reports` не отключает
диагностические списки bad_reads/unsupported, матрицу или per-sample результаты.

## Таблица соответствия полного контракта

Для всех `publishDir` способ — `params.mode` (default copy); saveAs исключает
versions.yml, FASTP оставляет только JSON. `collectFile` записывает прямо в OUT.
Статус **A**: адаптер реализован, контракт проверяется искусственными внешними
программами; это не биологический паритет. Статус **R**: реальные функции таблиц
под общим scheduler совпали с standalone на искусственных входах. Отдельные
реальные Docker-проверки annotation/matrix перечислены в validation.md.

| Режим/условие | Источник | Путь NF, формат | Путь нового запуска | Проверка |
|---|---|---|---|---|
| Valid FASTQ | conf/modules.config FASTP | fastp/S/*.fastp.json | тот же | A |
| !skip_qc | conf/modules.config FASTQC | fastqc/S/*.html, *.zip | тот же | A |
| До coverage gate | PICARD_COLLECTWGSMETRICS | stats/picard/wgs/S/*_metrics | тот же | A |
| До gate | PICARD_COLLECTALIGNMENTSUMMARYMETRICS | stats/picard/alignment/S/*.txt | тот же | A |
| До gate | SAMTOOLS_STATS / FLAGSTAT | stats/samtools/{stats,flagstat}/S/*.{stats,flagstat} | тот же | A |
| До gate | TB_MIX | tb-mix/S.mix.tsv | тот же | A |
| После gate | BCFTOOLS_VIEW | vcf/S/*.{vcf,vcf.gz,bcf,bcf.gz,tbi,csi}; default S.vcf.gz+tbi | тот же | A |
| После gate | BCFTOOLS_STATS | stats/bcftools/*stats.txt | тот же | A |
| После gate или annotation-only | SNPEFF_SNPEFF / VCF_ANNOTATION_SNPEFF | annotate_vcf/S/*.{ann.vcf,csv,html,genes.txt} | тот же | A |
| После gate | TBLG | lineage/S.lg.tsv | тот же | A |
| После gate | modules/local/genotyping/spotyping/main.nf | spotyping/S/S и S.* (включая TSV/log) | тот же | A |
| После gate, optional outputs | modules/nf-core/mosdepth/main.nf + config | stats/mosdepth/S/*.global.dist.txt, *.summary.txt, *.region.dist.txt, *.per-base.d4, *.{per-base,regions,quantized,thresholds}.bed.gz[.csi] | тот же | A |
| После MOSDEPTH | RD | rd/S/S.rd.tsv и S.rd.tsv.errors.tsv | тот же | A |
| После gate | TB_PROFILER_DR | tb-profiler/drug-resist/S/vcf/ целиком, results/S.results.json | тот же | A |
| PE после gate | ISMAPPER, path results/* | is6110/paired/S/ с полными деревьями результатов, включая возможные BAM/FASTQ/logs | is6110/S/ плоско; BAM/BAI только по publish-intermediates bam | A |
| kraken2_db && !skip_kraken, DB2 optional | KRAKEN2_DB1/2 | kraken2/kraken2/D/S/*report.txt | тот же | A |
| После Kraken | BRACKEN_DB1/2 | kraken2/bracken/D/S/{S.tsv,S.kraken2.report_bracken.txt} | тот же | A |
| После Bracken | ADD_DB1/2 | kraken2/bracken/D/S/*.add_Unclassified.tsv | тот же | A |
| После ADD | COMBINE_DB1/2 | kraken2/combined/D.all_samples.txt | тот же | A |
| !skip_snp_db или rebuild | SNP_DB_SHARDS / REBUILD_SHARDS | snp_db/shards/{sites,alleles,vcfrows}.T.tsv.gz, samples.T.txt, counts.T.tsv | тот же | A |
| !skip_snp_matrix, ≥2 c count<5000 | ANN_BCFTOOLS_MERGE | Reports/snp_matrix/cohort.merge.vcf.gz[.tbi] | тот же | A |
| Матрица | ANN_SNPEFF | Reports/snp_matrix/cohort.ann.vcf, *.csv, *.html, *.genes.txt | тот же | A |
| Матрица | ANN_BCFTOOLS_VIEW | Reports/snp_matrix/cohort.ann.vcf.gz[.tbi/.csi] | тот же | A |
| Матрица | MAKE_TABLE / POST_PROCESS_TABLE | Reports/snp_matrix/{ANNOTATION_TABLE,FINAL_ANNOTATION_TABLE}.tsv | тот же | A |
| !skip_multiqc && !skip_reports | MULTIQC | multiqc/*.html, *_data/, optional *_plots/ | тот же | A |
| Финальные отчёты | FINAL_TABLE saveAs | Reports/general/{FINAL_TABLE,drug_resist}.xlsx (только два файла) | OUT/Reports/general; standalone OUT/general | R |
| Финальные отчёты | TB_PLATFORM_TABLES | Reports/tb-platform/{filter.tbmix.tsv,tbmix.total.tsv,tblg.total.tsv,drug_resist.xlsx,drug_resist_and_uncertain.xlsx,general.tsv,spotyping.total.tsv,spotyping.full.tsv,spoligo_spacer_counts.tsv,rd.tsv} | OUT/Reports/tb-platform; standalone OUT/tb-platform | R |
| Финальные отчёты, empty допустим | IS6110_TABLES | Reports/tb-platform/is6110/{is_element,is6110_site,ismapper_run,sample_is6110_site,is6110_removed_hit,is6110_sample_summary,import_stats,missing_samples,duplicate_runs,is6110_import_warnings}.tsv | OUT/Reports/tb-platform/is6110 | R |
| SNP_DB_FINAL / standalone | SNP_DB_TABLES | Reports/tb-platform/snp/{snp_sites.tsv.gz,sample_snp_alleles.tsv.gz,vcf_table.tsv.gz,samples.txt,snp_db_manifest.tsv,import_snp.sql} | OUT/Reports/tb-platform/snp | R |
| WGS, даже skip_reports | subworkflows/local/trimming.nf collectFile | Reports/general/bad_reads_invalid_fastq.txt; batch_reports/filter/bad_reads_invalid_fastq.T.txt | тот же | A |
| WGS, даже skip_reports | subworkflows/local/filter.nf collectFile | Reports/general/bad_reads_low_coverage.txt; batch_reports/filter/bad_reads_low_coverage.T.txt | тот же | A |
| SRA, даже skip_reports | subworkflows/local/sra_input.nf collectFile | Reports/general/unsupported_sra_layout.txt; batch_reports/filter/unsupported_sra_layout.T.txt | тот же | A |
| main.nf, включая annotation-only | subworkflows/local/versions.nf | versions.txt: program/version TSV, sorted unique | тот же | A |

В legacy не публикуются: prefetched SRA (enabled:false), SRA FASTQ, trimmed/repaired FASTQ,
картирование BAM/BAI (publish закомментирован), raw FreeBayes/norm VCF,
COUNT_VARIANTS, PREPARE intermediates. BAM внутри ISMapper — отдельная публикация.

## Служебные файлы и ограничения отчётов

`.tb-lite/report-inputs.json` хранит лишь 12 классов входов отчётов. Полный
реестр публикаций нового движка — отдельный .tb-lite/publications.json. Собственный сборщик
пишет `.batch-reports-resume/`, `.batch-reports-status.txt`, `.batch-reports.lock`,
logs/ и, по флагу, benchmark/ID/{summary.tsv,resources.tsv,tasks.tsv,benchmark.html}.
В batch его outdir — OUT/Reports, logs — OUT/batch_reports/logs.
Старый batch benchmark имеет собственные environment.tsv, batches.tsv,
batch_N/{trace.tsv,report.html,timeline.html}, attempts/, per_*.tsv, summary.*.

## Выявленные расхождения и непроверенные режимы

1. DOCUMENTATION §11 не перечисляет extensionless SpoTyping, ANNOTATION_TABLE.tsv,
   полный набор mosdepth/index, optional MultiQC plots, unsupported_sra_layout.
2. Фраза «всё остальное только у прошедших фильтр» неверна для диагностик,
   versions.txt и FINAL_TABLE (включает fastp universe, в т.ч. rejected coverage).
3. Schema говорит строго больше min_align_pct, pass gate использует >=,
   bad_metrics — <=. Ровно 90% может и пройти, и попасть в список отбраковки.
   Это существующее научное поведение: в миграции не исправлялось.
4. Help/schema default outdir ./results, код ./results2. Не менялось.
5. Batch profile local означает отсутствие -profile, но default Docker enabled.
6. batch_reports.nf и snp_matrix.nf не вызывают VERSIONS.
7. Standalone reports используют фиксированные ASSETS/h37rv.gbk и spoldb4;
   Nextflow принимает params.gbk/spoldb4. Новый общий report adapter передаёт
   pipeline.gbk/spoldb4 в те же функции; standalone сохраняет свои прежние defaults.
8. Standalone не создаёт MultiQC/матрицу и не восстанавливает shards из VCF.
9. Legacy batch перезаписывал combined Kraken и versions последним батчем.
   Новый batch DAG объединяет весь selected cohort; это явное исправление потери
   ранних результатов. Batch plan закреплён в outdir и проверяется при resume;
   произвольный `$PWD/.batches` и неподтверждённый resume-from не переиспользуются.

Позже по запросу пользователя сравнены его реальные old/new каталоги, включая
парный запуск DRR034340/DRR034345: совпали 1418/884 VCF-записей, аннотации,
general.tsv и SNP-таблицы. Отличались tbdb и отдельные типы Excel
(подробности в validation.md). Нужны отдельные
контрольные прогоны SE/PE, SRA, annotation-only, SNP matrix, Kraken DB1/DB2,
skip_* комбинаций, custom assets и Conda/Docker/Singularity/Kubernetes.
Все перечисленные научные стадии реализованы для local/Conda/Docker. Полный биологический паритет
WGS ещё не подтверждён: нет сравнительного запуска старой и новой реализации
на согласованном SE/PE/SRA/Kraken наборе.

Дополнение 16 декабря: для нового графа добавлены самостоятельные
`environments/conda/*/environment.yaml`, автоматическое создание/повторное
использование Conda, общий домашний или отдельный run-кэш. Старые prefixes
по-прежнему поддерживаются. `engine/scientific/tbdb.py` готовит для local/Conda
базу `13b6ed451a796bacd75320cd59acac788826a891`, как в сравнённом старом запуске;
после TB-Profiler проверяется commit результата. Docker build scripts и пины
не менялись, подготовка образов остаётся отдельной. Рецепты и ограничения:
[environments/README.md](../../environments/README.md).
