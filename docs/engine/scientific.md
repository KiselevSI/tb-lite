# Научное приложение на общем движке

Научный граф реализован в `engine/scientific/` и запускается тем же
`engine/scheduler.py`, что и прежняя демонстрация. Он не вызывает Nextflow,
не читает `.nf` во время исполнения и не запускает самостоятельный планировщик
отчётов внутри задачи. Старый DSL2 сохранён в `legacy/nextflow/`.

**Реализация адаптеров и доказательство научной совместимости — разные этапы.**
Проверки контрактов с подставными внешними программами не доказывают равенство
биологических результатов. Актуальные результаты и ограничения приведены в
[validation.md](validation.md).

## Входы

```bash
./tb-lite.sh --config examples/wgs.yaml --input samples.csv --outdir results --dry-run
./tb-lite.sh --config examples/wgs.yaml --input samples.csv --outdir results
./tb-lite.sh --outdir results --resume

./tb-lite.sh --config examples/wgs.yaml --input-mode sra --input runs.txt --outdir sra-results
./tb-lite.sh --config examples/annotation.yaml --input vcfs.csv --outdir annotation-results
./tb-lite.sh --config examples/matrix.yaml --input vcfs.csv --outdir matrix-results
./tb-lite.sh --config examples/reports.yaml --input-dir previous-results --outdir rebuilt-results
./tb-lite.sh --workflow snp-db --profile docker --input-dir previous-results \
  --outdir rebuilt-snp --max-cpus 6 --max-memory 8GB
```

`--workflow reports` пишет `OUT/Reports/`, включая SNP DB и MultiQC, как отдельный
Nextflow entry. `--reports-only` по-прежнему вызывает существующий самостоятельный
сборщик и пишет `OUT/{general,tb-platform}`. Эти два интерфейса не смешиваются.
Режим `snp-db` при отсутствии шардов восстанавливает их из опубликованных annotated
VCF порциями по 500. Основной WGS публикует шарды; финализация SNP DB остаётся
отдельным режимом, как в исходном `main.nf`.

FASTQ: `sample,fastq_1,fastq_2`, также прежние `Sample,R1,R2,Layout`; допускаются
single-end и R2-only. SRA: Run accessions SRR/ERR/DRR, пустые строки/комментарии
игнорируются, дубли удаляются. VCF: `sample,vcf`, ровно один sample column;
он переименовывается в ID из CSV. Пути входов относительно cwd; параметры
ресурсов в `pipeline` относительно корня репозитория.

Сохранены входные aliases: `--samples` → WGS FASTQ, `--sra_ids` → WGS SRA,
`--vcf_list`/`--vcf_annotation_only` → annotation, `--vcf_input` → matrix.
Конфликтующие входы или workflow отклоняются. Старые `-profile`, `-resume` и
произвольные Nextflow executor options передаются только `nextflow-legacy.sh`;
это не параметры нового CLI.

Для безопасных имён задач и публикаций ID должен начинаться с ASCII буквы/цифры
и состоять из букв, цифр, точек, подчёркиваний и дефисов. Дубли ID отклоняются.
Это явное ужесточение старого FASTQ-входа, который такие имена не проверял.

## Граф и публикации

`inputs.py` проверяет конфигурацию и входные записи. `graph.py` создаёт обычные
Task-объекты; `catalog.py` задаёт пины подготовленных образов и заявки ресурсов.
`commands.py` создаёт экранированные Bash argv/скрипты; `control.py` выполняет
проверки FASTQ, gate и сбор диагностики стандартной библиотекой Python.
`report_task.py` вызывает существующие функции `bin/batch_report_tasks.py`
по одной задаче, в отдельных рабочих каталогах, с едиными CPU/RAM/SQLite.

```mermaid
flowchart LR
  Input[FASTQ или SRA] --> Validate[Проверки и fastp / repair]
  Validate --> QC[FastQC и Kraken]
  Validate --> Mapping[BWA / Picard]
  Mapping --> Metrics[Метрики и TB-Mix]
  Metrics --> Gate[Порог mapped и median]
  Gate --> Variants[FreeBayes / bcftools / SnpEff]
  Gate --> Genotype[Линия / spoligo / RD / IS6110 / TB-Profiler]
  Variants --> Matrix[SNP-матрица]
  Variants --> Shards[SNP shards]
  QC --> Reports[MultiQC и отдельные задачи таблиц]
  Metrics --> Reports
  Genotype --> Reports
  Variants --> Reports
```

Полный контракт относительных путей приведён в [inventory.md](inventory.md).
Динамические поддеревья ISMapper, TB-Profiler и MultiQC сохраняются целиком;
SnpEff CSV/HTML/genes, extensionless SpoTyping, промежуточный ANNOTATION_TABLE
и optional mosdepth-файлы не отбрасываются как «ненужные отчётам».

Каждая задача объявляет три дерева: промежуточные products, public с полными
относительными путями результатов и metadata. Публикация атомарна по отдельному
файлу; manifest хранит каждый файл и SHA-256. Это не атомарная транзакция всего
дерева: до успешного завершения запуск и реестр помечены незавершёнными.

Объявленные промежуточные деревья переносятся в `.tb-lite/cache/`; одноразовый
work после успеха очищается. Поэтому BAM/индексы доступны для восстановления,
но не попадают в пользовательское дерево. Старые поколения кеша автоматически
не удаляются. Исключённые из нового успешного поколения собственные публикации
переносятся в `.tb-lite/history/<run>/retired/`, чужие файлы сохраняются.

SRA во время загрузки лежит в `.tb-lite-work/<run>/<task>/<attempt>/<accession>/`,
после успешной задачи — в `.tb-lite/cache/<run>/<task>/data/<accession>/*.sra`.
Это промежуточный кэш, не пользовательская публикация. Изменение общего хеша
научного кода пока инвалидирует также готовую загрузку: наличие старого SRA
в кэше само по себе не означает, что текущий resume его восстановит.

Полный `.tb-lite/publications.json` и совместимый `.tb-lite/report-inputs.json`
имеют разные назначения. Первый описывает все outputs, второй — только источники
отчётности. Для engine-owned результатов отдельные отчёты читают актуальное
поколение manifest; для legacy результатов поддерживается реестр либо поиск
по прежним путям. Незавершённый или повреждённый реестр вызывает ошибку.
На время чтения удерживается shared `.tb-lite-publish.lock`, если producer
создал его; новый producer использует exclusive lock. Неуправляемые сторонние
каталоги без этого протокола должны оставаться неизменными во время чтения.

## Сохраняемые особенности науки

- FastQC, Kraken и TB-Mix выполняются до coverage gate. Fastp JSON сохраняется,
  даже если дальнейшая проверка отклонит чтения.
- Gate: mapped `>=90` и median `>=30`; диагностика low coverage сохраняет старое
  `mapped <=90`, поэтому ровно 90% одновременно проходит и записывается в список.
- FreeBayes гаплоидный; фильтр bcftools `QUAL>=10 && INFO/DP>=10` не изменён.
- Матрица: `<5000` вариантов, минимум два образца; порядок по staged basename.
- ISMapper — только paired-end; пустая IS6110-выборка допустима в отчётах.
- TB-Profiler сохраняет переименование NC_000962.3 → Chromosome.
- В WGS COUNT_VARIANTS сохранён исторический exit 1 для нуля записей у `grep -c`.
  Отдельный matrix-вход считает ноль через `wc -l` и штатно исключает малую когорту.
- SNP-конвертер переиспользуется без изменения site_key/ANN/GT. Новый адаптер
  дополнительно отклоняет неполный набор samples вместо ложного success при
  warning и rc=0 старого CLI. Это исправление контроля полноты, а не новый фильтр.

## Ошибки и предел повторов

Для **каждого этапа научного приложения** (WGS/SRA, annotation, matrix, reports,
snp-db и батчи) установлены максимум две попытки выполнения в одном запуске:
первая и один повтор.
После второй технической ошибки запуск останавливается с ненулевым кодом.
Эффективная политика каждого модуля — `retry_terminate`, `max_retries: 1`.
Она действует и при resume со старой сохранённой глобальной политикой.
Общие `errors.strategy`/`errors.max_retries` и CLI aliases не ослабляют эту
политику приложения; они сохраняются для generic demo/custom DAG.

Повторы управляются только scheduler. Внутренний цикл из восьми вызовов prefetch
и повторные запросы curl удалены; каждый вызов prefetch соответствует отдельной
попытке в SQLite и журнале. Лимит относится к запускам задачи, не к длительности
одной работающей биопрограммы. Ошибки конфигурации до запуска задачи не повторяются.
Штатные пропуски по качеству/layout/типу входа не превращаются в технические ошибки.
Это запрошенное отличие от прежней политики Nextflow, которая сохранена в legacy.

## Среды и ресурсы

Docker использует только существующие образы (`--pull=never`); сеть выключена
кроме объявленных SRA download tasks. Conda использует существующие prefixes,
local — установленные программы. Ничего не устанавливается и не скачивается
автоматически. Runtime версии собираются внутри фактически выполненных задач;
образ фиксируется отдельно по ID. Local executable hashes участвуют в resume.
В `versions.txt` ключи `environment:*` и `docker-image:*` обозначают среду,
а строки с именами инструментов — фактические runtime probes; версия Python
окружения не выдаётся за версию SnpEff или другой биопрограммы.

Заявки CPU/RAM сохранены по прежним process labels; `pipeline.resources.NAME`
позволяет задать явный override. Резерв суммируется по всем программам, включая
отчёты. BWA_INDEX и FreeBayes сохраняют рост RAM по номеру попытки. Бюджет ниже
заявки отклоняется до запуска; примеры задают достаточный общий бюджет.

Local/Conda резерв не является жёстким лимитом ОС. BWA и samtools в pipe, как
раньше, могут одновременно создавать свои рабочие потоки. Профиль машины
`cluster` не означает удалённый executor. Проверка NFS/SSH/tmux остаётся отдельной.

## Последовательные батчи без Nextflow

```bash
./tb-lite.sh --config examples/batches.yaml --input samples.csv --outdir batch-results
./tb-lite.sh --outdir batch-results --resume --resume-from 2
```

`--batch-size N` включает этот режим для WGS; SRA задаётся через `--input-mode sra`.
Выполняется один DAG и один logical cohort под общим output lock. Следующий батч
начинается после завершения всех задач предыдущего. Все научные задачи используют
`retry_terminate` с одним повтором; после второй неудачи следующий батч не запускается.
Поддержка ignore/retry_ignore остаётся во внутреннем scheduler для custom DAG и
проверяется отдельной искусственной фикстурой. Индексы общие; шарды и
диагностика получают `batch_N`; окончательные таблицы и SNP DB собираются один раз.
Матрица и MultiQC не запускаются, как в прежнем batch-wrapper. `--skip-reports`
отключает финальные таблицы и финализацию SNP DB, сохраняя per-sample и shard outputs.

План в `.tb-lite/batches.json` фиксирует исходный input hash, режим, размер, порядок
и состав. Изменение состава/размера требует другого outdir. `--resume-from N`
принимается только вместе с `--resume` и проверяет fingerprints/целостность всех
ранних батчей; повреждённый или незавершённый батч пропустить нельзя. Ранее
завершённый ignored failure допускается только при совпадающем fingerprint и
сохранённой разрешающей политике, оставаясь ошибкой в статистике. По умолчанию
каждый resume проверяет начиная с 1. Ошибка финального отчёта не отменяет готовые
научные задачи. В status/watch видны номер текущего и число завершённых батчей.

Объединённый Kraken и versions формируются по всему выбранному составу. Это
исправляет потерю ранних батчей при перезаписи этих файлов старым wrapper.
Исходный `$PWD/.batches` и Nextflow work не используются как новые checkpoints;
они сохранены для legacy. Root `run_batches.sh` остаётся совместимым вызовом
`legacy/nextflow/run_batches.sh`; новый вход — приведённая команда `tb-lite.sh`.
