# TB-Lite — карта для агента

Навигация, не спецификация. Если строка расходится с кодом, верна ссылка на файл. Научное описание: [DOCUMENTATION.md](../../DOCUMENTATION.md). Запуск: [README.md](../../README.md).

Научные контракты сверены по исходникам 2026-12-16. Проверки миграции: `docs/engine/validation.md`.

## Назначение

WGS *Mycobacterium tuberculosis* на H37Rv (`assets/h37rv.fa`, хромосома `NC_000962.3`): тримминг, картирование, фильтр по покрытию, гаплоидный вызов, линия, сполиготип, RD, IS6110, устойчивость, отчёты и таблицы TB Platform.

## Точки входа и стадии

| Вход | Реализация |
|---|---|
| `tb-lite.sh --workflow wgs` | `engine/scientific/inputs.py` проверяет FASTQ CSV или SRA-список. `graph.py` строит зависимости задач образца и когорты. |
| `--workflow annotation`, `--workflow matrix` | Тот же граф принимает CSV с VCF. Для матрицы он объединяет прошедшие входы перед аннотацией. |
| `--workflow reports`, `--workflow snp-db` | `engine/scientific/sources.py` читает публикации, а `graph.py` планирует сборку. |
| `run_batch_reports.sh` или `tb-lite.sh --reports-only` | Автономный Python-сборщик таблиц, со своим каталогом назначения и контрольными точками. |

Модули, зависимости, ресурсы и версии по профилям показаны в [интерактивной карте](../../PIPELINE_MAP.html).
Команды адаптеров — в `engine/scientific/commands.py`, проверка входа и отбора — в `engine/scientific/control.py`.
Отбракованные образцы остаются в FINAL_TABLE и исключаются из таблиц TB Platform. Пути результатов и условия публикации описаны в [научном руководстве](../engine/scientific.md).

## Конфигурация

`engine/version_picker.py` читает `config/conda-versions.yaml` и раскрывает
`--conda-versions FILE` в пины по средам и SHA базы. В состоянии запуска это
`conda.version_profile`. Его читают `engine/provision.py` и `engine/scientific/tbdb.py`. Выбор TBDB
проверяется по major-версии TB-Profiler. Для 6.6.3–6.6.5 передаётся приватный
каталог плоской базы, начиная с 6.6.6 используется каталог с `variables.json`.
Терминальное меню `tb-lite.sh versions` и вкладка «Выбор версий Conda» в
[HTML-карте](../../PIPELINE_MAP.html#conda-versions) используют один каталог.
[Штатный профиль](../../examples/conda-versions/default.yaml).

Для Conda ISMapper 2.0.2 штатные версии Python 3.9.23, SAMtools/HTSlib 1.23 и вспомогательных инструментов закреплены в `environments/conda/ismapper/environment.yaml`. `engine/environments.py` проверяет ответ SAMtools из этого префикса до начала задач и записывает путь, хеш и версию в метаданные.

`engine/spotyping_runtime.py` проверяет активный Python 2.7 и исполняемость SpoTyping 2.1; для стандартного Conda-рецепта выбирает `blastn/makeblastdb` отдельного префикса `spotyping/blast.yaml`. Среда попадает в fingerprint; локальный и Docker-адаптеры сохраняют собственную раскладку.

`--tools-config` дополняет блок `tools` в обычном YAML. `engine/tool_settings.py` проверяет типы и составляет аргументы для поддержанных адаптеров; `scientific/graph.py` включает их в описание и fingerprint задачи. `provision.py` применяет точные Conda-пины и исключения, сверяет conda-meta и различает кэш политик. В Conda mapping использует два префикса через pipe (BWA → sort), а profiler_bam в среде samtools передаёт приватный BAM/BAI в profiler. Внутренние зависимости ISMapper сохраняются в его среде. Источники и ограничения — [tool-settings.md](../engine/tool-settings.md).

Независимый движок: `config/defaults.yaml` + `config/profiles/{local,cluster}.yaml` → пользовательский YAML → CLI. `--machine-profile` задаёт бюджет машины, `--profile local|conda|docker` — среду. `engine/scientific/inputs.py` проверяет FASTQ/SRA/VCF/опубликованные входы; `graph.py` строит Task DAG, `catalog.py` хранит пины и заявки, `commands.py` создаёт команды без зависимости от Nextflow. Прежние `stages/demo.yaml` остаются примером generic DAG. Полный контракт — [inventory.md](../engine/inventory.md); научные адаптеры — [scientific.md](../engine/scientific.md).

`engine/scheduler.py` резервирует суммарные CPU/RAM/max-jobs для научных и отчётных задач; сохраняет maxForks и рост RAM BWA_INDEX/FreeBayes по attempt. `executor.py`/`worker.py` удерживают lock и управляют группами процессов. `environments.py` фиксирует Docker image ID, Conda metadata и local executable hashes. `provision.py` создаёт Conda-среды из `environments/conda/*/environment.yaml`: общий `~/.cache/tb-lite/conda` по умолчанию, `--conda-cache run` внутри outdir или явный `--conda-cache-dir`. Рецепт/платформа задают ключ; flock, две попытки, timeout, журналы и атомарный ready receipt защищают повторное использование. Prefix не перемещается; очистка батчей кэш сред не затрагивает. `--prepare-environments` выполняет только подготовку; `--check`/plan/config остаются без установки. Явные conda_prefix сохраняют прежний режим. Сеть Docker включена только у SRA download tasks; `build-docker-images.sh` сохранён, pull/build остаются отдельными действиями.

`engine/scientific/tbdb.py` готовит отдельную tbdb из commit `13b6ed451a796bacd75320cd59acac788826a891` по умолчанию для local/Conda, проверяет metadata/файлы и передаёт `--external_db`. `--profiler-db` задаёт уже подготовленную базу этого commit; её SHA-256 входят в fingerprint. `verify_tbdb.py` проверяет commit фактического JSON до публикации; Docker без внешней базы проверяется именно на этом шаге. Конфигурация и запись запуска сохраняются до подготовки, чтобы сбой установки можно было продолжить через resume. Подробности — [окружения](../../environments/README.md).

Все этапы научного приложения получают в `engine/scientific/graph.py` фиксированные `error_strategy=retry_terminate`, `max_retries=1`: две попытки всего, затем остановка с ошибкой, включая границы батчей. Глобальные error-strategy/max-retries применяются к generic demo/custom DAG. `scientific/sra.py` вызывает prefetch один раз за попытку и не повторяет curl внутри неё. Биологические skips сохранены. Без `--publish-intermediates` SRA находятся в `.tb-lite/cache/<run>/<task>/data/<accession>/` до очистки батча; выбор `sra` публикует `sra/<sample>/*.sra`, `bam` — dedup BAM/BAI в `bam/<sample>/` и BAM ISMapper. ISMapper через `collect_files.py` публикуется плоско в `is6110/<sample>/`, коллизия имён отклоняется. RD публикует только два TSV.

`state.py`/`resume.py` сохраняют SQLite и SHA-256 кода, реальных входов, сред и зависимостей/выходов; NFS ещё не подтверждена (`examples/check_state_storage.py`). Перед стартом задач `scientific/inputs.py` читает уникальные входные пути параллельно, до меньшего из `storage.hash_workers` (CLI `--hash-workers`, по умолчанию 8) и `resources.max_cpus`. Для исходных FASTQ `engine/fastq_cache.py` сопоставляет путь и dev/inode/size/mtime_ns/ctime_ns с SHA-256 из таблицы `fastq_checksums` того же outdir. Новые и изменившиеся файлы перечитываются, `--rehash-fastq` запрашивает полное чтение на один запуск. Завершённые чтения фиксирует поток планировщика транзакциями SQLite. Перед восстановлением повторно сверяются атрибуты всех FASTQ. Планировщик показывает объём чтения и число попаданий в кэш. Для промежуточных и опубликованных выходов научных задач `engine/result_cache.py` сохраняет отдельно от подписей задач подтверждённые атрибуты и SHA-256 по путям (`state.sqlite: result_stamps`, ключ задачи и выход). При resume валидатор проверяет манифесты и недостающие/изменившиеся отметки по содержимому. `--rehash-results` принудительно перечитывает выходы на одну операцию восстановления. При фиксации батча удаляются отметки удаляемых приватных выходов. Проверка целостности при финализации выполняется по содержимому. `storage.py` атомарно публикует файлы; scientific public-артефакт `kind=publications` хранит точный манифест путей в outdir без дублирующего cache/public. Ownership хранит workflow, включая неуспешные поколения; устаревшие собственные публикации архивируются в `.tb-lite/history/` при следующем успехе, чужие сохраняются. Чтение engine-owned источника удерживает shared publication lock, producer — exclusive. Полный `.tb-lite/publications.json` независим от совместимого `.tb-lite/report-inputs.json`.

`engine/scientific/profile_with_targets.sh` запускает TB-Profiler и сохраняет
штатный targets VCF либо входной VCF профилирования 7.0.1. Адаптер `profiler`
публикует этот файл вместе с содержимым `vcf/` и JSON. Для плоских Excel-книг
TB Platform `bin/profiler_parser.py` записывает совместимое имя класса `Sensitive`
при исходном `Susceptible`.

`engine/scientific/report_task.py` вызывает существующие функции `bin/batch_report_tasks.py` в общем scheduler; `sources.from_tasks` проецирует точные манифесты публикаций без обхода кэша. IS6110-таблицы содержат публичные пути. `wait_for` отделяет барьер всех научных задач от зависимостей данных; таблицы и MultiQC запускаются после него. SNP finalization добавлен и в обычный WGS. `build_final_table.py` сохраняет типы исходного DR Excel независимо от состава когорты. `sources.inventory` читает актуальный manifest для engine-owned внешних входов, либо registry/scan для legacy. `--workflow reports` пишет `Reports/`; `--reports-only` остаётся отдельным сборщиком.

Новый WGS без `batch_size` не разбивается на батчи; положительный `pipeline.batch_size` / `--batch-size` включает последовательные батчи, 0 отключает их. Resume сохраняет размер из прежнего config; менять или отключать существующий batch plan в том же outdir нельзя. `scientific/batches.py` фиксирует состав в `.tb-lite/batches.json` и проверяет `--resume-from`. `batch_cache.py` атомарно сохраняет в SQLite batch_checkpoints целый успешный/штатно skipped батч, проверяет публикации, затем идемпотентно удаляет его private data и work перед следующим батчем. Для штатного закрытия `FileChecks` из `engine/storage.py` повторно использует SHA-256 уже проверенных в этом процессе файлов по dev/inode/size/mtime_ns/ctime_ns. Изменившиеся или неизвестные файлы перечитываются. `--batch-verify full` начинает закрытие с пустым набором отметок. Формат контрольной точки v1 сохраняется, `engine/checkpoint_compat.py` сопоставляет точные редакции служебного кода с версиями из 6b331a5d для совместимости подписей задач. Фазы проверки, записи и очистки попадают в `batch_operation` снимка статуса и в панель. Малые control/metadata и общие индексы сохраняются; keep_temp отключает очистку. Resume сначала восстанавливает подтверждённый батч целиком; invalid receipt атомарно сбрасывает его task-строки. Неуспешный батч не очищается. Матрица включается `--snp-matrix` / pipeline.snp_matrix, MultiQC независимо управляется skip_multiqc; оба читают опубликованные данные всех батчей. Шарды/диагностика имеют batch_N; Kraken combine, versions и таблицы — по всей когорте. Весь DAG пока в RAM, масштабирование на 10 тысяч образцов не проверено.

Задача `multiqc` получает точные пути метрик через `sources.from_tasks`.
Со штатным `assets/multiqc/multiqc_config.yaml` скрипт `bin/multiqc_overview.py`
формирует HTML-сводку из Picard WGS и SAMtools flagstat. Внешнее оформление
встроено в HTML из `assets/multiqc/tb-lite.css`. Ключ FastQC включает направление
чтения. Пользовательский конфиг MultiQC управляет собственным оформлением.
[Чтение отчёта](../../README.md#как-читать-multiqc).

`engine/progress.py` строит группы/программы из описаний (в смешанной группе число образцов берётся только из задач scope=item, служебные задачи видны в деталях и состоянии группы), читатель `--status --watch` работает по атомарному JSON без обхода результатов; SHA-256 обновляет heartbeat и объём прочитанных входов. `engine/benchmark.py` при явном флаге переиспользует сборщик метрик/HTML отчётов и добавляет stages/programs/timeline в `benchmark/<ID>/`. `task_usage.py` измеряет попытки: local/Conda process tree + rusage, Docker cgroup v2; отсутствие счётчиков — NA, интервальные Docker counters — нижние оценки. SQLite хранит task_usage; агрегация линейна по количеству попыток. Проверки искусственного графа не доказывают биологический паритет WGS; текущая граница — в validation.md.

## Контейнеры

`engine/docker_images.py` определяет теги по Dockerfile и lock-файлам.
`bash build-docker-images.sh engine [среды]` собирает образы для научного графа.
Автономный сборщик таблиц в Docker использует тот же образ reports. Для его
отдельного профиля Singularity остаётся рецепт `containers/def/tb_platform_tables.def`.
[Каталог образов и проверка](../../environments/docker/README.md).

## Вход и выход

Входы нового движка: `--workflow wgs --input` CSV `sample,fastq_1,fastq_2` или `--sra-ids`; `--workflow annotation|matrix --input` CSV `sample,vcf`; `--workflow reports|snp-db --input-dir` опубликованные результаты. Образец FASTQ samplesheet делает `make_samplesheet.py`.

Главный отчёт: `<outdir>/Reports/general/FINAL_TABLE.xlsx`. Каталоги публикации — [README.md](../../README.md#результаты-и-кэш) и [inventory.md](../engine/inventory.md). Импорт в TB Platform — [DOCUMENTATION.md](../../DOCUMENTATION.md#7-загрузка-в-tb-platform): сначала `general.tsv`, затем остальные TSV, затем `import_snp.sql`.

Новый движок хранит состояние и кэш в `<outdir>/.tb-lite/`, рабочие попытки — в `<outdir>/.tb-lite-work/`. При положительном `--batch-size` приватные data/work очищаются после подтверждения батча; без разбиения остаются для resume.

## Тесты и примеры

Общий набор тестов запускается командой `python -m unittest discover -s tests`.
Примеры настроек находятся в `examples/`, контракт ключа SNP — в `tests/test_vcf_to_snp_shards.py`.
