# TB-Lite: архитектура текущего движка

Все основные режимы запускаются через `tb-lite.sh` без Nextflow.
Команды для пользователя — в [README.md](README.md), подробные научные
контракты — в [docs/engine/scientific.md](docs/engine/scientific.md).

## 1. Точки входа

`tb-lite.sh` → `engine/cli.py` → `engine/scientific/graph.py` → общий scheduler.

| Workflow | Вход | Результат |
|---|---|---|
| `wgs` | FASTQ CSV или SRA-список | WGS, генотипирование и отчёты |
| `annotation` | Однообразцовые VCF по CSV | Аннотированные VCF и отчёты SnpEff |
| `matrix` | Однообразцовые VCF по CSV | Общая аннотированная SNP-матрица |
| `reports` | Опубликованные результаты | Пересборка отчётов в новом outdir |
| `snp-db` | SNP-шарды или аннотированные VCF | Финальные SNP-таблицы TB Platform |

`demo` и `custom` — отдельные примеры/пользовательские графы общего движка.
Дополнительный `run_batch_reports.sh` остаётся самостоятельным Python-сборщиком
с прежним интерфейсом; Nextflow он не запускает. Основной интерфейс отчётов —
`tb-lite.sh --workflow reports`.

## 2. Научные стадии

| Стадия | Программы и передаваемые данные |
|---|---|
| Вход | FASTQ validation; для SRA — prefetch, определение layout, fasterq-dump |
| Подготовка | fastp, BBMap repair; очищенные риды |
| QC / таксономия | FastQC, Kraken2/Bracken; отчёты до отбора по покрытию |
| Картирование | BWA, samtools, Picard MarkDuplicates; BAM и индексы |
| Метрики и отбор | Picard/samtools, TB-Mix; решение по проценту картирования и медиане покрытия |
| Варианты | FreeBayes, bcftools, SnpEff; VCF, аннотации и статистика |
| Генотипирование | tblg, SpoTyping, TB-Profiler, mosdepth/RD, ISMapper |
| Финализация | Отчёты, MultiQC, SNP DB и опциональная SNP-матрица |

После фильтра продолжаются только подходящие образцы; QC, Kraken и TB-Mix
сохраняют сведения и о впоследствии отбракованных. Отбракованные остаются в
FINAL_TABLE, но не попадают в таблицы TB Platform. ISMapper выполняется только
для paired-end. Научные пороги и формат `site_key` сохраняются при миграции.
Аргументы программ находятся в `engine/scientific/commands.py`; текущий код
имеет приоритет над историческим описанием.

## 3. Отчёты и матрица

Задачи отчётов используют тот же бюджет и scheduler, что научные этапы,
и ждут завершения научной части всей когорты. `sources.from_tasks` передаёт
прямые списки публикаций, поэтому повторный поиск по всему results не нужен.
При отдельном чтении внешнего legacy-каталога без манифеста остаётся обход.

WGS создаёт SNP-таблицы в `Reports/tb-platform/snp/`, если SNP DB включена.
Матрица WGS включается только через `--snp-matrix`; отдельный `--workflow matrix`
строит её из готовых VCF без WGS. В matrix проходят образцы с менее чем 5000
VCF-записей; нужны хотя бы два прошедших образца. Пустая ячейка означает REF
или отсутствие данных. Полные схемы и публикации — в
[inventory.md](docs/engine/inventory.md).

## 4. Батчи, состояние и файлы

Для нового запуска без `batch_size` разбиения нет. Положительный
`--batch-size N` / `pipeline.batch_size: N` включает последовательные WGS-батчи
в одном графе. `--batch-size 0` отключает разбиение. Resume берёт сохранённое
значение, поэтому прежний запуск с размером 100 остаётся таким же.

SQLite хранит историю задач/попыток и контрольные точки батчей. Для восстановления
проверяются входы, код, среды и SHA-256 артефактов. После подтверждения полного
батча очищается его приватный data/work; опубликованные файлы, общие индексы,
журналы и окружения остаются. Без батчей промежуточный кэш сохраняется для resume.
`--keep-temp` сохраняет рабочие данные. Nextflow work и старые `.batches` не
импортируются как состояние нового движка.

Публикации учитываются манифестом и владельцем пути. Чужие файлы не перезаписываются;
заменяемые собственные результаты архивируются. SRA/BAM публикуются только с
`--publish-intermediates`; IS6110 имеет структуру `is6110/<sample>/<files>`.

## 5. Окружения и ресурсы

`--profile` выбирает `local`, `conda` или `docker`. Профиль машины и бюджет
CPU/RAM/jobs задаются независимо; `--machine-profile cluster` не включает SLURM
или другой удалённый executor. Local/Conda резервируют ресурсы, Docker получает
также ограничения контейнера. Научный этап имеет две попытки, затем ошибку.

Conda создаётся из самостоятельных YAML, кэшируется и сохраняется после батчей.
Docker использует подготовленные образы из [точных Conda-пакетов](environments/docker/README.md). По умолчанию TBDB закреплена на `13b6ed45`, но автоматическая её
подготовка пока реализована для local/Conda; Docker принимает внешнюю базу или
проверяет commit встроенной по результату. В Conda версия программы и SHA базы выбираются через
`./tb-lite.sh versions`. Подробности и ограничения:
[environments/README.md](environments/README.md).

## 6. Проверки и границы

[validation.md](docs/engine/validation.md) разделяет реализацию, искусственные
тесты, реальные сравнения и проверки, требующие кластера. Результаты generic demo
не доказывают биологический паритет WGS.

## 7. Загрузка в TB Platform

Импорт выполняется отдельно от расчёта. Сначала загружается `general.tsv`,
затем остальные таблицы и SNP-данные: SNP-таблицы ссылаются на ID из general.
SQL-файл нового движка находится в `<outdir>/Reports/tb-platform/snp/import_snp.sql`.
Пути к сжатым TSV должны быть видны клиенту psql, выполняющему `\copy`.
При другом mount-пути SQL можно подготовить командой:

```bash
python3 bin/write_import_snp_sql.py --data-dir /mnt/snp -o import_snp.sql
```

SQL формирует `bin/write_import_snp_sql.py`. Контракт ключей SNP проверяется
в `tests/test_vcf_to_snp_shards.py`. Исходное описание полей и схемы загрузки
сохранено в [истории проекта](https://github.com/KiselevSI/tb-lite/blob/073bed016d62542dccb3c1302b95313ecc010f6f/docs/superpowers/specs/2026-08-06-snp-db-tables-design.md).
Требования актуальной установки TB Platform нужно сверять отдельно; запуск
TB-Lite сам по себе импорт в базу не выполняет.

## 8. Файлы реализации

- `engine/cli.py`, `engine/config.py`, `config/` — CLI и конфигурация.
- `engine/scientific/inputs.py`, `graph.py`, `commands.py` — научные входы и граф.
- `engine/scheduler.py`, `executor.py`, `worker.py` — очередь и процессы.
- `engine/state.py`, `resume.py`, `storage.py`, `scientific/batch_cache.py` — состояние, публикация и очистка.
- `engine/environments.py`, `provision.py`, `scientific/tbdb.py`, `environments/conda/` — среды и база.
- `engine/progress.py`, `benchmark.py` — терминал и измерения.
- `bin/` — переиспользуемые научные и отчётные CLI.
