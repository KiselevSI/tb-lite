# TB-Lite

Пайплайн для WGS-анализа *Mycobacterium tuberculosis*: от FASTQ
(или SRA accession) до лекарственной устойчивости, линий, сполиготипа, RD,
IS6110, SNP-матрицы и таблиц для TB Platform. Референс — H37Rv.

Этот файл — быстрый старт: как запускать и что получится на выходе.
Как пайплайн устроен внутри, какие инструменты и параметры используются —
в [DOCUMENTATION.md](DOCUMENTATION.md).

## Новый движок без Nextflow

Научный граф перенесён в `engine/scientific/`: WGS FASTQ/SRA, аннотация VCF,
SNP-матрица, Kraken, SNP DB и отчёты используют общий Python-планировщик.
Подготовленный Python с PyYAML/Rich управляет инструментами. При `--profile conda`
движок сам создаёт необходимые окружения из `environments/conda/*/environment.yaml`
и использует их повторно. Нужна установленная Conda. Docker пока использует
подготовленные образы; скрипт сборки локальных образов сохранён.

```bash
./tb-lite.sh --config examples/wgs.yaml --input samples.csv --outdir results --dry-run
./tb-lite.sh --config examples/wgs.yaml --input samples.csv --outdir results
./tb-lite.sh --outdir results --resume
./tb-lite.sh --status --watch --outdir results
# Последовательные батчи с общей финализацией:
./tb-lite.sh --config examples/batches.yaml --input samples.csv --outdir batch-results
```

WGS автоматически обрабатывает батчи по 100 образцов; `--batch-size 1` удобен
для проверки, `--batch-size 1000` увеличивает размер. После подтверждения всех
задач батча промежуточные данные удаляются, публикации и контрольная точка остаются.
Финальные отчёты и SNP-база собираются после научных этапов всей когорты.
SNP-матрица включается только через `--snp-matrix` (или `pipeline.snp_matrix: true`).
IS6110 публикуется без лишней вложенности: `is6110/<sample>/<files>`.

SRA/BAM по умолчанию не публикуются. Чтобы сохранить их после очистки:

```bash
./tb-lite.sh --config examples/wgs.yaml --input-mode sra --input runs.txt \
  --outdir results --batch-size 100 --publish-intermediates sra bam
```

Можно указать только `sra` или только `bam`. BAM — итоговое выравнивание после
MarkDuplicates с индексом и BAM-файлы ISMapper. Исходники Nextflow сохранены
в `legacy/nextflow/`.
Команды других режимов и границы поддержки: [научный граф](docs/engine/scientific.md),
[движок](docs/engine/README.md), [готовность и проверки](docs/engine/validation.md).
Сквозные искусственные проверки не заменяют сравнение биологических результатов.

Первый SRA-запуск с автоматической подготовкой Conda:

```bash
./tb-lite.sh --workflow wgs --profile conda --input-mode sra --input sra_ids.txt \
  --outdir results_conda_auto --batch-size 1 --max-cpus 12 --max-memory 24GB --max-jobs 4
```

По умолчанию окружения и закреплённая база TB-Profiler находятся в
`~/.cache/tb-lite/conda`. Для кэша внутри результатов добавьте `--conda-cache run`;
для другого общего каталога — `--conda-cache-dir /path/to/cache`.
`--prepare-environments` выполняет только подготовку, без анализа образцов.
TB-Profiler использует tbdb `13b6ed45`, как в сравнённом старом запуске.
Подробности, требования и журналы: [окружения](environments/README.md).

## Сохранённый пайплайн Nextflow

Ниже — прежнее руководство запуска. Его исходники и конфигурация находятся
в `legacy/nextflow/`; вместо `nextflow run main.nf` используйте
`./nextflow-legacy.sh main`, для прежних reports/matrix — соответственно
`./nextflow-legacy.sh reports` и `./nextflow-legacy.sh matrix`.
Корневой `run_batches.sh` сохраняет старый batch-интерфейс и вызывает legacy.
Новый WGS не требует ручного разбиения списка: `--batch-size` задаёт размер
автоматических батчей внутри общего графа, с проверяемым `--resume-from`.

## Содержание

- [Требования](#требования)
- [Быстрый старт](#быстрый-старт)
- [Входные данные](#входные-данные)
- [Режимы запуска](#режимы-запуска)
  - [1. FASTQ](#1-fastq)
  - [2. SRA](#2-sra)
  - [3. Kraken2/Bracken](#3-kraken2bracken)
  - [4. Batch-режим (большие наборы)](#4-batch-режим-большие-наборы)
  - [5. Сборка отчётов по готовому каталогу](#5-сборка-отчётов-по-готовому-каталогу)
  - [6. Только аннотация VCF](#6-только-аннотация-vcf)
  - [7. SNP-матрица из готовых VCF](#7-snp-матрица-из-готовых-vcf)
- [Профили запуска](#профили-запуска)
- [Что получается на выходе](#что-получается-на-выходе)
- [Основные параметры](#основные-параметры)
- [Перезапуск и частые проблемы](#перезапуск-и-частые-проблемы)

## Требования

- Nextflow ≥ 23.04 (проверено на 25.10) и Java 17+.
- Один из runtime: Docker, Singularity/Apptainer или Conda.
- Для Docker нужно один раз собрать локальные образы `tb-lite/*` (в публичных
  реестрах их нет), а после обновления пайплайна пересобрать их:

  ```bash
  bash build-docker-images.sh
  ```

  Если образ не собран, Nextflow падает с
  `pull access denied for tb-lite/...` — см. [частые проблемы](#перезапуск-и-частые-проблемы).
  Про Singularity и локальные образы см.
  [DOCUMENTATION.md](DOCUMENTATION.md#13-известные-ограничения).

## Быстрый старт

```bash
# samplesheet из папки с *.fastq.gz / *.fq.gz
python make_samplesheet.py -i /data/fastq -o run.csv

nextflow run main.nf -profile docker \
  --input run.csv \
  --outdir results \
  -resume
```

Главный результат — `results/Reports/general/FINAL_TABLE.xlsx`.

## Входные данные

| Режим | Параметр | Формат |
|---|---|---|
| FASTQ | `--input` | CSV `sample,fastq_1,fastq_2` |
| SRA | `--sra_ids` | TXT, один accession на строку |
| Аннотация VCF | `--vcf_list` | CSV `sample,vcf` |
| SNP-матрица из VCF | `--vcf_input` | CSV `sample,vcf` |

**FASTQ samplesheet.** Нужны полные пути, только gzip (`*.fastq.gz` или
`*.fq.gz`). Для single-end колонка `fastq_2` остаётся пустой. Старый формат
`Sample,R1,R2,Layout` тоже принимается.

```csv
sample,fastq_1,fastq_2
ERR123,/data/ERR123_1.fastq.gz,/data/ERR123_2.fastq.gz
SRR456,/data/SRR456.fastq.gz,
```

**SRA.** Пустые строки и строки с `#` пропускаются, дубликаты убираются.

```text
SRR32010433
ERR15166664
```

**VCF-список.** В каждом VCF должна быть ровно одна sample-колонка. Имя
образца — только буквы, цифры, `.`, `_`, `-`.

```csv
sample,vcf
sample1,/data/sample1.vcf
sample2,/data/sample2.vcf.gz
```

## Режимы запуска

### 1. FASTQ

```bash
nextflow run main.nf -profile docker \
  --input run.csv \
  --outdir results \
  -resume
```

Полный анализ: тримминг → QC → картирование → фильтр по покрытию →
варианты → генотипирование → отчёты. Если в наборе больше одного образца,
строится ещё и когортная SNP-матрица.

### 2. SRA

```bash
nextflow run main.nf -profile docker \
  --sra_ids sra_ids.txt \
  --outdir results \
  -resume
```

То же, что режим FASTQ, но риды сначала скачиваются из SRA
(`prefetch` + `fasterq-dump`). Accession, у которых после скачивания не 1 и не 2
FASTQ-файла, пропускаются и попадают в `Reports/general/unsupported_sra_layout.txt`.

### 3. Kraken2/Bracken

По умолчанию Kraken не запускается: он включается, если указать `--kraken2_db`.
Баз может быть одна или две.

```bash
nextflow run main.nf -profile docker \
  --input run.csv \
  --kraken2_db   /db/kraken_standard --kraken2_db_label   ALL \
  --kraken2_db_2 /db/kraken_myco     --kraken2_db_label_2 ONLY_MYCOBACTERIUM \
  --outdir results \
  -resume
```

Если метка не задана, она берётся из имени каталога базы. Метки двух баз
не должны совпадать.

### 4. Batch-режим (большие наборы)

Для сотен и тысяч образцов. `run_batches.sh` делит вход на батчи, прогоняет
их по очереди в один общий `outdir`, после каждого успешного батча чистит
`work/` и в конце вызывает `run_batch_reports.sh`. Общие отчёты собираются
непосредственно из файлов в `outdir`, без второго запуска Nextflow.
Во время запуска с первого батча скрипт собирает реестр путей из событий
публикации Nextflow. После последнего успешного батча сборщик получает
списки файлов и автоматически создаёт отчёты. Исходный `--input` нужен
только для разбиения на батчи. На узле запуска нужны Python 3 и `flock`.
Перед длинным прогоном можно проверить окружение финальной сборки
командой `./run_batch_reports.sh --profile docker --check` с выбранным профилем.

```bash
./run_batches.sh \
  --pipeline /home/zerg/git/tb-lite \
  --input /data/run.csv \
  --batch-size 500 \
  --profile docker \
  --outdir /data/results_batches \
  --workdir /data/work_batches
```

| Опция | По умолчанию | Назначение |
|---|---|---|
| `--pipeline` | — (обязательна) | Каталог с `main.nf` |
| `--input` | — (обязательна) | Samplesheet CSV или список SRA |
| `--input-mode` | `auto` | `fastq`/`sra`; `auto`: если в первой строке есть запятая — FASTQ |
| `--batch-size` | `500` | Образцов в батче |
| `--profile` | **`conda`** | `docker`, `singularity`, `conda`, `local` |
| `--outdir` | `./results` | Общий каталог результатов |
| `--workdir` | `./work` | Work-каталог Nextflow (**очищается после каждого батча**) |
| `--resume-from N` | `1` | Продолжить с батча N |
| `--resume` | выкл. | Восстановить задачи финальной сводки. Батчи выполняются как обычно |
| `--with-kraken`, `--kraken2_db*` | выкл. | Kraken, как в режиме 3 |
| `--benchmark` | выкл. | Трассировка Nextflow и сводка производительности в `<outdir>/benchmark/` |

Ресурсы финальной сборки задаются отдельно. Эти параметры принимают оба
скрипта, `run_batches.sh` и `run_batch_reports.sh`.

| Опция | По умолчанию | Назначение |
|---|---|---|
| `--report-jobs` | `3` | Сколько задач сводки можно выполнять одновременно |
| `--report-layout` | `auto` | Готовый реестр или обычный поиск. Принудительные режимы поиска — `scan` и `standard` |
| `--scan-threads` | Как при чтении | Потоки поиска на одну задачу, включая general |
| `--general-threads` | `8` | Потоки чтения метрик для general |
| `--report-threads` | `4` | Потоки поиска и чтения файлов на одну из остальных задач |
| `--profiler-jobs` | `2` | Процессы разбора JSON для трёх книг TB-Profiler |
| `--snp-threads` | `4` | Потоки GNU sort и pigz, если он установлен |
| `--snp-sort-mem` | `2G` | Начальный буфер на один вызов GNU sort |
| `--report-tmpdir` | В каталоге отчётов | Можно указать существующий каталог для временных TSV, Excel и сортировки |

Лимиты действуют на отдельные задачи. Например, при `--report-jobs 2`
и `--general-threads 8` вместе с восемью читателями general может работать
ещё одна задача со своими потоками.

Для временных файлов сборщик создаёт `.tb-lite-work-*` в каталоге отчётов.
В обычном batch-режиме это `<outdir>/Reports/`, при отдельной сборке
это сам `--outdir`. Свободное место нужно на диске с отчётами. Сборщик
игнорирует унаследованный `TMPDIR` и отклоняет пути записи в `/tmp`.

Разбивка сохраняется в `./.batches/`, журнал батчей — в `./batches.log`
(оба в текущем каталоге). Если батч упал, скрипт печатает готовую команду
с `--resume-from` для продолжения, а `work/` не трогает.

> Не используйте `--mode link`/`symlink` в batch-режиме: `work/` удаляется
> после каждого батча, и ссылки в `outdir` станут битыми.

С `--benchmark` для каждого батча сохраняются `trace.tsv`, `report.html` и
`timeline.html` Nextflow, а в конце считается сводка: образцов в час/сутки,
CPU-часы и пиковая память на образец, время по процессам, конфигурация
машины. Главный файл — `<outdir>/benchmark/summary.md`. Подробности — в
[DOCUMENTATION.md](DOCUMENTATION.md#бенчмарк---benchmark).

### 5. Сборка отчётов по готовому каталогу

Для отдельной сборки `run_batch_reports.sh` нужны два пути.

- `--input-dir` указывает на каталог готовых данных, в котором находятся
  `fastp/`, `stats/`, `snp_db/` и остальные результаты батчей.
- `--outdir` задаёт каталог отчётов. Скрипт создаёт его при необходимости
  и пишет `general/` и `tb-platform/` прямо в него.

В примере новые отчёты появятся в `/data/Reports_new/`, а старые
в `/data/results_batches/Reports/` останутся на месте. При включённом
Kraken добавьте `--with-kraken`.

```bash
./run_batch_reports.sh --profile conda --check

./run_batch_reports.sh --profile conda \
  --input-dir /data/results_batches --outdir /data/Reports_new \
  --report-jobs 3 --general-threads 8 --report-threads 4 \
  --profiler-jobs 2 --snp-threads 4 --snp-sort-mem 2G
```

#### План и состояние отчётов

В отдельной SSH-сессии можно посмотреть план, последний статус или следить
за сборкой до завершения. Эти команды только читают данные. План показывает
источник путей и задачи без проверки каждого файла. При сборке статус
обновляется раз в пять секунд. После аварийного завершения может остаться
предыдущая запись.

```bash
./tb-lite.sh --dry-run --input-dir /data/results_batches --outdir /data/Reports_new
./tb-lite.sh --status --outdir /data/Reports_new
./tb-lite.sh --status --watch --outdir /data/Reports_new
```

Команда `./tb-lite.sh --reports-only` принимает аргументы
`run_batch_reports.sh`. В batch-режиме отчёты собираются автоматически.
Для обоих способов доступны настройки панели и замеров.

- `--progress auto` выбирает вид панели по размеру терминала. Для одной строки
  укажите `--progress compact`, для списка задач — `--progress detailed`.
  `--no-color` отключает цвет, `--no-progress` скрывает панель. Статус
  остаётся доступным в другой сессии.
- `--benchmark` включает замеры CPU и памяти для сборщика и дочерних процессов.
  Интервал задаётся в секундах, по умолчанию `--benchmark-interval 5`.
  Откройте `benchmark/<ID запуска>/benchmark.html` в каталоге отчётов.
  Страница работает без сети. При повторе с `--resume` и `--benchmark`
  создаётся новый каталог.
- При сбое сборки причина сохраняется в `error.log` и `errors.tsv`.
  По умолчанию журналы находятся в `<outdir>/logs/` при отдельной сборке
  и в `<outdir>/batch_reports/logs/` при запуске через `run_batches.sh`.

#### Поиск файлов и продолжение после сбоя

По умолчанию `auto` читает готовый реестр `<input-dir>/.tb-lite/report-inputs.json`
и списки отдельных источников. В журнале появится строка «Реестр публикации».
Сборщик проверяет метаданные перечисленных файлов, сохраняя проверку
`--resume`. Новые файлы, добавленные вручную после публикации, в список
не попадут. Для их включения можно явно указать `--report-layout scan`.

Для старых данных без реестра, запуска с `--resume-from N`, где N больше 1,
или при недоступности событий публикации используется `scan`. Этот режим
учитывает все совпадения, включая файлы от прежних запусков в том же
каталоге. Всегда указывайте каталог результатов одного запуска.

Если запись реестра прервалась, список повреждён или зарегистрированный
файл исчез, автоматическая сборка останавливается. При самостоятельной
сборке `--report-layout registry` требует готового реестра даже для старых
данных. Если каталог перенесли, используйте `--report-layout scan`.

После завершения списков панель показывает число образцов для сайта
по файлам bcftools stats и для Excel по файлам fastp JSON. Числа могут
различаться, поскольку fastp выполняется до фильтрации по качеству.

Пример для стандартных результатов TB-Lite на одном узле со 100 CPU.

```bash
./run_batch_reports.sh --profile conda \
  --input-dir /data/results_batches --outdir /data/Reports_100 \
  --resume --scan-threads 12 \
  --report-jobs 6 --general-threads 24 --report-threads 12 \
  --profiler-jobs 8 --snp-threads 12 --snp-sort-mem 4G
```

**Для продолжения повторите ту же команду с `--resume` и прежним `--outdir`.**
Флаг разрешён уже при первом запуске. Контрольные точки сохраняются
автоматически в `<outdir>/.batch-reports-resume/` даже без флага.
Восстановление доступно только для запусков, создавших контрольные точки.
При сбое в `run_batches.sh` на финальном этапе используйте напечатанную
команду `run_batch_reports.sh` для повтора только отчётов.

Восстановленные задачи отмечены на панели и в `logs/timings.tsv`.
Прерванные задачи выполняются с начала. Сборщик перепроверяет входные
файлы и контрольные суммы результатов. Изменённые задачи и их потребители
выполняются заново. Число потоков и одновременных задач можно менять.
Без `--resume` запускается полная пересборка.

В режиме `standard` скрипт берёт ID из имён папок образцов
и проверяет ожидаемые пути, например `fastp/A/A.fastp.json`.
Если ожидаемого файла нет, скрипт просматривает содержимое этой папки.
**Если рядом со штатным файлом лежат другие нужные файлы того же типа,
используйте режим `scan`.** Он включает и незарегистрированные совпадения.

При повторной сборке режим `standard` использует индекс имён
из `logs/path-index/`. Вложенные файлы проверяются при каждом
запуске. В журналах задач видны время
поиска, количество обходов подпапок и использование индекса.

При одновременной работе general и пяти других задач в основных пулах
может быть до `24 + 5 × 12 = 84` рабочих потоков и процессов. Такой расчёт
оставляет запас для записи Excel и вспомогательных процессов. Реальная
загрузка зависит от этапа. На сетевом диске избыток параллельных чтений
может замедлить сборку.

`--snp-sort-mem 4G` задаёт 4 ГиБ на буфер всего процесса GNU sort.
Две сортировки идут последовательно. Фактическое потребление памяти
может быть выше. Если у задания есть запас памяти с учётом остальных задач,
попробуйте `8G` или `16G`, чтобы сократить работу с временными файлами.

В заголовке панели видно общее время, в строках — время отдельных задач.
После публикации скрипт печатает длительность всей сборки в формате
`ЧЧ:ММ:СС`. Через сутки таймер покажет `24:00:00`. Время параллельных задач
не суммируется. В `logs/timings.tsv` записана длительность каждой задачи в секундах.

Пока общее число записей неизвестно, панель показывает `…`, число
найденных файлов, число просмотренных папок для вложенных каталогов
и среднюю скорость поиска. Процент учитывает число обработанных файлов
или шардов и этапы записи.
Галочка появляется после успешного завершения задачи. В перенаправленном
выводе остаются строки без ANSI-кодов. Журналы пишутся в `<outdir>/logs/`,
другой путь задаётся через `--log-dir`. Публикация начинается после успеха
всех задач. Повторный запуск с тем же `--outdir` заменяет одноимённые отчёты.
Списки отбраковки объединяет только `run_batches.sh`.

Скрипт использует уже установленное окружение с Python 3.10 или новее.
`--check` проверяет зависимости без чтения результатов батчей. Если задан
`--report-tmpdir`, проверяется и доступ к этому каталогу.

- `local` (по умолчанию при отдельном запуске) использует `python3` с
  pandas, openpyxl, XlsxWriter и Biopython, Bash, GNU sort, awk и gzip.
- `conda` (по умолчанию через `run_batches.sh`) ищет среду `tb-lite-reports`,
  проверяет окружения отчётов в кэше Nextflow и в `~/.conda/environments.txt`.
  Для кандидатов проверяется импорт четырёх модулей. Если среда не найдена,
  скрипт предупреждает о переходе на текущий `python3`. Переменная
  `TB_LITE_REPORT_CONDA` задаёт путь к готовой среде явно и отключает
  автопоиск. Зависимости описаны в `modules/local/reports/tb_platform_tables/environment.yml`.
- `docker` запускает локальный образ `tb-lite/tb-platform-tables:1.1`.
- `singularity` использует Apptainer или Singularity и готовый
  `containers/tb_platform_tables.sif`. Другой путь можно задать
  через `TB_LITE_REPORT_SIF`.

Для сборки нужны готовые шарды `snp_db/shards/`. Для старых каталогов
без шардов или ручной сборки с MultiQC сохранён отдельный вход Nextflow.

```bash
# Все отчёты + SNP-таблицы
nextflow run batch_reports.nf -profile docker --outdir /data/results_batches

# Только SNP-таблицы для TB Platform
nextflow run batch_reports.nf -entry SNP_DB_ONLY -profile docker --outdir /data/results
```

Полная сборка через `batch_reports.nf` падает, если в `outdir` нет хотя бы одного из ожидаемых типов
файлов (например, `fastqc/` при запуске с `--skip_qc`). В таком случае
используйте `-entry SNP_DB_ONLY`. Для Kraken передайте те же `--kraken2_db*`,
иначе добавьте `--skip_kraken`.

### 6. Только аннотация VCF

SnpEff-аннотация готовых per-sample VCF без WGS-анализа:

```bash
nextflow run main.nf -profile docker \
  --vcf_annotation_only \
  --vcf_list vcf_samples.csv \
  --outdir results_vcf_annotation
```

`--input`/`--sra_ids` в этом режиме не задаются.

### 7. SNP-матрица из готовых VCF

Когортная SNP-матрица из готовых VCF (аннотировать их заранее не нужно):

```bash
nextflow run snp_matrix.nf -profile docker \
  --vcf_input vcf_samples.csv \
  --outdir results_snp_matrix
```

CSV можно собрать из каталогов с VCF:

```bash
# sample ID из имени файла — быстро
python make_snp_matrix_csv.py -i /data/vcf1 /data/vcf2 -o vcf_samples.csv \
  --sample-source filename --jobs 16

# sample ID из заголовка VCF — надёжнее, но открывает каждый файл
python make_snp_matrix_csv.py -i /data/vcf -o vcf_samples.csv \
  --sample-source header --jobs 16
```

В матрицу не попадают образцы с 5000 и более вариантами (обычно это
контаминация или не MTBC). Если после этого осталось меньше двух образцов,
матрица не строится.

## Профили запуска

| Профиль | Когда |
|---|---|
| `-profile docker` | Обычный сервер с Docker |
| `-profile singularity` | HPC/кластер с Apptainer/Singularity |
| `-profile conda` | Нет контейнеров; окружения из `environment.yml` модулей |
| `-profile docker -c k8s.config` | Kubernetes (executor `k8s`) |

Без `-profile` используется Docker, но лучше указывать профиль явно.

## Что получается на выходе

### Режимы 1–3 (FASTQ, SRA, Kraken)

| Путь | Что это |
|---|---|
| `Reports/general/FINAL_TABLE.xlsx` | **Главная сводная таблица**: все образцы после fastp, QC-метрики, TB-Mix, линия, сполиготип, устойчивость, Kraken top-5 |
| `Reports/general/drug_resist.xlsx` | Лекарственная устойчивость (TB-Profiler) |
| `Reports/general/bad_reads_low_coverage.txt` | Отбракованные по % картирования / медиане покрытия |
| `Reports/general/bad_reads_invalid_fastq.txt` | Отбракованные из-за пустых или битых FASTQ |
| `Reports/general/unsupported_sra_layout.txt` | Только SRA: accession с неподдерживаемым layout |
| `Reports/tb-platform/` | Таблицы для загрузки в TB Platform (только прошедшие фильтр образцы) |
| `Reports/tb-platform/is6110/` | Нормализованные таблицы вставок IS6110 |
| `Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv` | Когортная SNP-матрица (если образцов ≥ 2) |
| `multiqc/TB-Lite-QC_multiqc_report.html` | Сводный QC-отчёт MultiQC |
| `versions.txt` | Версии всех использованных программ |
| `snp_db/shards/` | Заготовки SNP-таблиц TB Platform; готовые таблицы — через режим 5 |

Кроме того, в `outdir` лежат результаты по каждому образцу: `fastp/`,
`fastqc/`, `stats/`, `vcf/`, `annotate_vcf/`, `tb-mix/`, `lineage/`,
`spotyping/`, `rd/`, `tb-profiler/`, `is6110/`, `kraken2/` (если включён Kraken).
Полный список — в [DOCUMENTATION.md](DOCUMENTATION.md#11-выходные-каталоги).
BAM-файлы не сохраняются.

### Режим 4 (batch)

Каталоги по образцам — те же, что в режимах 1–3, но общие для всех батчей.
После последнего батча собираются:

| Путь | Что это |
|---|---|
| `Reports/general/`, `Reports/tb-platform/` | Общие отчёты по всем батчам |
| `Reports/tb-platform/snp/` | Готовые SNP-таблицы и `import_snp.sql` для TB Platform |
| `Reports/general/bad_reads_*.txt` | Объединённые списки отбракованных |
| `batch_reports/filter/` | Те же списки отбракованных по каждому батчу |
| `batch_reports/logs/` | Журналы задач и `timings.tsv` с длительностью в секундах |
| `benchmark/` | Только с `--benchmark`: trace/report/timeline по батчам и сводка производительности |

В batch-режиме **не строятся** MultiQC и когортная SNP-матрица. Матрицу
при необходимости строят отдельно (режим 7) по `vcf/`.

### Режим 5 (`run_batch_reports.sh` или `batch_reports.nf`)

`run_batch_reports.sh` пишет таблицы в `<outdir>/general/` и
`<outdir>/tb-platform/`. Вход Nextflow `batch_reports.nf` сохраняет их в
`<outdir>/Reports/`. С `-entry SNP_DB_ONLY` он создаёт только `Reports/tb-platform/snp/`.

### Режим 6 (аннотация VCF)

| Путь | Что это |
|---|---|
| `annotate_vcf/<sample>/<sample>.annotated.ann.vcf` | VCF с SnpEff-аннотацией, sample-колонка переименована по CSV |
| `annotate_vcf/<sample>/snpEff_summary.html` и др. | Отчёты SnpEff |
| `versions.txt` | Версии программ |

### Режим 7 (SNP-матрица)

| Путь | Что это |
|---|---|
| `Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv` | SNP-матрица с аннотацией |
| `Reports/snp_matrix/cohort.*` | Промежуточные когортные VCF |

Как загрузить результаты в базу TB Platform, описано в
[DOCUMENTATION.md](DOCUMENTATION.md#7-загрузка-в-tb-platform).

## Основные параметры

| Параметр | По умолчанию | Назначение |
|---|---|---|
| `--outdir` | `./results2` | Каталог результатов |
| `--min_align_pct` | `90` | Минимальный % картированных ридов |
| `--min_median` | `30` | Минимальная медиана покрытия |
| `--mode` | `copy` | Как публиковать файлы (`copy`, `link`, `symlink`) |
| `--skip_qc` | `false` | Без FastQC |
| `--skip_kraken` | `false` | Без Kraken, даже если задана база |
| `--skip_multiqc` | `false` | Без MultiQC |
| `--skip_final_reports` | `false` | Без `Reports/general` и `Reports/tb-platform` |
| `--skip_snp_matrix` | `false` | Без когортной SNP-матрицы |
| `--skip_snp_db` | `false` | Без SNP-таблиц TB Platform |

Полный список (референс, SnpEff, базы, ресурсы) — в
[DOCUMENTATION.md](DOCUMENTATION.md#9-параметры). Справка: `nextflow run main.nf --help`.

## Перезапуск и частые проблемы

- **Перезапуск после падения** — та же команда с `-resume`: готовые задачи
  возьмутся из кэша. В batch-режиме — `--resume-from N`.
- **`pull access denied for tb-lite/<имя>`** — на машине нет локального
  образа нужной версии. Соберите его: `bash build-docker-images.sh`.
- **Образца нет в отчётах** — проверьте `Reports/general/bad_reads_*.txt`.
  Отбракованные образцы остаются в `FINAL_TABLE.xlsx` с пустыми полями
  после фильтра, но в `Reports/tb-platform/` не попадают.
- **ISMapper/IS6110 пустые** — ISMapper работает только с paired-end ридами.

## Искусственный пример движка

Новый `tb-lite.sh --config examples/demo.yaml --input examples/items.csv --outdir ./demo-results`
выполняет искусственный граф без Nextflow: YAML, общий бюджет CPU/RAM, восстановление,
панель и бенчмарк. Это пример инфраструктуры; научный запуск использует `examples/wgs.yaml`.
Интерфейс самостоятельной сборки `--reports-only` сохранён.
Команды, границы поддержки и результаты проверок: [руководство движка](docs/engine/README.md).
