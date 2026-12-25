# TB-Lite

Пайплайн для анализа *Mycobacterium tuberculosis*: FASTQ или SRA → картирование
на H37Rv → варианты, линия, устойчивость, сполиготип, RD, IS6110 и отчёты.
Все команды ниже используют собственный движок TB-Lite **без Nextflow**.

[Интерактивная карта пайплайна](PIPELINE_MAP.html) — откройте файл в браузере для просмотра связей модулей, сравнения версий Conda и проверки настроек программ.

## Содержание

- [Требования и окружения](#требования-и-окружения)
- [Быстрый старт](#быстрый-старт)
- [Входные данные](#входные-данные)
- [1. FASTQ](#1-fastq)
- [2. SRA](#2-sra)
- [3. Kraken2/Bracken](#3-kraken2bracken)
- [4. Батчи в обычном запуске](#4-батчи-в-обычном-запуске)
- [5. Отчёты и SNP-таблицы из готовых результатов](#5-отчёты-и-snp-таблицы-из-готовых-результатов)
- [6. Только аннотация VCF](#6-только-аннотация-vcf)
- [7. SNP-матрица из готовых VCF](#7-snp-матрица-из-готовых-vcf)
- [Результаты и кэш](#результаты-и-кэш)
- [Ресурсы, продолжение и наблюдение](#ресурсы-продолжение-и-наблюдение)
- [Основные параметры](#основные-параметры)
- [Что ещё требует проверки](#что-ещё-требует-проверки)

## Требования и окружения

Для запуска движка нужны Linux, Bash и Python 3.12+ с пакетами из
[engine/requirements.txt](engine/requirements.txt) — PyYAML и Rich.
`tb-lite.sh` выбирает `python3`; другой интерпретатор задаётся переменной
`TB_LITE_ENGINE_PYTHON`. Java для научных инструментов поставляется в их средах.

| Профиль | Подготовка |
|---|---|
| `--profile conda` | Установленная Conda; движок создаёт нужные окружения из `environments/conda/*/environment.yaml` и использует повторно. Git нужен для подготовки tbdb |
| `--profile docker` | Docker и подготовленные образы. `bash build-docker-images.sh` собирает образы движка для linux/amd64 из фиксированных Conda-пакетов ([версии и проверка](environments/docker/README.md)) |
| `--profile local` | Все необходимые программы уже доступны в PATH |

Указывайте профиль явно: значение по умолчанию — `local`.
Docker автоматически не собирает и не скачивает недостающие образы.
Singularity/Apptainer, SLURM и Kubernetes в новом движке пока не поддерживаются.

Кэш Conda по умолчанию — `~/.cache/tb-lite/conda`. `--conda-cache run` размещает
его в `<outdir>/.tb-lite/conda`, `--conda-cache-dir /path/to/cache` задаёт свой путь.
Очистка батчей не удаляет окружения. `--prepare-environments`, добавленный к
команде выбранного режима, подготавливает только среды, без анализа образцов
и без скачивания чтений SRA. `--check` проверяет уже подготовленные среды.

По умолчанию для local/Conda готовится tbdb `13b6ed45`, как в сравнённом старом
запуске. Для Docker доступна внешняя база через `--profiler-db /path/to/tbdb`;
без неё используется база образа. Commit фактического результата проверяется,
при несовпадении этап завершается ошибкой. Подробности —
[окружения, версии и журналы установки](environments/README.md).

Для SpoTyping 2.1 движок готовит Python 2.7.15 и отдельный набор команд
BLAST 2.17.0. Если в прежнем Conda-запуске появился `SyntaxError` на `+=`,
используйте обновлённый рецепт; вручную указанный старый `conda_prefix`
для SpoTyping нужно убрать или заменить. [Устройство и проверка среды](environments/README.md#spotyping-в-conda).

## Быстрый старт

Из корня репозитория:

```bash
# Создать CSV из папки с *.fastq.gz / *.fq.gz
python3 make_samplesheet.py -i /data/fastq -o samples.csv

# Проверить план: инструменты и окружения не запускаются и не устанавливаются
./tb-lite.sh --workflow wgs --profile conda \
  --input samples.csv --outdir results \
  --max-cpus 12 --max-memory 24GB --max-jobs 4 --dry-run

# Выполнить расчёт
./tb-lite.sh --workflow wgs --profile conda \
  --input samples.csv --outdir results \
  --max-cpus 12 --max-memory 24GB --max-jobs 4
```

Главная сводка — `results/Reports/general/FINAL_TABLE.xlsx`.
Без `--batch-size` вход обрабатывается одним общим графом, без разбиения на батчи.
Бюджет ресурсов в примерах нужно выбирать по доступной машине; отдельная заявка
этапа должна помещаться в него. Обычный WGS требует как минимум 6 CPU и 8 ГиБ
для самых крупных заявок первой попытки; увеличение памяти при повторе также
должно помещаться в бюджет.

## Входные данные

| Режим | Вход |
|---|---|
| WGS FASTQ | `--workflow wgs --input samples.csv`, CSV `sample,fastq_1,fastq_2` |
| WGS SRA | `--workflow wgs --input-mode sra --input sra_ids.txt`, один Run accession на строку |
| Аннотация | `--workflow annotation --input vcf_samples.csv`, CSV `sample,vcf` |
| SNP-матрица | `--workflow matrix --input vcf_samples.csv`, тот же CSV |
| Отчёты / SNP-таблицы | `--workflow reports` / `--workflow snp-db` и `--input-dir /data/results` |

FASTQ должны быть gzip-сжаты. Для single-end оставьте `fastq_2` пустой:

```csv
sample,fastq_1,fastq_2
sampleA,/data/sampleA_1.fastq.gz,/data/sampleA_2.fastq.gz
sampleB,/data/sampleB.fastq.gz,
```

Старые имена колонок `Sample,R1,R2` тоже принимаются. Используйте абсолютные
пути: относительные пути входных файлов считаются от рабочего каталога запуска.
ID уникальны, начинаются с ASCII-буквы или цифры, далее допустимы `._-` и
ASCII-буквы/цифры. В SRA-списке принимаются `SRR`, `ERR`, `DRR` с цифрами;
пустые строки и комментарии `#` пропускаются, повторы удаляются.

```csv
sample,vcf
sampleA,/data/sampleA.vcf
sampleB,/data/sampleB.vcf.gz
```

В каждом VCF должна быть ровно одна sample-колонка. При подготовке её имя
заменяется на ID из CSV; исходные файлы не изменяются.

## 1. FASTQ

```bash
./tb-lite.sh --workflow wgs --profile conda \
  --input samples.csv --outdir results_fastq \
  --max-cpus 12 --max-memory 24GB --max-jobs 4
```

Полный анализ: проверка ридов → fastp/repair → QC → картирование → метрики и
фильтр → варианты и генотипирование → финальные отчёты.
Когортная SNP-матрица включается дополнительно флагом `--snp-matrix`.

## 2. SRA

```bash
./tb-lite.sh --workflow wgs --profile conda \
  --input-mode sra --input sra_ids.txt --outdir results_sra \
  --max-cpus 12 --max-memory 24GB --max-jobs 4
```

Движок сам выполняет prefetch, определение layout и fasterq-dump, затем тот же
WGS-анализ. Неподдерживаемый layout и несовпадение длины рида/качества отражаются
в `Reports/general/unsupported_sra_layout.txt`. Сетевые и другие технические
ошибки имеют максимум две попытки, затем останавливают запуск.

SRA и BAM по умолчанию не публикуются. Для сохранения добавьте
`--publish-intermediates sra`, `--publish-intermediates bam` или
`--publish-intermediates sra bam`.

## 3. Kraken2/Bracken

Kraken включается при указании базы. Базы должны быть подготовлены заранее;
поддерживаются одна или две. Можно использовать и FASTQ, и SRA-вход.

```bash
./tb-lite.sh --workflow wgs --profile conda \
  --input samples.csv --outdir results_kraken \
  --kraken2-db /db/kraken_standard --kraken2-db-label ALL \
  --kraken2-db-2 /db/kraken_myco --kraken2-db-label-2 ONLY_MYCOBACTERIUM \
  --max-cpus 12 --max-memory 24GB --max-jobs 4
```

Без метки используется имя каталога базы; метки должны различаться.
Для большой базы увеличьте бюджет и заявку Kraken в `pipeline.resources`
пользовательского YAML. База не скачивается автоматически.

## 4. Батчи в обычном запуске

Отдельного batch-режима или скрипта не требуется. **Без размера батча — обычный
запуск. `--batch-size N`, где N > 0, включает последовательные батчи по N образцов.**
То же можно задать как `pipeline.batch_size` в YAML; `--batch-size 0` отключает
разбиение, в том числе заданное YAML. При `--resume` сохраняется настройка
предыдущего запуска.

```bash
./tb-lite.sh --workflow wgs --profile conda \
  --input-mode sra --input sra_ids.txt --outdir results_sra_batches \
  --batch-size 100 --max-cpus 12 --max-memory 24GB --max-jobs 4
```

После успешного завершения всех этапов батча движок проверяет публикации,
сохраняет контрольную точку и удаляет его промежуточные данные перед следующим
батчем. Неуспешный батч сохраняется для продолжения. `--keep-temp` отключает
эту очистку. Публикуемые результаты и окружения остаются.

По умолчанию (`--batch-verify auto`) движок запоминает SHA-256 файлов при
публикации или восстановлении задач. При закрытии батча он сверяет состав
каталогов и атрибуты файлов (устройство, inode, размер, mtime и ctime).
При изменении атрибутов движок повторно читает содержимое. Расхождение с
сохранённой суммой останавливает очистку. Для проверки содержимого каждого файла
при закрытии батча укажите `--batch-verify full`. Этот режим подходит в том
числе для выявления порчи, при которой файловая система возвращает прежние атрибуты.

Текущая операция видна в панели запуска и в `--status --watch`: проверка
результатов, запись контрольной точки, проверка каталогов или очистка.
При чтении SHA-256 отображаются объём и средняя скорость, при очистке —
число обработанных каталогов и текущая задача. При восстановлении движок
проверяет файлы задач по сохранённым атрибутам и контрольным суммам.
В конце всего запуска выполняется полная проверка сохраняемых результатов.

Общие отчёты, MultiQC и SNP-таблицы собираются после научных этапов всей когорты.
Матрица с `--snp-matrix` также учитывает все батчи. Журналы находятся в общем
`<outdir>/logs/`, план — в `<outdir>/.tb-lite/batches.json`.

```bash
./tb-lite.sh --outdir results_sra_batches --resume
# Продолжить со второго батча после проверки предыдущих:
./tb-lite.sh --outdir results_sra_batches --resume --resume-from 2
```

Размер и состав сохранённого batch-плана менять нельзя; для другого разбиения
нужен новый outdir. Подробности — [батчи и восстановление](docs/engine/scientific.md#последовательные-батчи-без-nextflow).

## 5. Отчёты и SNP-таблицы из готовых результатов

В основном WGS отчёты собираются автоматически. Для отдельной пересборки из
опубликованных данных используйте новый outdir; старые результаты сохранятся:

```bash
./tb-lite.sh --workflow reports --profile conda \
  --input-dir /data/results_existing --outdir results_reports \
  --max-cpus 12 --max-memory 24GB --max-jobs 3

# Только SNP-таблицы TB Platform: из готовых шардов или аннотированных VCF
./tb-lite.sh --workflow snp-db --profile conda \
  --input-dir /data/results_existing --outdir results_snp_db \
  --max-cpus 12 --max-memory 24GB --max-jobs 3
```

Результаты появятся внутри `<outdir>/Reports/`, SNP-таблицы — в
`Reports/tb-platform/snp/`. Для полного режима reports нужны опубликованные
метрики и результаты генотипирования; одной папки сырых VCF недостаточно.
У нового запуска используются прямые списки публикаций; для внешнего старого
каталога без манифеста выполняется поиск файлов. Standalone reports не создаёт
MultiQC и SNP-матрицу из исходных чтений.

Дополнительный совместимый сборщик `run_batch_reports.sh` / `--reports-only`
тоже работает на Python без Nextflow. У него отдельные настройки и семантика
outdir: `<outdir>/{general,tb-platform}`. Для нового общего движка используйте
показанный выше `--workflow reports`.

### Как читать MultiQC

Откройте `multiqc/TB-Lite-QC_multiqc_report.html`. Вверху образцы упорядочены
по доле картирования. Эта доля отвечает на вопрос, какая часть записей BAM
имеет выравнивание на референс. Рядом приведены медианная глубина и доля
позиций генома, покрытых хотя бы 30 раз. Цветная полоса показывает четыре
интервала глубины, а ссылка **Picard** ведёт к подробному распределению.
Ссылка **Flagstat** открывает счётчики выровненных, дублирующихся и парных записей.

В обзоре показано до 12 образцов с метриками Picard WGS или flagstat. Полная
таблица находится в General Statistics. Для парных образцов FastQC показывает
R1 и R2 отдельно, для одиночных — SE. Эти данные записаны в `multiqc_fastqc.txt`
в каталоге данных отчёта. HTML работает с диска без подключения к сети.

Чтобы построить только MultiQC по существующему запуску:

```bash
./tb-lite.sh --workflow reports --profile conda \
  --input-dir /data/results_existing --outdir results_qc \
  --skip-final-reports --skip-snp-db --max-cpus 4 --max-memory 8GB
```

## 6. Только аннотация VCF

```bash
./tb-lite.sh --workflow annotation --profile conda \
  --input vcf_samples.csv --outdir results_vcf_annotation \
  --max-cpus 6 --max-memory 8GB --max-jobs 2
```

Выполняются подготовка и переименование sample-колонки, необходимое для выбранной
базы переименование хромосомы и SnpEff-аннотация. Результат:
`annotate_vcf/<sample>/<sample>.annotated.ann.vcf`, а также отчёты SnpEff.
Картирование, WGS-фильтр и генотипирование не запускаются.

## 7. SNP-матрица из готовых VCF

Предварительно аннотировать VCF не требуется:

```bash
./tb-lite.sh --workflow matrix --profile conda \
  --input vcf_samples.csv --outdir results_snp_matrix \
  --max-cpus 12 --max-memory 16GB --max-jobs 3
```

Главный файл — `Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv`; рядом сохраняются
когортные VCF, индексы и аннотации. Образцы с 5000 и более VCF-записями
исключаются из матрицы. Если остаётся меньше двух образцов, этап матрицы
штатно пропускается. Пустая ячейка означает REF или отсутствие данных.

CSV можно подготовить помощником:

```bash
python3 make_snp_matrix_csv.py -i /data/vcf -o vcf_samples.csv \
  --sample-source header --jobs 16
```

## Результаты и кэш

| Путь относительно outdir | Содержимое |
|---|---|
| `Reports/general/FINAL_TABLE.xlsx` | Общая сводка, включая отбракованные образцы |
| `Reports/general/drug_resist.xlsx` | Устойчивость TB-Profiler |
| `Reports/general/bad_reads_*.txt`, `unsupported_sra_layout.txt` | Причины штатного исключения |
| `Reports/tb-platform/` | Таблицы прошедших фильтр образцов, включая `is6110/` и `snp/` |
| `Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv` | Матрица: отдельный matrix или WGS с `--snp-matrix` |
| `multiqc/TB-Lite-QC_multiqc_report.html` | Общий QC-отчёт WGS, если включён MultiQC |
| `vcf/`, `annotate_vcf/`, `stats/`, `fastp/`, `fastqc/` | Варианты, аннотации и метрики |
| `tb-mix/`, `lineage/`, `spotyping/`, `rd/`, `tb-profiler/` | Результаты генотипирования |
| `is6110/<sample>/<files>` | IS6110 без вложенности paired/повторного sample |
| `sra/<sample>/`, `bam/<sample>/` | Только с выбранными `--publish-intermediates`; BAM ISMapper остаются в is6110 |
| `versions.txt`, `configuration.yaml`, `summary.txt`, `logs/` | Версии, настройки, итог и журналы |
| `benchmark/<run>/benchmark.html` | Только с `--benchmark` |

`.tb-lite/` хранит состояние, манифесты и кэш промежуточных данных;
`.tb-lite-work/` — рабочие каталоги задач. Без батчей промежуточный кэш остаётся
для resume; собственные рабочие каталоги после успеха очищаются, если не задан
`--keep-temp`. С батчами промежуточные данные завершённых батчей очищаются по
контрольным точкам. Результаты и кэш Conda автоматически не удаляются.
Целевой VCF профайлера публикуется в
`tb-profiler/drug-resist/<sample>/vcf/<sample>.targets.vcf.gz`. [Происхождение файла в TB-Profiler 6 и 7](docs/engine/scientific.md#выход-tb-profiler-для-каждого-прошедшего-образца).

Полный контракт — [inventory.md](docs/engine/inventory.md).

## Ресурсы, продолжение и наблюдение

`--max-cpus`, `--max-memory`, `--max-jobs` задают общий бюджет научных задач
и отчётов. Для local/Conda это резервирование, для Docker задаются также лимиты
контейнера. Невозможная заявка отклоняется до запуска.

При первой проверке движок читает исходные FASTQ и сохраняет их SHA-256 в
`<outdir>/.tb-lite/state.sqlite`. При `--resume` он сверяет путь, устройство,
inode, размер, mtime и ctime каждого FASTQ с сохранённой записью. Повторно
читаются только новые файлы, файлы с изменёнными атрибутами и файлы без
пригодной записи. Старому каталогу результатов потребуется один проход для
заполнения кэша. Завершённые проверки сохраняются по мере чтения, в том числе
при штатном прерывании. Итоговые счётчики видны в `logs/pipeline.log` по
строке `fastq_checksums verified`.

Чтобы проверить содержимое всех FASTQ, в том числе при возможной порче с
неизменившимися атрибутами, добавьте `--rehash-fastq` к команде продолжения.
Флаг действует один раз. Для VCF, референсов и остальных внешних входов движок
по-прежнему проверяет содержимое. По умолчанию он читает до 8 входов параллельно
в пределах `--max-cpus`. Например, `--max-cpus 100 --hash-workers 50` разрешает
до 50 одновременных чтений. Наблюдатель `--status --watch` показывает фактически
прочитанные GiB и число FASTQ, взятых из кэша.

Для промежуточных и опубликованных файлов научных задач (включая
`*_repaired.fastq.gz` и BAM) движок при публикации сохраняет путь, SHA-256,
устройство, inode, размер, mtime и ctime. При `--resume` проверяются подпись
задачи, состав выходов и атрибуты файлов. Старые выходы без отметок и выходы
с изменившимися атрибутами перечитываются по содержимому. Один раз прочитанный
и подтверждённый старый выход получает отметку для последующих запусков.
При повреждении результата движок заново планирует задачу или затронутый батч.
Для полного чтения выходов при восстановлении добавьте `--rehash-results`.
Эта проверка выявляет и порчу содержимого с неизменившимися атрибутами.
Строка `resume_results verified` в `logs/pipeline.log` содержит число файлов,
принятых по атрибутам и прочитанных для проверки SHA-256.

```bash
./tb-lite.sh --outdir results --resume
./tb-lite.sh --status --watch --outdir results --progress detailed
./tb-lite.sh --outdir results --resume --benchmark --benchmark-interval 5
```

`--resume` читает сохранённые настройки и проверяет входы, код, среды и артефакты.
Изменение значимых условий может потребовать пересчёта; старый Nextflow work
не является кэшем этого движка. Повтор без resume в занятый outdir отклоняется.
Для каждого научного этапа — две попытки, после второй технической ошибки остановка.

В панели: D — детали, E — ошибки, B — бенчмарк, N/P — страницы.
Q скрывает/возвращает панель без остановки расчёта; в `--watch` завершает наблюдение.
S переключает панель и историю терминала для прокрутки.
`--progress compact` даёт компактный вид, `--no-color` отключает цвет,
`--no-progress` скрывает панель; status/watch остаётся доступен.
Бенчмарк включается явно при каждом запуске, включая resume.

## Основные параметры

| Параметр | По умолчанию | Назначение |
|---|---|---|
| `--outdir` | Обязателен для расчёта | Каталог результатов и состояния |
| `--batch-size N` | Без разбиения | Последовательные WGS/SRA-батчи при N > 0 |
| `--snp-matrix` | Выключен | Дополнительная матрица WGS |
| `--publish-intermediates sra bam` | Ничего | Сохранить выбранные SRA/BAM |
| `--min-align-pct` | 90 | Минимальный процент картированных ридов |
| `--min-median` | 30 | Минимальная медиана покрытия |
| `--skip-qc`, `--skip-kraken`, `--skip-multiqc` | Выключены | Отключить выбранную ветку |
| `--skip-final-reports`, `--skip-snp-db` | Выключены | Отключить таблицы или SNP DB |
| `--batch-verify auto\|full` | `auto` | Способ проверки файлов при закрытии батча |
| `--keep-temp` | Выключен | Сохранить временные данные |
| `--dry-run`, `--print-config`, `--check` | — | План, итоговые настройки, проверка готовых сред |

### Как поменять версии в Conda

Откройте [карту пайплайна](PIPELINE_MAP.html#conda-versions), выберите вкладку
**Выбор версий Conda** и скачайте YAML. Его также можно создать и редактировать
из терминала:

```bash
./tb-lite.sh versions
./tb-lite.sh versions --set fastp=1.4.0 picard=3.5.0
./tb-lite.sh --workflow wgs --profile conda --conda-versions conda-versions.local.yaml \
  --sra-ids sra_ids.txt --outdir results_versions --max-cpus 12 --max-memory 24GB
```

Команда `./tb-lite.sh versions --reset` возвращает все штатные версии в локальном
профиле, включая TBDB. Для одной программы используйте, например,
`./tb-lite.sh versions --set fastp=default`. В браузере та же операция доступна
кнопкой **Вернуть штатные версии**. Для скачанного файла укажите его путь после
`--conda-versions`. [Готовые профили](examples/conda-versions/) · [Штатный набор](examples/conda-versions/default.yaml).

Аргументы программ и ручные пины по-прежнему задаёт `--tools-config tools.yaml`.
[Правила выбора версий и параметров](docs/engine/tool-settings.md).

Настройки YAML и ресурсы отдельных программ — в [руководстве движка](docs/engine/README.md).
Справка текущего CLI: `./tb-lite.sh --help`.

## Что ещё требует проверки

Режимы WGS/SRA, annotation, matrix, reports и snp-db реализованы на новом движке.
На парном образце DRR473731 полный WGS прошёл в Docker и Conda. Для других
условий ещё нужны расширенное сравнение результатов, проверка NFS и испытание
на 10 тысячах образцов.

[Текущая готовность и результаты тестов](docs/engine/validation.md) ·
[Техническая документация](DOCUMENTATION.md).
