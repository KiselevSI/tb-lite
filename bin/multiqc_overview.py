#!/usr/bin/env python3
"""Build a compact MultiQC report header from the published per-sample QC metrics."""
import json
import math
import sys
from html import escape
from pathlib import Path

from build_metrics_table import parse_flagstat, parse_picard

LIMIT = 12


def number(raw, maximum=None):
    try:
        value = float(raw)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) and value >= 0 and (maximum is None or value <= maximum) else None


def fmt(value, unit=''):
    if value is None:
        return '—'
    text = f'{value:.2f}'
    if unit != '%':
        text = text.rstrip('0').rstrip('.')
    return text.replace('.', ',') + unit


def card(title, value, note):
    return f'<div class="tb-card"><span>{title}</span><strong>{value}</strong><small>{note}</small></div>'


def comparison_band(row):
    # Picard stores cumulative fractions; display disjoint coverage intervals.
    pct = [number(row.get(f'PCT_{depth}X'), 1) for depth in (1, 10, 30)]
    if None in pct or not 1 >= pct[0] >= pct[1] >= pct[2] >= 0:
        return '—'
    ends = [1, *pct, 0]
    segments = []
    descriptions = []
    for i, label in enumerate(('0×', '1–9×', '10–29×', '≥30×')):
        width = (ends[i] - ends[i + 1]) * 100
        descriptions.append(f'{label} · {fmt(width, "%")}')
        segments.append(f'<i class="tb-bin-{i}" style="width:{width:.6f}%" title="{label} · {fmt(width, "%")}"></i>')
    return (f'<span class="tb-band" role="img" aria-label="{", ".join(descriptions)}">'
            + ''.join(segments) + '</span>')


def overview(sources):
    rows = {}
    for group, parser in (('wgs', parse_picard), ('flagstat', parse_flagstat)):
        for path in sources[group]:
            record = parser(Path(path))
            if record:
                rows.setdefault(record['ID'], {}).update(record)
    if not rows:
        return ''
    mapped = {s: number(row.get('reads_mapped_percent'), 100) for s, row in rows.items()}
    ranked = sorted(rows, key=lambda s: (mapped[s] is None, mapped[s] or 0, s))
    coverages = [value for row in rows.values() if (value := number(row.get('MEDIAN_COVERAGE'))) is not None]
    low = ranked[0]
    coverage_range = '—'
    if coverages:
        coverage_range = fmt(min(coverages), '×')
        if max(coverages) != min(coverages):
            coverage_range = fmt(min(coverages)) + '–' + fmt(max(coverages), '×')
    cards = [
        card('Образцы в обзоре', str(len(rows)), 'По файлам Picard WGS или flagstat'),
        card('Минимум картирования', fmt(mapped[low], '%'), escape(low) if mapped[low] is not None else 'Нет данных flagstat'),
        card('Медианное покрытие', coverage_range, 'Диапазон по образцам'),
    ]
    table = []
    for sample in ranked[:LIMIT]:
        row = rows[sample]
        breadth = number(row.get('PCT_30X'), 1)
        table.append('<tr><th scope="row">' + escape(sample) + '</th>'
                     f'<td data-label="Картировано">{fmt(mapped[sample], "%")}</td>'
                     f'<td data-label="Медиана">{fmt(number(row.get("MEDIAN_COVERAGE")), "×")}</td>'
                     f'<td data-label="Геном ≥30×">{fmt(None if breadth is None else breadth * 100, "%")}</td>'
                     f'<td>{comparison_band(row)}</td></tr>')
    legend = ''.join(f'<span><i class="tb-bin-{i}"></i>{label}</span>' for i, label in enumerate(('0×', '1–9×', '10–29×', '≥30×')))
    note = (f'Первые {LIMIT} из {len(rows)} по возрастанию доли картирования. '
            '<a href="#general_stats">Все образцы ↓</a>' if len(rows) > LIMIT else 'По возрастанию доли картирования.')
    links = []
    if coverages:
        links.append('<a href="#picard-wgsmetrics-cov"><b>Picard →</b>Как распределена глубина покрытия генома</a>')
    if mapped[low] is not None:
        links.append('<a href="#samtools-flagstat"><b>Flagstat →</b>Сколько записей выровнено, помечено дубликатами и образует пары</a>')
    return ('<div class="tb-overview"><div class="tb-hero"><h2>Покрытие и картирование</h2>'
             '<p>Сравнение образцов по выравниванию на референс и глубине секвенирования.</p>'
             '<div class="tb-cards">' + ''.join(cards) + '</div></div>'
             '<div class="tb-comparison"><h3>Сравнение образцов</h3><p>' + note + '</p>'
             '<div class="tb-scroll"><table><thead><tr><th>Образец</th><th>Картировано</th>'
             '<th>Медиана</th><th>Геном ≥30×</th><th>Распределение покрытия</th></tr></thead><tbody>'
             + ''.join(table) + '</tbody></table></div><div class="tb-legend">' + legend + '</div>'
             '<details><summary>Как читать эти показатели</summary>'
             '<p><b>Картировано</b> — процент записей BAM с выравниванием среди записей, прошедших QC по флагу SAM. '
             'Источник — строка mapped в samtools flagstat.</p>'
             '<p><b>Медиана</b> — как минимум половина учитываемых позиций имеет глубину не ниже этого значения. '
             '<b>Геном ≥30×</b> — доля учитываемых позиций, покрытых не менее 30 раз по правилам Picard WGS. '
             'Полоса показывает, как эти позиции распределены по четырём интервалам. Прочерк означает отсутствие данных.</p>'
             '</details><div class="tb-guides">' + ''.join(links) + '</div></div></div>')


def main():
    source_file, output = map(Path, sys.argv[1:])
    comment = overview(json.loads(source_file.read_text(encoding='utf-8')))
    output.write_text(json.dumps({'report_comment': comment}, ensure_ascii=False), encoding='utf-8')


if __name__ == '__main__':
    main()
