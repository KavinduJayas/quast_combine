#!/usr/bin/env python3
# Copyright (c) 2026 Kavindu Jayasooriya
# GNU General Public License, Version 2 (see LICENSE).
# HTML_COLORS is from QUAST (https://github.com/ablab/quast), GPLv2,
# Copyright (c) 2011-2024 Saint Petersburg Academic University,
# Saint Petersburg State University, HIPS/HZI.
"""Combine independent QUAST runs into a single report, as if they had been
run together in one quast.py invocation.

QUAST evaluates each assembly independently and its joint report is just a
column-wise concatenation, so merging the per-run JSON blobs embedded in
report.html reproduces a genuine joint report rather than an approximation.

Usage:
    quast_combine.py -o combined RUN [RUN ...]

RUN may be a report.html, a results_YYYY_..._ dir, a quast_results dir, or the
run directory containing quast_results/.

A RUN holding several assemblies contributes one column each.  Append
'::SELECTION' to keep only some of them -- names, 1-based indices and i-j
ranges, comma separated (e.g. path/report.html::1,3-4).  Without a selection
such a run is asked about interactively; --all keeps every column instead, and
--list just prints what each input holds.
"""

import argparse
import colorsys
import json
import os
import re
import sys
from datetime import datetime
from glob import glob
from os.path import abspath, basename, dirname, isdir, isfile, join

JSON_DIV = re.compile(r"(<div id=['\"](?P<key>[a-z\-]+-json)['\"]>\s*)(?P<body>.*?)(\s*</div>)", re.S)

# The per-run `var colors = [...]` QUAST writes just above broken_scaffolds_labels.
# Anchoring on that neighbour avoids the commented-out and local `colors` vars.
COLORS_DECL = re.compile(
    r"(var\s+colors\s*=\s*)\[[^\]]*\](\s*;\s*\n\s*var\s+broken_scaffolds_labels\s*=)")

# QUAST's own html_saver.html_colors, in the same order.
HTML_COLORS = [
    '#FF0000',  # red
    '#0000FF',  # blue
    '#008000',  # green
    '#A22DCC',  # fuchsia
    '#FFA500',  # orange
    '#800000',  # maroon
    '#00CCCC',  # aqua
    '#B2DF8A',  # light green
    '#333300',  # dark green
    '#CCCC00',  # olive
    '#000080',  # navy
    '#008080',  # teal
    '#00FF00',  # lime
]

# Blobs whose fields are parallel per-assembly lists.
SERIES_KEYS = (
    ('contigs-lengths-json', ('filenames', 'lists_of_lengths')),
    ('assemblies-lengths-json', ('filenames', 'assemblies_lengths')),
    ('coord-nx-json', ('filenames', 'coord_x', 'coord_y')),
    ('coord-ngx-json', ('filenames', 'coord_x', 'coord_y')),
    ('coord-nax-json', ('filenames', 'coord_x', 'coord_y')),
    ('coord-ngax-json', ('filenames', 'coord_x', 'coord_y')),
    ('coord-misassemblies-json', ('filenames', 'coord_x', 'coord_y')),
)

MISSING = '-'


def die(msg):
    sys.exit('quast_combine: error: ' + msg)


def warn(msg):
    print('quast_combine: warning: ' + msg, file=sys.stderr)


def resolve_report(path):
    p = abspath(path)
    if isfile(p):
        return p
    if not isdir(p):
        die('no such file or directory: ' + path)
    for cand in (p, join(p, 'latest'), join(p, 'quast_results', 'latest'), join(p, 'quast_results')):
        if isfile(join(cand, 'report.html')):
            return join(cand, 'report.html')
    for pattern in (join(p, 'results_*'), join(p, 'quast_results', 'results_*')):
        hits = sorted(d for d in glob(pattern) if isfile(join(d, 'report.html')))
        if hits:
            return join(hits[-1], 'report.html')
    die('no report.html found under ' + path)


def _skip_wrappers(d):
    while d and d != '/' and (basename(d) in ('quast_results', 'latest')
                              or basename(d).startswith('results_')):
        d = dirname(d)
    return d


def derive_label(html_fpath):
    """Walk up past results_*/latest/quast_results to the run directory."""
    d = _skip_wrappers(dirname(html_fpath))
    if not d or d == '/':
        return 'assembly', ''
    return basename(d), basename(_skip_wrappers(dirname(d)))


def unique_labels(pairs):
    """pairs: list of (label, parent). Prefix the parent where labels collide."""
    counts = {}
    for label, _ in pairs:
        counts[label] = counts.get(label, 0) + 1
    out, seen = [], {}
    for label, parent in pairs:
        name = '%s/%s' % (parent, label) if counts[label] > 1 and parent else label
        seen[name] = seen.get(name, 0) + 1
        if seen[name] > 1:
            name = '%s_%d' % (name, seen[name])
        out.append(name)
    return out


def read_json_divs(html_fpath):
    with open(html_fpath, encoding='utf-8', errors='replace') as f:
        html = f.read()
    blobs = {}
    for m in JSON_DIV.finditer(html):
        body = m.group('body').strip()
        if not body or body.startswith('{{'):
            continue
        try:
            blobs[m.group('key')] = json.loads(body)
        except ValueError:
            continue
    if 'total-report-json' not in blobs:
        die('no total-report-json in ' + html_fpath)
    return html, blobs


def read_tsv(results_dir):
    """Return OrderedDict metric -> list of values from a run's report.tsv."""
    fpath = join(results_dir, 'report.tsv')
    if not isfile(fpath):
        return None
    rows = {}
    order = []
    with open(fpath, encoding='utf-8', errors='replace') as f:
        for line in f:
            cells = line.rstrip('\n').split('\t')
            if len(cells) < 2:
                continue
            rows[cells[0]] = cells[1:]
            order.append(cells[0])
    return order, rows


def tsv_from_total_report(total_report):
    """Fallback when report.tsv is unavailable: flatten the grouped HTML table."""
    order, rows = [], {}
    for _section, metrics in total_report['report']:
        for metric in metrics:
            name = metric['metricName']
            rows[name] = [MISSING if v is None else str(v) for v in metric['values']]
            order.append(name)
    return order, rows


def split_selector(arg):
    """RUN or RUN::SELECTION -> (path, selection or None)."""
    path, sep, sel = arg.rpartition('::')
    return (path, sel.strip()) if sep else (arg, None)


def parse_selection(sel, names):
    """Names, 1-based indices and i-j ranges -> column indices, in given order."""
    picked = []
    for tok in sel.split(','):
        tok = tok.strip()
        if not tok:
            continue
        if tok in names:                      # a name shadows a numeric reading
            picked.append(names.index(tok))
        elif tok in ('*', 'all'):
            picked.extend(range(len(names)))
        elif re.match(r'^\d+$', tok):
            picked.append(int(tok) - 1)
        elif re.match(r'^\d+\s*-\s*\d+$', tok):
            lo, hi = (int(x) for x in tok.split('-'))
            picked.extend(range(lo - 1, hi))
        else:
            raise ValueError('no assembly %r; choose from %s' % (tok, ', '.join(names)))
    out_of_range = [i + 1 for i in picked if not 0 <= i < len(names)]
    if out_of_range:
        raise ValueError('outside 1-%d: %s'
                         % (len(names), ', '.join(str(i) for i in out_of_range)))
    out = []
    for i in picked:
        if i not in out:
            out.append(i)
    if not out:
        raise ValueError('empty selection')
    return out


def prompt_selection(names, source):
    print('\n%s holds %d assemblies:' % (source, len(names)))
    for i, name in enumerate(names, 1):
        print('  %2d) %s' % (i, name))
    while True:
        try:
            reply = input('  keep which? (e.g. 1,3-4) [all]: ').strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return list(range(len(names)))
        if not reply:
            return list(range(len(names)))
        try:
            return parse_selection(reply, names)
        except ValueError as e:
            print('  ' + str(e))


def _take(seq, idx):
    return [seq[i] for i in idx if i < len(seq)]


def subset_blobs(blobs, idx):
    """Return blobs as if the run had been given only the selected assemblies."""
    out = json.loads(json.dumps(blobs))
    total = out['total-report-json']
    total['assembliesNames'] = _take(total['assembliesNames'], idx)
    total['order'] = list(range(len(idx)))
    for _section, metrics in total['report']:
        for metric in metrics:
            metric['values'] = _take(metric['values'], idx)

    for key, fields in SERIES_KEYS:
        blob = out.get(key)
        if not blob:
            continue
        for field in fields:
            if field in blob:
                blob[field] = _take(blob[field], idx)

    gc = out.get('gc-json')
    if gc:
        n = len(gc['filenames'])
        ref_idx = gc.get('reference_index')
        dists = gc.get('list_of_GC_distributions') or []
        ref_dist = dists[ref_idx] if ref_idx is not None and ref_idx < len(dists) else None
        if ref_dist is not None:
            dists = [d for i, d in enumerate(dists) if i != ref_idx]
        gc['filenames'] = _take(gc['filenames'], idx)
        gc['list_of_GC_distributions'] = _take(dists[:n], idx)
        gc['list_of_GC_contigs_distributions'] = _take(
            (gc.get('list_of_GC_contigs_distributions') or [])[:n], idx)
        if ref_dist is not None:
            gc['reference_index'] = len(gc['list_of_GC_distributions'])
            gc['list_of_GC_distributions'].append(ref_dist)
        else:
            gc.pop('reference_index', None)
    return out


def merge_total_report(reports, labels):
    base = json.loads(json.dumps(reports[0]))
    base['date'] = datetime.now().strftime('%d %B %Y, %A, %H:%M:%S')
    base['assembliesNames'] = labels
    base['order'] = list(range(len(labels)))

    sections = []
    seen_sections = {}
    for report in reports:
        for section, metrics in report['report']:
            if section not in seen_sections:
                seen_sections[section] = {'order': [], 'metrics': {}}
                sections.append(section)
            slot = seen_sections[section]
            for metric in metrics:
                name = metric['metricName']
                if name not in slot['metrics']:
                    slot['metrics'][name] = dict(metric, values=[])
                    slot['order'].append(name)

    for report in reports:
        n_here = len(report['assembliesNames'])
        present = {}
        for section, metrics in report['report']:
            for metric in metrics:
                present[(section, metric['metricName'])] = metric['values']
        for section in sections:
            slot = seen_sections[section]
            for name in slot['order']:
                values = present.get((section, name), [None] * n_here)  # null: the HTML renders it as "-" and chokes on the string
                slot['metrics'][name]['values'].extend(values)

    base['report'] = [[s, [seen_sections[s]['metrics'][n] for n in seen_sections[s]['order']]]
                      for s in sections]
    return base


def merge_series(blobs_list, key, fields):
    """Concatenate the parallel per-assembly lists of a coord/lengths blob."""
    present = [b[key] for b in blobs_list if key in b]
    if not present:
        return None
    out = json.loads(json.dumps(present[0]))
    for field in fields:
        out[field] = []
        for blob in present:
            out[field].extend(blob.get(field, []))
    return out


def merge_gc(blobs_list, labels):
    present = [b['gc-json'] for b in blobs_list if 'gc-json' in b]
    if not present:
        return None
    out = json.loads(json.dumps(present[0]))
    dists, contig_dists, names = [], [], []
    reference_dist = None
    for blob in present:
        n = len(blob['filenames'])
        ref_idx = blob.get('reference_index')
        all_dists = blob.get('list_of_GC_distributions') or []
        if ref_idx is not None and ref_idx < len(all_dists):
            if reference_dist is None:
                reference_dist = all_dists[ref_idx]
            all_dists = [d for i, d in enumerate(all_dists) if i != ref_idx]
        dists.extend(all_dists[:n])
        contig_dists.extend((blob.get('list_of_GC_contigs_distributions') or [])[:n])
        names.extend(blob['filenames'])
    out['filenames'] = labels[:len(names)]
    out['list_of_GC_distributions'] = dists
    out['list_of_GC_contigs_distributions'] = contig_dists
    if reference_dist is not None:
        out['reference_index'] = len(dists)
        out['list_of_GC_distributions'] = dists + [reference_dist]
    else:
        out.pop('reference_index', None)
    out['lists_of_gc_info'] = None
    return out


def check_consistent(blobs_list, force):
    def complain(what):
        msg = 'runs disagree on %s; columns are not comparable' % what
        if force:
            warn(msg)
        else:
            die(msg + ' (use --force to combine anyway)')

    refs = {b['total-report-json'].get('referenceName') for b in blobs_list}
    if len(refs) > 1:
        complain('reference (%s)' % ', '.join(sorted(str(r) for r in refs)))
    mins = {b['total-report-json'].get('minContig') for b in blobs_list}
    if len(mins) > 1:
        complain('--min-contig (%s)' % ', '.join(sorted(str(m) for m in mins)))
    reflens = {json.dumps(b['reference-length-json']) for b in blobs_list if 'reference-length-json' in b}
    if len(reflens) > 1:
        complain('reference length')


def write_txt(fpath, rows, min_contig):
    widths = [max(len(c) for c in col) for col in zip(*rows)]
    with open(fpath, 'w') as f:
        if min_contig:
            f.write('All statistics are based on contigs of size >= %d bp, unless otherwise noted '
                    '(e.g., "# contigs (>= 0 bp)" and "Total length (>= 0 bp)" include all contigs).\n\n'
                    % min_contig)
        for row in rows:
            f.write('  '.join('%-*s' % (w, c) for w, c in zip(widths, row)) + '\n')


def write_tsv(fpath, rows):
    with open(fpath, 'w') as f:
        for row in rows:
            f.write('\t'.join(row) + '\n')


def assign_colors(n):
    """One distinct plot colour per column: QUAST's palette, then generated hues."""
    out = list(HTML_COLORS[:n])
    extra = n - len(out)
    for i in range(extra):
        # golden-angle hue walk, alternating value, so added colours stay apart
        hue = (i * 0.618033988749895) % 1.0
        r, g, b = colorsys.hsv_to_rgb(hue, 0.55 if i % 2 else 0.85, 0.95 if i % 2 else 0.65)
        out.append('#%02X%02X%02X' % (int(r * 255), int(g * 255), int(b * 255)))
    return out


def apply_colors(html, n):
    colors = assign_colors(n)
    html, count = COLORS_DECL.subn(
        lambda m: m.group(1) + json.dumps(colors) + m.group(2), html, count=1)
    if not count:
        warn('could not find the colors declaration in the template; '
             'plots may reuse a single colour')
    return html


def render_html(skeleton, merged, n_columns):
    def sub(m):
        key = m.group('key')
        if key not in merged:
            return m.group(0)
        return m.group(1) + json.dumps(merged[key], separators=(',', ':')) + m.group(4)
    return apply_colors(JSON_DIV.sub(sub, skeleton), n_columns)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inputs', nargs='+', metavar='RUN[::SEL]',
                    help='report.html, results_* dir, quast_results dir, or run dir; '
                         'SEL keeps only some of a multi-assembly run (names, '
                         '1-based indices, i-j ranges, comma separated)')
    ap.add_argument('-o', '--output', default='combined_quast_results',
                    help='output directory (default: %(default)s)')
    ap.add_argument('-l', '--labels', help='comma-separated column labels, one per input')
    ap.add_argument('-f', '--force', action='store_true',
                    help='combine even if runs used a different reference or --min-contig')
    ap.add_argument('-a', '--all', action='store_true',
                    help='keep every assembly of a multi-assembly run without asking')
    ap.add_argument('--list', action='store_true', dest='list_only',
                    help='list the assemblies each input holds, then exit')
    args = ap.parse_args()

    paths = [split_selector(a)[0] for a in args.inputs]
    selectors = [split_selector(a)[1] for a in args.inputs]
    htmls = [resolve_report(p) for p in paths]
    if args.labels:
        labels = [l.strip() for l in args.labels.split(',')]
        if len(labels) != len(htmls):
            die('got %d labels for %d inputs' % (len(labels), len(htmls)))
    else:
        labels = unique_labels([derive_label(h) for h in htmls])

    skeleton, first_blobs = read_json_divs(htmls[0])
    blobs_list = [first_blobs] + [read_json_divs(h)[1] for h in htmls[1:]]

    if args.list_only:
        for html, blobs in zip(htmls, blobs_list):
            print(html)
            for i, name in enumerate(blobs['total-report-json']['assembliesNames'], 1):
                print('  %2d) %s' % (i, name))
        return

    # pick the columns to keep out of each run, then merge as if that is all it had
    ask = not args.all and sys.stdin.isatty()
    selections = []
    for path, sel, blobs in zip(paths, selectors, blobs_list):
        names = blobs['total-report-json']['assembliesNames']
        if sel is not None:
            try:
                selections.append(parse_selection(sel, names))
            except ValueError as e:
                die('%s: %s' % (path, e))
        elif len(names) > 1 and ask:
            selections.append(prompt_selection(names, path))
        else:
            selections.append(list(range(len(names))))
    blobs_list = [subset_blobs(b, idx) for b, idx in zip(blobs_list, selections)]

    check_consistent(blobs_list, args.force)

    # one column per assembly: expand a label if its run itself held several
    columns = []
    for label, blobs in zip(labels, blobs_list):
        names = blobs['total-report-json']['assembliesNames']
        if len(names) == 1:
            columns.append(label)
        else:
            columns.extend('%s/%s' % (label, n) for n in names)

    merged = {}
    merged['total-report-json'] = merge_total_report(
        [b['total-report-json'] for b in blobs_list], columns)
    for key, fields in SERIES_KEYS:
        blob = merge_series(blobs_list, key, fields)
        if blob is None:
            continue
        if 'filenames' in blob:
            blob['filenames'] = columns[:len(blob['filenames'])]
        merged[key] = blob
    gc = merge_gc(blobs_list, columns)
    if gc:
        merged['gc-json'] = gc
    merged['icarus-json'] = {'links': [], 'links_names': []}

    # metric table: prefer each run's own report.tsv so row order matches QUAST
    order, table, filled = [], {}, 0
    for blobs, html, idx in zip(blobs_list, htmls, selections):
        parsed = read_tsv(dirname(html))
        if parsed is None:  # the fallback reads blobs, which are already subset
            run_order, run_rows = tsv_from_total_report(blobs['total-report-json'])
        else:
            run_order, all_rows = parsed
            run_rows = {name: _take(values, idx) for name, values in all_rows.items()}
        n_here = len(blobs['total-report-json']['assembliesNames'])
        for name in run_order:
            if name != 'Assembly' and name not in table:
                table[name] = [MISSING] * filled
                order.append(name)
        for name in order:
            table[name].extend(run_rows.get(name, [MISSING] * n_here))
        filled += n_here

    rows = [['Assembly'] + columns]
    rows += [[name] + table[name] for name in order]
    transposed = [list(col) for col in zip(*rows)]

    min_contig = merged['total-report-json'].get('minContig')
    os.makedirs(args.output, exist_ok=True)
    write_tsv(join(args.output, 'report.tsv'), rows)
    write_txt(join(args.output, 'report.txt'), rows, min_contig)
    write_tsv(join(args.output, 'transposed_report.tsv'), transposed)
    write_txt(join(args.output, 'transposed_report.txt'), transposed, min_contig)
    with open(join(args.output, 'report.html'), 'w', encoding='utf-8') as f:
        f.write(render_html(skeleton, merged, len(columns)))

    print('combined %d assembl%s: %s'
          % (len(columns), 'y' if len(columns) == 1 else 'ies', ', '.join(columns)))
    for name in ('report.html', 'report.tsv', 'report.txt',
                 'transposed_report.tsv', 'transposed_report.txt'):
        print('  ' + join(abspath(args.output), name))


if __name__ == '__main__':
    main()
