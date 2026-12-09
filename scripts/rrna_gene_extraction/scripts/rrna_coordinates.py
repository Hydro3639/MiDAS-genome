#!/usr/bin/env python3
"""Shared coordinate rules for rRNA call deduplication and operon detection.

Used by extract_rrna.py. The same rules were developed for the rRNA comparison
of the MiDAS and GWASMC catalogs (Fig. 1d). Genes use 1-based inclusive
coordinates.
"""
import collections
import csv
import math
from pathlib import Path

KINDS = ['5S', '16S', '23S']
HIT_FIELDS = ['genome', 'predictor', 'rrna_type', 'contig', 'start', 'end', 'strand',
              'length_bp', 'contig_length_bp', 'truncated', 'partial']

def fail(message):
    raise ValueError(message)


def read_table(path, required):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        missing = set(required) - set(fields)
        if missing or len(fields) != len(set(fields)):
            fail('{}: missing columns {} or duplicate header names'.format(path, sorted(missing)))
        rows = []
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                fail('{}: inconsistent number of tab-separated cells at line {}'.format(path, number))
            rows.append({key: value.strip() for key, value in row.items()})
    return rows


def number(value, name, integer=False, minimum=0, maximum=None):
    try:
        parsed = float(value)
    except (ValueError, TypeError):
        fail('Invalid numeric value for {}: {}'.format(name, value))
    if not math.isfinite(parsed) or parsed < minimum or (maximum is not None and parsed > maximum):
        fail('Out-of-range value for {}: {}'.format(name, value))
    if integer:
        if parsed != int(parsed):
            fail('Expected integer for ' + name)
        return int(parsed)
    return parsed


def load_hits(path, selected):
    rows = read_table(path, HIT_FIELDS)
    result = collections.defaultdict(list)
    contig_lengths = {}
    for line, row in enumerate(rows, 2):
        if row['genome'] not in selected:
            continue
        if row['predictor'] not in ('Bakta', 'Barrnap') or row['rrna_type'] not in KINDS or row['strand'] not in ('+', '-'):
            fail('Unexpected predictor / RNA type / strand in {} at line {}'.format(path, line))
        if not row['contig']:
            fail('Empty contig ID in {} at line {}'.format(path, line))
        for field in ['start', 'end', 'length_bp', 'contig_length_bp']:
            row[field] = number(row[field], '{}:{}'.format(line, field), integer=True, minimum=1)
        if row['start'] > row['end']:
            fail('Origin-spanning feature at line {} in {}; circular coordinates need a separate analysis'.format(line, path))
        if row['end'] > row['contig_length_bp'] or row['length_bp'] != row['end'] - row['start'] + 1:
            fail('Invalid coordinates or length at line {} in {}'.format(line, path))
        key = (row['genome'], row['contig'])
        if key in contig_lengths and contig_lengths[key] != row['contig_length_bp']:
            fail('Contig lengths disagree across RNA calls for ' + ':'.join(key))
        contig_lengths[key] = row['contig_length_bp']
        for field in ['truncated', 'partial']:
            row[field] = number(row[field], field, integer=True, maximum=1)
        row['unflagged'] = int(not (row['truncated'] or row['partial']))
        row['source_row'] = line
        result[row['genome']].append(row)
    return result, len(rows)


def overlap_fraction(a, b):
    overlap = max(0, min(a['end'], b['end']) - max(a['start'], b['start']) + 1)
    return overlap / min(a['length_bp'], b['length_bp'])


def deduplicate_hits(hits, threshold, edge_margin):
    groups = collections.defaultdict(list)
    for hit in hits:
        groups[(hit['contig'], hit['strand'], hit['rrna_type'])].append(hit)
    loci = []
    for key in sorted(groups):
        clusters = []
        for hit in sorted(groups[key], key=lambda r: (-r['unflagged'], -r['length_bp'], r['start'], r['predictor'], r['source_row'])):
            compatible = [cluster for cluster in clusters if all(overlap_fraction(hit, other) >= threshold for other in cluster)]
            if compatible:
                max(compatible, key=lambda cluster: overlap_fraction(hit, cluster[0])).append(hit)
            else:
                clusters.append([hit])
        for cluster in clusters:
            best = cluster[0]
            lengths = {h['contig_length_bp'] for h in cluster}
            if len(lengths) != 1:
                fail('Predictor contig lengths disagree for ' + best['genome'] + ':' + best['contig'])
            full_sources = {h['predictor'] for h in cluster if h['unflagged']}
            loci.append(dict(genome=best['genome'], contig=key[0], strand=key[1], rrna_type=key[2],
                             start=best['start'], end=best['end'], length_bp=best['length_bp'],
                             contig_length_bp=best['contig_length_bp'], representative_predictor=best['predictor'],
                             n_raw_calls=len(cluster), predictors=';'.join(sorted({h['predictor'] for h in cluster})),
                             unflagged=int(bool(full_sources)), consensus_unflagged=int(full_sources == {'Bakta', 'Barrnap'}),
                             partial_full_disagreement=int(bool(full_sources) and any(not h['unflagged'] for h in cluster)),
                             near_contig_edge=int(min(best['start'] - 1, best['contig_length_bp'] - best['end']) <= edge_margin),
                             source_rows=';'.join(str(h['source_row']) for h in cluster)))
    loci.sort(key=lambda r: (r['contig'], r['start'], r['end'], r['strand'], r['rrna_type']))
    for index, locus in enumerate(loci, 1):
        locus['locus_id'] = '{}:rRNA{:04d}'.format(locus['genome'], index)
    return loci


def find_operons(loci, max_gap):
    groups = collections.defaultdict(list)
    for locus in loci:
        groups[(locus['contig'], locus['strand'])].append(locus)
    result = []
    for (contig, strand), features in sorted(groups.items()):
        ordered = sorted(features, key=lambda r: (r['start'], r['end']), reverse=(strand == '-'))
        for index in range(len(ordered) - 2):
            triplet = ordered[index:index + 3]
            if [r['rrna_type'] for r in triplet] != ['16S', '23S', '5S'] or not all(r['unflagged'] for r in triplet):
                continue
            gaps = [b['start'] - a['end'] - 1 if strand == '+' else a['start'] - b['end'] - 1
                    for a, b in zip(triplet, triplet[1:])]
            if not all(0 <= gap <= max_gap for gap in gaps):
                continue
            result.append(dict(genome=triplet[0]['genome'], contig=contig, strand=strand,
                               start=min(r['start'] for r in triplet), end=max(r['end'] for r in triplet),
                               locus_16S=triplet[0]['locus_id'], locus_23S=triplet[1]['locus_id'], locus_5S=triplet[2]['locus_id'],
                               gap_16S_23S_bp=gaps[0], gap_23S_5S_bp=gaps[1],
                               consensus_unflagged=int(all(r['consensus_unflagged'] for r in triplet)),
                               near_contig_edge=int(any(r['near_contig_edge'] for r in triplet))))
    return result

