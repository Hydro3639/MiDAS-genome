#!/usr/bin/env python3
"""Extract length-qualified rRNA genes and same-strand 16S-23S-5S operons."""
import argparse
import collections
import csv
from contextlib import ExitStack
from datetime import datetime, timezone
import fcntl
import gzip
import json
from pathlib import Path
import sys
import tempfile
from urllib.parse import quote

from rrna_coordinates import KINDS, deduplicate_hits, find_operons, load_hits, number, read_table


GENE_FIELDS = [
    'genome', 'gtdb_domain', 'locus_id', 'rrna_type', 'contig', 'start', 'end',
    'strand', 'length_bp', 'min_length_bp', 'representative_predictor',
    'predictors', 'unflagged', 'n_raw_calls'
]
OPERON_FIELDS = [
    'genome', 'gtdb_domain', 'operon_id', 'contig', 'start', 'end', 'strand',
    'length_bp', 'locus_16S', 'locus_23S', 'locus_5S',
    'gap_16S_23S_bp', 'gap_23S_5S_bp'
]
SUMMARY_FIELDS = [
    'genome', 'gtdb_domain', 'n_5S', 'n_16S', 'n_23S',
    'has_5S', 'has_16S', 'has_23S', 'all_three_rrna_present',
    'n_intact_operons', 'intact_operon_present'
]
FASTA_NAMES = {gene: 'rRNA_' + gene + '.fna' for gene in KINDS}
FASTA_NAMES['operon'] = 'rRNA_operons.fna'
TABLE_NAMES = ['rrna_genes.tsv', 'rrna_operons.tsv', 'rrna_summary.tsv']
MANAGED_FILES = TABLE_NAMES + list(FASTA_NAMES.values()) + ['run_summary.json']
COMPLEMENT = str.maketrans('ACGTRYMKSWBDHVN', 'TGCAYRKMSWVHDBN')


def indexed_rows(path, required):
    rows = read_table(path, ['genome'] + required)
    indexed = {}
    for row in rows:
        genome = row['genome']
        if not genome or genome in indexed:
            raise ValueError(f'{path}: empty or duplicate genome ID {genome!r}')
        indexed[genome] = row
    return indexed


def load_inputs(args):
    genomes = indexed_rows(args.manifest, ['path'])
    if not genomes:
        raise ValueError('The genome manifest is empty')
    domains = indexed_rows(args.domain_map, ['domain'])
    summaries = indexed_rows(args.rna_summary, ['gtdb_domain', 'rrna_hit_count'])
    for label, rows in [('domain map', domains), ('RNA summary', summaries)]:
        if set(rows) != set(genomes):
            raise ValueError(f'Genome IDs differ between the manifest and {label}')
    hits, total_rows = load_hits(args.hits, genomes)
    if sum(map(len, hits.values())) != total_rows:
        raise ValueError('The rRNA hit table contains genome IDs outside the manifest')
    for genome, row in genomes.items():
        domain = domains[genome]['domain']
        if domain not in {'Bacteria', 'Archaea', 'Unknown'}:
            raise ValueError(f'Unsupported domain {domain!r} for {genome}')
        if summaries[genome]['gtdb_domain'] != domain:
            raise ValueError(f'Domain map and RNA summary disagree for {genome}')
        expected = number(summaries[genome]['rrna_hit_count'], 'rrna_hit_count', integer=True)
        if len(hits[genome]) != expected:
            raise ValueError(f'rRNA hit count differs from the RNA summary for {genome}')
        if any(hit.get('gtdb_domain', domain) != domain for hit in hits[genome]):
            raise ValueError(f'Hit-table domain differs from the domain map for {genome}')
        path = Path(row['path']).expanduser()
        if not path.is_absolute():
            path = args.manifest.parent / path
        row['fasta_path'] = path
        row['domain'] = domain
    return genomes, hits


def cutoffs(args, domain):
    minimum_16s = {
        'Bacteria': args.min_16s_bacteria,
        'Archaea': args.min_16s_archaea,
        'Unknown': args.min_16s_unknown
    }[domain]
    return {'5S': args.min_5s, '16S': minimum_16s, '23S': args.min_23s}


def feature_id(record, kind):
    genome = quote(record['genome'], safe='._-')
    contig = quote(record['contig'], safe='._-')
    return f"{genome}|{kind}|{contig}|{record['start']}-{record['end']}|{record['strand']}"


def select_features(genome, domain, hits, args):
    minimum = cutoffs(args, domain)
    # Keep every annotated locus when determining adjacency, including short calls.
    loci = deduplicate_hits(hits, 0.8, 10)
    for locus in loci:
        locus['locus_id'] = feature_id(locus, locus['rrna_type'])
    by_id = {locus['locus_id']: locus for locus in loci}

    # A length-qualified prediction can be extracted even when another predictor
    # calls a shorter unflagged feature at the same physical locus.
    passing_hits = [hit for hit in hits if hit['length_bp'] >= minimum[hit['rrna_type']]]
    genes = deduplicate_hits(passing_hits, 0.8, 10)
    for gene in genes:
        gene.update(
            locus_id=feature_id(gene, gene['rrna_type']),
            gtdb_domain=domain,
            min_length_bp=minimum[gene['rrna_type']]
        )

    operons = []
    for operon in find_operons(loci, args.operon_max_gap):
        if min(operon['gap_16S_23S_bp'], operon['gap_23S_5S_bp']) < args.operon_min_gap:
            continue
        if not all(by_id[operon['locus_' + gene]]['length_bp'] >= minimum[gene] for gene in KINDS):
            continue
        operon.update(
            operon_id=feature_id(operon, 'operon'),
            gtdb_domain=domain,
            length_bp=operon['end'] - operon['start'] + 1
        )
        operons.append(operon)

    gene_ids = {gene['locus_id'] for gene in genes}
    for operon in operons:
        if any(operon['locus_' + gene] not in gene_ids for gene in KINDS):
            raise ValueError(f'Operon-to-gene coordinate reconciliation failed for {genome}')
    counts = collections.Counter(gene['rrna_type'] for gene in genes)
    summary = {'genome': genome, 'gtdb_domain': domain}
    summary.update({'n_' + gene: counts[gene] for gene in KINDS})
    summary.update({'has_' + gene: int(counts[gene] > 0) for gene in KINDS})
    summary.update(
        all_three_rrna_present=int(all(counts[gene] > 0 for gene in KINDS)),
        n_intact_operons=len(operons),
        intact_operon_present=int(bool(operons))
    )
    return genes, operons, summary


def read_contigs(path, required):
    opener = gzip.open if str(path).endswith('.gz') else open
    sequences, seen, pieces = {}, set(), []
    current = None
    with opener(path, 'rt', encoding='utf-8-sig') as handle:
        for line in handle:
            if line.startswith('>'):
                if current in required:
                    sequences[current] = ''.join(pieces).upper()
                name = line[1:].strip().split()
                if not name or name[0] in seen:
                    raise ValueError(f'Empty or duplicate FASTA contig ID in {path}')
                current = name[0]
                seen.add(current)
                pieces = []
            elif line.strip():
                if current is None:
                    raise ValueError(f'Sequence before the first FASTA header in {path}')
                if current in required:
                    pieces.append(''.join(line.split()))
        if current in required:
            sequences[current] = ''.join(pieces).upper()
    missing = required - set(sequences)
    if missing:
        raise ValueError(f'{path}: annotated contigs missing from FASTA: {sorted(missing)}')
    for contig, sequence in sequences.items():
        if not sequence or set(sequence) - set('ACGTRYMKSWBDHVN'):
            raise ValueError(f'Empty or invalid DNA sequence for {contig} in {path}')
    return sequences


def write_fasta(handle, sequence_id, record, contigs):
    sequence = contigs[record['contig']][record['start'] - 1:record['end']]
    if len(sequence) != record['length_bp']:
        raise ValueError(f'Extracted length differs from the annotation for {sequence_id}')
    if record['strand'] == '-':
        sequence = sequence.translate(COMPLEMENT)[::-1]
    handle.write(f">{sequence_id} length_bp={len(sequence)}\n")
    for start in range(0, len(sequence), 80):
        handle.write(sequence[start:start + 80] + '\n')


def publish(stage, destination):
    # Replace managed outputs together, restoring the previous files if publication fails.
    previous = stage / 'previous'
    previous.mkdir()
    moved, installed = [], []
    try:
        for name in MANAGED_FILES:
            target = destination / name
            if target.is_symlink() or (target.exists() and not target.is_file()):
                raise ValueError(f'Output path is not a regular file: {target}')
            if target.exists():
                target.replace(previous / name)
                moved.append(name)
        for name in MANAGED_FILES:
            if (stage / name).exists():
                (stage / name).replace(destination / name)
                installed.append(name)
    except BaseException:
        for name in installed:
            (destination / name).unlink()
        for name in moved:
            (previous / name).replace(destination / name)
        raise


def extract(args, genomes, hits, stage):
    totals = collections.Counter()
    with ExitStack() as stack:
        writers = []
        for name, fields in zip(TABLE_NAMES, [GENE_FIELDS, OPERON_FIELDS, SUMMARY_FIELDS]):
            handle = stack.enter_context((stage / name).open('w', newline=''))
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t',
                                    lineterminator='\n', extrasaction='ignore')
            writer.writeheader()
            writers.append(writer)
        fasta = {}
        if args.write_fasta:
            for kind, filename in FASTA_NAMES.items():
                fasta[kind] = stack.enter_context((stage / filename).open('w'))
        for index, (genome, row) in enumerate(genomes.items(), 1):
            genes, operons, summary = select_features(genome, row['domain'], hits[genome], args)
            if args.write_fasta and genes:
                contigs = read_contigs(row['fasta_path'], {gene['contig'] for gene in genes})
                for gene in genes:
                    if len(contigs[gene['contig']]) != gene['contig_length_bp']:
                        raise ValueError(f'FASTA/annotation contig lengths differ for {genome}:{gene["contig"]}')
                    write_fasta(fasta[gene['rrna_type']], gene['locus_id'], gene, contigs)
                for operon in operons:
                    write_fasta(fasta['operon'], operon['operon_id'], operon, contigs)
            writers[0].writerows(genes)
            writers[1].writerows(operons)
            writers[2].writerow(summary)
            totals.update({field: summary[field] for field in SUMMARY_FIELDS[2:]})
            if index % 1000 == 0:
                print(f'Processed {index:,}/{len(genomes):,} genomes', file=sys.stderr)
    metadata = {
        'completed_utc': datetime.now(timezone.utc).isoformat(),
        'n_genomes': len(genomes),
        'parameters': {name: value for name, value in vars(args).items()
                       if not isinstance(value, Path)},
        'inputs': {name: str(getattr(args, name)) for name in
                   ['manifest', 'domain_map', 'rna_summary', 'hits']},
        'counts': dict(totals),
        'coordinate_system': '1-based inclusive, linear contigs',
        'fasta_orientation': 'transcriptional orientation',
        'duplicate_overlap_fraction': 0.8
    }
    (stage / 'run_summary.json').write_text(json.dumps(metadata, indent=2) + '\n')
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['manifest', 'domain-map', 'rna-summary', 'hits', 'output']:
        parser.add_argument('--' + name, type=Path, required=True)
    for name, default in [('min-5s', 80), ('min-16s-bacteria', 1200),
                          ('min-16s-archaea', 900), ('min-16s-unknown', 1200),
                          ('min-23s', 1900), ('operon-min-gap', 0), ('operon-max-gap', 5000)]:
        parser.add_argument('--' + name, type=int, default=default)
    parser.add_argument('--write-fasta', type=int, choices=[0, 1], default=1)
    args = parser.parse_args()
    numeric = [value for name, value in vars(args).items()
               if name.startswith('min_') or name.startswith('operon_')]
    if min(numeric) < 0 or args.operon_min_gap > args.operon_max_gap:
        parser.error('Lengths and gaps must be nonnegative, with minimum gap ≤ maximum gap')
    for name in ['manifest', 'domain_map', 'rna_summary', 'hits', 'output']:
        setattr(args, name, getattr(args, name).expanduser().resolve())
    genomes, hits = load_inputs(args)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / '.extract_rrna.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f'Another extraction is running in {args.output}')
        with tempfile.TemporaryDirectory(prefix='.rrna-stage-', dir=args.output) as temporary:
            stage = Path(temporary)
            metadata = extract(args, genomes, hits, stage)
            publish(stage, args.output)
    print(json.dumps({'output': str(args.output), 'n_genomes': metadata['n_genomes'],
                      'n_intact_operons': metadata['counts'].get('n_intact_operons', 0)}))


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, csv.Error) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        sys.exit(1)
