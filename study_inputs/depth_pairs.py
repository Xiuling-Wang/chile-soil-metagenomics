"""Rebuild the marker contrasts in Supplementary Data S1 from the full KO models."""
import argparse
import csv
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKERS = [('K06281', 'hyaB/hybC'), ('K00436', 'hoxH'), ('K02361', 'entC/menF'),
           ('K01991', 'wza/gfcE'), ('K03519', 'coxM/cutM'), ('K00360', 'nasB'), ('K11936', 'pgaC/icaA')]
MODELS = [('Primary', 'AB_depth', 8, 7704), ('Complete-pit sensitivity', 'AB_complete_depth', 6, 7500)]
CONTRASTS = ['20_40_vs_5_10', '60_80_vs_5_10', '60_80_vs_20_40']
HEADER = 'model libraries_n marker KO contrast log2FC F PValue FDR BH_family_KOs_n'.split()


def read_model(path, family):
    with path.open() as src:
        rows = sorted(csv.DictReader(src, delimiter='\t'), key=lambda r: float(r['PValue']))
    by_ko = {r['KO']: r for r in rows}
    if len(rows) != family or len(by_ko) != family:
        raise ValueError(f'Unexpected number of tested KOs in {path}')
    # Each coefficient has its own full set of tests, including non-significant KOs.
    adjusted = 1.0
    for rank in range(family, 0, -1):
        row = rows[rank - 1]
        p = float(row['PValue'])
        if not 0 <= p <= 1:
            raise ValueError(f'Invalid probability in {path}')
        adjusted = min(adjusted, p * family / rank)
        if not isclose(adjusted, float(row['FDR']), abs_tol=1e-13, rel_tol=1e-9):
            raise ValueError(f'BH mismatch in {path} at rank {rank}')
    return by_ko


def contrasts():
    data = []
    for model, stem, n, family in MODELS:
        fits = {c: read_model(ROOT / 'KO_results' / f'{stem}_{c}.tsv', family) for c in CONTRASTS}
        for ko, marker in MARKERS:
            for code, fit in fits.items():
                label = code.replace('_vs_', 'cm_vs_') + 'cm'
                values = [float(fit[ko][k]) for k in ('logFC', 'F', 'PValue', 'FDR')]
                data.append([model, n, marker, ko, label, *values, family])
    return data


def check_book(path, rows):
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        table = list(book['NA_marker_pairwise'].values)[3:]
        if list(table[0]) != HEADER or len(table) != len(rows) + 1:
            raise ValueError('Unexpected columns or row count in NA_marker_pairwise')
        for i, (given, expected) in enumerate(zip(table[1:], rows), 5):
            for column, a, b in zip(HEADER, given, expected):
                if a == b or (isinstance(b, float) and isinstance(a, (int, float))
                              and isclose(a, b, rel_tol=1e-9, abs_tol=1e-13)):
                    continue
                raise ValueError(f'NA_marker_pairwise row {i} {column}: {a!r} vs {b!r}')
    finally:
        book.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-book', type=Path)
    args = parser.parse_args()
    rows = contrasts()
    if args.check_book:
        check_book(args.check_book, rows)
    output = ROOT / 'validation' / 'NA_marker_pairwise.tsv'
    output.parent.mkdir(exist_ok=True)
    with output.open('w', newline='') as dst:
        writer = csv.writer(dst, delimiter='\t', lineterminator='\n')
        writer.writerows([HEADER, *rows])
    print(f'{len(rows)} contrasts exported. Checked all six full BH families.')
