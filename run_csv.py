"""Run localFobs on the entries of a spreadsheet (CSV with columns `name` = PDB ID and `selection` = 'chain X').

    python run_csv.py proteins-pre.csv --p1                # every row, one molecule each, results in localFobs_out/results.tsv
    python run_csv.py proteins-pre.csv --p1 --rows 0-4     # the first five rows only
    python run_csv.py proteins-pre.csv --p1 --waters near  # any localFobs option can be added (python -m localFobs -h)
    python run_csv.py proteins-pre.csv --all-chains        # the whole crystal, every chain, its own space group

The chain comes from the spreadsheet's `selection` column.  One failed entry (e.g. not in PDB-REDO) is recorded in
the results table and the run goes on.
"""
import argparse
import csv
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import localFobs
from localFobs.__main__ import build_parser, kwargs_from

COLUMNS = ['id', 'chain', 'status', 'seconds', 'spacegroup', 'output_spacegroup', 'd_min', 'grid', 'n_H', 'tls',
           'scale_from', 'R_work', 'R_free', 'R_work_program', 'R_fit', 'R_fit_all', 'k_sol', 'B_sol',
           'electrons_selection', 'electrons_addback_map', 'electrons_squashed_fofc', 'n_waters', 'conformer_sets',
           'weight_mean', 'vacuum_mean', 'vacuum_rms', 'final_min', 'final_max', 'message']


def parse_rows(text, n):
    if not text:
        return list(range(n))
    rows = []
    for part in text.split(','):
        a, _, b = part.partition('-')
        rows += list(range(int(a), int(b) + 1)) if b else [int(a)]
    return [r for r in rows if r < n]


def row_result(pid, chain, t0, s=None, err=None):
    out = dict(id=pid, chain=chain, status='ok' if err is None else 'error', seconds='%.0f' % (time.time() - t0),
               message='' if err is None else str(err).replace('\t', ' ').replace('\n', ' ')[:300])
    if s:
        sc = s['scale']
        env = s['envelope']
        f = lambda x, fmt='%.4f': '' if x is None else fmt % x
        out.update(spacegroup=s['spacegroup'], output_spacegroup=s['output_spacegroup'], d_min=f(s['d_min'], '%.3f'),
                   grid='x'.join(map(str, s['grid'])), n_H=s['hydrogens']['n'],
                   tls='%s (%d groups)' % (sc['tls_used'], sc['tls_groups']), scale_from=sc['scale_from'],
                   R_work=f(sc['R_work']), R_free=f(sc['R_free']), R_work_program=f(sc['R_work_program']),
                   R_fit=f(sc.get('R_fit')), R_fit_all=f(sc['R_fit_all']), k_sol=f(sc.get('bulk_k_sol'), '%.3f'),
                   B_sol=f(sc.get('bulk_B_sol'), '%.1f'),
                   electrons_selection=f(s['electrons_selection_one_copy'], '%.1f'),
                   electrons_addback_map=f(s['electrons_addback_map'], '%.1f'),
                   electrons_squashed_fofc=f(s['electrons_squashed_fofc'], '%.1f'),
                   n_waters=s['selection']['n_waters'], conformer_sets=' '.join(env.get('conformer_sets', [])),
                   weight_mean=f(env.get('weight_mean')), vacuum_mean=f(s['vacuum_mean']), vacuum_rms=f(s['vacuum_rms']),
                   final_min=f(s['final_min'], '%.3f'), final_max=f(s['final_max'], '%.3f'))
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('csv')
    p.add_argument('--rows', help="row numbers to run, counting from 0 (e.g. '0-4,9')")
    p.add_argument('--results', help='results table (default OUTDIR/results.tsv)')
    p.add_argument('--all-chains', action='store_true', help="ignore the spreadsheet's chain: keep every chain")
    a, rest = p.parse_known_args(argv)
    o = build_parser('run_csv.py').parse_args(['row'] + rest)     # every localFobs option; the ID comes per row
    with open(a.csv) as f:
        table = list(csv.DictReader(f))
    results = a.results or os.path.join(o.outdir, 'results.tsv')
    os.makedirs(os.path.dirname(os.path.abspath(results)), exist_ok=True)
    new = not os.path.exists(results)
    with open(results, 'a') as out:
        if new:
            out.write('\t'.join(COLUMNS) + '\n')
        for i in parse_rows(a.rows, len(table)):
            pid = table[i]['name'].strip().lower()
            chain = table[i].get('selection', 'chain A').split()[-1]
            t0 = time.time()
            print('### row %d: %s chain %s' % (i, pid, chain), flush=True)
            kw = kwargs_from(o)
            kw['chain'] = None if a.all_chains else chain
            try:
                res = localFobs.run(pid, outdir=os.path.join(o.outdir, pid), **kw)
                r = row_result(pid, chain, t0, res['summary'])
            except Exception as e:
                traceback.print_exc()
                r = row_result(pid, chain, t0, err=e)
            out.write('\t'.join(str(r.get(c, '')) for c in COLUMNS) + '\n')
            out.flush()


if __name__ == '__main__':
    main()
