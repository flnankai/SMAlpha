"""Audit the empirical CSVs beside this script without rewriting any files.

python check_empirical.py
python check_empirical.py --cache runs/common
python check_empirical.py --repeat --data data
python check_empirical.py --previous /path/to/v10/replication

The default check needs only NumPy and pandas. The optional refits also use
the local common_scores implementation and its numerical dependencies.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
KEY = ['T', 'start', 'end', 'p', 'B']
MAIN = ['SM_L2', 'SM_L4', 'SM_L6', 'SM_Linf', 'SM_L2inf', 'SM_L246inf',
        'PY', 'FLLM', 'LS_L246inf', 'XZ5', 'AT10', 'FLY', 'YYX', 'LFM',
        'OB_Linf', 'OB_L2inf']
METHODS = MAIN + ['SM_L2inf_80_20', 'CM_Linf']
MONTH = pd.period_range('2009-07', '2024-06', freq='M').strftime('%Y%m').astype(int)
FIXED = [(180, 0), (60, 0), (60, 60), (60, 120)]
LENGTHS = (60, 80, 90, 100, 110, 120)
OLD_LENGTHS = (60, 90, 120)
REPEAT = [(80, 0, 3), (110, 70, 5)]
MODELS = (3, 5)
CELLS = [(180, 0, p) for p in MODELS] + [
    (t, start, p) for t in LENGTHS for start in range(181 - t) for p in MODELS]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def key(t, start, p):
    b = 9999 if (t, start) in FIXED else 1999
    return t, MONTH[start], MONTH[start + t - 1], p, b


def read_table(filename, index, columns, folder=HERE):
    frame = pd.read_csv(folder / filename)
    require(list(frame.columns) == list(index.names) + columns,
            f'{filename} has missing, reordered or unexpected columns')
    frame = frame.set_index(list(index.names), verify_integrity=True)
    missing, extra = index.difference(frame.index), frame.index.difference(index)
    require(not len(missing) and not len(extra),
            f'{filename} has missing keys {list(missing[:3])} or extra keys {list(extra[:3])}')
    return frame.loc[index]


def check_values(actual, expected, label, tol=0.0):
    a, b = actual.to_numpy(dtype=float), expected.to_numpy(dtype=float)
    same = np.isclose(a, b, atol=tol, rtol=0, equal_nan=True)
    if not same.all():
        i, j = np.argwhere(~same)[0]
        raise ValueError(f'{label} at {expected.index[i]}, {expected.columns[j]}: '
                         f'got {a[i, j]}, expected {b[i, j]}')


def check_csvs(folder=HERE, previous=None):
    index = pd.MultiIndex.from_tuples([key(*cell) for cell in CELLS], names=KEY)
    require(len(index) == 1054 and index.is_unique, 'Expected 1,054 distinct fits')
    ranks = read_table('window_ranks.csv', index, METHODS, folder)
    r = ranks.to_numpy(dtype=float)
    k = index.get_level_values('B').to_numpy()[:, None] + 1
    require(np.isfinite(r).all() and (r == np.floor(r)).all() and
            (r >= 1).all() and (r <= k).all(), 'Each rank must be an integer in [1,B+1]')
    expected = pd.DataFrame(r / k, index=index, columns=METHODS)
    pv = read_table('window_pvalues.csv', index, METHODS, folder)
    check_values(pv, expected, 'Window p-value', tol=1e-14)
    decisions = 20 * r <= k
    require(np.array_equal(pv.to_numpy() <= 0.05, decisions),
            'Five-percent decisions differ between the ranks and the p-values')

    fixed = pd.MultiIndex.from_tuples([key(t, u, p) for t, u in FIXED for p in MODELS],
                                      names=KEY)
    fixed_p = expected.loc[fixed]
    check_values(read_table('empirical.csv', fixed, METHODS, folder), fixed_p,
                 'Fixed p-value', tol=1e-14)
    wide = fixed_p.T
    wide.index.name = 'method'
    wide.columns = [f'{a}-{b}_F{p}' for _, a, b, p, _ in fixed]
    ordered=wide.loc[:,[f'{a}-{b}_F{m}' for m in MODELS for t,a,b,p,_ in fixed if p==m and t==180]]
    check_values(read_table('Empirical_pvalues_v50.csv', ordered.index, list(ordered.columns), folder),
                 ordered, 'Transposed fixed p-value', tol=1e-14)

    # The three disjoint 60-month windows also enter the rolling counts once each.
    flags = pd.DataFrame(decisions, index=index, columns=METHODS)
    rows = []
    for t in LENGTHS:
        for p in MODELS:
            windows = flags.xs((t, p), level=['T', 'p'])
            total = len(windows)
            require(total == 181 - t, f'Incorrect window count for T={t}, p={p}')
            counts = windows.sum()
            places = counts[MAIN].rank(ascending=False, method='min')
            for name in METHODS:
                n = int(counts[name])
                rows.append((total, n, 100 * n / total, places.get(name, np.nan)))
    groups = pd.MultiIndex.from_product([LENGTHS, MODELS, METHODS],
                                        names=['months', 'factors', 'method'])
    cols = ['windows', 'rejections', 'rate_percent', 'rank_main']
    summary = pd.DataFrame(rows, index=groups, columns=cols)
    stored = read_table('Rolling_rejections_v50.csv', groups, cols, folder)
    for col in cols:
        check_values(stored[[col]], summary[[col]], 'Rolling summary',
                     tol=5.01e-10 if col == 'rate_percent' else 0)
    print(f'Checked {len(index)} windows, {r.size} ranks, p-values and decisions, '
          f'{len(fixed)} fixed fits and {len(groups)} rolling summaries.')
    if previous is not None:
        old = index[index.get_level_values('T').isin((*OLD_LENGTHS, 180))]
        prior_groups = groups[groups.get_level_values('months').isin(OLD_LENGTHS)]
        require(len(old) == 548 and len(index) - len(old) == 506,
                'Expected 548 original fits and 506 added fits')
        for filename, current in [('window_ranks.csv', ranks.loc[old]),
                                  ('window_pvalues.csv', pv.loc[old]),
                                  ('empirical.csv', fixed_p),
                                  ('Empirical_pvalues_v10.csv', wide),
                                  ('Rolling_rejections_v10.csv', stored.loc[prior_groups])]:
            prior = read_table(filename, current.index, list(current.columns), previous)
            check_values(current, prior, f'Change from {filename}')
        print(f'All {len(old)} original fits and {len(prior_groups)} summaries are unchanged.')
    return ranks


def draw_signs(cell):
    t, u, p = cell
    seed = ([318201, FIXED.index((t, u)), p] if (t, u) in FIXED
            else [318201, 10, t, u, p])
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1., 1.], size=(key(*cell)[-1], t))
    return signs, rng


def tail_ranks(x, rng):
    # Assign ranks 1,...,B+1 to rows in descending order with seeded tie breaks.
    order = np.lexsort((rng.random(x.shape), -x), axis=0)
    out = np.empty_like(order)
    np.put_along_axis(out, order, np.arange(1, len(x) + 1)[:, None], axis=0)
    return out


def verify_scores(cell, x, ranks, rng):
    """Reconstruct all 18 ranks independently from the observed and signed scores."""
    k = key(*cell)[-1] + 1
    require(x.shape == (k, 28) and np.isfinite(x).all(), f'Invalid scores for {cell}')
    sm = tail_ranks(x[:, :4], rng)
    c = 1 / np.tan(np.pi * ((sm - .5) / k))
    two = (c[:, 0] + c[:, 3]) / 2
    four = (.4*c[:, 0] + .25*c[:, 1]) + (.25*c[:, 2] + .1*c[:, 3])
    ratio = .8*c[:, 0] + .2*c[:, 3]
    # The alternate two-endpoint weights reuse the same tie variates.
    state = rng.bit_generator.state
    joint = tail_ranks(np.column_stack([two, four]), rng)
    rng.bit_generator.state = state
    alt = tail_ranks(np.column_stack([two, ratio]), rng)[0, 1]
    cm = tail_ranks(x[:, 4:8], rng)[0, 3]

    top = x[:, 13:23]
    at = ((top - top[1:].mean(0)) / top[1:].std(0)).max(1)
    require((x[:, 26] > 0).all(), f'Nonpositive trace for {cell}')
    lfm = (x[:, 25] - x[1:, 25].mean()) / np.sqrt(2 * x[:, 26])
    raw = np.column_stack([x[:, 8:13], top[:, 4], at, x[:, 23:25], lfm, x[:, 27]])
    other = np.random.default_rng([834533, *cell])
    marg = tail_ranks(raw, other)
    mid = (marg - .5) / k
    ls = (1 / np.tan(np.pi * mid[:, 1:5])).mean(axis=1)
    yyx = -2 * (np.log(mid[:, 8]) + np.log(mid[:, 4]))
    ob = mid[:, 9:11]
    adaptive = .5 * np.where(ob < .5, 1 / np.tan(np.pi * ob), 0.).sum(axis=1)
    combined = tail_ranks(np.column_stack([ls, yyx, adaptive]), other)[0]
    result = np.r_[sm[0], joint[0], marg[0, [0, 4]], combined[0], marg[0, 5:8],
                   combined[1], marg[0, 9:11], combined[2], alt, cm]
    expected = ranks.loc[key(*cell)].to_numpy()
    if not np.array_equal(result, expected):
        j = np.flatnonzero(result != expected)[0]
        raise ValueError(f'{cell} {METHODS[j]}: recomputed {result[j]}, stored {expected[j]}')


def repeat(ranks, data):
    import common_scores as cs
    for name in ['100_Portfolios_10x10.csv', 'F-F_Research_Data_5_Factors_2x3.csv']:
        require((data / name).is_file(), f'Missing local input {data / name}')
    y, f = cs.data(data)
    require(np.array_equal(y.index, MONTH), 'Unexpected dates in the raw panel')
    for cell in REPEAT:
        t, u, p = cell
        signs, rng = draw_signs(cell)
        panel = cs.Panel(y.values[u:u+t], f.values[u:u+t, :p])
        sm = cs.spatial(panel, signs)
        cm = cs.spatial(panel, signs, True)
        ext = np.vstack([cs.external(panel), cs.ext_chunk((panel.Z, panel.Q, panel.h, signs))])
        verify_scores(cell, np.column_stack([sm, cm, ext]), ranks, rng)
        print(f'Refitted {MONTH[u]}-{MONTH[u+t-1]} with {p} factors and {len(signs)} signs '
              'and verified all 18 ranks.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--cache', type=Path, help='Reconstruct every rank from cached scores')
    parser.add_argument('--repeat', action='store_true', help='Refit 80- and 110-month panels')
    parser.add_argument('--data', type=Path, default=Path('data'), help='Local raw CSV directory')
    parser.add_argument('--previous', type=Path, help='Check original fits against v10 CSVs')
    args = parser.parse_args()
    table = check_csvs(previous=args.previous)
    if args.cache:
        for cell in CELLS:
            scores = np.load(args.cache / ('w%03d_s%03d_p%d.npy' % cell), allow_pickle=False)
            verify_scores(cell, scores, table, draw_signs(cell)[1])
        print(f'Reconstructed all {table.size} ranks from the score cache.')
    if args.repeat:
        repeat(table, args.data)
