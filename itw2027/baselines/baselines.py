#!/usr/bin/env python3
"""Baseline tag codes for the BFC revision (reviewer 4, comment on Fig. 3).

Schemes, all using an nt-bit private-coin tag A(i) = (seed, hash_seed(i)):

  rs1    single-layer RS tagging (the paper): r = nt/2, T = 2^r.
  rs2    two-layer (concatenated) RS tagging, Derebeyoglu-Deppe-Ferrara
         (Entropy 2020) and Ferrara et al. (EW 2022): the message is encoded
         by an outer (n2, K2) RS code over GF(2^{r2}); one outer symbol is
         split into k1 symbols of GF(2^{r1}) and encoded by an inner (n1, k1)
         RS code. The tag is (u2, u1, c) with t2 + t1 + r1 = nt bits.
         Parameters are chosen per (task, nt) to minimise the worst-case bound
         (the most favourable choice for the baseline), with a genuine inner
         layer k1 >= 2 and r2 = k1 r1 <= 62 (uint64 arithmetic).
  prime  random-prime (Rabin/Yao) fingerprinting, the classical private-coin
         equality test (Yao 1979; Kushilevitz-Nisan 1997): a uniformly random
         prime p from the window [2^{b-1}, 2^{b-1} + 2^s) and the residue
         int(i) mod p, with s + b = nt bits.

Worst-case FP bounds (union over the S positives):
  rs1    S (K-1) / T
  rs2    S [e2 + (1 - e2) e1],  e2 = (K2-1)/n2, e1 = (k1-1)/n1
  prime  S k / pi(W), k = largest number of window primes whose product is
         below 2^m (at most k window primes divide a nonzero |g| < 2^m).

For identification the bounds of rs1 and prime are attained by explicit
negatives (adversarial = bound); for rs2 an outer difference polynomial with
K2-1 roots gives the lower bound e2.

Actions: design (writes params.json), noiseless/noisy (manifests),
summarize, plot. Run with the torch28 conda environment.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PARAMS = HERE / 'params.json'

FAMILIES = {
    'id': dict(m=100_000, S=1),
    'rank': dict(m=150, S=2001, rank_threshold=2000),
    'exact': dict(m=100, S=4950),
}
NOISELESS_NT = tuple(range(28, 47, 2))
NOISY_NT = 60
SCHEMES = ('rs1', 'rs2', 'prime')
NOISY_SNR_DB = tuple(round(-5.0 + i / 10, 1) for i in range(9))
# Same message and noise streams as the paper's BFC campaigns (rank: the
# m=150 task-error campaign; id/exact: the 100k-frame campaign).
NOISY_SEEDS = {
    'id': dict(source_seed=20261006, noise_seed=20261008),
    'exact': dict(source_seed=20261006, noise_seed=20261008),
    'rank': dict(source_seed=20261001, noise_seed=20261003),
}


def save_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + '\n')


# ---------------------------------------------------------------- primes
def window_primes(lo, length, keep=6000, segment=1 << 24):
    """Count primes in [lo, lo+length) and return the `keep` smallest."""
    hi = lo + length
    root = math.isqrt(hi) + 1
    small = np.ones(root + 1, dtype=bool)
    small[:2] = False
    for p in range(2, math.isqrt(root) + 1):
        if small[p]:
            small[p * p::p] = False
    base = np.flatnonzero(small)
    count, first = 0, []
    for start in range(lo, hi, segment):
        stop = min(start + segment, hi)
        sieve = np.ones(stop - start, dtype=bool)
        for p in base:
            if p * p >= stop:
                break
            offset = (-start) % p
            if start + offset == p:  # never strike the prime itself
                offset += p
            sieve[offset::p] = False
        if start < 2:
            sieve[:2 - start] = False
        found = np.flatnonzero(sieve)
        count += found.size
        if len(first) < keep:
            first.extend((found[:keep - len(first)] + start).tolist())
    return count, first


def prime_params(m, S, nt):
    b = nt // 2 + 1
    s = nt - b
    assert 1 <= s <= b - 1 and b <= 31, (nt, b, s)
    lo = 1 << (b - 1)
    count, first = window_primes(lo, 1 << s, keep=m // (b - 1) + 2)
    logs = np.cumsum(np.log2(np.array(first, dtype=float)))
    k = int(np.searchsorted(logs, m, side='left'))          # product < 2^m
    k_adv = int(np.searchsorted(logs, m - 1, side='right'))  # product <= 2^(m-1)
    return dict(scheme='prime', nt=nt, b=b, s=s, window_lo=lo,
                window_length=1 << s, num_primes=count, k_max=k,
                bound=min(1.0, S * k / count),
                adversarial_id=k_adv / count if S == 1 else None,
                avg_estimate=S / 2 ** (b - 0.5))


def rs1_params(m, S, nt):
    """Ours: seed of t = nt/2 bits, value r = nt/2 bits in GF(2^r)."""
    r = t = nt // 2
    K, T = math.ceil(m / r), 2 ** t
    assert K <= T
    return dict(scheme='rs1', nt=nt, r=r, t=t, T=T, K=K,
                pad=r * K - m, poly=irreducible_poly(r),
                evaluation_points=f'u-1 as a polynomial-basis element of GF(2^{r}), u <= 2^{t}',
                bound=min(1.0, S * (K - 1) / T),
                adversarial_id=(K - 1) / T if S == 1 else None,
                avg_estimate=S / 2 ** r)


def _pmod(a, f):
    df = f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        a ^= f << (a.bit_length() - 1 - df)
    return a


def _pmulmod(a, b, f):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a = _pmod(a << 1, f)
    return _pmod(out, f)


def _pgcd(a, b):
    while b:
        a, b = b, _pmod(a, b)
    return a


def is_irreducible(f):
    """Rabin's test over GF(2); f is an int whose bits are coefficients."""
    n = f.bit_length() - 1
    def frob(k):  # x^(2^k) mod f
        y = 2
        for _ in range(k):
            y = _pmulmod(y, y, f)
        return y
    if frob(n) != _pmod(2, f):
        return False
    for q in {q for q in range(2, n + 1) if n % q == 0 and all(q % d for d in range(2, q))}:
        if _pgcd(f, frob(n // q) ^ 2) != 1:
            return False
    return True


def irreducible_poly(n):
    """Lowest-weight irreducible polynomial of degree n, as exponents."""
    for k in range(1, n):
        if is_irreducible((1 << n) | (1 << k) | 1):
            return [n, k, 0]
    for a in range(3, n):
        for b in range(2, a):
            for c in range(1, b):
                if is_irreducible((1 << n) | (1 << a) | (1 << b) | (1 << c) | 1):
                    return [n, a, b, c, 0]
    raise ValueError(n)


def rs2_params(m, S, nt, max_r2=62):
    best = None
    for r1 in range(1, nt):
        for t1 in range(1, min(r1, nt - r1 - 1) + 1):
            t2 = nt - r1 - t1
            for k1 in range(2, min(2 ** t1, max_r2 // r1) + 1):
                r2 = k1 * r1
                K2 = math.ceil(m / r2)
                if not 1 <= t2 <= r2 or K2 > 2 ** t2:
                    continue
                e2, e1 = (K2 - 1) / 2 ** t2, (k1 - 1) / 2 ** t1
                raw = S * (e2 + (1 - e2) * e1)
                avg = S * (2.0 ** -r1 + 2.0 ** -r2)
                # Unclipped bound: the best worst-case guarantee even when it
                # exceeds one, so degenerate inner codes are never selected.
                key = (raw, avg, -r1)
                bound = min(1.0, raw)
                if best is None or key < best[0]:
                    best = (key, dict(scheme='rs2', nt=nt, r1=r1, t1=t1, k1=k1,
                                      r2=r2, t2=t2, K2=K2, n1=2 ** t1, n2=2 ** t2,
                                      pad=r2 * K2 - m, bound=bound,
                                      adversarial_id_lower=e2 if S == 1 else None,
                                      avg_estimate=avg))
    if best is None:
        raise ValueError(f'No feasible two-layer RS code for m={m}, nt={nt}')
    p = best[1]
    p.update(raw_bound=best[0][0], poly1=irreducible_poly(p['r1']),
             poly2=irreducible_poly(p['r2']),
             evaluation_points='u-1 as a polynomial-basis field element')
    return p


def design(_args):
    params = {}
    for family, f in FAMILIES.items():
        for nt in NOISELESS_NT + (NOISY_NT,):
            for p in (rs1_params(f['m'], f['S'], nt),
                      rs2_params(f['m'], f['S'], nt), prime_params(f['m'], f['S'], nt)):
                params[f"{family}_{p['scheme']}_{nt}"] = dict(p, family=family, **f)
                print(f"{family:5s} nt={nt} {p['scheme']:5s} bound={p['bound']:.3g} "
                      + ' '.join(f'{k}={p[k]}' for k in
                                 ('r', 't', 'r1', 't1', 'k1', 'r2', 't2', 'K2', 'b', 's', 'num_primes', 'k_max')
                                 if k in p))
    save_json(PARAMS, params)
    print(f'Wrote {PARAMS}')


# ------------------------------------------------------------- manifests
def _fresh(out):
    if (out / 'tasks.json').exists():
        raise ValueError(f'{out} already has a manifest; use a fresh directory')


def noiseless(args):
    """Noiseless FP on the paper's sampled negatives (seed group 2)."""
    out = args.out.resolve()
    _fresh(out)
    messages = dict(id=args.id_messages, rank=args.messages, exact=args.messages)
    shard = dict(id=args.id_shard, rank=args.shard, exact=args.shard)
    positions = dict(id=args.id_positions, rank=args.positions, exact=args.positions)
    tasks = []
    for family in FAMILIES:
        for scheme in args.schemes:
            for nt in NOISELESS_NT:
                for first in range(1, messages[family] + 1, shard[family]):
                    count = min(shard[family], messages[family] - first + 1)
                    tasks.append(dict(kind='noiseless', family=family, scheme=scheme,
                        nt=nt, seed_group=2, first_message=first, messages=count,
                        positions=positions[family], position_seed=20261219,
                        runtime_limit=args.runtime_limit,
                        output=f'noiseless/{family}_{scheme}_{nt}_{first:05d}.mat',
                        **{k: v for k, v in FAMILIES[family].items() if k != 'S'}))
    # Heaviest work first so the array tail is short.
    tasks.sort(key=lambda t: (t['family'] != 'id', t['scheme'], -t['nt'], t['first_message']))
    save_json(out / 'tasks.json', tasks)
    save_json(out / 'design.json', dict(stage='baseline_noiseless', schemes=args.schemes,
        nt=list(NOISELESS_NT), messages=messages, positions=positions,
        estimator=dict(rs1='Monte Carlo over shared uniform positions',
                       rs2='Monte Carlo over shared uniform positions',
                       prime='exact enumeration of every window prime'),
        negatives='ft_sample seed 50000000+seed_group*1e6+family_id*1e5+message',
        params=str(PARAMS)))
    print(f'{out}: {len(tasks)} noiseless tasks')


def noisy(args):
    """Average-error tasks (random negatives) for args.schemes, plus ID tasks whose
    negatives are the worst-case messages of each scheme in args.adversarial_schemes."""
    out = args.out.resolve()
    _fresh(out)
    groups = [(family, list(args.schemes), 'random') for family in args.families]
    if args.adversarial_schemes:
        groups.append(('id', list(args.adversarial_schemes), 'adversarial'))
    tasks = []
    for family, schemes, negatives in groups:
        shard = args.id_shard_frames if family == 'id' else args.shard_frames
        tag = '' if negatives == 'random' else '_adv'
        for snr_index, snr in enumerate(NOISY_SNR_DB, 1):
            # Plateau points (FER near one) are resolved by far fewer frames.
            total = args.low_snr_frames if snr <= args.low_snr_max else args.frames
            for first in range(1, total + 1, shard):
                count = min(shard, total - first + 1)
                tasks.append(dict(kind='noisy', family=family, schemes=schemes,
                    negatives=negatives,
                    nt=NOISY_NT, G=360, ldpc_rate=1 / 3, frames_per_point=total,
                    frames=count, first_frame=first, snr_db=snr, snr_index=snr_index,
                    position_seed=20261220, runtime_limit=args.runtime_limit,
                    output=f'noisy/{family}{tag}_{snr:+06.2f}_{first:07d}.mat',
                    **NOISY_SEEDS[family],
                    **{k: v for k, v in FAMILIES[family].items() if k != 'S'}))
    tasks.sort(key=lambda t: (t['first_frame'], t['family'], t['negatives'], t['snr_db']))
    save_json(out / 'tasks.json', tasks)
    save_json(out / 'design.json', dict(stage='baseline_noisy', schemes=list(args.schemes),
        adversarial_id_schemes=list(args.adversarial_schemes),
        families=list(args.families), snr_db=NOISY_SNR_DB, frames_per_point=args.frames,
        low_snr=dict(max_snr_db=args.low_snr_max, frames_per_point=args.low_snr_frames),
        nt=NOISY_NT, G=360, Nb=64800, ldpc_rate=1 / 3, snr_definition='Es/N0',
        pairing=('Messages are the streams of the paper BFC campaigns (id/exact '
                 'also share its noise substreams); every scheme in a frame sees '
                 'the same noise vector. Adversarial ID tasks replace each negative '
                 'by target XOR d, where the scheme polynomial of d has K-1 roots '
                 'among the evaluation points, so its noiseless FP equals the bound.'),
        params=str(PARAMS)))
    print(f'{out}: {len(tasks)} noisy tasks, {sum(t["frames"] for t in tasks):,} frames')


# ------------------------------------------------------------- summaries
def _load(path):
    from scipy.io import loadmat
    return loadmat(path, simplify_cells=True)['result']


def summarize(args):
    import csv
    from scipy.stats import beta
    out = args.out.resolve()
    tasks = json.loads((out / 'tasks.json').read_text())
    missing = [t['output'] for t in tasks if not (out / t['output']).exists()]
    if missing and not args.partial:
        raise ValueError(f'{len(missing)} results missing, e.g. {missing[:3]}')
    rows = []
    if tasks[0]['kind'] == 'noiseless':
        groups = {}
        for t in tasks:
            if (out / t['output']).exists():
                r = _load(out / t['output'])
                if not r['complete']:
                    continue
                groups.setdefault((t['family'], t['scheme'], t['nt']), []).append(r)
        params = json.loads(PARAMS.read_text())
        for (family, scheme, nt), results in sorted(groups.items()):
            hits = np.concatenate([np.atleast_1d(r['hits']) for r in results]).astype(float)
            trials = np.concatenate([np.atleast_1d(r['trials']) for r in results]).astype(float)
            fp = hits / trials
            p = params[f'{family}_{scheme}_{nt}']
            total_h, total_n = hits.sum(), trials.sum()
            upper = beta.ppf(0.975, total_h + 1, total_n - total_h) if total_h < total_n else 1
            rows.append(dict(family=family, scheme=scheme, nt=nt, messages=fp.size,
                             mean_fp=fp.mean(), sample_max_fp=fp.max(), hits=int(total_h),
                             trials=int(total_n), ci_upper=upper, bound=p['bound'],
                             adversarial=p.get('adversarial_id') or p.get('adversarial_id_lower'),
                             estimator=results[0]['estimator']))
    else:
        groups = {}
        for t in tasks:
            if (out / t['output']).exists():
                r = _load(out / t['output'])
                if r['complete']:
                    for scheme, c in zip(np.atleast_1d(r['schemes']), np.atleast_1d(r['counts'])):
                        key = (t['family'], str(scheme), t.get('negatives', 'random'), t['snr_db'])
                        g = groups.setdefault(key,
                                              dict(fp=0, fn=0, neg=0, pos=0, fer=0, frames=0, nfp=0))
                        for k_out, k_in in (('fp', 'false_positives'), ('fn', 'false_negatives'),
                                            ('neg', 'negative_trials'), ('pos', 'positive_trials'),
                                            ('fer', 'payload_frame_errors'), ('frames', 'frames'),
                                            ('nfp', 'noiseless_false_positives')):
                            g[k_out] += int(c[k_in])
        for (family, scheme, negatives, snr), g in sorted(groups.items()):
            err = g['fp'] + g['fn']
            n = g['neg'] + g['pos']
            rows.append(dict(family=family, scheme=scheme, negatives=negatives,
                             snr_db=snr, frames=g['frames'],
                             balanced_error=err / n, FP=g['fp'] / g['neg'], FN=g['fn'] / g['pos'],
                             FER=g['fer'] / g['frames'], noiseless_FP=g['nfp'] / g['neg'],
                             errors=err, trials=n))
    path = out / 'summary.csv'
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f'{path}: {len(rows)} rows ({len(missing)} result files missing)')


def pending(args):
    """Print incomplete task indices as a Slurm --array list for resubmission."""
    out = args.out.resolve()
    tasks = json.loads((out / 'tasks.json').read_text())
    todo = []
    for i, t in enumerate(tasks):
        path = out / t['output']
        try:
            if not (path.exists() and bool(_load(path)['complete'])):
                todo.append(i)
        except Exception:  # partially written or unreadable checkpoint
            todo.append(i)
    ranges, start = [], None
    for a, b in zip([None] + todo, todo + [None]):
        if a is not None and (b is None or b != a + 1):
            ranges.append(f'{start}' if start == a else f'{start}-{a}')
        if b is not None and (a is None or b != a + 1):
            start = b
    print(f'{len(todo)} of {len(tasks)} incomplete', file=__import__('sys').stderr)
    print(','.join(ranges))


CONVENTIONAL_CSV = (HERE.parent / 'fixed_task' / 'results' /
                    'task_error_rank2000_m150_nt60_fixed100k_20260926' / 'task_error_summary.csv')
STYLE = dict(rs1=('C0', 'o', 'RS tagging (ours)'),
             rs2=('C3', 's', 'Two-layer RS [22],[23]'),
             prime=('C2', '^', 'Prime fingerprint [17],[18]'))


def _plot_noiseless(rows, out, plt):
    fig, axes = plt.subplots(3, 1, figsize=(3.5, 5.2), sharex=True)
    for ax, family in zip(axes, FAMILIES):
        for scheme, (color, marker, label) in STYLE.items():
            rr = [r for r in rows if r['family'] == family and r['scheme'] == scheme]
            if not rr:
                continue
            x = [float(r['nt']) for r in rr]
            ax.semilogy(x, [float(r['mean_fp']) for r in rr], color=color, marker=marker,
                        ms=3, lw=1, label=label)
            ax.semilogy(x, [float(r['bound']) for r in rr], color=color, ls=':', lw=1)
            adv = [(float(r['nt']), float(r['adversarial'])) for r in rr if r['adversarial']]
            if adv and scheme != 'rs2':  # rs2 value is only a lower bound
                ax.semilogy(*zip(*adv), ls='none', marker='x', ms=4, color=color)
        ax.set_title(family, fontsize=8)
        ax.grid(alpha=.3, lw=.4)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=2, fontsize=6, frameon=False)
    axes[-1].set_xlabel('$n_t$')
    fig.supylabel('FP (solid: mean, dotted: bound, x: attained worst case)', fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    return fig


def _crossing(rr, level, key='balanced_error'):
    """SNR where a falling curve crosses `level`, by log-linear interpolation."""
    pts = [(float(r['snr_db']), float(r[key])) for r in rr if float(r[key]) > 0]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if y0 >= level > y1:
            return x0 + (math.log(y0) - math.log(level)) / (math.log(y0) - math.log(y1)) * (x1 - x0)
    return None


# Style of the paper figure (fixed_task/plot_noiseless_noisy_results_nt60_three_panels.py).
FAMILY_COLORS = {'id': '#0072B2', 'rank': '#D55E00', 'exact': '#009E73'}
FAMILY_LABELS = {'id': r'ID ($m=10^5$)', 'rank': 'Rank\n' + r'($m=150$)',
                 'exact': 'Exact weight\n' + r'($m=100$)'}
BASELINE_STYLE = {'prime': ('0.35', '^', 'Prime fingerprint [17],[18]'),
                  'rs2': ('0.65', 'D', 'Two-layer RS [22],[23]')}


def _clean_axis(ax):
    ax.grid(axis='y', which='major', color='0.88', linewidth=.55)
    ax.tick_params(axis='both', which='both', direction='out', length=3,
                   labelsize=4.5, pad=1.2)
    ax.set_axisbelow(True)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


def _plot_noisy(rows, out, plt, conventional_csv):
    """Two panels in the paper's noisy-panel style: (a) average and (b) worst-case task
    error. Rank/exact SNR axes break between the hashing and conventional waterfalls."""
    import csv
    from matplotlib.lines import Line2D
    from matplotlib.patches import ConnectionPatch
    import matplotlib.transforms as mtransforms
    params = json.loads(PARAMS.read_text())
    conv = []
    if conventional_csv.is_file():
        conv = [r for r in csv.DictReader(conventional_csv.open()) if r['scheme'] == 'conventional']
    series = lambda family, scheme, negatives='random': sorted(
        (r for r in rows if r['family'] == family and r['scheme'] == scheme
         and r.get('negatives', 'random') == negatives), key=lambda r: float(r['snr_db']))
    level, ylim, low = 1e-5, (1e-8, .95), (-5.05, -4.1)
    high = {'rank': (1.6, 2.22), 'exact': (-1.25, -.78)}
    high_ticks = {'rank': (1.8, 2., 2.2), 'exact': (-1.2, -1., -.8)}
    line = dict(lw=.8, ms=1.9, markeredgewidth=.6)

    fig = plt.figure(figsize=(3.5, 2.1))
    outer = fig.add_gridspec(1, 2, wspace=.12)
    for col, panel in enumerate(('(a) Average', '(b) Worst case')):
        grid = outer[0, col].subgridspec(3, 2, width_ratios=[1.35, 1.], hspace=.32, wspace=.09)
        for row, family in enumerate(FAMILIES):
            color = FAMILY_COLORS[family]
            cc = sorted((r for r in conv if r['family'] == family and float(r['snr_db']) >= -5
                         and float(r['balanced_error']) > 0), key=lambda r: float(r['snr_db']))
            if cc:
                ax, rax = fig.add_subplot(grid[row, 0]), fig.add_subplot(grid[row, 1])
            else:
                ax, rax = fig.add_subplot(grid[row, :]), None
            err = {}
            for scheme in ('rs2', 'prime', 'rs1'):
                rr = series(family, scheme)
                bound = params[f'{family}_{scheme}_{NOISY_NT}']['bound']
                y = [float(r['balanced_error']) if col == 0 else (float(r['FN']) + bound) / 2
                     for r in rr]
                err[scheme] = [dict(snr_db=r['snr_db'], balanced_error=v) for r, v in zip(rr, y)]
                c, marker, _ = BASELINE_STYLE.get(scheme, (color, 'o', ''))
                ax.semilogy([float(r['snr_db']) for r in rr], [max(v, 1e-9) for v in y],
                            color=c, marker=marker, mfc=c, mec=c, **line)
            adv = series(family, 'rs1', 'adversarial')
            if col == 1 and adv:
                ax.semilogy([float(r['snr_db']) for r in adv],
                            [float(r['balanced_error']) for r in adv], ls='none', marker='o',
                            ms=3.2, mfc='none', mec='k', markeredgewidth=.5)
            ax.text(.025, .06, FAMILY_LABELS[family], transform=ax.transAxes, color=color,
                    fontsize=5.1, ha='left', va='bottom')
            if rax is not None:
                # Conventional (FP = 0, so worst case = average): plateau on the left
                # segment, waterfall on the right one.
                x = [float(r['snr_db']) for r in cc]
                y = [float(r['balanced_error']) for r in cc]
                for a in (ax, rax):
                    a.semilogy(x, y, color=color, ls='--', marker='s', mfc='white', mec=color,
                               **line)
            ax.set(ylim=ylim, xlim=low)
            ax.set_yticks((1e-7, 1e-5, 1e-3, 1e-1))
            _clean_axis(ax)
            if col == 1:
                ax.tick_params(labelleft=False)
            if rax is None:
                ax.set_xticks([-5., -4.75, -4.5, -4.25])
                continue
            ax.set_xticks([-5., -4.7, -4.4, -4.1])
            rax.set(ylim=ylim, xlim=high[family])
            rax.set_yticks((1e-7, 1e-5, 1e-3, 1e-1))
            rax.set_xticks(high_ticks[family])
            _clean_axis(rax)
            rax.tick_params(axis='y', which='both', left=False, labelleft=False)
            rax.spines['left'].set_visible(False)
            ax.get_xticklabels()[-1].set_horizontalalignment('right')
            rax.get_xticklabels()[0].set_horizontalalignment('left')
            rax.get_xticklabels()[-1].set_horizontalalignment('right')
            for a, xpos in ((ax, 1), (rax, 0)):
                a.plot([xpos - .022, xpos + .022], [-.018, .018], transform=a.transAxes,
                       color='k', clip_on=False, lw=.8)
            ours, ref = _crossing(err['rs1'], level), _crossing(cc, level)
            if ours is not None and ref is not None:
                fig.add_artist(ConnectionPatch(
                    xyA=(ours, level), coordsA=ax.transData, xyB=(ref, level),
                    coordsB=rax.transData, arrowstyle='<->,head_length=.25,head_width=.12',
                    lw=.45, color='0.3'))
                rax.text(.08, level * 2, f'{ref - ours:.1f} dB', ha='left', va='bottom',
                         transform=mtransforms.blended_transform_factory(rax.transAxes,
                                                                          rax.transData),
                         fontsize=4.3, color='0.2')
            if row == len(FAMILIES) - 1:
                ax.set_xlabel('SNR (dB)', x=.84, fontsize=6, labelpad=1)
        fig.text(.29 + .47 * col, .925, panel, ha='center', va='top', fontsize=7.1)
    handles = [Line2D([], [], color='.25', marker='o', label='Ours', **line)]
    handles += [Line2D([], [], color=c, marker=mk, label=lab, **line)
                for c, mk, lab in (BASELINE_STYLE['prime'], BASELINE_STYLE['rs2'])]
    handles += [Line2D([], [], color='.25', ls='--', marker='s', mfc='white', label='Conventional',
                       **line),
                Line2D([], [], ls='none', marker='o', ms=3.2, mfc='none', mec='k',
                       markeredgewidth=.5, label='Ours, simulated worst case')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.53, 1.03), ncol=5,
               frameon=False, fontsize=4.1, handlelength=1.6, columnspacing=.6,
               handletextpad=.25, borderaxespad=0)
    fig.text(.005, .48, 'Task error', rotation=90, ha='center', va='center', fontsize=6)
    fig.subplots_adjust(left=.085, right=.985, bottom=.16, top=.87)
    return fig

def plot(args):
    import csv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = args.out.resolve()
    rows = list(csv.DictReader((out / 'summary.csv').open()))
    for extra in args.merge or ():
        rows += list(csv.DictReader((extra.resolve() / 'summary.csv').open()))
    if 'nt' in rows[0]:
        fig = _plot_noiseless(rows, out, plt)
    else:
        fig = _plot_noisy(rows, out, plt, args.conventional)
    for ext in ('pdf', 'png'):
        fig.savefig(out / f'baselines.{ext}', dpi=300, bbox_inches='tight', pad_inches=.02)
    print(f'Wrote {out}/baselines.pdf')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='action', required=True)
    sub.add_parser('design').set_defaults(func=design)
    p = sub.add_parser('noiseless')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--schemes', nargs='+', default=list(SCHEMES))
    p.add_argument('--messages', type=int, default=2000)
    p.add_argument('--id-messages', type=int, default=2000)
    p.add_argument('--shard', type=int, default=250)
    p.add_argument('--id-shard', type=int, default=100)
    p.add_argument('--positions', type=int, default=1 << 16)
    p.add_argument('--id-positions', type=int, default=1 << 16)
    p.add_argument('--runtime-limit', type=int, default=3000)
    p.set_defaults(func=noiseless)
    p = sub.add_parser('noisy')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--families', nargs='+', default=list(FAMILIES))
    p.add_argument('--schemes', nargs='+', default=list(SCHEMES))
    p.add_argument('--frames', type=int, default=100_000)
    p.add_argument('--low-snr-frames', type=int, default=10_000)
    p.add_argument('--low-snr-max', type=float, default=-4.8)
    p.add_argument('--shard-frames', type=int, default=600)
    p.add_argument('--id-shard-frames', type=int, default=600)
    p.add_argument('--adversarial-schemes', nargs='*', default=[],
                   help='also run ID with worst-case negatives for these schemes (rs1)')
    p.add_argument('--runtime-limit', type=int, default=3000)
    p.set_defaults(func=noisy)
    for name, func in (('summarize', summarize), ('plot', plot), ('pending', pending)):
        p = sub.add_parser(name)
        p.add_argument('--out', type=Path, required=True)
        p.add_argument('--partial', action='store_true')
        p.add_argument('--conventional', type=Path, default=CONVENTIONAL_CSV,
                       help='task_error_summary.csv holding the conventional curves (plot only)')
        p.add_argument('--merge', type=Path, nargs='*',
                       help='plot only: further campaign folders whose summary.csv rows are added')
        p.set_defaults(func=func)
    args = parser.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
