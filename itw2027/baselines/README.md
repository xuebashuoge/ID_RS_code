# Hashing baselines for the BFC revision (branch `claude_ISIT`)

Addresses Reviewer 4 ("comparisons with alternative hashing-based
constructions") and the missing ID baseline in Fig. 3(b). Every scheme sends
an nt-bit private-coin tag `(seed, hash_seed(i))`, so all are packed into the
same rate-1/3 DVB-S2 LDPC frame (G = 360 tags, nt = 60) as in the paper.

| scheme | reference | tag | worst-case FP bound |
|---|---|---|---|
| `rs1` | ours (paper) | `(u, P_i(u))`, r = nt/2, T = 2^r | `S(K-1)/T` |
| `rs2` | two-layer RS, [22] Derebeyoglu et al. 2020, [23] Ferrara et al. 2022 | `(u2, u1, inner(outer_u2(i))(u1))`, t2+t1+r1 = nt | `S[e2+(1-e2)e1]`, `e2=(K2-1)/n2`, `e1=(k1-1)/n1` |
| `prime` | random-prime fingerprint, [17] Yao 1979, [18] Kushilevitz–Nisan | `(p, int(i) mod p)`, p uniform over primes in `[2^(b-1), 2^(b-1)+2^s)`, b = nt/2+1, s = nt/2-1 | `S k/pi(W)` |

`rs2` parameters are optimised per (task, nt) for the worst-case bound (the
best case for the baseline), with a real inner layer (k1 ≥ 2) and r2 ≤ 62.
All are in [params.json](params.json) (from `baselines.py design`), and so are
the exactly counted prime windows.

Worst-case bounds (from params.json):

| task | nt | rs1 (ours) | rs2 | prime |
|---|---|---|---|---|
| ID, m=1e5 | 28 | 0.44 | **0.10** | 1 |
| ID | 34 | 0.045 | **0.020** | 1 |
| ID | 40 | **0.0048** | 0.0048 | 0.13 |
| ID | 46 | **5.2e-4** | 9.9e-4 | 0.017 |
| ID | 60 | **3.1e-6** | 2.7e-5 | 1.3e-4 |
| rank, S=2001 | 46 | **1.4e-3** | 0.16 | 0.046 |
| rank | 60 | **7.5e-6** | 5.3e-3 | 3.1e-4 |
| exact, S=4950 | 46 | **2.4e-3** | 0.36 | 0.076 |
| exact | 60 | **1.4e-5** | 0.012 | 5.8e-4 |

The two-layer code beats ours only in the small-weight regime (ID) with short
tags (nt ≤ 34 at m = 1e5), as expected from its rate-1 identification
asymptotics. For medium weights (rank, exact) its S·e1 inner term dominates.

## Caveats found while building this

* **`get_primpoly.m` returns reducible polynomials for r = 26, 27, 29, 30, 32.**
  The integer constants do not match the (irreducible) polynomials in their
  comments, so the paper's nt = 60 simulations (r = 30) ran over the ring
  GF(2)[x]/(x^30+x^5+x^4+x^2+1), not GF(2^30). nt ≤ 46 (r ≤ 23) is unaffected.
  The code here uses verified irreducible polynomials (Rabin test, checked
  against sympy) and re-simulates `rs1` at nt = 60 next to the baselines.
* The **average** FP over uniformly sampled negatives is about S·2^-(hash
  bits) for every randomised tag, so `prime` (one extra residue bit) can match
  or slightly beat `rs1` on that metric. It loses by 20–40x on the worst-case
  guarantee, which is what the BFC definition (max over i, f) requires.
  The ID rows of the table are tight: explicit negatives attain the rs1 and
  prime bounds (`adversarial_id` in params.json).

## Results (campaign `baselines_20261219`, complete)

Copies of the figures and summaries are in `results/noiseless/` and `results/noisy/`
(Spartan: `/data/gpfs/projects/punim2792/yangshuo/ID_RS_code_results/baselines_20261219/`).

Noiseless (2000 messages per point, nt = 28..46):

| nt = 46 | RS tagging (ours) | Two-layer RS | Prime fingerprint |
|---|---|---|---|
| ID mean FP / bound | 1.3e-7 / 5.2e-4 | 2.4e-4 / 9.8e-4 | 1.1e-7 / 1.7e-2 |
| Rank mean FP / bound | 2.4e-4 / 1.4e-3 | 0.12 / 0.16 | 1.9e-4 / 4.6e-2 |
| Exact mean FP / bound | 5.9e-4 / 2.4e-3 | 0.26 / 0.36 | 4.8e-4 / 7.6e-2 |

- Two-layer RS has the smaller worst-case bound only for ID at short tags (nt <= 38).
  Its mean FP is 100-1000x worse than ours everywhere, and for rank/exact it is near 1 until nt ~ 40.
- Prime fingerprint has about 20% lower mean FP (one extra residue bit), but its worst-case
  bound is 1 up to nt = 34 (38 for rank/exact) and 30-70x looser than ours at nt = 46.
  The adversarial ID negatives meet the rs1 and prime bounds exactly.

Noisy (nt = 60, DVB-S2 rate 1/3, 100k frames per point, 10k at SNR <= -4.8 dB):

- All three share the waterfall. Two-layer RS then floors at its noiseless FP:
  1.5e-5 (ID), 1.9e-3 (rank) and 4.7e-3 (exact) task error at -4.2 dB.
- Ours and prime track each other for ID and exact. For rank, prime is about 2-3x lower in the
  waterfall (e.g. 2.0e-4 vs 6.0e-4 at -4.4 dB). This is structural, not a bug: the rank region
  `j XOR {0..2000}` is a near-contiguous block of integers, so its residues mod p form a
  near-contiguous interval. A residue hit by low-order bit errors after a failed decode often
  still lands inside it, which lowers FN. Our GF(2)-linear tag has no such tolerance.

Noisy follow-up (campaign `baselines_20261220`, 4212 tasks, summary in `results/noisy_20261220/`):
the uneven split `rs1u` (t = 29 seed bits, r = 31 value bits, same split as prime), and ID with
worst-case negatives (`target XOR d`, d with K-1 roots among the seeds) for rs1 and rs1u.
The figure `results/noisy/baselines.png` merges both campaigns and the conventional baseline
(`plot --out results/noisy --merge results/noisy_20261220`).

| Balanced task error at -4.2 dB | rs1 | rs1u | prime | rs2 |
|---|---|---|---|---|
| ID, average | 2.8e-8 | 1.7e-7 | 1.4e-7 | 7.8e-6 |
| ID, simulated worst case | 1.8e-6 | 2.8e-6 | | |
| ID, (FN + bound)/2 | 1.6e-6 | 3.0e-6 | 6.5e-5 | 1.3e-5 |
| Rank, average | 1.3e-6 | 7.5e-7 | 7.8e-7 | 1.9e-3 |
| Exact, average | 2.4e-6 | 1.1e-6 | 1.9e-6 | 4.7e-3 |

- The simulated ID worst case sits on the bound: noiseless FP 5.8-6.0e-6 vs 6.0e-6 (rs1u)
  and 3.9e-6 vs 3.1e-6 (rs1, about 40 hits vs 31 expected, one realization shared by all SNRs).
- rs1u matches or beats prime in the rank and exact averages at -4.2 dB; the -4.4 dB rank
  waterfall gap remains (6.1e-4 vs 2.0e-4).
- Coding gain over conventional at 1e-5 (rs1): 6.4 dB (rank), 3.4 dB (exact).

## Runs (Spartan, from `~/Git/ID_RS_code`)

```sh
sbatch itw2027/baselines/bl_smoke.slurm                      # smoke test, ~1 min
R=/data/gpfs/projects/punim2792/yangshuo/ID_RS_code_results/baselines_20261219
PY="conda run -p /data/gpfs/projects/punim2792/anaconda3/envs/torch28 python"
$PY itw2027/baselines/baselines.py noiseless --out $R/noiseless   # 1080 tasks
$PY itw2027/baselines/baselines.py noisy --out $R/noisy           # 3159 tasks
bash itw2027/baselines/submit_baselines.sh $R/noiseless 300 2 8G 01:00:00
bash itw2027/baselines/submit_baselines.sh $R/noisy 300 2 6G 01:00:00
# Tasks checkpoint at 3000 s; resubmit whatever is unfinished (resumes):
bash itw2027/baselines/submit_baselines.sh $R/noiseless 300 2 8G 01:00:00 \
    "$($PY itw2027/baselines/baselines.py pending --out $R/noiseless)"
$PY itw2027/baselines/baselines.py summarize --out $R/noisy && \
$PY itw2027/baselines/baselines.py plot --out $R/noisy
```

* Noiseless: the paper's 2000 sampled negatives per task (same `ft_sample`
  seeds, group 2), nt = 28:2:46. `prime` is exact (every window prime).
  `rs1`/`rs2` are Monte Carlo over 2^16 uniform tag seeds shared by all
  messages. Their mean FP is resolvable above ~1e-7, and the paper's full
  enumeration remains the reference for `rs1`.
* Noisy: nt = 60, -5.0:0.1:-4.2 dB. There are 10^4 frames per point at ≤ -4.8 dB
  (FER ≈ 1) and 10^5 above. Each frame uses the paper's message stream (ID and
  exact also use its noise substreams), and all three schemes see the same
  noise vector.
