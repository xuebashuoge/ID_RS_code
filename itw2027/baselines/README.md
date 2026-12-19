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
