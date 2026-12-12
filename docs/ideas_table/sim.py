"""Effect of each sequencing idea for one parameter set (simulation of random band starts).

Counts, for one random instance:
  cts   = number of nonempty output ciphertexts
  mults = number of plaintext-ciphertext products, i.e. distinct (output ciphertext, input ciphertext t,
          rotation amount r, row swap c) with a nonzero plaintext E_{t,r,c}  (eq. homdecode)
"""
import sys, numpy as np
N = 8192; H = N // 2
PAR = {16: (98304, 55, 12, 11, 1, 32), 18: (393216, 57, 22, 38, 2, 32), 20: (1572864, 59, 35, 144, 3, 32), 22: (7135232, 46, 51, 568, 2, 64)}
logn = int(sys.argv[1]); seed = int(sys.argv[2])
m, w, zeta, TWIN, TOV, D = PAR[logn]
n = 2 ** logn; b = m // H
rng = np.random.default_rng(seed)
a = rng.integers(0, m - w + 1, size=n)
tau = a // b; g = a % b


def mults(mu, lay, d):
    """distinct (mu, t, r, c) over all band entries; rows given by (mu, layer, shift d) and their g."""
    key = np.unique(np.stack([mu, lay, g, d], axis=1), axis=0)
    mu_, l_, g_, d_ = key.T.astype(np.int64)
    out = []
    for j in range(w):
        beta = (g_ + j) % b; k = (g_ + j) // b
        t = beta // 2; c = ((beta % 2) != l_).astype(np.int64); r = d_ + k
        out.append(np.unique(((mu_ * (b // 2 + 1) + t) * 4096 + r) * 2 + c))
    return len(np.unique(np.concatenate(out)))


def rank_within(groups, order_key):
    """rank of each row within its group, in increasing order of order_key."""
    idx = np.lexsort((order_key, groups))
    gs = groups[idx]
    startpos = np.r_[0, np.flatnonzero(gs[1:] != gs[:-1]) + 1]
    grp_start = np.repeat(startpos, np.diff(np.r_[startpos, len(gs)]))
    rk = np.empty(len(gs), dtype=np.int64); rk[idx] = np.arange(len(gs)) - grp_start
    return rk


zero = np.zeros(n, dtype=np.int64)
res = {}
# ---- naive: the k-th row with the same start goes to the k-th m x m matrix; N consecutive rows = one ciphertext
lev = rank_within(a, np.arange(n))
mu = lev * (b // 2) + g // 2
res['naive'] = (len(np.unique(mu)), mults(mu, g % 2, zero), int(lev.max()) + 1)
# ---- Idea 1: bins modulo H; a layer takes one ball of each bin (arrival order / sorted by starting block)
for name, key in (('idea1 (arrival order)', np.arange(n)), ('idea1 (sorted by block)', g)):
    k = rank_within(tau, key)
    res[name] = (int(k.max()) // 2 + 1, mults(k // 2, k % 2, zero), int(k.max()) + 1)


# ---- windows (Algorithm 4, windowed tier)
def windowed(twin):
    z = min(zeta, b)
    s = (np.arange(twin) * (b + z - 1)) // twin - (z - 1)
    lo = np.searchsorted(s + z - 1, np.arange(b), side='left')      # first j with s_j + z - 1 >= g
    hi = np.searchsorted(s, np.arange(b), side='right') - 1         # last j with s_j <= g
    occ = np.zeros((H, twin), dtype=np.int8)
    mu = np.full(n, -1, dtype=np.int64); lay = np.zeros(n, dtype=np.int64)
    order = np.lexsort((np.arange(n), g))
    tl = tau.tolist(); gl = g.tolist(); lol = lo.tolist(); hil = hi.tolist()
    for i in order.tolist():
        row = occ[tl[i]]
        for j in range(lol[gl[i]], hil[gl[i]] + 1):
            if row[j] < 2:
                mu[i] = j; lay[i] = row[j]; row[j] += 1
                break
    return mu, lay


def run(twin, tov, dmax):
    mu, lay = windowed(twin)
    ov = np.flatnonzero(mu < 0)
    d = np.zeros(n, dtype=np.int64)
    if len(ov) == 0:
        return (twin, mults(mu, lay, d), 0, 0)
    if tov == 0:
        return None
    C = 2 * tov
    O = np.bincount(tau[ov], minlength=H)
    Bk = 0; t0 = None
    for t in range(2 * H):
        Bk = max(0, Bk + O[(H - 1 - t) % H] - C)
        if t >= H and Bk == 0:
            t0 = t; break
    if t0 is None:
        return None
    tau0 = (H - 1 - (t0 + 1)) % H
    by = {}
    for i in ov.tolist():
        by.setdefault(int(tau[i]), []).append(i)
    queue = []
    for step in range(H):
        ts = (tau0 - step) % H
        queue.extend(by.get(ts, []))
        take, queue = queue[:C], queue[C:]
        for q, i in enumerate(take):
            dd = (int(tau[i]) - ts) % H
            if dd > dmax:
                return None
            mu[i] = twin + q // 2; lay[i] = q % 2; d[i] = dd
    if queue:
        return None
    return (len(np.unique(mu)), mults(mu, lay, d), len(ov), int(d.max()))


# ---- Idea 1 + 2: windows only; smallest number of ciphertexts that places every row of this instance
lo_, hi_ = n // N, 4 * n // N
while run(hi_, 0, 0) is None:
    hi_ *= 2
while lo_ < hi_:
    mid = (lo_ + hi_) // 2
    if run(mid, 0, 0) is None: lo_ = mid + 1
    else: hi_ = mid
res['idea1+2 (windows only, smallest T for this instance)'] = run(lo_, 0, 0)
# ---- Idea 1 + 2 + 3: deployed parameters
res['idea1+2+3 (deployed T_win=%d, T_ov=%d, D=%d)' % (TWIN, TOV, D)] = run(TWIN, TOV, D)
print('n=2^%d seed=%d  m=%d w=%d zeta=%d b=%d  m/N=%d n/N=%d' % (logn, seed, m, w, zeta, b, m // N, n // N))
for k, v in res.items():
    print('  %-62s %s' % (k, v))
