"""Public numbers of ciphertexts that give failure probability <= 2^-40 for each arrangement (n = 2^20)."""
import math, numpy as np
N = 8192; H = N // 2
n = 2 ** 20; m = 1572864; w = 59; zeta = 35
b = m // H; S = m - w + 1; rho = n / S
TARGET = 2.0 ** -40


def pois_tail(lam, k):          # P(Poi(lam) >= k), summed from the tail for accuracy
    s = 0.0; term = math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1)); j = k
    while term > 1e-320 and j < k + 4000:
        s += term; j += 1; term *= lam / j
    return s


# naive: K matrices of size m x m, K = bound on the number of rows that share a start
K = next(k for k in range(1, 100) if 2 * S * pois_tail(rho, k + 1) <= TARGET)
print('naive: K = %d matrices  ->  K * m/N = %d ciphertexts' % (K, K * m // N))
# Idea 1: L layers, L = bound on the load of one of the H bins (load ~ Poi(rho * b))
Lb = next(k for k in range(1, 2000) if 2 * H * pois_tail(rho * b, k + 1) <= TARGET)
print('Idea 1: L = %d layers  ->  %d ciphertexts   (mean load %.1f)' % (Lb, (Lb + 1) // 2, rho * b))


# windows only: exact probability that a slot has an overflow query (recursion of the two-tier lemma)
def slot_overflow(twin):
    z = min(zeta, b)
    s = (np.arange(twin) * (b + z - 1)) // twin - (z - 1)
    A = np.array([np.sum((s <= beta) & (beta <= s + z - 1)) for beta in range(b)])
    c = np.array([np.sum(s + z == beta) for beta in range(b)])
    umax = 2 * int(A.max())
    pm = np.array([math.exp(-rho + x * math.log(rho) - math.lgamma(x + 1)) for x in range(umax + 60)])
    dist = np.zeros(umax + 1); dist[0] = 1.0
    fail = 0.0; eo = 0.0
    for beta in range(b):
        nd = np.zeros_like(dist)                      # u <- max(0, u - 2 c)
        sh = 2 * int(c[beta])
        nd[0] = dist[:sh + 1].sum(); nd[1:umax + 1 - sh] = dist[sh + 1:]
        cap = 2 * int(A[beta])
        new = np.zeros_like(dist)
        for u in np.flatnonzero(nd > 0):
            p = nd[u]
            room = cap - u
            if room < 0:                              # cannot happen for u <= previous cap after the shift
                fail += p; continue
            k = np.arange(len(pm))
            new[u:cap + 1] += p * pm[:room + 1] if room + 1 <= len(pm) else 0
            over = pm[room + 1:]
            fail += p * over.sum()                    # mass that overflows at this block (first overflow only is an upper bound of P(O>=1) when not removed)
            eo += p * (over * np.arange(1, len(over) + 1)).sum()
            new[cap] += p * over.sum()                # overflowing queries leave, u stays at the cap
        dist = new
    return fail, eo       # fail = sum over blocks of P(overflow at that block) >= P(O >= 1)


for twin in (144,):
    f, eo = slot_overflow(twin)
    print('check T_win = 144: expected overflow queries per slot %.3f  (x H = %.0f; simulation gave about 3700-3850)' % (eo, eo * H))
lo, hi = 150, 600
while lo < hi:
    mid = (lo + hi) // 2
    if 2 * H * slot_overflow(mid)[0] <= TARGET: hi = mid
    else: lo = mid + 1
f, _ = slot_overflow(lo)
print('windows only: smallest T_win with 2*H*P(overflow) <= 2^-40 is %d  (log2 bound %.1f)' % (lo, math.log2(2 * H * f)))
for t in (lo - 1, lo + 5):
    print('   T_win = %d: log2 bound %.1f' % (t, math.log2(2 * H * slot_overflow(t)[0])))
