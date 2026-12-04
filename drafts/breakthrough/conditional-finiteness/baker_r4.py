"""Explicit bound for r = 4 under Baker's explicit abc conjecture (A. Baker, 'Experiments on the abc-conjecture',
Publ. Math. Debrecen 65 (2004)): coprime a+b=c => c < (6/5) N (log N)^w / w!,  N = rad(abc), w = omega(N).
For a 4-full primitive triple N^4 <= abc <= c^3/4, so c >= (4 N^4)^(1/3), hence
    (4^(1/3)) N^(1/3) < (6/5) (log N)^w / w!      (*)
with N >= p_1 p_2 ... p_w (primorial). We find, for each w, the largest log N satisfying (*), and the resulting
bound c < (6/5) N (log N)^w / w!. Work with logs (mpmath, 60 digits)."""
from mpmath import mp, mpf, log, loggamma
from sympy import primerange
PR = list(primerange(2, 4*10**6))
mp.dps = 30
def F(L, w):  # log RHS - log LHS of (*), L = log N
    return log(mpf(6)/5) + w*log(L) - loggamma(w+1) - (log(mpf(4))/3 + L/3)
best = None
logprim = mpf(0)
last = 0
for w in range(1, len(PR)):
    logprim += log(PR[w-1])
    if logprim > 3*w and F(logprim, w) <= 0:
        last += 1
        if last > 50: break  # past the peak and infeasible from here on (F(logprim(w), w) decreases)
        continue
    # F is concave in L; maximum at L = 3w. (*) holds for L in an interval; we need the right end, if >= logprim
    Lpk = mpf(3*w)
    if F(max(Lpk, logprim), w) <= 0:
        # beyond the peak F is decreasing; if F<=0 at max(peak, logprim), no admissible N with L >= logprim on the right;
        # left of the peak: L >= logprim > peak handled; if logprim < peak, F(peak) <= 0 => none at all.
        continue
    hi = max(Lpk, logprim) + 1
    while F(hi, w) > 0: hi *= 2
    lo = max(Lpk, logprim)
    for _ in range(300):  # plain bisection, F(lo) > 0 >= F(hi)
        mid = (lo + hi) / 2
        if F(mid, w) > 0: lo = mid
        else: hi = mid
    Lmax = hi  # upper bound for admissible log N
    logc = log(mpf(6)/5) + Lmax + w*log(Lmax) - loggamma(w+1)
    if best is None or logc > best[2]: best = (w, Lmax, logc)
    if w % 1000 == 0 or w < 8: print(f'w={w}: log N <= {float(Lmax):.4f} (N <= 10^{float(Lmax/log(10)):.2f}), log10 c < {float(logc/log(10)):.2f}')
print('MAX over w:', f'w={best[0]}, N <= 10^{float(best[1]/log(10)):.3f}, c < 10^{float(best[2]/log(10)):.3f}')
