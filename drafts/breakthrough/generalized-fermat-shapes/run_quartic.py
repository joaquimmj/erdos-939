"""Driver for r4_quartic.triple with an exact local prefilter that uses the r = 4 constraints.

Solutions of A x^4 + B y^4 = D w^2 coming from r = 4 have gcd(x, y) = 1, rad(A) | x, rad(B) | y, D | w, w powerful,
A, B, D pairwise coprime, gcd(x, BD) = gcd(y, AD) = 1.  At p | 2ABD we test for a Z_p-point with these constraints
(p | A => p | x;  p | B => p | y;  p | D => p^2 | w), x, y not both divisible by p:
mod p for odd p (Hensel on a unit variable with unit coefficient: x, y, or w), mod 32 for p = 2
(Hensel on x or y needs v(F) >= 5; on w needs v(F) >= 3).  Necessary and sufficient for such a point.
A triple failing the test has no r = 4 solution at all ('L').
usage: run_quartic.py NA ND HCAP OUT.jsonl"""
import sys, json, math
import r4_quartic as R


def vals(p, e):
    """{(v^e mod M, p | v, p^2 | v)}"""
    M = 32 if p == 2 else p
    out = set()
    for v in range(M * p if p != 2 else 64):  # enough to see p^2 | v
        out.add((pow(v, e, M), v % p == 0, v % (p * p) == 0))
    return M, out


def local_ok(A, B, D, p):
    M, V4 = vals(p, 4); _, V2 = vals(p, 2)
    for sx, dx, _ in V4:
        if A % p == 0 and not dx: continue
        for sy, dy, _ in V4:
            if dx and dy: continue
            if B % p == 0 and not dy: continue
            for sw, dw, ddw in V2:
                if D % p == 0 and not ddw: continue
                if (A * sx + B * sy - D * sw) % M == 0: return True
    return False


def main():
    NA, ND, HCAP, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    done = set()
    try:
        for l in open(out):
            j = json.loads(l); done.add((j['A'], j['B'], j['D']))
    except FileNotFoundError:
        pass
    f = open(out, 'a')
    As = [a for a in range(1, NA + 1) if R.fpf(a)]
    Ds = [d for d in range(1, ND + 1) if R.sqf(d)]
    for A in As:
        for B in As:
            if B < A or math.gcd(A, B) != 1 or (A == B != 1): continue
            for D in Ds:
                if math.gcd(D, A * B) != 1 or (A, B, D) in done: continue
                bad = next((p for p in sorted(set([2] + R.rad_primes(A * B * D))) if not local_ok(A, B, D, p)), None)
                if bad:
                    rec = dict(A=A, B=B, D=D, status='L', p=bad)
                else:
                    rec, hits = R.triple(A, B, D, HCAP)
                    if hits: rec['hits'] = [list(map(str, h)) for h in hits]
                    rec.pop('_xy', None)
                f.write(json.dumps(rec) + '\n'); f.flush()


if __name__ == '__main__':
    main()
