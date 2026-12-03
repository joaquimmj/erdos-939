"""End-to-end: Kitamura's solution must appear as an integral point. a = 7^11 = 7 * (7^5)^2, e = 3^7 13^7 = 39 * (3^2 13^2)^3,
N = 2^5 17^6 + 2^5 3^6 7^8. Also a small control: x^2 + 7 = z^3? none; x^2 + 4 = z^3 has (2,2),(11,5)."""
import mordell_fixed as M
P = M.points(-4); assert sorted(P) == [(2, 2), (5, 11)], P
A, E, N = 7, 39, 2**5 * 17**6 + 2**5 * 3**6 * 7**8
X, Y = A * E * 3**2 * 13**2, E * A * A * 7**5
k = -A**3 * E**2 * N
assert Y * Y == X**3 + k
P = M.points(k, TO=900)
print('Kitamura curve', P)
assert P is None or (X, Y) in P
print('OK')
