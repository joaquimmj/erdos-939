"""Apply the radical-constrained local test of gf_r4 (rad(A) | x etc.) to the OPEN genus-3 triples of the sibling
r4-attack/fermat4.py run (read-only).  usage: postproc_f4.py F4.jsonl"""
import sys, json
import gf_r4 as G
L = [json.loads(l) for l in open(sys.argv[1])]
op = [r for r in L if r['status'] == 'open']
left = []
for r in op:
    A, B, C = r['A'], r['B'], r['C']
    bad = next((p for p in sorted(set(G.SMALL) | set(G.primes_of(2 * A * B * C))) if not G.local_ok((A, B, -C), p)), None)
    if bad is None: left.append((A, B, C))
print('triples', len(L), 'open', len(op), 'still open after radical local test', len(left))
print(left)
