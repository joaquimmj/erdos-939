"""one variant per configuration: the one with most pairs (over Fp-bar every variant of a configuration has the same
solutions up to labelling, so one suffices for the closure decision). usage: maxpair.py variants_file"""
import sys
best = {}
for l in open(sys.argv[1]):
    w = l.split(); cid = int(w[0]) // 100; npair = w.count('Q')
    if cid not in best or npair > best[cid][0]: best[cid] = (npair, l)
for cid in sorted(best): sys.stdout.write(best[cid][1])
