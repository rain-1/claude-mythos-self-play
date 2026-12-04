"""merge.py out.npz in1.npz in2.npz ... — concatenate short-order files (already in increasing order)."""
import sys, numpy as np
out = sys.argv[1]
P = []; O = []; K = []
for f in sys.argv[2:]:
    d = np.load(f); P.append(d["p"]); O.append(d["ord"]); K.append(d["idx"])
P = np.concatenate(P); O = np.concatenate(O); K = np.concatenate(K)
assert (np.diff(P) > 0).all() and (np.diff(K) > 0).all()
np.savez(out, p=P, ord=O, idx=K)
print("merged", P.size, "primes up to", P[-1])
