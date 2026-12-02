# NL344-1: candidate-count probe at one column (CP-SAT enumeration, splitcore model) with progress and a cap.
# usage: python3 -I probe_col.py <npz> <B> <n> <mB> <mU> <y> <cap> <tlimit> [out_npz]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ortools.sat.python import cp_model
from splitcore import params, column_system
npz, bexpr, n, mB, mU, y, cap, tl = sys.argv[1:9]
n, mB, mU, y, cap, tl = int(n), int(mB), int(mU), int(y), int(cap), float(tl)
d = np.load(npz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+"))
p = params(n, mB, mU)
Nbar, idx, eqs = column_system(B, y, n, mB, mU)
m = cp_model.CpModel(); s = [m.NewBoolVar("") for _ in Nbar]
m.Add(sum(s) == p['kU'])
for terms, own, rhs in eqs:
    e = sum(s[t] for t in terms)
    if own is not None: e = e + mB * s[own]
    m.Add(e == rhs)
sols = []; t0 = time.time()
class CB(cp_model.CpSolverSolutionCallback):
    def on_solution_callback(self):
        sols.append(np.array([self.Value(v) for v in s], dtype=np.uint8))
        if len(sols) % 20000 == 0: print("  %d solutions at %.0fs" % (len(sols), time.time() - t0), flush=True)
        if len(sols) >= cap: self.StopSearch()
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
sv.parameters.max_time_in_seconds = tl
st = sv.StatusName(sv.Solve(m, CB()))
complete = st in ("OPTIMAL", "INFEASIBLE") and len(sols) < cap
print("y=%d vars=%d candidates=%d status=%s complete=%s %.1fs" % (y, len(Nbar), len(sols), st, complete, time.time() - t0), flush=True)
if len(sys.argv) > 9 and complete:
    N = B.shape[0]; out = np.zeros((len(sols), N), dtype=np.uint8)
    for r, v in enumerate(sols): out[r, np.array(Nbar)[v.astype(bool)]] = 1
    if len(out): out = out[np.lexsort(out.T[::-1])]
    np.savez_compressed(sys.argv[9], **{"y%d" % y: out})
