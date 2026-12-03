"""m=7 spot tests with per-test output (run_cert.py prints only at the end).
usage: python run7.py SEED KIND(base|basehard|sym) TRIALS"""
import sys, time, random
sys.argv = [sys.argv[0], sys.argv[1], "7", "0"] + sys.argv[2:]
import run_cert as RC   # TRIALS=0: only import the generators
from lib61 import *
from cert61 import *
kind, trials = RC.sys.argv[4], int(RC.sys.argv[5])
rng = RC.rng
for _ in range(trials):
    t1 = time.time()
    m = 7
    if kind in ("base", "basehard"):
        fam, h = RC.random_submod(m)
        if kind == "basehard":
            fam = rng.choice(["lpx", "dicut", "conc", "huge"])
            h = {"lpx": lambda: RC.lp_extreme(m), "dicut": lambda: RC.dicut(m),
                 "conc": lambda: RC.concave_mod(m),
                 "huge": lambda: RC.plus(RC.dicut(m), RC.coverage(m), F(10) ** 30, F(1, 10 ** 12))}[fam]()
            h = RC.plus(h, RC.modular(m))
        hn = [v - h[0] for v in h]
        verts = [greedy_vertex(hn, m, rng.sample(range(m), m)) for _ in range(rng.randint(1, 4) if kind == 'base' else 8)]
        wts = [F(rng.randint(1, 5)) for _ in verts]
        b = [sum(w * v[i] for w, v in zip(wts, verts)) / sum(wts) for i in range(m)]
        Q, md = base_cert(hn, m, b)
        check(verify_base(hn, m, b, Q), f"BASE m=7 FAILED {fam}")
        Q2, val, Smin = sfm_cert(h, m)
        check(verify_min(h, m, Q2, val)[0], f"SFM m=7 FAILED {fam}")
        print(f"base+sfm m=7 {fam:5s} dimB={base_dim(hn, m)} facedim(b)={face_dim(hn, m, b)} |Q_base|={len(Q)} |Q_sfm|={len(Q2)} depth={md} {time.time()-t1:.0f}s PASS", flush=True)
    else:
        fam, f = RC.random_sym(m)
        Q, lam = symmetric_cert(f, m)
        check(verify_min(f, m, Q, lam, symmetric=True, nontrivial=True)[0], f"SYM n=7 FAILED {fam}")
        print(f"sym n=7 {fam:5s} |Q|={len(Q)} lam={lam} {time.time()-t1:.0f}s PASS", flush=True)
print("DONE7")
