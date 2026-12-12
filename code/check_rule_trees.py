# Separate check of Theorem 1, Propositions 2-4 and Corollary 5 of
# "Identifying a Deviator in a Coalition" on random and designed finite trees.
# Written separately from verify_attribution.py and shares no code with it.
# Usage: python3 -I -B check_rule_trees.py SEED NTREES   (needs mpmath)
# Exact arithmetic (fractions) for the rule, labels and false-blame probabilities;
# mpmath (60 digits) only for the supermartingale checks that involve D_0^{|J|/n}.
#
# Model: finite tree of public histories. At a live node h each player i has a finite
# action list with reference law x_i(.|h) (zeros allowed), then nature draws z from
# q(.|h,a) (zeros allowed). Leaves are terminal; E is a set of leaves.
# Coalition C: at each node picks a joint action (pure; any action, also off-support).
# Worst case over all coalition strategies: the false-blame probability is linear in
# the coalition's (correlated, history-dependent) mixed strategy, which is a mixture of
# pure adaptive joint plans; so the max is attained by a pure plan, and backward
# induction over the public tree (an MDP for the coalition) computes it exactly.
import itertools, random, sys
from fractions import Fraction as F
from math import ceil, log2
import mpmath as mp
mp.mp.dps = 60

class Node:
    __slots__ = ("term", "inE", "acts", "x", "q", "child", "PE", "PEa", "id")

NODE_ID = [0]

def rand_prob(rng, m, zero_ok=True):
    # random rational distribution on m points, some zeros allowed (at least one positive)
    while True:
        w = [rng.choice([0, 0, 1, 1, 2, 3, 5]) if zero_ok else rng.choice([1, 2, 3, 5]) for _ in range(m)]
        if sum(w) > 0:
            s = sum(w)
            return [F(v, s) for v in w]

def gen(rng, n, depth, pE, nature=True, maxa=2, stop_early=0.15):
    nd = Node(); nd.id = NODE_ID[0]; NODE_ID[0] += 1
    if depth == 0 or (rng.random() < stop_early and depth < 3):
        nd.term = True; nd.inE = rng.random() < pE
        return nd
    nd.term = False
    nd.acts = [list(range(rng.randint(1, maxa))) for _ in range(n)]
    nd.x = [dict(zip(A, rand_prob(rng, len(A)))) for A in nd.acts]
    nd.q = {}; nd.child = {}
    for a in itertools.product(*nd.acts):
        m = rng.randint(1, 2) if nature else 1
        nd.q[a] = dict(zip(range(m), rand_prob(rng, m)))
        for z in range(m):
            nd.child[(a, z)] = gen(rng, n, depth - 1, pE, nature, maxa, stop_early)
    return nd

def comp_PE(nd):
    if nd.term:
        nd.PE = F(1) if nd.inE else F(0); return nd.PE
    nd.PEa = {}
    for a in itertools.product(*nd.acts):
        s = F(0)
        for z, qz in nd.q[a].items():
            v = comp_PE(nd.child[(a, z)])
            s += qz * v
        nd.PEa[a] = s
    tot = F(0)
    for a in itertools.product(*nd.acts):
        w = F(1)
        for i, ai in enumerate(a): w *= nd.x[i][ai]
        tot += w * nd.PEa[a]
    nd.PE = tot
    return tot

def PEpart(nd, pre):
    # reference P(E | h, a_<=len(pre)) : sum over later coordinates with reference law
    n = len(nd.acts); m = len(pre)
    s = F(0)
    for rest in itertools.product(*nd.acts[m:]):
        w = F(1)
        for j, aj in enumerate(rest): w *= nd.x[m + j][aj]
        s += w * nd.PEa[tuple(pre) + rest]
    return s

# ---------- the rule (Theorem 1) -------------------------------------------------------
# state along a path: X (relative accounts, nature excluded, Fractions), Nat (product of D_0),
# frozen flag, viol (first violator label or None), supported flag.
def leaves_with_accounts(root, n, order=None):
    """Yield (leaf, path, X, Nat, viol) for every leaf; path = list of (node, a, z)."""
    if order is None: order = list(range(n))
    out = {}
    def rec(nd, X, Nat, frozen, viol):
        if nd.term:
            out[nd.id] = (nd, X, Nat, viol, frozen); return
        for a in itertools.product(*nd.acts):
            for z in nd.q[a]:
                if nd.q[a][z] == 0:
                    mark_unreach(nd.child[(a, z)]); continue
                X2 = list(X); Nat2 = Nat; fr = frozen; v2 = viol
                # support violation check in the fixed order
                if v2 is None:
                    for i in order:
                        if nd.x[i][a[i]] == 0:
                            v2 = i; break
                if not fr and nd.PE == 0:
                    fr = True
                if not fr:
                    pre = []
                    prev = nd.PE
                    stop_stage = False
                    for i in order:
                        if nd.x[i][a[i]] == 0:
                            # first support violation: keep earlier factors of this stage, then freeze
                            # (labels are the same as with the text's convention of freezing the whole stage)
                            fr = True; stop_stage = True; break
                        pre_i = pre + [a[i]]
                        # coordinates processed in 'order'; PEpart needs prefix in index order
                        cur = PEpart_order(nd, order, pre_i)
                        if prev == 0:
                            break  # cannot happen when not frozen
                        D = cur / prev
                        X2[i] *= D
                        pre = pre_i; prev = cur
                        if cur == 0:
                            fr = True; stop_stage = True; break  # zero factor, rest one, freeze
                    if not stop_stage:
                        child = nd.child[(a, z)]
                        D0 = child.PE / nd.PEa[a]
                        Nat2 = Nat * D0
                        if child.PE == 0:
                            fr = True
                    # (q(z|a)=0 branches are unreachable; skip their contribution via weights)
                rec(nd.child[(a, z)], X2, Nat2, fr, v2)
    def mark_unreach(nd):
        if nd.term:
            out[nd.id] = (nd, None, None, "unreachable", True); return
        for ch in nd.child.values(): mark_unreach(ch)
    rec(root, [F(1)] * n, F(1), False, None)
    return out

def PEpart_order(nd, order, pre):
    # P(E | h, a_{order[0..m-1]} = pre) under the reference law of the other coordinates
    m = len(pre); fixed = dict(zip(order[:m], pre))
    free = [j for j in range(len(nd.acts)) if j not in fixed]
    s = F(0)
    for rest in itertools.product(*[nd.acts[j] for j in free]):
        a = [None] * len(nd.acts)
        for j, v in fixed.items(): a[j] = v
        w = F(1)
        for j, v in zip(free, rest): a[j] = v; w *= nd.x[j][v]
        s += w * nd.PEa[tuple(a)]
    return s

def labels(acc, n, p):
    """det label and randomized weights at each E-leaf. Also checks identity (1)."""
    det = {}; rnd = {}; info = {"supportedE": 0, "violE": 0}
    for lid, (nd, X, Nat, viol, frozen) in acc.items():
        if not nd.inE: continue
        if viol == "unreachable": continue
        if viol is not None:
            det[lid] = viol; w = [F(0)] * n; w[viol] = F(1); rnd[lid] = w
            info["violE"] += 1
        else:
            prod = F(1)
            for v in X: prod *= v
            assert prod * Nat == 1 / p, ("identity (1) fails", prod * Nat, 1 / p)
            assert all(v > 0 for v in X)
            m = max(X); det[lid] = X.index(m)
            s = sum(X); rnd[lid] = [v / s for v in X]
            info["supportedE"] += 1
    return det, rnd, info

# ---------- worst case over coalition strategies --------------------------------------
def worst(root, n, C, f, zero=F(0)):
    """max over pure adaptive coalition plans of E[f(leaf)] (f: leaf id -> value)."""
    C = sorted(C); I = [i for i in range(n) if i not in C]
    def V(nd):
        if nd.term: return f.get(nd.id, zero)
        best = None
        for aC in itertools.product(*[nd.acts[i] for i in C]):
            tot = zero
            for aI in itertools.product(*[[b for b in nd.acts[i] if nd.x[i][b] > 0] for i in I]):
                w = F(1)
                for i, b in zip(I, aI): w *= nd.x[i][b]
                a = [None] * n
                for i, b in zip(C, aC): a[i] = b
                for i, b in zip(I, aI): a[i] = b
                a = tuple(a)
                for z, qz in nd.q[a].items():
                    if qz == 0: continue
                    tot += (w * qz) * V(nd.child[(a, z)]) if not isinstance(zero, mp.mpf) else mp.mpf(w.numerator) / w.denominator * mp.mpf(qz.numerator) / qz.denominator * V(nd.child[(a, z)])
            if best is None or tot > best: best = tot
        return best
    return V(root)

def enum_pure_plans_max(root, n, C, f):
    """Brute force: enumerate ALL pure adaptive coalition plans (assignment of a joint action at
    every live node) -- only for tiny trees -- to validate the backward induction."""
    nodes = []
    def coll(nd):
        if nd.term: return
        nodes.append(nd)
        for ch in nd.child.values(): coll(ch)
    coll(root)
    C = sorted(C); I = [i for i in range(n) if i not in C]
    choices = [list(itertools.product(*[nd.acts[i] for i in C])) for nd in nodes]
    best = None
    for plan in itertools.product(*choices):
        pl = {nd.id: c for nd, c in zip(nodes, plan)}
        def V(nd):
            if nd.term: return f.get(nd.id, F(0))
            aC = pl[nd.id]; tot = F(0)
            for aI in itertools.product(*[nd.acts[i] for i in I]):
                w = F(1)
                for i, b in zip(I, aI): w *= nd.x[i][b]
                if w == 0: continue
                a = [None] * n
                for i, b in zip(C, aC): a[i] = b
                for i, b in zip(I, aI): a[i] = b
                a = tuple(a)
                for z, qz in nd.q[a].items():
                    tot += w * qz * V(nd.child[(a, z)])
            return tot
        v = V(root)
        if best is None or v > best: best = v
    return best

def le_root(val, p, k, c=1, h=1):
    """exact test of val <= h^{k/(k+1)} p^{1/(k+1)} / c   <=>  (c*val)^{k+1} <= h^k p"""
    return (c * val) ** (k + 1) <= F(h) ** k * p

def ratio(val, p, k, c=1, h=1):
    b = (float(h) ** (k / (k + 1))) * float(p) ** (1 / (k + 1)) / c
    return float(val) / b if b > 0 else (0.0 if val == 0 else float("inf"))

# ---------- binary search variant (single deviator) -----------------------------------
def bs_labels(root, n, p):
    """Balanced binary search: at a suspect set S split into G (first half) and S\\G; account of G =
    product of Q(a_G|h)/x_G(a_G|h) with G processed first; choose G iff account^2 >= 1/p."""
    acc = {}
    def rec(nd, path, viol):
        if nd.term:
            acc[nd.id] = (nd, list(path), viol); return
        for a in itertools.product(*nd.acts):
            v2 = viol
            if v2 is None:
                for i in range(n):
                    if nd.x[i][a[i]] == 0: v2 = i; break
            for z in nd.q[a]:
                if nd.q[a][z] == 0: continue
                rec(nd.child[(a, z)], path + [(nd, a)], v2)
    rec(root, [], None)
    lab = {}
    for lid, (nd, path, viol) in acc.items():
        if not nd.inE: continue
        if viol is not None: lab[lid] = viol; continue
        S = list(range(n))
        while len(S) > 1:
            G = S[: (len(S) + 1) // 2]
            FG = F(1)
            for (hd, a) in path:
                # Q(a_G|h)/x_G(a_G|h) = P(E|h,a_G)/P(E|h)
                fixed = {i: a[i] for i in G}
                free = [j for j in range(n) if j not in fixed]
                s = F(0)
                for rest in itertools.product(*[hd.acts[j] for j in free]):
                    aa = [None] * n
                    for j, vv in fixed.items(): aa[j] = vv
                    w = F(1)
                    for j, vv in zip(free, rest): aa[j] = vv; w *= hd.x[j][vv]
                    s += w * hd.PEa[tuple(aa)]
                FG *= s / hd.PE
            S = G if FG * FG >= 1 / p else S[(len(S) + 1) // 2:]
        lab[lid] = S[0]
    return lab

# ---------- one full check of a tree --------------------------------------------------
def check_tree(root, n, report, tag, do_mp=True, order=None):
    p = comp_PE(root)
    acc = leaves_with_accounts(root, n, order)
    res = {"tag": tag, "n": n, "p": p}
    if p == 0:
        # finite tree, p = 0: every E-leaf must carry a violation label
        for lid, (nd, X, Nat, viol, fr) in acc.items():
            if nd.inE:
                # reachable E leaf with p=0 under some coalition must have a violator; check
                pass
        det = {lid: v[3] for lid, v in acc.items() if v[0].inE}
        for k in range(n):
            for C in itertools.combinations(range(n), k):
                for i in range(n):
                    if i in C: continue
                    f = {lid: F(1) for lid, l in det.items() if l == i}
                    w = worst(root, n, C, f)
                    assert w == 0, ("p=0 false blame", tag, C, i, w)
        report.append((tag, "p=0", "ok"))
        return res
    det, rnd, info = labels(acc, n, p)
    worst_ratio_det = {}; worst_ratio_rnd = {}; agg_det = {}; agg_rnd = {}
    for k in range(n):
        for C in itertools.combinations(range(n), k):
            I = [i for i in range(n) if i not in C]
            for i in I:
                fd = {lid: F(1) for lid, l in det.items() if l == i}
                fr = {lid: w[i] for lid, w in rnd.items() if w[i] != 0}
                wd = worst(root, n, C, fd); wr = worst(root, n, C, fr)
                assert le_root(wd, p, k), ("DET BOUND FAILS", tag, C, i, wd, p)
                assert le_root(wr, p, k, c=k + 1), ("RND BOUND FAILS", tag, C, i, wr, p)
                assert wr <= wd or True
                # p^{1/n}/n remark
                assert (n * wr) ** n <= p, ("p^{1/n}/n FAILS", tag, C, i, wr, p)
                worst_ratio_det[k] = max(worst_ratio_det.get(k, 0), ratio(wd, p, k))
                worst_ratio_rnd[k] = max(worst_ratio_rnd.get(k, 0), ratio(wr, p, k, c=k + 1))
            h = len(I)
            fa = {lid: F(1) for lid, l in det.items() if l in I}
            fra = {lid: sum(w[i] for i in I) for lid, w in rnd.items()}
            wa = worst(root, n, C, fa); wra = worst(root, n, C, fra)
            assert le_root(wa, p, k, h=h), ("AGG DET FAILS", tag, C, wa, p)
            assert le_root(wra, p, k, c=k + 1, h=h), ("AGG RND FAILS", tag, C, wra, p)
            agg_det[k] = max(agg_det.get(k, 0), ratio(wa, p, k, h=h))
            agg_rnd[k] = max(agg_rnd.get(k, 0), ratio(wra, p, k, c=k + 1, h=h))
            if k == 0:
                assert wa == p and wra == p
            if do_mp:
                # supermartingale (2) at the horizon for J = I and J = {i}; and E[Y_i 1_{E,supp}] <= 1
                pm = mp.mpf(p.numerator) / p.denominator
                def XJ(J, onlyE=False):
                    out = {}
                    for lid, (nd, X, Nat, viol, frz) in acc.items():
                        if onlyE and not (nd.inE and viol is None): continue
                        if viol == "unreachable": continue
                        v = mp.mpf(1)
                        for j in J: v *= mp.mpf(X[j].numerator) / X[j].denominator
                        v *= (mp.mpf(Nat.numerator) / Nat.denominator) ** (mp.mpf(len(J)) / n)
                        out[lid] = v
                    return out
                Js = [tuple(I)] + [(i,) for i in I]
                for J in Js:
                    if not J: continue
                    m = worst(root, n, C, XJ(J), zero=mp.mpf(0))
                    assert m <= 1 + mp.mpf(10) ** -40, ("SUPERMART FAILS", tag, C, J, m)
                    res.setdefault("maxXJ", 0); res["maxXJ"] = max(res["maxXJ"], float(m))
                if k >= 1:
                    XI = XJ(I, True)
                    for i in I:
                        Xi = XJ((i,), True)
                        Y = {lid: Xi[lid] ** (mp.mpf(k) / (k + 1)) * XI[lid] ** (mp.mpf(1) / (k + 1)) for lid in Xi}
                        m = worst(root, n, C, Y, zero=mp.mpf(0))
                        assert m <= 1 + mp.mpf(10) ** -40, ("Y FAILS", tag, C, i, m)
    # binary search, single deviator
    bl = bs_labels(root, n, p)
    L = ceil(log2(n))
    bs_worst = 0
    for j in range(n):
        f = {lid: F(1) for lid, l in bl.items() if l != j}
        w = worst(root, n, (j,), f)
        assert (w / L) ** 2 <= p, ("BINARY SEARCH FAILS", tag, j, w, p)
        bs_worst = max(bs_worst, float(w) / (L * float(p) ** 0.5))
    res.update(dict(info=info, det=worst_ratio_det, rnd=worst_ratio_rnd, aggd=agg_det, aggr=agg_rnd, bs=bs_worst))
    report.append(res)
    return res

# ---------- designed trees -------------------------------------------------------------
def leaf(inE):
    nd = Node(); nd.id = NODE_ID[0]; NODE_ID[0] += 1; nd.term = True; nd.inE = inE; return nd

def live(acts, x, q, childfun):
    nd = Node(); nd.id = NODE_ID[0]; NODE_ID[0] += 1; nd.term = False
    nd.acts = acts; nd.x = x; nd.q = {}; nd.child = {}
    for a in itertools.product(*acts):
        nd.q[a] = q(a)
        for z in nd.q[a]: nd.child[(a, z)] = childfun(a, z)
    return nd

def sharp_example(n, k, r):
    # k+1 choosers produce 1 w.p. r; the other n-k-1 have one action; E = all ones
    acts = [[0, 1] if i <= k else [0] for i in range(n)]
    x = [({0: 1 - r, 1: r} if i <= k else {0: F(1)}) for i in range(n)]
    return live(acts, x, lambda a: {0: F(1)}, lambda a, z: leaf(all(a[i] == 1 for i in range(k + 1))))

def random_walk_tree(N, start=1):
    # two players alternate +-1 steps (A odd, B even), fair coins; E = walk never hits 0 within N steps
    def node(t, pos):
        if pos == 0: return leaf(False)
        if t == N: return leaf(True)
        mover = t % 2
        acts = [[-1, 1] if i == mover else [0] for i in range(2)]
        x = [({-1: F(1, 2), 1: F(1, 2)} if i == mover else {0: F(1)}) for i in range(2)]
        return live(acts, x, lambda a: {0: F(1)}, lambda a, z: node(t + 1, pos + a[mover]))
    return node(0, start)

def main():
    report = []
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ntrees = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    rng = random.Random(seed)
    # 0. validate backward induction against brute force on tiny trees
    nval = 0
    for t in range(40):
        n = 2
        root = gen(rng, n, 2, 0.4, nature=rng.random() < 0.5, maxa=2, stop_early=0.3)
        p = comp_PE(root)
        acc = leaves_with_accounts(root, n)
        if p == 0: continue
        det, rnd, info = labels(acc, n, p)
        nlive = [0]
        def cnt(nd):
            if nd.term: return
            nlive[0] += 1
            for ch in nd.child.values(): cnt(ch)
        cnt(root)
        if nlive[0] > 7: continue
        for C in [(0,), (1,)]:
            i = 1 - C[0]
            f = {lid: F(1) for lid, l in det.items() if l == i}
            a = worst(root, n, C, f); b = enum_pure_plans_max(root, n, C, f)
            assert a == b, ("DP != brute force", a, b)
            nval += 1
    print("backward induction == brute-force enumeration of pure adaptive plans on", nval, "cases")
    # 1. sharpness examples: worst false blame equals the bound exactly
    for n in (2, 3, 4):
        for k in range(1, n):
            for r in (F(1, 3), F(1, 10)):
                root = sharp_example(n, k, r)
                p = comp_PE(root); assert p == r ** (k + 1)
                acc = leaves_with_accounts(root, n); det, rnd, info = labels(acc, n, p)
                best_det = F(0); best_rnd = F(0)
                for C in itertools.combinations(range(n), k):
                    for i in range(n):
                        if i in C: continue
                        best_det = max(best_det, worst(root, n, C, {lid: F(1) for lid, l in det.items() if l == i}))
                        best_rnd = max(best_rnd, worst(root, n, C, {lid: w[i] for lid, w in rnd.items()}))
                print(f"sharp example n={n} k={k} r={r}: p={p}, worst det={best_det} (bound p^(1/(k+1))={r}),"
                      f" worst rnd={best_rnd} (bound {r}/{k+1}={r/(k+1)}, lower bound r/n={r/n})")
                assert best_det == r and r / n <= best_rnd <= r / (k + 1)
    # 2. random-walk mini example (Alon et al. 1D, finite horizon)
    for N in (4, 6, 8, 10):
        root = random_walk_tree(N)
        res = check_tree(root, 2, report, f"rw N={N}", do_mp=True)
        print(f"random walk N={N}: p={res['p']} ~ {float(res['p']):.4f}; worst det/sqrt(p) k=1: {res['det'][1]:.4f};"
              f" binary-search wrong/sqrt(p): {res['bs']:.4f}")
    # 3. random trees
    cnt = {"p0": 0, "pos": 0}
    worst_seen = {}
    for t in range(ntrees):
        n = rng.choice([2, 2, 3, 3, 3])
        depth = rng.choice([1, 2, 2, 3]) if n == 2 else rng.choice([1, 2, 2])
        pE = rng.choice([0.05, 0.1, 0.25, 0.5, 0.8])
        nat = rng.random() < 0.6
        root = gen(rng, n, depth, pE, nature=nat, maxa=2 if n == 3 else rng.choice([2, 3]))
        order = None
        if rng.random() < 0.3:
            order = list(range(n)); rng.shuffle(order)
        res = check_tree(root, n, report, f"rand{t}", do_mp=(n == 2 or depth <= 2), order=order)
        if res["p"] == 0: cnt["p0"] += 1; continue
        cnt["pos"] += 1
        tag = "p=1" if res["p"] == 1 else "p<1"
        cnt[tag] = cnt.get(tag, 0) + 1
        cnt[("n", n, tag)] = cnt.get(("n", n, tag), 0) + 1
        if res["info"]["violE"] > 0: cnt["trees with E-leaves reachable only by support violation"] = cnt.get("trees with E-leaves reachable only by support violation", 0) + 1
        for key in ("det", "rnd", "aggd", "aggr"):
            for k, v in res[key].items():
                worst_seen[(key, k, tag)] = max(worst_seen.get((key, k, tag), 0), v)
        worst_seen["bs"] = max(worst_seen.get("bs", 0), res["bs"])
        worst_seen["maxXJ"] = max(worst_seen.get("maxXJ", 0), res.get("maxXJ", 0))
    print("random trees:", cnt)
    print("largest (worst false blame)/(bound) seen, by (rule,k):")
    for key in sorted(worst_seen, key=str):
        print("  ", key, round(worst_seen[key], 6))
    print("ALL ASSERTIONS PASSED")

if __name__ == "__main__":
    main()
