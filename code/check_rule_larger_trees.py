# Larger trees: n=3 depth 3, n=4 depth 2, rare events. Uses the functions of check_rule_trees.py.
# Usage: python3 -I -B check_rule_larger_trees.py SEED NTREES   (needs mpmath)
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_rule_trees as P

def run(seed, count):
    rng = random.Random(seed)
    stats = {}
    for t in range(count):
        n, depth = rng.choice([(3, 3), (4, 2), (4, 1), (2, 4)])
        pE = rng.choice([0.03, 0.1, 0.3])
        nat = rng.random() < 0.5
        root = P.gen(rng, n, depth, pE, nature=nat, maxa=2, stop_early=0.1)
        order = None
        if rng.random() < 0.3:
            order = list(range(n)); rng.shuffle(order)
        res = P.check_tree(root, n, [], f"stress{seed}-{t}", do_mp=(n * depth <= 8), order=order)
        if res["p"] in (0, 1): continue
        for key in ("det", "rnd", "aggd", "aggr"):
            for k, v in res[key].items():
                stats[(key, n, k)] = max(stats.get((key, n, k), 0), v)
        stats[("bs", n)] = max(stats.get(("bs", n), 0), res["bs"])
        stats["count0<p<1"] = stats.get("count0<p<1", 0) + 1
    return stats

if __name__ == "__main__":
    s = run(int(sys.argv[1]), int(sys.argv[2]))
    for k in sorted(s, key=str): print(k, round(s[k], 6))
    print("ALL ASSERTIONS PASSED")
