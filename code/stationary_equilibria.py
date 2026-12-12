"""Enumerate all stationary discounted Nash equilibria of the quitting game of Proposition 12.

Exact coefficients with sympy for rational c, delta; real roots to 50 digits, verified.
Usage: python3 -I -B stationary_equilibria.py [c]   (needs sympy)
Game: players 0,1,2; solo quit of j: j gets a, j+1 gets D, j+2 gets b;
pair quit {j,j+1}: j gets a, j+1 gets b, j+2 gets D; triple: S/3 each; nobody quits: stay live (reward 0).
Normalized discounted payoff with hazard delta, beta=1-delta: quitting at stage t (T=t live stages)
pays beta^T * terminal reward.  d = E beta^T.

For player i facing stationary p_{-i}:
  Q_i  = beta * E[r_i(B u {i})]                   (quit now)
  K_i  = beta*E[r_i(B); B nonempty]/(1-beta*pi(B empty))   (continue forever)
Stationary p is an equilibrium iff for each i:
  0<p_i<1 => Q_i = K_i ; p_i = 1 => Q_i >= K_i ; p_i = 0 => Q_i <= K_i.
(One-shot deviation principle in the discounted MDP of player i.)
"""
import itertools, sys
import sympy as sp

def rows(a, b, D, S):
    R = {}
    for A in itertools.product((0, 1), repeat=3):
        k = sum(A)
        if k == 0:
            continue
        if k == 3:
            R[A] = (S / 3,) * 3
            continue
        r = [None] * 3
        if k == 1:
            j = A.index(1)
            r[j], r[(j + 1) % 3], r[(j + 2) % 3] = a, D, b
        else:
            # pair {j, j+1} where j+2 is the nonquitter
            m = A.index(0)
            j = (m + 1) % 3
            r[j], r[(j + 1) % 3], r[m] = a, b, D
        R[A] = tuple(r)
    return R

def setup(c, delta):
    a, b = sp.Rational(1), sp.Rational(1, 2)
    S = 3 * a / c
    D = S - a - b
    assert 0 < b < a < D
    R = rows(a, b, D, S)
    for A, r in R.items():
        assert sum(r) == S and min(r) > 0
    beta = 1 - delta
    p = sp.symbols('p0:3')
    def prob(A, excl=None):
        e = sp.Integer(1)
        for j in range(3):
            if j == excl:
                continue
            e *= p[j] if A[j] else (1 - p[j])
        return e
    Q, K, Hpoly = [], [], []
    for i in range(3):
        q = 0
        num = 0
        stay = 0
        for B in itertools.product((0, 1), repeat=3):
            if B[i] == 1:
                continue
            pr = prob(B, excl=i)
            Bq = list(B); Bq[i] = 1; Bq = tuple(Bq)
            q += pr * R[Bq][i]
            if sum(B) == 0:
                stay = pr
            else:
                num += pr * R[B][i]
        Qi = beta * q
        Ki = beta * num / (1 - beta * stay)
        Q.append(sp.expand(Qi)); K.append(Ki)
        Hpoly.append(sp.expand(Qi * (1 - beta * stay) - beta * num))  # sign(H) = sign(Q-K)
    return p, Q, K, Hpoly, R, a, b, D, S, beta

def value(pv, R, beta):
    stay = 1
    for j in range(3):
        stay *= (1 - pv[j])
    V = [0, 0, 0]
    for A, r in R.items():
        pr = 1
        for j in range(3):
            pr *= pv[j] if A[j] else (1 - pv[j])
        for i in range(3):
            V[i] += pr * r[i]
    den = 1 - beta * stay
    V = [beta * v / den for v in V]
    h = 1 - stay
    d = beta * h / den
    return V, d

def _uroots(expr, v):
    P = sp.Poly(expr, v)
    if P.degree() <= 0:
        return None if P.is_zero else []
    out = []
    for r in P.nroots(n=50, maxsteps=500):
        re_, im_ = sp.re(r), sp.im(r)
        if abs(im_) < sp.Float('1e-35'):
            out.append(sp.Float(re_, 50))
    return out

def solve_interior(eqs, vars_):
    """Real solutions in (0,1)^m via resultants + back-substitution (numeric, 50 digits), verified."""
    eqs = [sp.expand(e) for e in eqs]
    m = len(vars_)
    if m == 0:
        return [dict()]
    if any(e == 0 for e in eqs):
        return ['continuum']
    cands = []
    if m == 1:
        r = _uroots(eqs[0], vars_[0])
        cands = [{vars_[0]: x} for x in r]
    elif m == 2:
        x, y = vars_
        res = sp.resultant(eqs[0], eqs[1], y)
        if sp.expand(res) == 0:
            return ['continuum?']
        for xv in _uroots(res, x):
            for e in eqs:
                ys = _uroots(e.subs(x, xv), y)
                if ys is None: continue
                for yv in ys:
                    cands.append({x: xv, y: yv})
                break
    else:
        x, y, z = vars_
        # eqs[0] in (y,z), eqs[1] in (x,z), eqs[2] in (x,y)
        R1 = sp.expand(sp.resultant(eqs[1], eqs[2], x))  # in y,z
        R2 = sp.expand(sp.resultant(eqs[0], R1, z))      # in y
        if R2 == 0:
            return ['continuum?']
        for yv in _uroots(R2, y):
            zs = _uroots(eqs[0].subs(y, yv), z) or []
            for zv in zs:
                xs = _uroots(eqs[2].subs(y, yv), x) or []
                for xv in xs:
                    cands.append({x: xv, y: yv, z: zv})
    sols = []
    for s in cands:
        if all(0 < s[v] < 1 for v in vars_) and all(abs(sp.N(e.subs(s), 50)) < sp.Float('1e-30') for e in eqs):
            if not any(all(abs(s[v]-t[v]) < 1e-25 for v in vars_) for t in sols):
                sols.append(s)
    return sols

def enumerate_eq(c, delta):
    p, Q, K, H, R, a, b, D, S, beta = setup(c, delta)
    found = []
    for pattern in itertools.product(('0', '1', 'i'), repeat=3):
        fixed = {p[j]: (0 if pattern[j] == '0' else 1) for j in range(3) if pattern[j] != 'i'}
        ivars = [p[j] for j in range(3) if pattern[j] == 'i']
        eqs = [H[j].subs(fixed) for j in range(3) if pattern[j] == 'i']
        sols = solve_interior(eqs, ivars)
        for s in sols:
            if isinstance(s, str):
                found.append((pattern, s, None, None)); continue
            full = dict(fixed); full.update(s)
            pv = [full[p[j]] for j in range(3)]
            Hv = [sp.N(H[j].subs(full), 30) for j in range(3)]
            ok = True
            for j in range(3):
                if pattern[j] == '1' and Hv[j] < -1e-25: ok = False
                if pattern[j] == '0' and Hv[j] > 1e-25: ok = False
            if ok:
                V, d = value([sp.N(x, 40) for x in pv], R, beta)
                found.append((pattern, [sp.N(x, 15) for x in pv], [sp.N(v, 15) for v in V], sp.N(d, 15)))
    return found

if __name__ == '__main__':
    cs = [sp.Rational(1, 100), sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4), sp.Rational(99, 100)]
    deltas = [sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 1000), sp.Rational(1, 10000)]
    if len(sys.argv) > 1:
        cs = [sp.Rational(sys.argv[1])]
    for c in cs:
        for dl in deltas:
            eqs = enumerate_eq(c, dl)
            print(f'c={c} delta={dl}: {len(eqs)} stationary equilibria')
            for e in eqs:
                print('   pattern', ''.join(e[0]), 'p=', e[1], 'V=', e[2], 'd=', e[3])
        print(f'   target: d -> c = {float(c)}, V -> a = 1')
        sys.stdout.flush()
