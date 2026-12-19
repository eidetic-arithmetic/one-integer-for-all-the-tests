"""Compile integer polynomial feasibility into a convex Markov initial set, in SMT-LIB.

Read {"variables": r, "terms": [[integer coefficient, [r exponents]], ...]} on stdin.
The output defines (allowed mu0 ... mu{2r+1}), with real arguments, for the
(2r+2)-state chain of the paper. Pass --closed for the compact convex body
and --sup for the sup-norm coefficient ball used by the formal proof.
The emitted formula is over real arithmetic only. No unbounded-time decision
call is made. This compiler needs only Python's standard library.
"""
import argparse
import json
import sys


def app(op, *args):
    if op in ("and", "or") and len(args) == 1:
        return str(args[0])
    return "(" + " ".join([op, *map(str, args)]) + ")"


def add(xs):
    return app("+", *xs) if len(xs) > 1 else xs[0] if xs else "0"


def mul(xs):
    return app("*", *xs) if len(xs) > 1 else xs[0] if xs else "1"


def integer(n):
    return str(n) if n >= 0 else app("-", -n)


def power(x, n):
    if n < 2:
        return x if n else "1"
    half = power(x, n // 2)
    factors = ["sq", "sq"] + ([x] if n % 2 else [])
    return f"(let ((sq {half})) {mul(factors)})"


def quantify(kind, names, formula):
    declarations = " ".join(f"({name} Real)" for name in names)
    return f"({kind} ({declarations}) {formula})"


def define(name, args, result, formula):
    declarations = " ".join(f"({arg} Real)" for arg in args)
    return f"(define-fun {name} ({declarations}) {result}\n  {formula})"


def names(prefix, n):
    return [f"{prefix}{i}" for i in range(n)]


def compile_source(data, closed=False, sup=False):
    if not isinstance(data, dict) or not isinstance(data.get("terms"), list):
        raise ValueError("expected a polynomial object with a list of terms")
    r = data.get("variables")
    if type(r) is not int or r < 1:
        raise ValueError("variables must be a positive integer")
    k, s = 2*r, 2*r+2
    u, x, y = (names(prefix, r) for prefix in ("u", "x", "y"))
    c, mu = names("c", k+1), names("mu", s)
    terms = []
    for term in data["terms"]:
        if not isinstance(term, list) or len(term) != 2:
            raise ValueError("expected each term to be [coefficient, exponents]")
        a, exps = term
        if (type(a) is not int or not isinstance(exps, list) or len(exps) != r
                or any(type(e) is not int or e < 0 for e in exps)):
            raise ValueError("invalid sparse polynomial term")
        terms.append(mul([integer(a)] + [power(v,e) for v,e in zip(u,exps) if e]))
    script = ["(set-logic NRA)", define("inputF", u, "Real", add(terms))]
    decoded = [app("-", x[0], r+3)] + [app("-", x[i], x[i-1], r+3) for i in range(1,r)]
    half = "(/ 1 2)"
    box = app("and", *[app("<=", app("-", v, "eta"), w, app("+", v, "eta")) for v,w in zip(y,x)])
    pred = app("and", *[app(">", value, app("-", half)) for value in decoded],
               app("<", app("-", half), app("inputF", *decoded), half))
    adm = app("and", app(">", y[0], 0), app("<", 0,"eta","(/ 1 4)"),
              *[app(">", app("-", y[i], y[i-1]), 1) for i in range(1,r)],
              app(">", app("*", "ampl", power("eta", k)), r+1),
              quantify("forall", x, app("=>", box, pred)))
    script.append(define("admissible", y+["eta","ampl"], "Bool", adm))
    factors = [power(app("-", "t", v),2) for v in y]
    script.append(define("window", ["t"]+y+["ampl"], "Real", app("-", 1, mul(["ampl"]+factors))))
    poly = c[-1]
    for a in reversed(c[:-1]):
        poly = app("+", a, app("*", "t", poly))
    script.append(define("poly", ["t"]+c, "Real", poly))
    # Convex hull of the generators and zero is their conic hull since
    # every generator may be positively rescaled. Allow zero coefficients.
    slots = k+2
    real_vars, tests, signals, leading = [], [], [], [c[-1]]
    for i in range(slots):
        w, a, e = f"w{i}", f"a{i}", f"e{i}"
        centers = names(f"y{i}_", r)
        real_vars += [w,a,e]+centers
        tests.append(app("or", app("=",w,0), app("and", app(">",w,0), app("admissible",*centers,e,a))))
        signals.append(app("*", w, app("window","t",*centers,a)))
        leading.append(app("*", w, a))
    tests.append(app("<", add(leading), 0))
    tests.append(quantify("forall", ["t"], app("=>", app(">=","t",0), app("<",app("poly","t",*c),add(signals)))))
    radius_denom = 2*s*(k+1)
    def in_ball(arguments, relation):
        squares = [app("*",v,v) for v in arguments]
        if sup:
            return app("and", *[app(relation,app("*",radius_denom**2,q),1) for q in squares])
        return app(relation,app("*",radius_denom**2,add(squares)),1)

    ball = in_ball(c, "<")
    script.append(define("interior",c,"Bool",app("and",ball,quantify("exists",real_vars,app("and",*tests)))))
    coords = [app("-",v,app("/",1,s)) for v in mu[:-1]]
    membership = app("interior", *coords)
    if closed:
        d = names("d",k+1)
        dist = add([power(app("-",v,z),2) for v,z in zip(d,coords)])
        near = quantify("exists",d,app("and",app("interior",*d),app("<",dist,app("*","eps","eps"))))
        membership = quantify("forall",["eps"],app("=>",app(">","eps",0),near))
    # These implied bounds allow quick rejection without expanding the quantifiers.
    tests = [app("=",add(mu),1), *[app(">",v,0) for v in mu],
             in_ball(coords, "<=" if closed else "<"), membership]
    script.append(define("allowed",mu,"Bool",app("and",*tests)))
    return "\n".join(script)+"\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--closed",action="store_true", help="take the compact closure")
    cli.add_argument("--sup",action="store_true", help="use a sup-norm bound on coefficients")
    args = cli.parse_args()
    try:
        print(compile_source(json.load(sys.stdin),args.closed,args.sup),end="")
    except ValueError as exc:
        cli.error(str(exc))
