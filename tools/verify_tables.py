"""Re-evaluate the symbolic names of the tables with mpmath and compare
with the stored 110-digit values (sanity check of the extraction)."""
import json
import re
import sys

import mpmath as mp

mp.mp.dps = 60


def fresnelf(x):
    C, S = mp.fresnelc(x), mp.fresnels(x)
    t = mp.pi * x * x / 2
    return (mp.mpf(1) / 2 - S) * mp.cos(t) - (mp.mpf(1) / 2 - C) * mp.sin(t)


def fresnelg(x):
    C, S = mp.fresnelc(x), mp.fresnels(x)
    t = mp.pi * x * x / 2
    return (mp.mpf(1) / 2 - C) * mp.cos(t) + (mp.mpf(1) / 2 - S) * mp.sin(t)


class _Gamma:
    """Maple 'gamma' = Euler constant, 'gamma(n)' = Stieltjes constant."""
    def __call__(self, n):
        return mp.stieltjes(int(n))


def GAMMA(a, x=None):
    return mp.gamma(a) if x is None else mp.gammainc(a, x)


def Psi(a, x=None):
    return mp.digamma(a) if x is None else mp.psi(int(a), x)


def Zeta(a, s=None):
    return mp.zeta(a) if s is None else mp.zeta(s, 1, int(a))


def Ei(a, x=None):
    return mp.ei(a) if x is None else mp.expint(int(a), x)


def Airy(f):
    def g(a, x=None):
        return f(a) if x is None else f(x, derivative=int(a))
    return g


NS = {
    "mpf": mp.mpf, "Pi": mp.pi, "exp": mp.exp, "ln": mp.log, "log": mp.log,
    "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "csc": mp.csc,
    "sinh": mp.sinh, "cosh": mp.cosh, "tanh": mp.tanh, "arctan": mp.atan,
    "Catalan": mp.catalan, "GAMMA": GAMMA, "lnGAMMA": mp.loggamma,
    "Psi": Psi, "Zeta": Zeta, "polylog": mp.polylog,
    "LambertW": mp.lambertw, "Ei": Ei,
    "BesselI": mp.besseli, "BesselJ": mp.besselj, "BesselK": mp.besselk,
    "BesselY": mp.bessely,
    "FresnelC": mp.fresnelc, "FresnelS": mp.fresnels,
    "Fresnelf": fresnelf, "Fresnelg": fresnelg,
    "AiryAi": Airy(mp.airyai), "AiryBi": Airy(mp.airybi),
    "Si": mp.si, "Ci": mp.ci, "Shi": mp.shi, "Chi": mp.chi,
    "Ssi": lambda x: mp.si(x) - mp.pi / 2,
    "hypergeom": lambda a, b, z: mp.hyper(a, b, z),
    "RiemannZero": lambda n: mp.zetazero(int(n)).imag,
    "BesselJZeros": lambda v, n: mp.besseljzero(v, int(n)),
    "BesselYZeros": lambda v, n: mp.besselyzero(v, int(n)),
    "AiryAiZeros": lambda n: mp.airyaizero(int(n)),
    "KelvinBer": mp.ber, "KelvinBei": mp.bei,
    "KelvinKer": mp.ker, "KelvinKei": mp.kei,
}


def to_python(expr):
    e = expr.replace("^", "**")
    e = re.sub(r"(?<![\w.])(\d+)(?![\w.])", r"mpf(\1)", e)
    return e


def evaluate(expr):
    ns = dict(NS)
    if re.search(r"\bgamma\(", expr):
        ns["gamma"] = _Gamma()
    else:
        ns["gamma"] = mp.euler
    return mp.mpf(mp.re(eval(to_python(expr), {"__builtins__": {}}, ns)))


def main(path):
    tables = json.load(open(path))
    ok = bad = skipped = 0
    for k, t in enumerate(tables, 1):
        for name, val in zip(t["names"], t["values"]):
            try:
                v = evaluate(name)
            except Exception as ex:  # unsupported function
                skipped += 1
                continue
            ref = mp.mpf(val)
            err = abs(v - ref) / max(abs(ref), mp.mpf(1))
            if err < mp.mpf(10) ** -50:
                ok += 1
            else:
                bad += 1
                print(f"table {k} [{t['title']}]: {name} -> {mp.nstr(v, 25)} "
                      f"stored {mp.nstr(ref, 25)}")
    print(f"ok={ok} mismatch={bad} not-evaluated={skipped}")


if __name__ == "__main__":
    main(sys.argv[1])
