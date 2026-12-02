#!/usr/bin/env python3
"""Tests de non-régression de plouffe_inverter.py.
Lancer :  python test_plouffe.py     (environ 1 minute)"""
import contextlib
import io
import sys

import plouffe_inverter as P


def run(*argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = P.main(list(argv))
    return rc, buf.getvalue()


CASES = [
    # (arguments, texte attendu dans la sortie)
    (["lookup", "0.9159655941772190150546"], "Catalan"),
    (["lookup", "-pi"], "= Pi "),
    (["smart", "exp(Catalan)"], "log(K)           = Catalan"),
    (["smart", "1/(1+zeta(3))"], "1-1/K            = Zeta(3)"),
    (["dev", "tan(1)"], "ogf : (1 + x - x^2 + x^3)/(1 - 2*x^2 + x^4)"),
    (["dev", "exp(1)"], "ogf : (2 - 2*x + x^2)/(1 - 2*x + x^2)"),
    (["expand", "355/113", "--type", "cf"], "[3, 7, 16]"),
    (["expand", "pi", "--type", "cf"], "[3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2]"),
    (["alg", "sqrt(2) + 3^(1/3)"], "x^6 - 6*x^4 - 6*x^3 + 12*x^2 - 36*x + 1"),
    (["alg", "-d", "40", "-sqrt(3)"], "x^2 - 3"),
    (["alg", "khinchin"], "pas un nombre algébrique"),
    (["lll", "3*Pi - 2/5*exp(1) + gamma", "-t", "1", "2", "3"],
     "x = 3*Pi - 2/5*exp(1) + gamma"),
    (["lll", "-gamma-3*ln(2)-pi/2 + 2*psi(1/5)", "-t", "2"],
     "x = (-gamma-3*ln(2)-1/2*Pi) + 2*Psi(1/5)"),
    (["lll", "BesselJ(0,1/3)*5/7 - 2*BesselJ(0,1/2)", "-t", "16", "--full"],
     "x = 5/7*BesselJ(0, 1/3) - 2*BesselJ(0, 1/2)"),
    (["lll", "1.2020569031595942853997381615114", "-t", "4", "12"], "x = Zeta(3)"),
    (["lll", "khinchin", "-t", "1", "2", "3", "4", "5", "6"], "0 identité(s)"),
]


def main():
    fails = 0
    for argv, expected in CASES:
        rc, out = run(*argv)
        ok = expected in out
        fails += not ok
        print(f"{'ok  ' if ok else 'ÉCHEC'}  {' '.join(argv)}")
        if not ok:
            print("      attendu :", expected)
            print("      " + out.replace("\n", "\n      "))
    print(f"\n{len(CASES) - fails}/{len(CASES)} tests réussis")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
