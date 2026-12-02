#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Inverseur de Plouffe -- portage Python de l'interface Maple
"Plouffe's Inverter Maple interface, version of Sept. 18 2004"
Copyright (c) 1986-2004 Simon Plouffe.  Programme libre, à redistribuer en
citant la source (conditions de l'original).

Correspondance avec les procédures Maple d'origine :

    pilook  -> lookup   recherche de x dans les tables (locales, voir plus bas)
    pismart -> smart    165 transformations simples de x, chacune recherchée
                        dans les tables
    pidev   -> dev      16 développements de x (fraction continue, base 2,
                        fractions égyptiennes, base factorielle, Fibonacci...)
                        et recherche d'une fonction génératrice (guessgf)
    pilll   -> lll      PSLQ : x est-il combinaison linéaire rationnelle des
                        constantes d'une des 127 tables ?
    pialg   -> alg      x est-il racine d'un polynôme à coefficients entiers ?
    piall   -> all      tout ce qui précède

Différences avec l'original (voir README) :
  * la partie web a été retirée : pilook/pismart interrogeaient la base en
    ligne de 201 millions de constantes (bootes.math.uqam.ca), qui n'existe
    plus. Les recherches se font ici dans les ~4000 constantes à 110 chiffres
    embarquées dans le programme d'origine (tables val/noms) ;
  * EISlook (requête à l'OEIS par lynx) est supprimé ;
  * guessgf (paquetage gfun de Maple) est remplacé par une réimplémentation
    réduite : fonction génératrice rationnelle (ordinaire ou exponentielle)
    et récurrence à coefficients polynomiaux (suite P-récursive).

Dépendance : mpmath (pip install mpmath ; gmpy2 en option pour la vitesse).
"""

import argparse
import ast
import json
import math
import os
import sys
import time
from fractions import Fraction
from functools import lru_cache

try:
    import mpmath as mp
    from mpmath import mpf
except ImportError:  # pragma: no cover
    sys.exit("Ce programme nécessite mpmath :  pip install mpmath")

TABLES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "plouffe_tables.json")

VERBOSE = False


def info(msg=""):
    print(msg, flush=True)


def debug(msg):
    if VERBOSE:
        print(msg, flush=True)


# ===========================================================================
#  Lecture du nombre à identifier
# ===========================================================================
#  Le nombre peut être un décimal ("1.2020569031595942853997") ou une
#  expression ("tan(1)", "Pi^2/6", "cosh(1)+sin(1)", "GAMMA(1/3)").
#  Les entiers et les fractions sont exacts ; un littéral décimal est
#  considéré comme une approximation dont le nombre de chiffres significatifs
#  limite la précision de travail.

def _psi(a, x=None):          # Maple : Psi(x) ou Psi(n, x)
    return mp.digamma(a) if x is None else mp.psi(int(a), x)


def _zeta(a, s=None):         # Maple : Zeta(s) ou Zeta(n, s) (dérivée n-ième)
    return mp.zeta(a) if s is None else mp.zeta(s, 1, int(a))


def _ei(a, x=None):           # Maple : Ei(x) ou Ei(n, x)
    return mp.ei(a) if x is None else mp.expint(int(a), x)


def _gamma(a, x=None):        # Maple : GAMMA(a) ou GAMMA(a, x) (incomplète)
    return mp.gamma(a) if x is None else mp.gammainc(a, x)


def _airy(f):
    def g(a, x=None):         # Maple : AiryAi(x) ou AiryAi(n, x)
        return f(a) if x is None else f(x, derivative=int(a))
    return g


def _root(x, n):
    return mp.root(x, int(n))


CONSTANTS = {
    "pi": lambda: +mp.pi, "Pi": lambda: +mp.pi,
    "e": lambda: +mp.e, "E": lambda: +mp.e,
    "gamma": lambda: +mp.euler, "euler": lambda: +mp.euler,
    "Catalan": lambda: +mp.catalan, "catalan": lambda: +mp.catalan,
    "phi": lambda: +mp.phi, "golden": lambda: +mp.phi,
    "ln2": lambda: +mp.ln2, "zeta3": lambda: +mp.apery,
    "glaisher": lambda: +mp.glaisher, "khinchin": lambda: +mp.khinchin,
}

FUNCTIONS = {
    "sqrt": mp.sqrt, "cbrt": mp.cbrt, "root": _root, "abs": abs,
    "exp": mp.exp, "log": mp.log, "ln": mp.log, "log10": mp.log10,
    "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "cot": mp.cot,
    "sec": mp.sec, "csc": mp.csc,
    "asin": mp.asin, "acos": mp.acos, "atan": mp.atan,
    "arcsin": mp.asin, "arccos": mp.acos, "arctan": mp.atan,
    "sinh": mp.sinh, "cosh": mp.cosh, "tanh": mp.tanh,
    "asinh": mp.asinh, "acosh": mp.acosh, "atanh": mp.atanh,
    "arcsinh": mp.asinh, "arccosh": mp.acosh, "arctanh": mp.atanh,
    "gamma": _gamma, "GAMMA": _gamma, "lngamma": mp.loggamma,
    "lnGAMMA": mp.loggamma, "loggamma": mp.loggamma,
    "factorial": mp.factorial, "binomial": mp.binomial, "beta": mp.beta,
    "psi": _psi, "Psi": _psi, "digamma": mp.digamma,
    "zeta": _zeta, "Zeta": _zeta, "polylog": mp.polylog,
    "ei": _ei, "Ei": _ei, "li": mp.li, "erf": mp.erf, "erfc": mp.erfc,
    "si": mp.si, "Si": mp.si, "ci": mp.ci, "Ci": mp.ci,
    "shi": mp.shi, "Shi": mp.shi, "chi": mp.chi, "Chi": mp.chi,
    "besselj": mp.besselj, "BesselJ": mp.besselj,
    "bessely": mp.bessely, "BesselY": mp.bessely,
    "besseli": mp.besseli, "BesselI": mp.besseli,
    "besselk": mp.besselk, "BesselK": mp.besselk,
    "airyai": _airy(mp.airyai), "AiryAi": _airy(mp.airyai),
    "airybi": _airy(mp.airybi), "AiryBi": _airy(mp.airybi),
    "fresnelc": mp.fresnelc, "FresnelC": mp.fresnelc,
    "fresnels": mp.fresnels, "FresnelS": mp.fresnels,
    "lambertw": lambda x: mp.re(mp.lambertw(x)),
    "LambertW": lambda x: mp.re(mp.lambertw(x)),
    "hyper": mp.hyper, "hypergeom": mp.hyper, "agm": mp.agm,
    "ellipk": mp.ellipk, "ellipe": mp.ellipe,
}


def significant_digits(text):
    t = text.lower().replace("_", "")
    mant = t.split("e")[0].replace(".", "").lstrip("+-").lstrip("0")
    return max(len(mant), 1)


class Target:
    """Le nombre x à identifier, évaluable à n'importe quelle précision."""

    def __init__(self, text):
        self.text = text.strip()
        src = self.text.replace("^", "**")
        try:
            self.tree = ast.parse(src, mode="eval")
        except SyntaxError as ex:
            raise ValueError(f"expression illisible : {text!r}") from ex
        self.src = src
        self.known_digits = None          # None = valeur exacte
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                d = significant_digits(ast.get_source_segment(src, node))
                self.known_digits = d if self.known_digits is None \
                    else min(self.known_digits, d)
        self.value(20)                    # contrôle immédiat de l'expression

    # -- évaluation -------------------------------------------------------
    def _ev(self, node):
        if isinstance(node, ast.Expression):
            return self._ev(node.body)
        if isinstance(node, ast.Constant):
            v = node.value
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError("constante non numérique")
            if isinstance(v, int):
                return mpf(v)
            return mpf(ast.get_source_segment(self.src, node))
        if isinstance(node, ast.BinOp):
            a, b = self._ev(node.left), self._ev(node.right)
            op = type(node.op)
            if op is ast.Add:
                return a + b
            if op is ast.Sub:
                return a - b
            if op is ast.Mult:
                return a * b
            if op is ast.Div:
                return a / b
            if op is ast.Pow:
                return a ** b
            raise ValueError("opérateur non autorisé")
        if isinstance(node, ast.UnaryOp):
            a = self._ev(node.operand)
            if isinstance(node.op, ast.USub):
                return -a
            if isinstance(node.op, ast.UAdd):
                return +a
            raise ValueError("opérateur non autorisé")
        if isinstance(node, ast.Name):
            if node.id in CONSTANTS:
                return CONSTANTS[node.id]()
            raise ValueError(f"nom inconnu : {node.id}")
        if isinstance(node, ast.List):
            return [self._ev(e) for e in node.elts]
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                and not node.keywords:
            if node.func.id not in FUNCTIONS:
                raise ValueError(f"fonction inconnue : {node.func.id}")
            return FUNCTIONS[node.func.id](*[self._ev(a) for a in node.args])
        raise ValueError("élément non autorisé dans l'expression")

    def value(self, dps):
        """Valeur réelle de x avec dps chiffres."""
        with mp.workdps(dps + 15):
            v = self._ev(self.tree)
            if isinstance(v, mp.mpc):
                if abs(v.imag) > abs(v) * mpf(10) ** (-dps):
                    raise ValueError("la valeur est complexe")
                v = v.real
            if not isinstance(v, mpf):
                raise ValueError("la valeur n'est pas un nombre")
        with mp.workdps(dps):
            return +v

    def digits(self, default, forced=None):
        """Précision de travail : défaut de la méthode, bornée par la
        précision connue du nombre, sauf si --digits est imposé."""
        if forced:
            if self.known_digits is not None and forced > self.known_digits:
                info(f"  attention : x n'est connu qu'à {self.known_digits} "
                     f"chiffres, --digits {forced} risque de produire des "
                     f"résultats faux")
            return forced
        if self.known_digits is None:
            return default
        return min(default, self.known_digits)


# ===========================================================================
#  Tables de constantes (val / noms / longnames du programme Maple)
# ===========================================================================

@lru_cache(maxsize=1)
def tables():
    with open(TABLES_FILE, encoding="utf-8") as f:
        return json.load(f)


@lru_cache(maxsize=8)
def table_values(dps):
    with mp.workdps(dps):
        return [[mpf(v) for v in t["values"]] for t in tables()]


@lru_cache(maxsize=1)
def lookup_index():
    """Toutes les constantes (en valeur absolue), triées, à 60 chiffres."""
    items = []
    with mp.workdps(60):
        for ti, t in enumerate(tables()):
            for name, v in zip(t["names"], t["values"]):
                y = abs(mpf(v))
                if y:
                    items.append((y, name, ti))
    items.sort(key=lambda it: it[0])
    return items, [it[0] for it in items]


def pretty_name(name):
    """Remet des espaces après les virgules (les noms ont été compactés)."""
    return name.replace(",", ", ")


# ===========================================================================
#  pilook / pismart : recherche dans les tables
# ===========================================================================

def pilook_value(y, tol):
    """Constantes c des tables telles que | |y| - c | <= tol.
    Renvoie une liste de (nom, n° de table), le nom le plus court d'abord
    (pilook renvoyait la description la plus courte)."""
    import bisect
    items, keys = lookup_index()
    y = abs(y)
    if y == 0:
        return []
    lo = bisect.bisect_left(keys, y - tol)
    hi = bisect.bisect_right(keys, y + tol)
    seen, out = set(), []
    for c, name, ti in sorted(items[lo:hi], key=lambda it: (len(it[1]), it[2])):
        if name not in seen:
            seen.add(name)
            out.append((name, ti))
    return out


def lookup_tolerance(y, d):
    return abs(y) * mpf(10) ** (-(d - 2))


def print_match(label, y, matches):
    name, ti = matches[0]
    extra = f"  (+{len(matches) - 1} autre(s) forme(s))" if len(matches) > 1 else ""
    info(f"  {label:<16} = {pretty_name(name):<34} "
         f"[table {ti + 1} : {tables()[ti]['title']}]{extra}")
    if VERBOSE:
        info(f"  {'':<16}   valeur {mp.nstr(y, 20)}")
        for n, t in matches[1:]:
            info(f"  {'':<16}   = {pretty_name(n)}  [table {t + 1}]")


MIN_LOOKUP_DIGITS = 8


def too_few_digits(name, d, minimum, ideal):
    if d < minimum:
        info(f"{name} : x n'a que {d} chiffre(s) significatif(s) ; il en faut "
             f"au moins {minimum} ({ideal} conseillés).  Un nombre exact "
             f"s'écrit sous forme d'expression, par ex. 5/2 au lieu de 2.5.")
        return True
    return False


def cmd_lookup(target, args):
    d = target.digits(24, args.digits)
    if too_few_digits("pilook", d, MIN_LOOKUP_DIGITS, 16):
        return False
    with mp.workdps(d):
        y = abs(target.value(d))
        info(f"pilook : x = {mp.nstr(y, d)}  ({d} chiffres)")
        m = pilook_value(y, lookup_tolerance(y, d))
        if m:
            print_match("K", y, m)
        else:
            info(f"  K = {mp.nstr(y, d)} ... aucune correspondance dans les "
                 f"tables locales")
    return bool(m)


# Les 41 rationnels de pismart
PISMART_DD = [Fraction(*p) for p in [
    (11, 12), (9, 10), (8, 9), (7, 8), (6, 7), (5, 6), (4, 5), (7, 9), (3, 4),
    (5, 7), (7, 10), (1, 25), (1, 24), (5, 24), (7, 24), (19, 24), (2, 3),
    (5, 8), (3, 5), (7, 12), (4, 7), (5, 9), (1, 2), (4, 9), (3, 7), (5, 12),
    (2, 5), (3, 8), (1, 3), (11, 24), (13, 24), (17, 24), (23, 24), (2, 7),
    (1, 4), (2, 9), (1, 6), (1, 7), (1, 8), (1, 9), (1, 12)]]


def _q(fr):
    return mpf(fr.numerator) / fr.denominator


# list05 de pismart : (étiquette Maple, fonction de a = |x|)
PISMART_FUNCS = [
    ("2*K", lambda a: 2 * a), ("3*K", lambda a: 3 * a), ("7*K", lambda a: 7 * a),
    ("log(K)", lambda a: abs(mp.log(a))),
    ("log(1+K)", lambda a: abs(mp.log(1 + a))),
    ("exp(K-1)", lambda a: mp.exp(a - 1)), ("exp(1-K)", lambda a: mp.exp(1 - a)),
    ("exp(K)", lambda a: mp.exp(a)),
    ("cos(K)", lambda a: abs(mp.cos(a))), ("sin(K)", lambda a: abs(mp.sin(a))),
    ("sin(Pi*K)", lambda a: abs(mp.sin(mp.pi * a))),
    ("cos(Pi*K)", lambda a: abs(mp.cos(mp.pi * a))),
    ("exp(-K)", lambda a: mp.exp(-a)),
    ("K^(1/2)", lambda a: mp.sqrt(a)), ("K^(1/3)", lambda a: mp.cbrt(a)),
    ("K^(3/2)", lambda a: a * mp.sqrt(a)), ("K^(2/3)", lambda a: mp.cbrt(a) ** 2),
    ("1/K^(1/2)", lambda a: 1 / mp.sqrt(a)), ("1/K^(1/3)", lambda a: 1 / mp.cbrt(a)),
    ("1/K^(3/2)", lambda a: 1 / (a * mp.sqrt(a))),
    ("1/K^(2/3)", lambda a: 1 / mp.cbrt(a) ** 2),
    ("1/(1-K)", lambda a: abs(1 / (1 - a))), ("1/(1+K)", lambda a: abs(1 / (1 + a))),
    ("(1+K)^2", lambda a: (1 + a) ** 2),
    ("(K-1)/(1+K)", lambda a: abs((a - 1) / (1 + a))),
    ("(1+K)/(K-1)", lambda a: abs((1 + a) / (a - 1))),
    ("trunc(K)+1-K", lambda a: int(a) + 1 - a),
    ("1/K", lambda a: 1 / a), ("K^2", lambda a: a ** 2), ("1/K^2", lambda a: 1 / a ** 2),
    ("K^3", lambda a: a ** 3), ("abs(1-K)", lambda a: abs(1 - a)),
    ("K-2", lambda a: abs(a - 2)), ("K-3", lambda a: abs(a - 3)),
    ("1+K", lambda a: 1 + a), ("K+2", lambda a: a + 2),
    ("1-1/K", lambda a: abs(1 - 1 / a)), ("K/Pi", lambda a: a / mp.pi),
    ("arctan(K)", lambda a: abs(mp.atan(a))), ("GAMMA(K)", lambda a: abs(mp.gamma(a))),
    ("Psi(K)", lambda a: abs(mp.digamma(a))), ("Pi*K", lambda a: mp.pi * a),
]


def pismart_transforms():
    tr = [("K", lambda a: a)]                       # ajout : x lui-même
    for q in PISMART_DD:                             # list01..list04
        tr.append((f"K*{q}", lambda a, q=q: abs(a * _q(q))))
    for q in PISMART_DD:
        tr.append((f"K+{q}", lambda a, q=q: a + _q(q)))
    for q in PISMART_DD:
        tr.append((f"K-{q}", lambda a, q=q: abs(a - _q(q))))
    return tr + PISMART_FUNCS


def cmd_smart(target, args):
    d = target.digits(24, args.digits)
    if too_few_digits("pismart", d, MIN_LOOKUP_DIGITS, 16):
        return False
    found = 0
    with mp.workdps(d + 5):
        a = abs(target.value(d))
        info(f"pismart : x = {mp.nstr(a, d)}  ({d} chiffres, "
             f"{len(pismart_transforms())} transformations)")
        eps = a * mpf(10) ** (-d)
        for label, f in pismart_transforms():
            try:
                y = f(a)
                if not isinstance(y, mpf) or y == 0 or not mp.isfinite(y):
                    continue
                # propagation de l'incertitude sur x
                delta = max(abs(f(a + eps) - y), abs(f(a - eps) - y))
            except (ZeroDivisionError, ValueError, ArithmeticError):
                continue
            tol = 4 * delta + lookup_tolerance(y, d)
            m = pilook_value(y, tol)
            if m:
                found += 1
                print_match(label, y, m)
            else:
                debug(f"  {label:<16} = {mp.nstr(y, 16)} ... aucune correspondance")
    if not found:
        info("  aucune correspondance dans les tables locales")
    return found > 0


# ===========================================================================
#  pidev : développements de x
# ===========================================================================

def _frac(x):
    return x - mp.floor(x)


def _trunc(x):
    return int(x)        # troncature vers 0, comme trunc() de Maple


def _max_iter():
    return 10 * mp.mp.dps + 50


def r2cf(s):
    """Fraction continue.  Maple prenait convert(S, confrac) en retirant les
    3 derniers termes ; ici on ne garde que les quotients communs aux deux
    bornes de l'intervalle d'incertitude de x (termes certains)."""
    S = abs(s)
    man, exp = S.man_exp
    man, exp = int(man), int(exp)          # mpz (gmpy2) -> int
    x = Fraction(man) * Fraction(2) ** exp if exp >= 0 \
        else Fraction(man, 2 ** (-exp))
    eps = x * Fraction(1, 10 ** max(mp.mp.dps - 2, 1))
    lo, hi, c = x - eps, x + eps, x
    out = []
    p0, q0, p1, q1 = 0, 1, 1, 0            # réduites successives
    while len(out) < 400:
        a, b = math.floor(lo), math.floor(hi)
        if a != b:
            # l'intervalle chevauche un entier : x est (numériquement)
            # rationnel si l'une des réduites possibles p/q l'approche au
            # niveau de l'arrondi ET bien mieux que 1/q^2 (Legendre)
            for cand in range(a, min(b, a + 3) + 1):
                if cand <= 0:
                    continue
                p, q = cand * p1 + p0, cand * q1 + q0
                err = abs(x - Fraction(p, q))
                if err <= eps / 10 and err * q * q < Fraction(1, 10 ** 6):
                    out.append(cand)
                    break
            break
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        out.append(a)
        lo, hi, c = lo - a, hi - a, c - a
        if c == 0 or lo <= 0 or hi <= 0:
            break
        lo, hi, c = 1 / hi, 1 / lo, 1 / c
    return out


def r2ef(s):
    """Fraction égyptienne : y(n) = 1+[1/x(n)], x(n+1) = x(n) - 1/y(n)."""
    S = _frac(abs(s))
    mx = mpf(10) ** (mp.mp.dps - 5)
    prod, liste = 1, [_trunc(s)]
    while prod <= mx and S > 0 and len(liste) < _max_iter():
        T = 1 + _trunc(1 / S)
        S = S - mpf(1) / T
        liste.append(T)
        prod *= T
    return liste


def r2ep(s):
    """Produit égyptien : y(n) = 1+[1/x(n)], x(n+1) = {x(n)*y(n)}."""
    S = _frac(abs(s))
    mx = mpf(10) ** (mp.mp.dps - 5)
    prod, liste = 1, [_trunc(s)]
    while prod <= mx and S > 0 and len(liste) < _max_iter():
        T = 1 + _trunc(1 / S)
        S = _frac(S * T)
        liste.append(T)
        prod *= T
    return liste


def r2aef(s):
    """Fraction égyptienne alternée : y(n) = [1/x(n)], x(n+1) = 1/y(n) - x(n)."""
    S = _frac(abs(s))
    mx = mpf(10) ** (mp.mp.dps - 5)
    prod, liste = 1, [_trunc(s)]
    while prod <= mx and S > 0 and len(liste) < _max_iter():
        T = _trunc(1 / S)
        S = mpf(1) / T - S
        liste.append(T)
        prod *= T
    return liste


def r2aep(s):
    """Produit égyptien alterné : y(n) = [1/x(n)], x(n+1) = 1 - {x(n)*y(n)}."""
    S = _frac(abs(s))
    mx = mpf(10) ** (mp.mp.dps - 5)
    prod, liste = 1, [_trunc(s)]
    while prod <= mx and S > 0 and len(liste) < _max_iter():
        T = _trunc(1 / S)
        S = 1 - _frac(S * T)
        liste.append(T)
        prod *= T
    return liste


def r2bk(s, b):
    """Base b : y(n) = [b*x(n)], x(n+1) = {b*x(n)}."""
    v = abs(s)
    fin = min(_trunc(mpf(mp.mp.dps) / mp.log10(b)) - 5, 32)
    return [_trunc(v)] + [_trunc(v * mpf(b) ** (i + 1)) - b * _trunc(v * mpf(b) ** i)
                          for i in range(fin + 1)]


def r2fb(s):
    """Base factorielle : y(n) = [n!*x(n)], x(n+1) = x(n) - y(n)/n!."""
    S = _frac(abs(s))
    mx = mpf(10) ** (mp.mp.dps - 2)
    prod, k, liste = 1, 1, [_trunc(s)]
    while prod <= mx:
        f = math.factorial(k)
        T = _trunc(f * S)
        S = S - mpf(T) / f
        liste.append(T)
        k += 1
        prod *= k
    return liste


def r2p(s):
    """Produit infini  x = prod (1 +/- 1/y(n))."""
    S = abs(s)
    mx = mpf(10) ** (mp.mp.dps - 5)
    prod, liste = 1, [_trunc(S)]
    if S > 1:
        while prod < mx and S != 1 and len(liste) < _max_iter():
            T = 1 + int(mp.floor(1 / (S - 1)))
            S = S * T / (T + 1)
            liste.append(T)
            prod *= T
    elif S < 1:
        while prod < mx and S != 1 and len(liste) < _max_iter():
            T = 1 + int(mp.floor(1 / abs(S - 1)))
            S = S * T / (T - 1)
            liste.append(T)
            prod *= T
    return liste


def r2fib(s):
    """Représentation de {x} comme somme d'inverses de nombres de Fibonacci
    (algorithme glouton, indices 3..128)."""
    S = _frac(abs(s))
    stop = mpf(10) ** (-(mp.mp.dps - 3))
    liste = []
    for j in range(3, 129):
        u = mpf(1) / mp.fib(j)
        if u < stop:
            break
        if u <= S:
            S -= u
            liste.append(j)
    return liste


def r2phi(s):
    """Représentation de {x} en base phi (somme de phi^-j, j = 1..256).
    Présente dans le source Maple mais non utilisée par pidev."""
    S = _frac(abs(s))
    stop = mpf(10) ** (-(mp.mp.dps - 3))
    v = mp.phi
    liste = []
    for j in range(1, 257):
        u = 1 / v ** j
        if u < stop:
            break
        if u < S:
            S -= u
            liste.append(j)
    return liste


EXPANSIONS = {
    "cf": ("fraction continue", r2cf),
    "ef": ("fraction égyptienne", r2ef),
    "ep": ("produit égyptien", r2ep),
    "aef": ("fraction égyptienne alternée", r2aef),
    "aep": ("produit égyptien alterné", r2aep),
    "fb": ("base factorielle", r2fb),
    "b2": ("développement binaire", lambda s: r2bk(s, 2)),
    "b10": ("développement décimal", lambda s: r2bk(s, 10)),
    "p": ("produit infini", r2p),
    "fib": ("représentation de Fibonacci", r2fib),
    "phi": ("représentation en base phi", r2phi),
}

# les 16 tests de pidev, dans l'ordre de l'original : (clé, sur 1/x ?)
PIDEV_TESTS = [("cf", False), ("ef", False), ("ep", False), ("ep", True),
               ("ef", True), ("p", False), ("aep", False), ("aef", False),
               ("aep", True), ("aef", True), ("fb", False), ("fb", True),
               ("b2", False), ("b2", True), ("fib", False), ("fib", True)]


# ---------------------------------------------------------------------------
#  guessgf : recherche d'une fonction génératrice pour une suite d'entiers
# ---------------------------------------------------------------------------

def _integerize(coeffs):
    """Multiplie une liste de rationnels pour obtenir des entiers premiers
    entre eux."""
    den = 1
    for c in coeffs:
        den = den * Fraction(c).denominator // math.gcd(den, Fraction(c).denominator)
    ints = [int(Fraction(c) * den) for c in coeffs]
    g = 0
    for c in ints:
        g = math.gcd(g, c)
    return [c // g for c in ints] if g else ints


def poly_str(coeffs, var, descending=False):
    """coeffs[k] = coefficient de var^k."""
    idx = range(len(coeffs))
    if descending:
        idx = reversed(idx)
    terms = []
    for k in idx:
        c = coeffs[k]
        if c == 0:
            continue
        ac = abs(c)
        if k == 0:
            mono = str(ac)
        else:
            v = var if k == 1 else f"{var}^{k}"
            mono = v if ac == 1 else f"{ac}*{v}"
        terms.append(("-" if c < 0 else "+", mono))
    if not terms:
        return "0"
    s = ("-" if terms[0][0] == "-" else "") + terms[0][1]
    for sg, mono in terms[1:]:
        s += f" {sg} {mono}"
    return s


def berlekamp_massey(seq):
    """Plus courte récurrence linéaire à coefficients constants (sur Q).
    Renvoie (L, C) avec seq[n] + C[1]*seq[n-1] + ... + C[L]*seq[n-L] = 0."""
    C, B = [Fraction(1)], [Fraction(1)]
    L, m, b = 0, 1, Fraction(1)
    for n in range(len(seq)):
        d = seq[n]
        for i in range(1, L + 1):
            d += C[i] * seq[n - i]
        if d == 0:
            m += 1
            continue
        coef = d / b
        T = C[:]
        if len(C) < len(B) + m:
            C += [Fraction(0)] * (len(B) + m - len(C))
        for i, bi in enumerate(B):
            C[i + m] -= coef * bi
        if 2 * L <= n:
            L, B, b, m = n + 1 - L, T, d, 1
        else:
            m += 1
    C = (C + [Fraction(0)] * (L + 1))[:L + 1]
    return L, C


def guess_rational(seq, var="x", margin=3):
    """Fonction génératrice rationnelle P(x)/Q(x), si la suite en a une
    vérifiée par au moins `margin` termes surabondants."""
    N = len(seq)
    L, C = berlekamp_massey(seq)
    if L == 0:
        return "0"
    if 2 * L + margin > N:
        return None
    P = [sum(C[i] * seq[k - i] for i in range(k + 1) if i <= L) for k in range(L)]
    while P and P[-1] == 0:
        P.pop()
    allc = _integerize(P + C)
    Pn, Cn = allc[:len(P)], allc[len(P):]
    if Cn[0] < 0:
        Pn, Cn = [-c for c in Pn], [-c for c in Cn]
    num, den = poly_str(Pn, var), poly_str(Cn, var)
    if den == "1":
        return num
    wrap = (lambda p: f"({p})" if (" + " in p or " - " in p) else p)
    return f"{wrap(num)}/{wrap(den)}"


def nullspace(rows, ncols):
    """Noyau d'une matrice rationnelle (élimination de Gauss exacte)."""
    M = [[Fraction(v) for v in r] for r in rows]
    pivots, r = [], 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
        if r == len(M):
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(pivots):
            v[pc] = -M[i][fc]
        basis.append(v)
    return basis


def guess_recurrence(seq, margin=3, max_order=3, max_deg=3):
    """Récurrence  sum_i P_i(n) a(n+i) = 0  à coefficients polynomiaux
    (suite P-récursive, fonction génératrice holonome)."""
    N = len(seq)
    cands = sorted(((r, d) for r in range(1, max_order + 1)
                    for d in range(1, max_deg + 1)),
                   key=lambda t: ((t[0] + 1) * (t[1] + 1), t[0]))
    for r, d in cands:
        unk = (r + 1) * (d + 1)
        neq = N - r
        if neq < unk - 1 + margin:
            continue
        rows = [[seq[n + i] * n ** j for i in range(r + 1) for j in range(d + 1)]
                for n in range(neq)]
        for vec in nullspace(rows, unk):
            vec = _integerize(vec)
            P = [vec[i * (d + 1):(i + 1) * (d + 1)] for i in range(r + 1)]
            if all(c == 0 for c in P[r]):
                continue
            terms = []
            for i in range(r, -1, -1):
                if all(c == 0 for c in P[i]):
                    continue
                arg = "n" if i == 0 else f"n+{i}"
                p = poly_str(P[i], "n", descending=True)
                if len([c for c in P[i] if c]) > 1:
                    p = f"({p})"
                terms.append(f"{p}*a({arg})")
            return " + ".join(terms).replace("+ -", "- ") + " = 0"
    return None


def guessgf(seq):
    """Remplace guessgf de gfun : essaie une fonction génératrice
    rationnelle ordinaire, puis exponentielle, puis une récurrence
    P-récursive (sur toute la suite puis sans son premier terme)."""
    if len(seq) < 6:
        return None
    s = [Fraction(int(a)) for a in seq]
    g = guess_rational(s)
    if g:
        return f"ogf : {g}"
    e = [a / math.factorial(n) for n, a in enumerate(s)]
    g = guess_rational(e)
    if g:
        return f"egf : {g}"
    g = guess_recurrence(s)
    if g:
        return f"récurrence : {g}"
    g = guess_recurrence(s[1:])
    if g:
        return f"récurrence (à partir du 2e terme) : {g}"
    return None


def fmt_list(lst, width=100):
    s = "[" + ", ".join(str(v) for v in lst) + "]"
    if len(s) <= width or VERBOSE:
        return s
    return s[:s.rfind(",", 0, width - 5)] + ", ...]"


def cmd_dev(target, args):
    d = target.digits(24, args.digits)
    if too_few_digits("pidev", d, MIN_LOOKUP_DIGITS, 16):
        return False
    found = 0
    with mp.workdps(d):
        v = abs(target.value(d))
        if v == 0:
            info("pidev : x = 0")
            return False
        w = 1 / v
        info(f"pidev : x = {mp.nstr(v, d)}  ({d} chiffres)")
        for key, inv in PIDEV_TESTS:
            label, fn = EXPANSIONS[key]
            label = f"{label} de {'1/x' if inv else 'x'}"
            try:
                aa = fn(w if inv else v)
            except (ZeroDivisionError, ValueError, OverflowError):
                info(f"  {label:<38}: impossible")
                continue
            g = guessgf(aa)
            if g:
                found += 1
                info(f"  {label:<38}: {fmt_list(aa)}")
                info(f"  {'':<38}  => {g}")
            else:
                info(f"  {label:<38}: FAIL : {fmt_list(aa)}")
    return found > 0


def cmd_expand(target, args):
    d = target.digits(24, args.digits)
    with mp.workdps(d):
        v = target.value(d)
        info(f"x = {mp.nstr(v, d)}  ({d} chiffres)")
        keys = list(EXPANSIONS) if args.type == "all" else [args.type]
        for k in keys:
            label, fn = EXPANSIONS[k]
            aa = fn(v)
            info(f"  {label:<30}: {fmt_list(aa, 10 ** 6)}")
            if args.guess:
                g = guessgf(aa)
                info(f"  {'':<30}  => {g or 'FAIL'}")


# ===========================================================================
#  pilll : relations linéaires entières (PSLQ) avec les tables
# ===========================================================================

def relation_size(rel):
    """Taille d'une relation entière : nombre total de chiffres de ses
    coefficients non nuls.  (Maple utilisait length(v), qui mesure à peu
    près la même chose.)"""
    return sum(len(str(abs(c))) for c in rel if c)


def pslq(vec, dps, max_size):
    maxcoeff = 10 ** (int(max_size) + 1)
    try:
        return mp.pslq(vec, maxcoeff=maxcoeff, maxsteps=40 * dps * len(vec))
    except ValueError:
        return None


def needs_parens(name):
    depth = 0
    for i, ch in enumerate(name):
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        elif ch in "+-" and depth == 0 and i > 0 and name[i - 1] not in "eE(*/^":
            return True
    return name.startswith("-")


def split_rational_prefix(name):
    """'-14*Zeta(3)' -> (Fraction(-14), 'Zeta(3)') ; 'Pi' -> (1, 'Pi')."""
    import re
    m = re.fullmatch(r"(-?\d+(?:/\d+)?)\*(.+)", name)
    if m and not needs_parens(m.group(2)):
        return Fraction(m.group(1)), m.group(2)
    m = re.fullmatch(r"-?\d+(?:/\d+)?", name)
    if m:
        return Fraction(name), "1"
    return Fraction(1), name


def fmt_combination(terms):
    """terms : liste de (Fraction, nom).  Rend 'a*nom1 + b*nom2 ...'
    (préfixes rationnels des noms intégrés aux coefficients, termes
    identiques regroupés)."""
    merged = {}
    for c, name in terms:
        f, base = split_rational_prefix(name)
        merged[base] = merged.get(base, Fraction(0)) + c * f
    if "1" in merged:                       # constante rationnelle en dernier
        merged["1"] = merged.pop("1")
    parts = []
    for name, c in merged.items():
        if c == 0:
            continue
        ac = abs(c)
        if name == "1":
            mono = str(ac)
        else:
            nm = f"({pretty_name(name)})" if needs_parens(name) else pretty_name(name)
            mono = nm if ac == 1 else f"{ac}*{nm}"
        parts.append(("-" if c < 0 else "+", mono))
    if not parts:
        return "0"
    s = ("-" if parts[0][0] == "-" else "") + parts[0][1]
    for sg, mono in parts[1:]:
        s += f" {sg} {mono}"
    return s


def find_linear_relation(x, consts, dps, max_size):
    """PSLQ sur [x, c_1, ..., c_nb].  Si la relation trouvée ne contient pas
    x (relation entre constantes de la table), on retire une des constantes
    en cause et on recommence."""
    active = list(range(len(consts)))
    for _ in range(4):
        rel = pslq([x] + [consts[i][1] for i in active], dps, max_size)
        if rel is None or relation_size(rel) >= max_size:
            return None
        if rel[0] != 0:
            c0 = Fraction(rel[0])
            return [(-Fraction(rel[k + 1]) / c0, consts[i][0])
                    for k, i in enumerate(active)]
        last = max(k for k in range(1, len(rel)) if rel[k])
        del active[last - 1]
        if not active:
            return None
    return None


def _lll_task(task):
    """Traitement d'une table (exécutable dans un processus séparé)."""
    k, x_pair, d, nb, max_size, full = task
    with mp.workdps(d):
        x = mpf(x_pair)
        t = tables()[k - 1]
        consts = list(zip(t["names"], table_values(d)[k - 1]))
        if full:   # la table entière, par blocs de nb constantes
            chunks = [consts[i:i + nb] for i in range(0, len(consts), nb)]
        else:      # comportement de Maple : les nb premières constantes
            chunks = [consts[:nb]]
        out = []
        for ch in chunks:
            res = find_linear_relation(x, ch, d, max_size)
            if res:
                out.append(fmt_combination(res))
        return k, out


def cmd_lll(target, args):
    d = target.digits(110, args.digits)
    if d > 110:
        info("  les tables n'ont que 110 chiffres : précision ramenée à 110")
        d = 110
    if too_few_digits("pilll", d, 16, "24 à 110"):
        return False
    nb = 1 + math.isqrt(d)
    max_size = d / 3
    full = getattr(args, "full", False)
    jobs = max(1, getattr(args, "jobs", None) or os.cpu_count() or 1)
    found = {}
    t0 = time.time()
    with mp.workdps(d):
        x = target.value(d)
        info(f"pilll : x = {mp.nstr(x, min(d, 40))}{'...' if d > 40 else ''}  "
             f"({d} chiffres, {nb} constantes par "
             f"{'bloc' if full else 'table'})")
        if x == 0:
            info("  x = 0")
            return True
        sel = getattr(args, "table", None) or range(1, len(tables()) + 1)
        sign, man, exp, _ = x._mpf_          # (man_exp perd le signe)
        x_pair = ((-1) ** sign * int(man), int(exp))
        tasks = [(k, x_pair, d, nb, max_size, full) for k in sel]
    if jobs > 1 and len(tasks) > 1:
        from concurrent.futures import ProcessPoolExecutor
        pool = ProcessPoolExecutor(max_workers=jobs)
        results = pool.map(_lll_task, tasks)
    else:
        pool, results = None, map(_lll_task, tasks)
    try:
        for k, formulas in results:
            t = tables()[k - 1]
            if not formulas:
                debug(f"  pas de résultat avec la table {k} : {t['title']}")
            for formula in formulas:
                if formula not in found:
                    found[formula] = []
                    info(f"  résultat : x = {formula}")
                    info(f"             [table {k} : {t['title']}]")
                found[formula].append(k)
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    info(f"  {len(found)} identité(s) trouvée(s)  "
         f"({time.time() - t0:.1f} s)")
    return bool(found)


# ===========================================================================
#  pialg : nombres algébriques
# ===========================================================================

def cmd_alg(target, args):
    d = target.digits(110, args.digits)
    if too_few_digits("pialg", d, 16, "24 ou plus"):
        return False
    nb = math.isqrt(d)
    with mp.workdps(d):
        v = target.value(d)
        info(f"pialg : x = {mp.nstr(v, min(d, 40))}{'...' if d > 40 else ''}  "
             f"({d} chiffres, degré <= {nb})")
        if v == 0:
            info("  x = 0")
            return True
        lmin, best = d / 2, None
        for j in range(2, nb + 1):
            res = pslq([v ** i for i in range(j + 1)], d, lmin)
            if res and relation_size(res) < lmin:
                best, lmin = res, relation_size(res)
        if best:
            while best and best[-1] == 0:
                best.pop()
            if best[-1] < 0:
                best = [-c for c in best]
            info(f"  x est racine de : {poly_str(best, 'x', descending=True)}")
            return True
        info(f"  pas un nombre algébrique simple de degré <= {nb}")
        return False


# ===========================================================================
#  piall
# ===========================================================================

def cmd_all(target, args):
    for title, cmd in (("pismart", cmd_smart), ("pidev", cmd_dev),
                       ("pilll", cmd_lll), ("pialg", cmd_alg)):
        info(f"\n========== {title} ==========")
        cmd(target, args)


def cmd_tables(args):
    T = tables()
    if args.show:
        for k in args.show:
            t = T[k - 1]
            info(f"table {k} : {t['title']}  ({len(t['names'])} constantes)")
            for n, v in zip(t["names"], t["values"]):
                info(f"  {pretty_name(n):<60} {v[:32]}")
        return
    total = 0
    for k, t in enumerate(T, 1):
        total += len(t["names"])
        info(f"{k:4d}  {len(t['names']):3d}  {t['title']}")
    info(f"{len(T)} tables, {total} constantes")


# ===========================================================================
#  Interface en ligne de commande
# ===========================================================================

EPILOG = """\
exemples :
  %(prog)s lookup 0.9159655941772190150546
  %(prog)s smart 1.3541179394264004169452880281545
  %(prog)s dev "tan(1)"
  %(prog)s lll "3*Pi - 2/5*exp(1) + gamma"
  %(prog)s alg "sqrt(2) + 3^(1/3)"
  %(prog)s all 1.2020569031595942853997381615114
  %(prog)s expand "exp(1)" --type cf
  %(prog)s tables --show 1

Le nombre peut être un décimal ou une expression (Pi, exp, ln, sqrt,
GAMMA, Psi, Zeta, polylog, BesselJ, ... ; ^ ou ** pour la puissance).
Un décimal n'est connu qu'au nombre de chiffres donnés : pour lll et alg,
donnez-en le plus possible (24 au minimum, 110 idéalement).
Un nombre négatif s'écrit directement :  %(prog)s lookup -0.5772156649015328606
"""


def build_parser():
    p = argparse.ArgumentParser(
        prog="plouffe_inverter.py",
        description="Inverseur de Plouffe : recherche de formes closes pour "
                    "un nombre réel (portage Python du programme Maple de "
                    "Simon Plouffe, 2004).",
        epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True, metavar="commande")

    def add(name, helptext, fn):
        sp = sub.add_parser(name, help=helptext, description=helptext,
                            epilog=EPILOG % {"prog": "plouffe_inverter.py"},
                            formatter_class=argparse.RawDescriptionHelpFormatter)
        sp.add_argument("x", help="le nombre (décimal ou expression)")
        sp.add_argument("-d", "--digits", type=int,
                        help="précision de travail imposée (chiffres)")
        sp.add_argument("-v", "--verbose", action="store_true",
                        help="affiche aussi les échecs et les détails")
        sp.set_defaults(func=fn)
        return sp

    add("lookup", "pilook : recherche de x dans les tables locales", cmd_lookup)
    add("smart", "pismart : recherche de 165 transformations simples de x "
        "(et de x lui-même)",
        cmd_smart)
    add("dev", "pidev : 16 développements de x et recherche de fonction "
        "génératrice", cmd_dev)
    sp = add("lll", "pilll : x comme combinaison linéaire rationnelle des "
             "constantes d'une table (PSLQ)", cmd_lll)
    sp.add_argument("-t", "--table", type=int, nargs="+", metavar="N",
                    help="limiter la recherche à ces tables (numéros 1..127)")
    sp.add_argument("--full", action="store_true",
                    help="parcourir chaque table entière par blocs (Maple "
                         "n'utilisait que les premières constantes ; ~3x plus long)")
    sp.add_argument("-j", "--jobs", type=int,
                    help="nombre de processus en parallèle (défaut : nombre de cœurs)")
    add("alg", "pialg : x est-il racine d'un polynôme à coefficients entiers ?",
        cmd_alg)
    sp = add("all", "piall : smart, dev, lll et alg à la suite", cmd_all)
    sp.add_argument("--full", action="store_true",
                    help="lll : parcourir les tables entières")
    sp.add_argument("-j", "--jobs", type=int,
                    help="lll : nombre de processus en parallèle")
    sp.set_defaults(table=None)
    sp = add("expand", "affiche un développement de x", cmd_expand)
    sp.add_argument("--type", default="all", choices=["all"] + list(EXPANSIONS),
                    help="type de développement (défaut : tous)")
    sp.add_argument("-g", "--guess", action="store_true",
                    help="chercher aussi une fonction génératrice")

    sp = sub.add_parser("tables", help="liste les 127 tables de constantes")
    sp.add_argument("--show", type=int, nargs="+", metavar="N",
                    help="affiche le contenu des tables N")
    sp.set_defaults(func=None)
    return p


def _protect_negative(argv):
    """argparse prend '-pi' ou '-sqrt(2)' pour des options : on les
    préfixe d'une espace pour qu'ils soient lus comme le nombre x."""
    out = []
    for a in argv:
        body = a[1:]
        if a.startswith("-") and not a.startswith("--") and body and (
                body in CONSTANTS or "(" in body or body[0] in "(.0123456789"):
            a = " " + a
        out.append(a)
    return out


def main(argv=None):
    global VERBOSE
    argv = _protect_negative(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(argv)
    if args.cmd == "tables":
        cmd_tables(args)
        return 0
    VERBOSE = args.verbose
    try:
        target = Target(args.x)
    except (ValueError, TypeError, ZeroDivisionError) as ex:
        print(f"erreur : {ex}", file=sys.stderr)
        return 2
    if target.known_digits is not None:
        debug(f"(x est donné avec {target.known_digits} chiffres significatifs)")
    ok = args.func(target, args)
    return 0 if ok or ok is None else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
    except BrokenPipeError:      # sortie redirigée vers head, less...
        try:
            sys.stdout = open(os.devnull, "w")
        except OSError:
            pass
        sys.exit(0)
