# Plouffe Inverter — Python Port

This is a Python command-line port of
*Plouffe's Inverter Maple interface* (September 18, 2004,
© 1986-2004 Simon Plouffe, free to redistribute when the source is cited).

The program searches for a closed form for a real number given as a decimal or
an expression.

## Installation

Python 3.9 or later and mpmath:

    pip install mpmath gmpy2      # gmpy2 is optional but significantly accelerates the program

The `plouffe_inverter.py` and `plouffe_tables.json` files must remain in the
same directory.

## Commands

| Command | Maple Procedure | Purpose |
|---|---|---|
| `lookup x` | `pilook` | Search for x in the constant tables |
| `smart x`  | `pismart` | Search 165 transformations of x (x·3/4, x+1/3, 1/x, x², log x, exp x, Γ(x), ψ(x)…) |
| `dev x`    | `pidev` | Perform 16 expansions (continued fractions, Egyptian fractions and products, factorial base, base 2, Fibonacci, infinite products, for x and 1/x) and search for a generating function for each |
| `lll x`    | `pilll` | PSLQ: is x a rational linear combination of constants in one of the 127 tables? |
| `alg x`    | `pialg` | Is x a root of an integer polynomial of degree ≤ √(digits)? |
| `all x`    | `piall` | Run smart, dev, lll, and alg in sequence |
| `expand x` | (`r2cf`, `r2ef`…) | Display an expansion (`--type cf`, `ef`, `ep`, `aef`, `aep`, `fb`, `b2`, `b10`, `p`, `fib`, `phi`), and use `-g` to search for a generating function |
| `tables`   | — | List the tables; `tables --show 6` displays the contents of table 6 |

Common options: `-d N` sets the working precision, and `-v` also displays
failures and details. For `lll`: `-t 1 6 12` limits the search to specific
tables, `--full` searches the complete tables, and `-j N` sets the number of
parallel processes (all CPU cores by default).

### Examples

    $ python plouffe_inverter.py lll "3*Pi - 2/5*exp(1) + gamma"
    pilll : x = 8.914680894287294481850327251379846084531...  (110 digits, 11 constants per table)
      result : x = 3*Pi - 2/5*exp(1) + gamma
                [table 1 : Base constants, Pi, E, gamma, sqrt(2),...]

    $ python plouffe_inverter.py smart "exp(Catalan)"
      log(K)           = Catalan                  [table 1 : Base constants, ...]

    $ python plouffe_inverter.py dev "tan(1)"
      continued fraction of x : [1, 1, 1, 3, 1, 5, 1, 7, 1, 9, 1, 11, ...]
                                 => ogf : (1 + x - x^2 + x^3)/(1 - 2*x^2 + x^4)

    $ python plouffe_inverter.py alg "sqrt(2) + 3^(1/3)"
      x is a root of : x^6 - 6*x^4 - 6*x^3 + 12*x^2 - 36*x + 1

## Number Input and Precision

The number can be a decimal (`1.2020569031595942853997`) or an expression:
`Pi`, `exp`, `ln`, `sqrt`, `GAMMA`, `Psi`, `Zeta`, `polylog`, `BesselJ`,
`LambertW`, `hypergeom`… (Maple or mpmath names), with `^` or `**` for
exponentiation. Negative numbers can be entered directly
(`lookup -0.5772…`, `lookup -pi`).

* An **expression** is exact: it is recalculated at the requested precision.
* A **decimal** is known only to the number of digits entered, which limits
  the working precision. Write `5/2` rather than `2.5` for an exact number.

Default precision, inherited from the original: 24 digits for `lookup`,
`smart`, and `dev`; 110 for `lll` and `alg`. The minimum is 8 digits for the
first three commands and 16 for `lll` and `alg`. More digits allow a broader
search: at 110 digits, `lll` combines 11 constants per table and `alg` searches
up to degree 10; at 32 digits, it combines 6 constants and searches up to degree
5.

`lll` takes about 50 seconds on one core at 110 digits (127 PSLQ searches).
The work is distributed across all available cores.

## Differences from the Maple Program

* **The web component was removed.** `pilook` and `pismart` queried the online
  Inverter database (201 million constants, at
  `bootes.math.uqam.ca`), which no longer exists. They now search through
  **3,986 110-digit constants** that were already included in the Maple program
  for `pilll` (127 tables: Γ, ψ, ζ, polylog, Bessel, Airy, Fresnel, Kelvin,
  hypergeometric functions, ζ zeros, and Bessel zeros…). The coverage is therefore
  much smaller than the online Inverter. `EISlook`, which queried the OEIS via
  `lynx`, was also removed.
* **`guessgf` (Maple's gfun package) is implemented with reduced functionality.**
  The program searches for a rational ordinary generating function (`ogf`) or
  exponential generating function (`egf`), then for a recurrence with polynomial
  coefficients (order ≤ 3, degree ≤ 3). Each candidate must be confirmed by at
  least 3 extra terms. gfun additionally handles algebraic generating functions
  and other types.
* **PSLQ relation acceptance criterion.** Maple used
  `length(v) < Digits/3` for `pilll` and `< Digits/2` for `pialg`. Here, the
  size of a relation is the total number of digits in its nonzero coefficients,
  with the same thresholds. When PSLQ finds a relation among table constants
  that does not involve x, the corresponding constant is removed and the search
  is restarted, whereas Maple failed in this case.
* **Continued fractions.** Only terms that are certain at the available precision
  are retained, whereas Maple simply removed the last 3 terms. Rational numbers
  are expanded completely (355/113 → [3, 7, 16]).
* **Additions.** The `--full` option (Maple tested only the first 11 constants
  in each table), parallel computation, and the `expand` and `tables` commands.
  `smart` also searches for x itself. Found formulas are simplified (rational
  prefixes are grouped, and duplicates are merged).
* **Small bugs fixed.** “Fibonacci rep of x” label now displayed for 1/x,
  possible infinite loop in alternating Egyptian products, and divisions by
  zero on rational numbers.

## Files

* `plouffe_inverter.py`: the program.
* * `plouffe_inverter.txt`: the original program, for Maple.
* `plouffe_tables.json`: the `val`, `noms`, and `longnames` tables, extracted
  from the Maple source.
* `test_plouffe.py`: 16 non-regression tests (`python test_plouffe.py`,
  takes a few seconds).
* `tools/extract_tables.py` regenerates the JSON from the Maple source.
  `tools/verify_tables.py` recalculates the constants with mpmath: 3,773 of
  3,986 agree to 50 digits, and none differ. The remaining 213
  (Kelvin Her/Hei functions and `GammaVal[i]`) have no mpmath equivalent.
