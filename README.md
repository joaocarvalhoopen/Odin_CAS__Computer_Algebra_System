# Odin CAS - Computer Algebra System
Something nice that I beleave was not done in Odin.

## Description
A computer algebra system in pure Odin. Type an expression, run a batch of calculations, or call the library from an Odin program. Integer and rational arithmetic are exact. Symbolic results stay symbolic until you request a numerical evaluation.

```text
cas> f(x) := (x+1)^3
f(x)
cas> expand(f(x))
x^3 + 3 * x^2 + 3 * x + 1
cas> factor(x^4-1)
(x - 1) * (x + 1) * (x^2 + 1)
cas> diff(sin(x^2),x)
2 * x * cos(x^2)
cas> integrate(1/(1+x^2),x)
atan(x)
cas> solve(x^2-5x+6 = 0,x)
[2, 3]
cas> N(pi,40)
3.1415926535897932384626433832795028841972
```

## Build and run

Tested with `odin version dev-2026-12` on Linux. Only Odin and its `core:` library are required. Run these commands from the project directory.

```sh
odin build src -out:odin-cas -o:speed
./odin-cas
./odin-cas 'factor(x^4-1)'
odin run src -- 'integrate(x^2,x,0,1)'
odin run examples
```

With Make installed, `make` builds the optimized binary, `make run` starts the calculator, and `make verify` runs the build, strict checks, both test modes and the library example.

Quote command-line expressions to protect operators from the shell. With no arguments, a terminal gets prompts and a pipe gets one response per input line. Definitions persist through the stream. Blank lines and lines beginning with `#` are ignored. A malformed batch line writes a diagnostic to standard error. The process continues with the remaining lines and exits with status 1.

```sh
printf '%s\n' 'A := [[1,2],[3,4]]' 'det(A)' 'A*inv(A)' | ./odin-cas
```

## Language and session

- `+ - * / ^ ! %` are arithmetic operators. Powers associate to the right, so `2^3^2 = 512`. Prefix minus has lower precedence than powers, so `-2^2 = -4`.
- `2x` and `3(x+1)` are products. `xy` is one variable. `x(y)` is a function call. Write `x*(y)` for multiplication.
- Decimal and scientific literals are exact. `0.1+0.2` returns `3/10`. Hexadecimal integers begin with `0x`.
- Constants include `pi` or `π`, `e`, `i` and `infinity`. Variables default to real for domain-sensitive identities. Names are case-sensitive. Unknown functions are allowed in symbolic expressions.
- `= != < <= > >=` build relations. `:=` assigns values or defines functions. Function bodies are evaluated when called. Use unassigned variable names for differentiation, summation, integration and solving.
- `[a,b,c]` is a list. A matrix is a list of equal-length rows. Indices in `get(A,2,1)` start at 1.
- `ans` and `_` recall the last value. A numerical display saved to a variable or recalled with `ans` uses the explicitly rounded decimal as a rational. Keep an exact expression in a separate variable when you need more precision later.
- `:help` lists examples. `:precision N` sets the default decimal places from 1 through the current `digits` budget. `:pretty` toggles stacked fractions, powers and aligned matrices. `:time` toggles timings. `:mem` reports expression node counts. `:history` lists terminal input. `:clear` resets definitions, display settings and work limits. `:quit` exits.

## Adjusting computation limits

Use `:limits` to see the current value and maximum for each setting. Use `:limit name value` to change one budget in the active session. Changes affect subsequent commands. `:limits reset` restores the standard work limits while retaining definitions. A failed request preserves earlier definitions and `ans`.

```text
cas> :limit degree 1400
degree 1400
cas> degree(x^1200+1,x)
1200
cas> :limits reset
limits reset
```

| Settings | Defaults in the same order | What they control |
| --- | --- | --- |
| `steps` | 1,000,000 | Expression construction and root subdivision work |
| `tower`, `field_degree`, `field_steps`, `algebraic_terms` | 16, 256, 200,000, 128 | Levels including x, generator powers, field operations and algebraic search size |
| `degree`, `prime`, `recombine`, `subsets` | 1,024, 65,521, 100,000, 20,000 | Dense degree, field characteristic and the two factor recombination searches |
| `variables`, `basis`, `reductions` | 16, 128, 200,000 | Sparse variables, Groebner basis size and term updates |
| `matrix_size` | 256 | Maximum rows and columns per matrix |
| `gruntz_terms`, `gruntz_depth` | 64, 96 | Limit expansion width and comparison depth |
| `series`, `derivatives`, `finite_terms` | 80, 256, 20,000 | Truncation degree, differentiation order and direct sum or product length |
| `root_degree`, `root_digits` | 80, 500 | Degree for real isolation and decimal places for `isolate` and `nroots` |
| `digits`, `quad_digits`, `panels` | 1,000, 60, 256 | Decimal evaluation and quadrature precision and panel count |
| `sieve`, `prime_list`, `factorial` | 100,000,000, 1,000,000, 20,000 | Prime query bound, prime list bound and factorial argument |

Values are positive integers. The minimum for `steps` is 1,000. The minimum for `prime`, `tower` and `gruntz_terms` is 2. Increase only the settings needed for a calculation. More than one budget can apply to an input. An increased budget cannot guarantee convergence, sufficient memory or a closed form. Independent checks on nesting, expression size, branch validity and numerical accuracy still apply.

## Command reference

### Expressions and algebra

| Try this | Meaning |
| --- | --- |
| `simplify(sin(x)^2+cos(x)^2)` | Combine identities and compare expression sizes |
| `expand((x+y)^5)` | Distribute products and positive integer powers |
| `together(1/x+1/y)` | Build one common denominator |
| `cancel((x^2-1)/(x-1),x)` | Remove the polynomial GCD |
| `apart(1/(x*(x-1)^2),x)` | Split a rational function into partial fractions |
| `subs(x-y,[x,y],[y,x])` | Replace subexpressions simultaneously |
| `replace(f(x)+f(y),f(_a),_a^2)` | Apply an outermost structural rewrite |
| `match(f(x,x),f(_a,_a))` | Test repeated named wildcards |
| `assume(0<x<5)`, `ask(x>0)`, `forget(x)` | Set, query and clear a strict interval |
| `assume(z,complex)` | Suppress real-only simplifications for z |
| `piecewise(x<0,-x,x)` | Select a branch when a condition is decidable |
| `abs(3+4*i)`, `re(z)`, `im(z)`, `conj(z)` | Exact complex operations |

One active domain fact per symbol can be `positive`, `negative`, `real`, `complex`, `integer`, `nonzero`, `even` or `odd`. Inference is limited. For example, positivity controls `sqrt(x^2)`, and integer or parity facts simplify `floor(x)`. Assumptions affect future evaluations. `ask` returns `unknown` when its small relation prover cannot decide.

Other operations include `sqrt`, `abs`, `sign`, `floor`, `ceil`, `round`, `exp`, `ln`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `tanh`, `gamma`, `numerator`, `denominator`, `freeof`, `trig_simplify` and `expand_log`. Some functions have symbolic rules only.

### Polynomials, ideals and equations

Dense polynomials over the rational numbers use the `degree` setting. Pass the variable explicitly when there is any ambiguity. `coeffs` lists coefficients in increasing order and `degree(0)` returns -1.

| Expression | Result or purpose |
| --- | --- |
| `poly_div(x^4-2*x^3+1,x-2,x)` | `[x^3, 1]`, the quotient and remainder |
| `gcd(x^3-x,x^2-1,x)` | `x^2 - 1` |
| `coeff((x-2)^6,x,4)` | `60` |
| `discriminant(2x^2+3x+5,x)` | `-31` |
| `resultant(x^2-1,x-3,x)` | `8` |
| `factor(x^4+5*x^2+4,x)` | `(x^2 + 1) * (x^2 + 4)` |
| `factor(x^6+3*x^4+2*x^3+2*x^2+3*x+1,x)` | `(x^3 + x + 1) * (x^3 + 2 * x + 1)` |
| `factor(x*y+x+y+1)` | `(x + 1) * (y + 1)` |
| `factor_mod(x^4-1,x,5)` | `(x + 1) * (x + 2) * (x + 3) * (x + 4)` over GF(5) |
| `irreducible(x^4+1,x)` | `true` over the rationals |
| `groebner([x*y-1,y^2-x],[x,y],lex)` | Reduced rational Groebner basis |
| `normal_form(x*y-1,G,[x,y])` | Reduce against the supplied divisor list G |
| `ideal_member(x^3-1,[x*y-1,y^2-x],[x,y])` | `true` |
| `eliminate([x^2+y^2-1,x-y],[x,y])` | `[y^2 - 1/2]` after eliminating x |
| `solve_poly([x^2+y^2=5,x+y=3],[x,y])` | `[[2, 1], [1, 2]]` |
| `solve(x^2-2,x)` | `[-sqrt(2), sqrt(2)]` |
| `solve(1/x<1,x)` | `[open(-infinity, 0), open(1, infinity)]` |
| `root_count(x^5-x-1,x,-10,10)` | `1` distinct real root in the closed interval |
| `isolate(x^5-x-1,x,12)` | Rational enclosures of width at most `10^(-12)` |
| `nroots(x^5-x-1,x,12)` | Distinct real roots rounded to 12 places, here `[1.167303978261]` |

Additional commands include `degree`, `leading_coeff`, `content`, `primitive`, `squarefree`, `poly_lcm`, `quotient`, `remainder`, `spoly` and `sturm`. The multivariate orders are `lex`, `grlex` and `grevlex`. Use the same order for basis construction and reduction.

`factor` over Q extracts the leading coefficient and splits the monic part, retaining multiplicities. `irreducible` tests univariate rational polynomials. `factor_mod` accepts a prime within the configured range and rational coefficients with invertible denominators. It prints a representative in ordinary expression syntax. Subsequent arithmetic uses the usual exact domain. Multivariate factorization uses mixed-radix encoding and checks the decoded degrees to reject spurious splits. The product of the radices must fit in `degree + 1` slots. For example, `factor_mod(x^4-1,x,1013)` gives `(x + 1) * (x + 45) * (x + 968) * (x + 1012)`.

`solve` uses exact formulas through degree four and indexed `rootof` values for higher-degree irreducible factors. It also handles some symbolic, exponential, logarithmic, trigonometric and radical equations. For example, `solve(sqrt(x+1)=x-1,x)` returns `[3]` after rejecting the extraneous candidate 0. The symbol `k` in periodic solutions ranges over the integers. An inequality solution list denotes a union of open intervals and included points. Inequality breakpoints must be rational. Use `isolate` for rational bounds or `nroots` for rounded real roots. `solve_poly` handles triangular systems with rational solutions.

### Algebraic extensions and implicit functions

Use `algroot(polynomial,y,k)` for a polynomial in y, or `rootof([c0,c1,...,cn],k)` for coefficients in ascending order. The index starts at 1. Coefficients may depend on the independent variable, parameters and earlier algebraic values. Use a simple branch of a separable relation. For field arithmetic, supply an irreducible defining polynomial over the preceding field. A denominator must be invertible modulo that polynomial.

```text
cas> Y := algroot(y^3+y-x,y,1)
rootof([-x, 1, 0, 1], 1)
cas> alg_reduce(Y^3+Y-x,x)
0
cas> alg_reduce((3*Y^2+1)*algdiff(Y,x),x)
1
cas> Z := algroot(z^2+Y*z-x,z,1)
rootof([-x, rootof([-x, 1, 0, 1], 1), 1], 1)
cas> alg_reduce(Z^2+Y*Z-x,x)
0
cas> alg_reduce(diff(risch(Y,x),x)-Y,x)
0
cas> alg_reduce(1/(sqrt(2)+sqrt(3)),x)
sqrt(3) - sqrt(2)
```

`alg_reduce(f,x)` computes a power-basis representative and `algdiff(f,x)` differentiates in that field. Ordinary `diff` can also differentiate implicit roots. For fixed rational coefficients, real roots occupy the first indices in increasing order. Remaining indices distinguish formal conjugates. For variable coefficients, the index labels a local branch. Reordering roots at a new parameter value does not track analytic continuation through a branch crossing.

### Matrices

`A := [[1,2],[3,4]]` defines a matrix. `A * inv(A)` gives `[[1, 0], [0, 1]]`. Multiplication respects matrix order. `A^(-1)` also computes the inverse.

| Commands | Convention |
| --- | --- |
| `det(A)`, `trace(A)`, `transpose(A)`, `adjoint(A)`, `rank(A)` | Exact scalar or matrix results |
| `identity(3)`, `matmul(A,B)`, `kron(A,B)`, `dot(u,v)` | Products and constructors |
| `ref(A)`, `rref(A)`, `nullspace(A)`, `rowspace(A)`, `colspace(A)` | Echelon forms and lists of basis vectors |
| `linsolve(A,[2,3])` | Solution coordinates in column order |
| `solve([x+y=5,x-y=1],[x,y])` | `[3, 2]`. Free coordinates use t1, t2 and so on |
| `lu(A)`, `qr(A)` | `[P,L,U]` with `P*A=L*U` and `[Q,R]` with `A=Q*R` |
| `snf(A)`, `smith(A)` | Integer Smith form D or `[D,U,V]` with `U*A*V=D` |
| `hnf(A)`, `hermite(A)` | Row Hermite form H or `[H,U]` with `U*A=H` |
| `charpoly(A,x)`, `eigenvalues(A)`, `eigenvectors(A)` | `det(x*I-A)`, roots with multiplicity, or eigenvalue and basis pairs |
| `jordan(A)`, `jordan_form(A)` | Jordan matrix J, with ones directly above the diagonal within each block |
| `jordan_decomposition(A)`, `jordan(A,transform)` | `[P,J]` satisfying `A*P = P*J` |
| `jordan_basis(A)`, `diagonalize(A)` | P alone, or `[P,D]` when all blocks have size one |
| `minpoly(A,t)`, `minimal_polynomial(A,t)` | Monic minimal polynomial, using x when the variable is omitted |

The `matrix_size` setting controls input dimensions. Large symbolic matrices can reach the work limit earlier. Symbolic elimination assumes a pivot is nonzero unless it simplifies to zero. QR requires independent real columns.

Jordan decomposition accepts rational and symbolic matrices. General symbolic inputs use cyclic decomposition and may return indexed roots. For example, `minpoly([[0,1,0],[0,0,1],[a,b,c]],t)` gives `t^3 - c*t^2 - b*t - a`. Symbolic results assume generic parameters. Substituting values that merge eigenvalues or make a pivot zero can change the block structure. Recompute the decomposition after such substitutions. Inconclusive symbolic elimination reports a diagnostic.

```text
cas> A := [[2,0],[3,2]]
[[2, 0], [3, 2]]
cas> D := jordan_decomposition(A)
[[[0, 1], [3, 0]], [[2, 1], [0, 2]]]
cas> A*get(D,1)-get(D,1)*get(D,2)
[[0, 0], [0, 0]]
cas> minpoly(A,t)
t^2 - 4 * t + 4
```

### Calculus and differential equations

| Expression | Meaning |
| --- | --- |
| `diff(x^7,x,3)` | Third derivative |
| `implicit_diff(x^2+y^2=1,x,y)` | dy/dx |
| `grad(x^2*y,[x,y])`, `hessian(x^2*y,[x,y])` | First and second partial derivatives |
| `jacobian([x*y,x+y],[x,y])`, `curl([-y,x,0],[x,y,z])` | Coordinate derivatives |
| `series(exp(x)/x^2,x,0,4)` | Local expansion through degree 4, including poles |
| `limit(1/x,x,0,left)` | `-infinity`. Also accepts `right` or no side |
| `gruntz(exp(x+exp(-x))-exp(x),x,infinity)` | `1` after cancellation of the dominant terms |
| `limit(((1+1/x)^x-e)*x,x,infinity)` | `-e / 2` |
| `integrate(2x*exp(x^2),x)` | One primitive, without an additive constant |
| `integrate(1/(1+exp(x)),x)` | `x - ln(exp(x) + 1)` |
| `risch((1+2*x^2)*exp(x^2),x)` | `x * exp(x^2)` |
| `risch(exp(x^2),x)` | `non_elementary(exp(x^2), x)` |
| `integrate(1/sqrt(1-x^2),x,-1,1)` | `pi` |
| `integrate(1/x^2,x,-1,1)` | `divergent` |
| `sum(k^2,k,1,n)`, `product(k,k,1,10)` | Polynomial sum or finite product |
| `ode(2*y+4,y,x,0,1)` | Solve `y' = 2*y+4` with `y(0) = 1` |
| `ode2(1,0,4,x)` | Solve `y'' + 4*y = 0` |
| `laplace(exp(-2t)*sin(3t),t,s)` | `3 / ((s + 2)^2 + 9)` |
| `ilaplace(1/(s+2)^3,s,t)` | `t^2 * exp(-2 * t) / 2` |

`divergence` and `laplacian` also accept coordinate lists. `taylor(f,x,c,n)` and `maclaurin(f,x,n)` include degree n within the `series` budget. `ode(rhs,y,x)` handles selected linear and Bernoulli equations, using C for a free constant. Bernoulli substitution can exclude singular solutions. `ode2(a,b,c,x)` takes rational constants in `a*y'' + b*y' + c*y = 0`.

#### Limit and integration conventions

`limit` and `gruntz` use most rapidly varying subexpressions and generalized series in a positive scale approaching zero. They also have direct and quotient rules. The intended domain is real exp-log expressions on a suitable one-sided neighborhood. The expansion widens adaptively up to `gruntz_terms`. Unresolved order comparisons or deeper cancellations can leave a limit unevaluated.

`integrate` uses direct rules first and then differential-field reduction. `risch(f,x)` requests the decision path explicitly. It can return a primitive, `non_elementary(f,x)` for a proved obstruction, or the unchanged `risch(f,x)` if the method cannot decide. For example, `risch(sin(x)/x,x)` stays formal. Ordinary `integrate` keeps an unsolved integral in its original form. A work-limit error supplies no evidence about whether a primitive exists.

#### Symbolic coefficients and algebraic integrals

The integration variable determines the constant field. Symbols, functions of other variables, `pi`, `i`, and algebraic constants can all serve as coefficients. Logarithms, exponentials, radicals and implicit polynomial roots may be combined. Results apply locally on regular branches. Real logarithmic primitives may contain `ln(abs(...))`.

| Input | Result |
| --- | --- |
| `risch(exp(a*x+b),x)` | `exp(a*x+b)/a` for nonzero a |
| `risch(exp(sin(a)*x),x)` | `exp(x*sin(a))/sin(a)` for nonzero sin(a) |
| `risch(1/(x^2+a^2),x)` | `atan(x/a)/a` for nonzero real a |
| `risch((a+2*x)/(x^2+a*x+1)^(2/3),x)` | `3*(x^2+a*x+1)^(1/3)` |
| `risch(x^4/(1+x^5)^(3/7),x)` | `7*(x^5+1)^(4/7)/20` |
| `risch(1/sqrt(x^3+x+1),x)` | `non_elementary(1 / sqrt(x^3 + x + 1), x)` |

Parameter divisions use generic nonzero denominators. For exceptional values, substitute into the integrand before integrating. For example, `risch(subs(exp(a*x),a,0),x)` returns x. Arbitrary constant expressions can hide identities that the simplifier cannot prove. The algebraic solver can recover exact differentials in finite separable extensions, and it recognizes selected logarithmic and non-elementary cases. It does not decide every algebraic integral or every possible constant identity. A failed search stays unresolved.

`logsum(H,W,t)` represents the finite sum of `W(a)*ln(t-a)` over the distinct roots a of the monic square-free polynomial H. Coefficients in H and W are in ascending order. The integration routine establishes that the weights at those roots are constant. The CAS can differentiate the resulting sum exactly. When H has rational coefficients and all its roots are real, numerical evaluation uses the real primitive with `ln(abs(t-a))`. Complex-valued branches remain symbolic.

### Integers and combinatorics

- `gcd`, `lcm`, `egcd`, `divmod`, `mod`, `isqrt`, `iroot`, `hex`, `bitlen`, `bitand`, `bitor`, `bitxor`, `bitnot`, `shl` and `shr` operate on integers. `divmod` truncates toward zero. `mod` gives a nonnegative residue.
- `modinv(5,13)` returns `8`. `powmod(5,-2,13)` returns `12`. `crt([2,3,2],[3,5,7])` returns the residue and combined modulus `[23, 105]`.
- `isprime` checks divisibility up to the square root. `primepi` and `primes` use a segmented sieve. The `sieve` setting applies to all three, and `prime_list` also applies to `primes`. `continued_fraction` accepts a rational number.
- `100!`, `binomial(100,50)`, `fib(100)`, `stirling1(5,2)`, `stirling2(5,2)`, `bell(10)`, `bernoulli(12)`, `catalan(10)` and `partitions(20)` are exact. The first-kind Stirling numbers are signed and `bernoulli(1) = -1/2`.

### Numerical evaluation

`N(expr,places)` requests decimal places after the point. The default is 30. `ball(expr,places)` returns two outward-rounded endpoints. `quad(f,x,lo,hi,places)` independently integrates supported smooth real functions with rational endpoints and a Taylor remainder bound. The `quad_digits` and `panels` budgets control the requested precision and subdivision count.

```text
cas> ball(1/3,10)
[0.3333333333, 0.3333333334]
cas> N(get(solve(x^5-x-1=0,x),1),30)
1.167303978261418684256045899855
cas> quad(exp(-x^2),x,0,1,16)
0.7468241328124270
```

An explicit numerical request fails if the supported interval operations cannot establish the requested precision. The numerical evaluator handles real expressions only. An interval encloses the expression after symbolic normalization. Keep domain restrictions in mind when canceling factors or substituting at a singularity.

## Odin library

From a sibling directory such as `examples`, import `../src/cas`. The complete session example is in [examples/demo.odin](examples/demo.odin).

```odin
package main

import "core:fmt"
import "../src/cas"

main :: proc() {
    r := cas.calculate("factor(x^4-1)")
    defer delete(r.text)
    if r.ok {
        fmt.println(r.text)
    } else {
        fmt.eprintln(r.text)
    }
}
```

Use a zero-initialized `cas.Session` with `cas.execute(&session, line, allocator)` for persistent bindings. Delete each returned text with its allocator. Call `cas.reset(&session)` before releasing the backing allocator. Keep an initialized session at a stable address and use one session per concurrent caller. Internal expression procedures require the evaluation context installed by the public entry points. Low-level `src/num` values are immutable and may share limbs. Use an arena as `context.allocator` for those operations.

Each session also exposes a `cas.Work_Limits` array. Set individual entries before calling `execute`. Zero selects the project default. For example, `session.limits[.digits] = 1200` allows `N(1/7,1100)` in that session. The numerical and algebraic budgets are independent.

## Verification and scope

```sh
odin check src -vet -warnings-as-errors
odin test tests -all-packages
odin test tests -all-packages -o:speed -warnings-as-errors
```

The tests use deterministic inputs and Odin tracking allocators. They check exact laws, interval containment, substitution, differentiation of primitives, matrix transformations, critical pairs, parser round trips and malformed input. Each test checks the live allocation map and bad-free list after cleanup.

This is a working subset of the [master plan](odin_cas_architecture_and_implementation_plan.md). Cancellation uses formal rational-function equality and can lose excluded points. Solvers and calculus routines may leave an expression unevaluated. A returned `undefined` represents an invalid operation or a nonexistent supported limit. Errors include unsupported numerical requests and explicit work limits. Treat the calculator as a local tool for trusted input. Resource guards do not impose a hard memory or time quota.

[HOW_IT_ALL_WORKS.md](HOW_IT_ALL_WORKS.md) explains the algorithms, test coverage and remaining work. `src/main.odin` contains the CLI, `src/num` the number tower, `src/cas` the expression engine and mathematical algorithms, and `tests` the test suite. The symbolic modules share one package to use the same canonical constructors and memory context.

## License

Odin CAS is licensed under the [MIT License](LICENSE).

## Have fun
Best regards, <br>
Joao Carvalho
