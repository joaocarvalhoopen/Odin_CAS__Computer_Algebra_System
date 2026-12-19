# How Odin CAS works

This guide follows the code from a line of input to an exact result or a numerical enclosure. The [command reference](README.md) lists the supported forms. The [roadmap](odin_cas_architecture_and_implementation_plan.md) describes the longer-term goals.

## 1. A request from start to finish

Consider `cancel((x^2-1)/(x-1),x)`.

1. `execute` creates a dynamic arena and installs it as the Odin context allocator. It restores the live session values into a request-local engine.
2. The lexer produces identifiers, numbers and operator tokens. A Pratt parser builds an interned syntax tree. Holding operator calls in this phase allows the left side of `:=` and the body of a user function to keep their meaning.
3. Evaluation resolves names and constructs sums, products and powers. Division becomes multiplication by a negative power. Operands share nodes whenever their structures match.
4. `rational_parts` finds a numerator and denominator and recognizes their rational coefficient arrays. For this expression the arrays are `[-1,0,1]` and `[-1,1]`.
5. Long division gives quotient `[1,1]` and remainder zero. The monic GCD is `x-1`. Dividing both parts by the GCD gives `(x+1)/1`.
6. The printer produces `x + 1`. The successful result becomes `ans`. Only reachable definitions go into session storage. The returned text is cloned into the caller's allocator before the temporary arena is destroyed.

This equality holds as an identity of rational functions. The original expression excludes x = 1. A simplified value carries no separate list of excluded points. When exclusions matter, keep the original denominator and check it separately.

## 2. Memory and ownership

The public interface lives in [session.odin](src/cas/session.odin). Both `calculate` and `execute` take an optional allocator. Internally, procedures use `context.allocator`, which Odin passes through the call tree. The temporary `context.user_ptr` identifies the engine and its interning table. No process-wide mutable expression cache is required.

A persistent session has a second arena. Restoring a snapshot clones the live expression graph with a source-to-destination map. The map ensures that two references to one source node still share a destination node. Names, rational limbs and argument slices are copied. The new arena holds no references to a released input string. Once the line succeeds, the session arena is reset and rebuilt from the working graph. A failed parse or evaluation leaves the preceding snapshot intact. Resetting the session destroys its remaining blocks.

This choice keeps memory associated with live values across commands. It costs a graph copy per request, so large retained definitions slow later requests. A dynamic arena can reuse blocks after reset. Peak storage for one expensive symbolic expansion can greatly exceed the printed result. Numerical quadrature uses an additional reusable panel arena and copies out only the two final endpoints.

The caller owns `Result.text`, even when it contains an error. For low-level number operations, set a dynamic arena as the active allocator and retain it throughout the lifetime of every derived value. A sign change or multiplication by one can reuse a previous magnitude. Deleting the limbs of individual intermediates would break that sharing.

### Resource accounting

[limits.odin](src/cas/limits.odin) defines the validated budgets. Each session carries an array indexed by algorithm or resource. A zero entry in the Odin API selects the default. Each request copies the settings before restoring its live graph. Restoring saved values has its own phase so repeated use of a large definition does not consume every new calculation's step budget.

The calculator records resource exhaustion separately from algebraic failure. For example, limiting the size of the algebraic coefficient system cannot establish that an integral is non-elementary. A reported limit error aborts the request before committing a new snapshot. Some optional strategies, such as a wider Gruntz expansion, can reach a local limit and let another exact method try. See [the settings table](README.md#adjusting-computation-limits) and run `:limits` to inspect the effective values. These counters measure algorithm-specific work. They do not measure total wall time or guarantee a particular peak memory use.

## 3. Exact numbers

### Integer representation and division

[integer.odin](src/num/integer.odin) uses an explicit sign and a little-endian array of unsigned 64-bit limbs. Let B = 2^64. The magnitude is `d[0] + d[1]*B + d[2]*B^2 + ...`. Zero has an empty magnitude and a nonnegative sign. Trimming removes redundant high zeros. Decimal parsing multiplies the magnitude by ten and adds the next digit. Output uses chunks of 18 decimal digits. Hexadecimal output consumes whole limbs.

Addition propagates a carry held in a u128. Opposite signs require comparing magnitudes and subtracting the smaller from the larger. Schoolbook multiplication adds one product, one destination limb and one carry in a u128. The maximum is `(B-1)^2 + 2*(B-1) = B^2-1`, which fits exactly.

Balanced inputs with at least 32 limbs use Karatsuba multiplication. Write `a = ah*B^k+al` and `b = bh*B^k+bl`. Compute three products.

```text
lo  = al*bl
hi  = ah*bh
mid = (ah+al)*(bh+bl)-lo-hi
a*b = lo + mid*B^k + hi*B^(2*k)
```

The recursive work grows like `n^log2(3)` for balanced n-limb operands. The implementation uses schoolbook multiplication for smaller or highly unbalanced inputs.

A single-limb divisor uses a high-to-low scan. Multi-limb division uses normalized long division, also called Knuth Algorithm D. Shift both magnitudes until the divisor's highest bit is set. Estimate one quotient limb from the leading two dividend limbs and the leading divisor limb. Check the estimate against the second divisor limb. Subtract the estimated multiple, correcting an overshoot by adding the divisor back once. Unshift the remainder and restore signs. The signed result obeys `a = q*b+r`, `abs(r) < abs(b)`, with q truncated toward zero.

Euclid repeatedly maps `(a,b)` to `(b,a mod b)`. Extended Euclid carries the coefficients expressing each remainder in terms of the original inputs. Integer roots start above the answer and iterate `y = floor(((k-1)*x + floor(a/x^(k-1)))/k)` until no decrease is possible.

### Rationals and complex numbers

[rational.odin](src/num/rational.odin) reduces fractions by a nonnegative GCD and moves the sign into the numerator. The denominator is positive and zero is `0/1`. For instance `12.34e-5` is `1234/10^7`, which reduces to `617/5000000`. No binary floating-point representation is involved.

Exact complex numbers are rational pairs. Multiplication uses `(a+b*i)*(c+d*i) = (a*c-b*d)+(a*d+b*c)*i`. Inversion divides the conjugate by `a^2+b^2` after excluding zero. The symbolic engine also handles expressions such as `i*sqrt(3)` outside the rational-pair subset.

[modular.odin](src/num/modular.odin) supplies nonnegative residues, modular inverses and congruence merging. For two positive moduli m and n, compatibility requires `gcd(m,n)` to divide the difference of the residues. A successful merge uses modulus `lcm(m,n)`. Signed bit operations use one extra sign limb and a temporary two's complement representation.

## 4. Syntax, interning and simplification

The parser reads a left operand, then consumes operators that bind at least as strongly as the current threshold. A left-associative operator raises the threshold on the right. Exponentiation reuses its own threshold, producing `a^(b^c)`. Unary minus falls between multiplication and exponentiation. The printer uses the same relative precedence to retain necessary parentheses. Diagnostics include the offending line, a one-based byte column and a caret.

[expr.odin](src/cas/expr.odin) stores immutable expression nodes. A 64-bit hash combines the variant, name, ordered child hashes and numeric limbs. Equal hashes lead to a structural comparison. A collision cannot by itself identify two different expressions. Pointer equality then suffices for already-interned children in the current request.

There are three important normalization steps.

1. Flatten associative operations. A nested sum becomes a single sequence of terms.
2. In sums, extract a rational coefficient and use the residual node as a key. In products, use bases as keys and add rational exponents. Thus `2*x+3*x` becomes `5*x` and `x^2*x^3` becomes `x^5`.
3. Order distinct factors by variant, value, name and argument structure. Sum terms first use a decreasing degree estimate. Structural ordering breaks ties. This removes iteration order from the printed result.

These steps choose one representation for the identities they explicitly implement. They cannot decide every mathematical equality. For example, `(x+1)^2` and `x^2+2*x+1` require expansion to agree. `simplify` considers identities, cancellation and bounded expansion, accepting shorter candidates. The expansion estimate, three-pass limit, expression depth and operation counters constrain growth.

For branching identities, a real variable gives `sqrt(x^2) = abs(x)`. A positive variable gives x. A complex assumption prevents that real-domain rewrite. A strict interval can establish a sign. Structural patterns match already normalized argument order. Repeated wildcards have to bind to one identical node. They do not perform an exhaustive search over operand permutations.

## 5. Polynomial algorithms

### Dense univariate operations

In [poly.odin](src/cas/poly.odin), the coefficient at index k multiplies `x^k`. Removing leading zeros makes the zero polynomial the empty vector, with degree -1. Multiplication is dense convolution with zero skipping. Long division cancels the leading term using a rational quotient. Euclidean division ends when the remainder vanishes. Scaling the last nonzero divisor to leading coefficient one gives a unique GCD.

The resultant recurrence uses `Res(A,B) = (-1)^(m*n)*lc(B)^(m-r)*Res(B,R)` for `m = degree(A) >= n = degree(B)`, nonzero remainder R and `r = degree(R)`. A shared nonconstant factor yields zero. For degree d the discriminant is `(-1)^(d*(d-1)/2)*Res(P,P')/lc(P)`.

Yun's square-free decomposition starts with monic f, `c = gcd(f,f')` and `w = f/c`. At multiplicity j, extract `w/gcd(w,c)`, then update w and c by removing the extracted layer. A repeated factor is therefore solved once and can be restored with its original multiplicity.

### General rational factorization

The rational-root test remains a fast path. For a square-free layer without an obvious rational root, [finite.odin](src/cas/finite.odin) and [hensel.odin](src/cas/hensel.odin) implement modular factorization. The algorithms use small prime fields for intermediate calculations and arbitrary-precision integers for reconstruction.

1. Clear denominators and remove content. Let F be the resulting primitive polynomial and L its positive leading coefficient. Choose a prime p that preserves the degree and keeps F relatively prime to its derivative modulo p. The search compares up to four usable primes within the `prime` setting.
2. Make the reduction monic. In the quotient by this polynomial, form the matrix whose column j is the remainder of `x^(p*j)`. Subtract the identity and find its kernel over the prime field. A vector represents a polynomial b with `b^p = b` in the quotient. On each irreducible component its value is a field constant. Computing `gcd(F,b-c)` over c in the field separates the components. This is Berlekamp splitting. The public `factor_mod` also handles repeated factors, including vanishing formal derivatives by taking p-th roots.
3. Suppose `F = L*product(g_i) mod M`, initially with M = p. To lift to M*p, subtract the current product from F and divide the error by M. Modulo each original factor, multiply that error by the inverse of `L*product(g_j for j != i)`. Coprimality guarantees the inverse. Add M times each resulting correction to its factor. Cross-products of two corrections vanish modulo M*p.
4. Continue until M exceeds `2*abs(L)*2^degree(F)*sum(abs(F_i))`. This conservative coefficient bound permits unique centered reconstruction of factors scaled by L. Each rational factor corresponds to a subset of the lifted factors. It suffices to search one of each complementary pair. Remove the candidate's integer content and test exact divisibility over Z. Recurse on both sides of any successful split.

A square-free reduction that is irreducible already proves irreducibility over Q. A reducible reduction alone proves nothing about splitting over Q. For example, `x^4+1` is irreducible over Q even though its reduction modulo 2 is `(x+1)^4`. Exhausting the subset search is distinct from hitting the work limit. Budget exhaustion raises a diagnostic.

For p above 127, evaluating every possible field constant can be expensive. The finite-field splitter translates a Frobenius-fixed element and partitions its values by the three possible results of raising to `(p-1)/2`. Every split uses an exact polynomial GCD. Inconclusive separation after 128 translations produces an error. The prime ceiling keeps individual coefficient products within signed 64-bit arithmetic on the supported build.

For `x^n-1` the factorizer directly constructs the cyclotomic polynomials indexed by divisors of n. For `x^n+1` it takes divisors of 2*n that do not divide n. This avoids large Frobenius matrices and exponential recombination for these inputs.

For several variables, [multivariate.odin](src/cas/multivariate.odin) uses Kronecker substitution. With degrees d0, d1 and d2, the exponent tuple (i,j,k) maps to `i+(d0+1)*(j+(d1+1)*k)`. The univariate image can acquire extra factors. For a proposed split, decode both sides and check the sum of their degrees in each variable against the original degrees. This ensures multiplication cannot carry digits into the next variable. The decoded product then agrees by injectivity. Recursion normalizes contents and combines equal factors. The product of the radices determines the dense storage requirement, so even sparse high-dimensional inputs can exceed the current size limit.

For partial fractions let a monic denominator be a product of coprime powers `M = f^k`. Multiply the proper numerator by the inverse of `Q/M` modulo M. This inverse exists because the factors are coprime. Repeated division of the local residue by f supplies the coefficients of `1/f^j`. The polynomial quotient is added back.

### Sparse multivariate operations

[groebner.odin](src/cas/groebner.odin) represents a polynomial by a map from exponent vectors to rational coefficients. Zero coefficients are deleted. Lexicographic order compares the first unequal exponent. Graded lexicographic order first compares total degree. Graded reverse lexicographic order compares equal degrees from the last variable, preferring the smaller exponent at the last difference.

For leading monomials A and B let L have componentwise maximum exponents. The S-polynomial is `(L/LT(f))*f - (L/LT(g))*g`, with leading coefficients included in LT. The two leading terms cancel. Division repeatedly subtracts a multiple of an eligible basis polynomial. If no leading monomial divides the current term, move that term to the remainder.

Buchberger completion processes critical pairs by least common multiple degree. Pairs with relatively prime leading monomials can be skipped by the product criterion. Each nonzero remainder is made monic and added to the basis. Final interreduction drops redundant leading monomials and reduces each polynomial by the others. Membership uses the zero-remainder test. Lex elimination retains basis elements free of the first specified variables. A triangular rational system can then be solved by back-substitution and checking all original residuals.

The `variables`, `basis` and `reductions` settings bound the variable count, basis size and term updates. The current monomial layout has 32 exponent slots. Groebner bases can grow very rapidly even for a few variables.

## 6. Matrices and integer forms

[linalg.odin](src/cas/linalg.odin) validates rectangular lists and copies the rows before mutating them. Bareiss elimination replaces a trailing entry by

```text
(pivot*A[i,j] - A[i,k]*A[k,j]) / previous_pivot
```

The initial previous pivot is 1. The determinant identities for minors make these divisions exact over integral inputs. Row swaps reverse the determinant sign. Missing pivots give zero. The determinant of the empty matrix is 1.

Row reduction normalizes each pivot and clears its column. The pivot count is the rank. Each free column gives one nullspace vector. Reducing `[A | I]` produces the inverse when every original column has a pivot. LU records row permutations and lower multipliers. Real QR uses unnormalized orthogonal columns during projection to delay square roots. The characteristic polynomial is computed as a polynomial determinant. Eigenspaces use the kernel of `A-lambda*I`. Nested radicals may leave a zero test unresolved in symbolic elimination.

[normal_forms.odin](src/cas/normal_forms.odin) tracks integral row and column operations. Hermite form uses Euclid below each pivot, makes the pivot positive, and reduces entries above it to nonnegative residues. Smith form alternates row and column operations. If a trailing entry is not divisible by the pivot, adding its row to the pivot row allows another gcd reduction. The algorithm advances only after the pivot divides the remaining block. Elementary swaps, sign changes and integer row additions are unimodular, so the recorded transformations certify `H=U*A` and `D=U*A*V`.

### Jordan chains and minimal polynomials

[jordan.odin](src/cas/jordan.odin) uses the Faddeev-LeVerrier recurrence for rational matrices. Starting with B0 = I, compute `c_k = -trace(A*B_(k-1))/k` and `B_k = A*B_(k-1)+c_k*I`. These c values give the monic characteristic polynomial. For each irreducible factor f of multiplicity m, work in the exact field Q[t]/(f). The residue of t stands for an eigenvalue. Multiplication reduces modulo f, while extended polynomial Euclid supplies division by nonzero field elements.

Let N = A-t*I. Find the kernels of N, N^2 and successive powers until the dimension reaches m. A vector v in the kernel of N^k supplies the candidate chain `[N^(k-1)*v, ..., N*v, v]`. Consider the longest chains first. Keep a chain when its first vector increases the rank of the selected eigenvectors. Because applying N steps down a chain, independence of these bottom vectors gives independence of all the selected chain vectors. For the columns P and block matrix J this gives `A*P=P*J`.

The same calculation applies at each conjugate root. The output substitutes radical expressions when available and indexed roots otherwise. Positive powers of an indexed root reduce modulo its defining polynomial. The largest chain length for f is its exponent in the minimal polynomial. For example, a matrix with three copies of eigenvalue 2 and block sizes 2 and 1 has characteristic polynomial `(x-2)^3` and minimal polynomial `(x-2)^2`.

Diagonal matrices use a permutation basis. The triangular and two-dimensional symbolic paths check the similarity identity directly. For more general symbolic matrices, [jordan_symbolic.odin](src/cas/jordan_symbolic.odin) applies polynomial row and column operations to `t*I-A`. A row update `row_i -= q(t)*row_j` changes the corresponding generator by `g_j += q(A)*g_i`. Column operations change the chosen relations. Polynomial Euclid gives cyclic summands with monic annihilators h. The implementation checks `h(A)*g = 0` for each generator g and checks that the summand degrees add up to the dimension.

For an eigenvalue lambda of multiplicity k in h, the j-th chain vector is the result of applying `h(t)/(t-lambda)^j` at A to g, for j from 1 through k. Multiplying by `A-lambda*I` sends the first vector to zero and each later one to its predecessor. The minimal polynomial is the least common multiple of the cyclic annihilators. A degree-preserving specialization with no repeated root proves generic separability. Other cases use square-free decomposition over the parameter field.

Symbolic pivots and leading coefficients are treated generically. Specializing a parameter can merge eigenvalues, invalidate divisions or alter the rank. Recompute the decomposition at such exceptional parameter values.

## 7. Calculus and equations

[calculus.odin](src/cas/calculus.odin) differentiates by linearity, products, chains and powers. For a varying base and exponent the formal rule is `d(u^v)/dx = u^v*(v'*ln(u)+v*u'/u)` on a regular branch. An unknown function can retain a formal derivative.

Taylor coefficients are `f^(j)(c)/j!`. Local division removes a leading zero of order m in the denominator before recursively determining quotient coefficients. The resulting Laurent expansion starts at degree -m. Some isolated fractional-power factors are handled by shifting a regular series. Series output is a finite truncation, with no error term implied.

### Gruntz limits

[gruntz.odin](src/cas/gruntz.odin) follows the most rapidly varying subexpression method in [Dominik Gruntz's thesis, chapter 3](https://cybertester.com/data/gruntz.pdf#page=46). For a finite endpoint a, substitute `a+1/x` or `a-1/x` and send x to positive infinity. The two sides are compared for a two-sided limit. Negative infinity uses a sign reversal.

The engine rewrites variable powers as exponentials of logarithms on real branches where that transformation is valid. It traverses the expression, retaining the fastest varying class. Two positive candidates u and v are compared by recursively finding the limit of `ln(u)/ln(v)`. A zero quotient gives priority to v, an unbounded quotient gives priority to u and a finite nonzero quotient puts them in the same class. A cache avoids repeating completed comparisons. A comparison cannot use its own unfinished answer.

When x belongs to this class, substitution of exp(x) moves logarithmic coefficients to a slower scale. Choose a positive w approaching zero from an exponential in the class or its reciprocal. Each exponential exp(g) in that class becomes `w^q * exp(g-q*ln(w))`, with q the limiting ratio of g to ln(w). The correction retains information that would be lost by replacing each exponential with its growth order alone.

For example, take `exp(x+exp(-x))-exp(x)` and choose `w=exp(-x)`. The difference is `(exp(w)-1)/w`, with leading term 1 and next term w/2. [asymptotic_series.odin](src/cas/asymptotic_series.odin) represents ordered power-coefficient pairs and a cutoff for the first unknown coefficient. In a product, each operand's cutoff is shifted by the other's leading exponent. When cancellation exhausts a known prefix, the engine doubles the expansion width from 2 up to `gruntz_terms`, including a final partial step for a non-power-of-two budget. An unknown tail cannot be treated as an exact zero.

A positive leading exponent gives zero. A negative exponent uses the eventual sign of the coefficient to select the direction of divergence. A zero exponent reduces the problem to the limit of its slower coefficient. Constant comparisons use exact arithmetic and, when needed, outward-rounded enclosures that exclude zero. The existing rational, substitution, bounded L'Hopital and pole-direction methods remain available for unresolved cases.

### Risch integration

[integrate.odin](src/cas/integrate.odin) tries constant extraction, linearity, a primitive table, matching a multiple of an inner derivative, polynomial integration by parts and exact partial fractions. For example, `2*x*exp(x^2)` contains the derivative of `x^2`, so its primitive is `exp(x^2)`. Quadratic denominators are completed to squares. Repeated powers use a reduction recurrence. An indefinite result omits the arbitrary additive constant.

The [Risch driver](src/cas/risch.odin) builds a differential field tower. The mathematical background for the exponential and logarithmic steps is described in [Manuel Bronstein's Symbolic Integration I](https://link.springer.com/book/10.1007/978-3-662-03386-9). Write D for differentiation with respect to the original variable. The bottom generator is x, with D(x)=1. A logarithmic generator t has `D(t)=D(u)/u` and an exponential generator has `D(t)=D(u)*t`, where u lies in the preceding field. Algebraic generators carry a defining polynomial and an implicit derivative. [risch_field.odin](src/cas/risch_field.odin) uses polynomials in the highest generator with lower-field coefficients, recursively reducing numerator and denominator by their GCD. Rational multiples of the same exponential argument use one generator, so `exp(-x)` and `exp(-2*x)` become reciprocal powers of the same t.

**Symbolic coefficients.** [risch_constants.odin](src/cas/risch_constants.odin) regards a scalar expression independent of the integration variable as a constant. For example, `D(sin(a))=0` when differentiating with respect to x. To solve a constant linear combination of field elements, clear the common denominator in the highest variable. Equate coefficients and descend until only equations over constants remain. Incremental elimination solves those equations. Explicit radicals and indexed algebraic numbers can be inverted in a separate constant extension. The constant field can include opaque expressions, subject to the identities the engine can actually establish.

Zero recognition matters for division, linear independence and negative decisions. For generic symbols a surviving pivot is treated as nonzero. A parameter identity invisible to the simplifier can invalidate that assumption. General decision procedures have mathematical limits. [Richardson's theorem](https://www.math.tecnico.ulisboa.pt/~lgodin/Seminario/richardson.pdf) gives undecidability results for sufficiently expressive classes of real elementary expressions. That result does not imply that every smaller constant field is undecidable. The calculator applies verified algebraic identities, treats the remaining symbols generically and withholds the tower's negative decision when symbolic coefficients or algebraic levels have entered the calculation.

**Repeated poles.** Divide off the polynomial part and isolate powers of the exponential generator in the denominator. At a normal pole h of multiplicity k > 1, subtract `D(v/h^(k-1))`. Its highest pole has numerator `-(k-1)*v*D(h)` modulo h. Inverting D(h) modulo h determines v, reducing the pole order by one. This Hermite reduction leaves simple normal fractions and an exact rational primitive.

**Simple poles.** For a fraction p/h with square-free monic h, compute `w = p / D(h) mod h`. The values w(a) at roots of h must be constant differential residues. [risch_residues.odin](src/cas/risch_residues.odin) computes the monic Rothstein-Trager residue polynomial using traces of powers of multiplication by w and Newton identities. This gives the roots of the resultant without expanding a symbolic determinant. Nonconstant coefficients obstruct an elementary primitive in the supported independent tower.

For a rational residue c, the corresponding log argument is `gcd(h,w-c)`. A conjugate pair can give a real arctangent. More general algebraic residues are retained as `logsum(H,W,t)`, the finite sum of `W(a)*ln(t-a)` over roots a of H. The weights are constant. If a pole moves, differentiating H(a)=0 determines its motion. The derivative of the sum is computed by polynomial remainders without approximating any poles. In exponential extensions the leading coefficient of the logarithmic derivative also contributes a polynomial correction.

**Polynomial and Laurent parts.** For logarithmic t, descend from the highest power using the relation `D(b_j)+(j+1)*b_(j+1)*D(t)=f_j`. Reduce the residual in the preceding field and solve for rational linear combinations of available logarithmic derivatives. For exponential t and nonzero j, solve `D(b_j)+j*D(u)*b_j=f_j`, including negative j. The constant term descends to the preceding field.

[risch_equation.odin](src/cas/risch_equation.odin) bounds solution denominators using normal pole orders, resonant integer residues and the valuation at the exponential generator. After clearing denominators the equation has the form `a*D(y)+b*y=c`. When a and b are coprime, choose v with `b*v=c mod a` and substitute `y=a*z+v`. The allowed polynomial degree decreases. The remaining polynomial equations reduce by leading terms, logarithmic integrating factors or lower-field equations. A solution must satisfy the original differential equation exactly.

For instance, integrating `(1+2*x^2)*exp(x^2)` requires `D(b)+2*x*b=1+2*x^2`, solved by b=x. The same equation with right side 1 has no rational solution, giving the obstruction for `exp(x^2)`. The tower solver checks the differential identity in its own coordinates before releasing a primitive. An incomplete reduction or failed identity can leave the request formal. The relevant budgets are `tower`, `field_degree`, `field_steps`, `algebraic_terms` and `steps`.

### Algebraic extensions

The [algebraic field implementation](src/cas/algebraic.odin) represents a local generator y by a monic polynomial H over the preceding field. A degree d relation gives coordinate powers 1 through `y^(d-1)`, starting with `y^0 = 1`. Every product is reduced modulo H before the next operation. Polynomial extended Euclid supplies the inverse of a denominator coprime to H. Nonunits and inseparable relations are rejected during field construction or inversion. An irreducible relation is a precondition for a field. In a reducible quotient the same arithmetic is valid for invertible denominators, but the CAS does not choose an irreducible component automatically.

Differentiating `H(x,y)=0` gives `D(y)=-D_coeff(H)(y)/H_y(y)`. For example, on `y^3+y=x`, the identity `(3*y^2+1)*D(y)=1` can be checked without any numerical root approximations. The indexed branches in successive levels can refer to earlier generators. The expansion method requires a regular local branch. At a ramification point the implicit derivative may be singular.

For a radical `y^d=u`, each j-th basis power has logarithmic derivative `j*D(u)/(d*u)`. [algebraic_integral.odin](src/cas/algebraic_integral.odin) solves the resulting first-order coefficient equations in the lower field. For a relation linear in x it can instead parameterize x by y and transform the differential. The more general [algebraic basis solver](src/cas/algebraic_basis.odin) compares derivatives of candidate basis expressions. It includes logarithmic derivatives of denominators in the integrand and selected additional functions.

For purely algebraic towers, each generator is scaled by a polynomial S clearing denominators of its monic relation. This produces an integral power basis for an order, which can be smaller than the full integral closure. Multiplying the input by a common denominator L makes its coordinates integral at finite points. A pole of an algebraic primitive would give a pole of higher differential order, so L also bounds the finite denominators of such a primitive. The product T of the derivatives of the scaled monic relations clears the trace-dual denominators. The solver searches for `v=w/(L*T)` with polynomial coordinates for w. Growth orders at infinity bound the degrees for the exact differential search. Substitution in the differential equation gives a linear coefficient problem. Every accepted solution is checked by reduction in the field. For a nonzero additional coefficient in `D(v)+b*v=f`, the same basis gives a candidate search with no completeness claim.

**Independent obstructions.** [risch_binomial.odin](src/cas/risch_binomial.odin) uses the [Chebyshev binomial criterion](https://encyclopediaofmath.org/wiki/Chebyshev_theorem_on_the_integration_of_binomial_differentials). For a nondegenerate `x^m*(a+b*x^n)^p` with rational exponents, the integer tests are p, `(m+1)/n` and `p+(m+1)/n`. The latter two cases give substitutions reducing the integral to rational arithmetic. A negative decision here requires nonzero rational coefficients. A separate test recognizes a nonzero holomorphic differential `P(x)*Q(x)^(-j/d) dx` when Q is square-free, `0 < j/d < 1` and `j*degree(Q)/d > degree(P)+1`. The inequality controls the points at infinity. At finite branch points the zero of dx offsets the denominator. A nonzero differential of the first kind has no elementary primitive, as discussed in [this treatment of algebraic and elliptic integrals](https://discovery.ucl.ac.uk/id/eprint/10214939/13/Dalfonso%20Del%20Sordo_10214939_Thesis_sig_removed.pdf#page=39).

**Scope.** The field arithmetic accepts general finite separable polynomial presentations within the work limits. Finding all logarithmic contributions on arbitrary algebraic curves also requires solving divisor problems that this implementation does not cover. The distinction between algebraic arithmetic and full integration is important in [Bronstein's work on elementary integration](https://www.sciencedirect.com/science/article/pii/S0747717108800272). An unsuccessful search outside the certified cases leaves the integral unevaluated.

**Additional substitutions.** [risch_radical.odin](src/cas/risch_radical.odin) uses a common radical for fractional powers of a linear polynomial, recurrence relations for quadratic moments, and Euler substitutions for rationally parametrizable conics when a suitable point is found. [risch_trig.odin](src/cas/risch_trig.odin) rewrites rational combinations of commensurate circular functions in a tangent half-angle variable. The resulting primitive is local to intervals where the substitution is regular.

Before applying endpoint differences to a rational function on a finite rational interval, the integrator counts real roots of the reduced denominator. A pole, including an endpoint pole, yields `divergent`. Nonrational integrands use conservative regularity checks and a few explicit improper cases. For instance, `x^p` is integrable down to zero on the positive side when `p > -1`. Simple quadratic square-root endpoints are admitted only when the radicand is positive inside and all its zeros on the interval are accounted for at the ends. An unproved case can remain a formal integral.

### Solving equations

[solve.odin](src/cas/solve.odin) extracts factors and solves linear and quadratic residuals. [radicals.odin](src/cas/radicals.odin) depresses monic cubics and quartics by translating the variable. The cubic uses Cardano's relation `u*v = -p/3` or a real trigonometric formula for three distinct real roots. The quartic resolves `w*(p+w)^2 - 4*r*w = q^2` and factors the depressed quartic into two quadratics. Higher-degree irreducible factors provide distinct indexed algebraic values. Complicated systems can remain symbolic.

Sturm isolation starts with the square-free part and its derivative. Each subsequent polynomial is the negative remainder of its two predecessors. Positive rescaling preserves signs. Ignoring zero values, the variation difference `V(a)-V(b)` counts distinct roots in `(a,b]`. Closed-interval counting checks the left endpoint separately. Bisection continues until a retained interval contains one root and satisfies the requested width. A root at a known endpoint may be returned as a point interval.

[root_intervals.odin](src/cas/root_intervals.odin) uses an explicit stack and a common power-of-two denominator per panel. Once a bracket contains a single simple root and its lower endpoint is clear of zeros, the sign of the square-free polynomial suffices to choose the next half. Temporary Horner products are released after each split. The same brackets feed real `rootof` evaluation and the all-real case of `logsum`. The latter uses `ln(abs(t-root))` on each regular interval. Nonreal conjugates and root indices beyond the real count remain unavailable to the real numerical evaluator.

`nroots` requests one extra place of interval width. If the rounded endpoints disagree, the interval straddles a single rounding boundary. Exact evaluation detects a root at the boundary, with ties rounded away from zero. Otherwise the Sturm variation count at the boundary identifies which rounded value is correct. The result includes each distinct real root once.

[differential.odin](src/cas/differential.odin) uses an integrating factor for `y' = a*y+b`, and changes variables to `z = y^(1-p)` for selected Bernoulli equations. Constant-coefficient homogeneous second-order equations use the roots of `a*r^2+b*r+c`. The Laplace table uses linearity, exponential shifts and differentiation with respect to the transform variable. Inverse transforms recognize partial fractions with linear and simple quadratic poles.

## 8. Numerical enclosures

[ball.odin](src/num/ball.odin) contains a binary mantissa/exponent type with directed rational conversion. The numerical evaluator uses endpoint intervals on a common decimal grid. With `S = 10^(places+guard)`, the integer endpoints L and H represent `[L/S,H/S]`. This is equivalent to midpoint `(L+H)/(2*S)` and radius `(H-L)/(2*S)`.

Addition adds like endpoints. Negation reverses order. Multiplication takes the extreme four endpoint products and divides by S, rounding the lower bound toward negative infinity and the upper bound toward positive infinity. Division takes all four quotients with the scale restored and rejects any denominator containing zero. Square roots use integer floors and an upper correction when the square is inexact.

The elementary functions include a tail bound in addition to arithmetic rounding.

- For exp, halve to magnitude at most one. After the first term the next-term ratio is at most 1/2. Twice the final term magnitude covers the omitted tail. Repeated squaring reverses the reductions.
- For ln, write `x = 2^k*y` and use `ln(y) = 2*atanh((y-1)/(y+1))`. The reduced odd series requires argument magnitude at most 1/2. Successive powers then decrease by at least a factor of four.
- The same odd series with alternating signs gives atan. Reciprocal and half-angle identities reduce the argument. Machin's identity gives `pi = 16*atan(1/5)-4*atan(1/239)`.
- Sin and cos subtract an integer multiple of an interval enclosing `2*pi`. For magnitude at most eight, the successive-term ratio after order 12 is below 1/2. A symmetric tail interval encloses the remainder.

[eval.odin](src/cas/eval.odin) tries 10, 24, 64 and 160 guard places. A rounded answer is printed only if the two endpoints round to the same requested decimal. `ball` exposes outward-rounded endpoints directly. Dependency between repeated variables can make an enclosure wider than necessary.

[quadrature.odin](src/cas/quadrature.odin) integrates a symmetric Taylor polynomial on each panel. Center the panel at c with half-width h. Odd terms integrate to zero. An even term of degree j contributes `2*h^(j+1)*f^(j)(c)/(j+1)!`. The last even derivative is enclosed over the entire panel, bounding the Taylor remainder. Panel counts double until both total endpoints agree when rounded or the limit is reached. This independent method does not need a symbolic antiderivative. It rejects unsupported functions and intervals where it cannot establish a bound.

## 9. Verification

The Odin test harness wraps arena block and bookkeeping allocations in a tracking allocator. It records bad frees and checks both tracking collections after destruction. Stable SplitMix64 seeds make random inputs reproducible regardless of test scheduling.

The tests cover signed division reconstruction, integer and rational ring laws, Bezout coefficients, Karatsuba-sized products, decimal and hex round trips, directional rounding, interval containment, factor reconstruction, exact substitutions, primitive differentiation, numerical spot checks, matrix factorizations, basis reduction, root counts, known constants, parser stress and failure recovery. [Extension tests](tests/extensions_test.odin) exercise nested implicit branches, differentiation of classical and mixed algebraic primitives, numerical substitution at regular parameter values, symbolic matrix identities, large computations and isolation of session budgets. A finite suite provides evidence for these cases. It cannot prove algorithm correctness on every input.

## 10. Scope against the roadmap

| Area | Implemented approach | Remaining work |
| --- | --- | --- |
| Arithmetic | Custom limbs, Karatsuba, normalized division, rational pairs, interval evaluation | General binary floating-point arithmetic and wider special-function support |
| Expressions and UI | Interned DAG, structural patterns, single facts, Pratt parser, inline and selected stacked displays | Richer logical inference, full two-dimensional layout and history editing |
| Polynomials | Yun decomposition, Berlekamp splitting, multifactor Hensel lifting, exact recombination, Kronecker substitution | Faster recombination and large sparse multivariate inputs |
| Ideals | Reduced Buchberger bases with the product criterion | Chain criterion, weighted orders and general algebraic system solutions |
| Matrices | Exact elimination, integer forms, Jordan chains, symbolic cyclic decomposition and minimal polynomials | Exceptional parameter strata and matrix exponential |
| Calculus | Gruntz scale comparison, Hermite reduction, Rothstein-Trager residues, symbolic coefficients, algebraic differential towers and Risch equations | Complete divisor analysis on general curves, additional constant identities, series composition and branch tracking |
| Solving | Radical formulas, indexed algebraic roots, Sturm intervals, selected inequalities, ODEs and transforms | Complete branch and domain tracking, wider ODE classes and general inequalities |
| Discrete math | Segmented prime counting, exact combinatorics, polynomial sums and rational continued fractions | General hypergeometric summation, recurrence solving and broader number theory |
| Numerical work | Interval elementary functions, real indexed roots and log sums, iterative Sturm bisection and Taylor quadrature | Complex enclosures, Newton polishing and additional quadrature rules |

