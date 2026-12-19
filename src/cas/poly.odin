package cas

import n "../num"

// Poly contains coefficients in ascending order over Q. The empty slice means zero.
Poly :: []n.Q
Factor :: struct {
	p:     Poly,
	power: int,
}

// trim_poly drops trailing zero coefficients to maintain degree = len(p) - 1.
//
// Mathematical definition:
//   Drop all vanishing coefficients above the highest nonzero degree.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
trim_poly :: proc(p: Poly) -> Poly {
	k := len(p)
	for k > 0 && n.zero(p[k - 1].n) { k -= 1 }
	return p[:k]
}

// zeros constructs an initialized coefficient vector of the requested length.
//
// Mathematical definition:
//   A coefficient vector of size entries, each equal to 0/1.
//
// Input parameters:
//   - size: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
zeros :: proc(size: int) -> Poly {
	p := make(Poly, size)
	z := n.q(0)
	for &c in p { c = z }
	return p
}

// coeff reads missing coefficients as zero.
//
// Mathematical definition:
//   The coefficient of x^i, extended by zero beyond the stored range.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - i: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
coeff :: proc(p: Poly, i: int) -> n.Q {
	if i >= 0 && i < len(p) { return p[i] }
	return n.q(0)
}

// constant_poly embeds a rational coefficient in Q[x].
//
// Mathematical definition:
//   A degree-zero polynomial c or the empty zero polynomial.
//
// Input parameters:
//   - c: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
constant_poly :: proc(c: n.Q) -> Poly {
	if n.zero(c.n) { return nil }
	v := make(Poly, 1)
	v[0] = c
	return v
}

// p_one constructs the multiplicative identity.
//
// Mathematical definition:
//   The polynomial with constant coefficient 1.
//
// Input parameters:
//   None.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_one :: proc() -> Poly { return constant_poly(n.q(1)) }

// p_add adds or subtracts matching coefficients.
//
// Mathematical definition:
//   (a +/- b)[i] = a[i] +/- b[i].
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//   - subtract: Negate the second operand before addition.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_add :: proc(a, b: Poly, subtract := false) -> Poly {
	v := zeros(max(len(a), len(b)))
	for &c, i in v {
		x, y := coeff(a, i), coeff(b, i)
		c = n.minus(x, y) if subtract else n.plus(x, y)
	}
	return trim_poly(v)
}

// p_scale multiplies each coefficient by a scalar.
//
// Mathematical definition:
//   (k*a)[i] = k*a[i].
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - k: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_scale :: proc(a: Poly, k: n.Q) -> Poly {
	if n.zero(k.n) { return nil }
	v := zeros(len(a))
	for &c, i in v { c = n.times(a[i], k) }
	return v
}

// p_mul convolves two dense coefficient arrays, skipping structural zeroes.
//
// Mathematical definition:
//   (a*b)[k] = sum(a[i]*b[j]) over i+j=k.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_mul :: proc(a, b: Poly) -> Poly {
	if len(a) == 0 || len(b) == 0 { return nil }
	v := zeros(len(a) + len(b) - 1)
	for x, i in a {
		if n.zero(x.n) { continue }
		for y, j in b {
			if !n.zero(y.n) {
				v[i + j] = n.plus(v[i + j], n.times(x, y))
			}
		}
	}
	return v
}

// polynomial recognizes expressions in Q[x] without first expanding their syntax.
//
// Mathematical definition:
//   Recognize a = sum(p[i]*x^i) with rational p[i].
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The dense coefficients and whether conversion succeeded.
polynomial :: proc(a, x: E) -> (Poly, bool) {
	if a == x {
		p := zeros(2)
		p[1] = n.q(1)
		return p, true
	}
	if a.kind == .Number { return constant_poly(a.value), true }
	if a.kind == .Sum || a.kind == .Product {
		p: Poly
		if a.kind == .Product { p = p_one() }
		for t in a.args {
			b, ok := polynomial(t, x)
			if !ok { return nil, false }
			if a.kind == .Sum { p = p_add(p, b) } else {
				if len(p) + len(b) > work_limit(.degree) + 2 { return nil, false }
				p = p_mul(p, b)
			}
		}
		return p, true
	}
	if a.kind == .Power {
		k := small(a.args[1], -1, work_limit(.degree))
		if k < 0 { return nil, false }
		b, ok := polynomial(a.args[0], x)
		if !ok || k * (len(b) - 1) > work_limit(.degree) { return nil, false }
		v := p_one()
		for ; k > 0; k /= 2 {
			if k % 2 != 0 { v = p_mul(v, b) }
			if k > 1 { b = p_mul(b, b) }
		}
		return v, true
	}
	return nil, false
}

// from_poly reconstructs a symbolic sum from nonzero coefficients.
//
// Mathematical definition:
//   Sum of p[i]*x^i over the stored coefficients.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
from_poly :: proc(p: Poly, x: E) -> E {
	if x.kind == .Number { return number(p_eval(p, x.value)) }
	v: [dynamic]E
	for c, i in p {
		if !n.zero(c.n) {
			append(&v, mul(number(c), powi(x, i)))
		}
	}
	return sum(v[:])
}

// p_eval uses Horner evaluation in Q.
//
// Mathematical definition:
//   Horner recurrence y = y*x + p[j] from high degree to low.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - x: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
p_eval :: proc(p: Poly, x: n.Q) -> n.Q {
	y := n.q(0)
	for j := len(p) - 1; j >= 0; j -= 1 {
		y = n.plus(n.times(y, x), p[j])
	}
	return y
}

// p_derivative returns the formal derivative in Q[x].
//
// Mathematical definition:
//   The coefficient of x^i is (i+1)*p[i+1].
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_derivative :: proc(p: Poly) -> Poly {
	v := zeros(max(0, len(p) - 1))
	for &c, i in v { c = n.times(p[i + 1], n.q(i + 1)) }
	return v
}

// p_divmod returns q,r with a = b*q + r and degree(r) < degree(b) for b != 0.
//
// Mathematical definition:
//   a = b*q+r with deg(r) < deg(b). Requires nonzero b.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The quotient q and remainder r.
p_divmod :: proc(a, b: Poly) -> (q, r: Poly) {
	assert(len(b) > 0)
	if len(a) < len(b) { return nil, a }
	r = zeros(len(a))
	copy(r, a)
	q = zeros(len(a) - len(b) + 1)
	for k := len(q) - 1; k >= 0; k -= 1 {
		if n.zero(r[k + len(b) - 1].n) { continue }
		q[k] = n.divide(r[k + len(b) - 1], b[len(b) - 1])
		for c, i in b {
			if !n.zero(c.n) {
				r[k + i] = n.minus(r[k + i], n.times(q[k], c))
			}
		}
	}
	return trim_poly(q), trim_poly(r)
}

// p_quo extracts the quotient from polynomial long division.
//
// Mathematical definition:
//   The polynomial quotient after division by nonzero b.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_quo :: proc(a, b: Poly) -> Poly {
	q, _ := p_divmod(a, b)
	return q
}

// monic normalizes a nonzero polynomial by its leading coefficient.
//
// Mathematical definition:
//   Divide by the leading coefficient unless the polynomial vanishes.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
monic :: proc(a: Poly) -> Poly {
	if len(a) == 0 { return nil }
	return p_scale(a, n.divide(n.q(1), a[len(a) - 1]))
}

// p_gcd computes the monic Euclidean gcd over Q with gcd(0,0) = 0.
//
// Mathematical definition:
//   The common monic divisor of greatest degree, or zero for two zero inputs.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
p_gcd :: proc(a, b: Poly) -> Poly {
	x, y := a, b
	for len(y) > 0 {
		_, r := p_divmod(x, y)
		x, y = y, r
	}
	return monic(x)
}

// content computes the gcd of numerators divided by the lcm of denominators.
//
// Mathematical definition:
//   gcd of coefficient numerators divided by lcm of denominators.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
content :: proc(a: Poly) -> n.Q {
	g, l := n.Z{}, n.integer(1)
	for c in a {
		g = n.gcd(g, c.n)
		l = n.lcm(l, c.d)
	}
	return n.ratio(g, l)
}

// resultant eliminates x by the Euclidean remainder recurrence, retaining sign and scale.
//
// Mathematical definition:
//   Res(a,b) = (-1)^(deg(a)*deg(b))*Res(b,a).
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
resultant :: proc(a, b: Poly) -> n.Q {
	x, y := a, b
	res := n.q(1)
	for len(x) > 0 && len(y) > 0 {
		m, k := len(x) - 1, len(y) - 1
		if k == 0 { return n.times(res, n.raise(y[0], m)) }
		if m * k % 2 == 1 { res = n.opposite(res) }
		if m < k {
			x, y = y, x
			continue
		}
		_, r := p_divmod(x, y)
		if len(r) == 0 { return n.q(0) }
		res = n.times(res, n.raise(y[k], m - len(r) + 1))
		x, y = y, r
	}
	return n.q(0)
}

// square_free implements Yun's decomposition into coprime monic multiplicity layers.
//
// Mathematical definition:
//   The monic part of p is the product of successive coprime layers raised to their multiplicities.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed []Factor value.
square_free :: proc(p: Poly) -> []Factor {
	out: [dynamic]Factor
	if len(p) < 2 { return nil }
	f := monic(p)
	c := p_gcd(f, p_derivative(f))
	w := p_quo(f, c)
	for i := 1; len(w) > 1; i += 1 {
		y := p_gcd(w, c)
		z := p_quo(w, y)
		if len(z) > 1 { append(&out, Factor{z, i}) }
		w, c = y, p_quo(c, y)
	}
	return out[:]
}

// divisors lists candidate divisors for the bounded rational root search.
//
// Mathematical definition:
//   Positive d with k mod d = 0 for a bounded positive k.
//
// Input parameters:
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed []int value.
divisors :: proc(k: int) -> []int {
	v: [dynamic]int
	for i := 1; i * i <= k; i += 1 {
		if k % i == 0 {
			append(&v, i)
			if i * i != k {
				append(&v, k / i)
			}
		}
	}
	return v[:]
}

// linear_factor constructs the monic polynomial x - r.
//
// Mathematical definition:
//   x-r with leading coefficient 1.
//
// Input parameters:
//   - r: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
linear_factor :: proc(r: n.Q) -> Poly {
	v := zeros(2)
	v[0] = n.opposite(r)
	v[1] = n.q(1)
	return v}

// rational_root tests candidate roots of a primitive polynomial by exact evaluation.
//
// Mathematical definition:
//   For p(r)=0 in lowest terms, numerator divides the primitive constant and denominator divides the leading coefficient.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   A root and a flag indicating a successful search.
rational_root :: proc(p: Poly) -> (n.Q, bool) {
	if len(p) < 2 { return {}, false }
	if n.zero(p[0].n) { return n.q(0), true }
	if len(p) == 2 { return n.divide(n.opposite(p[0]), p[1]), true }
	c := content(p)
	u := abs(n.small(n.divide(p[0], c).n, 0, 100000000))
	v := abs(n.small(n.divide(p[len(p) - 1], c).n, 0, 100000000))
	ds, es := divisors(u), divisors(v)
	if u == 0 || v == 0 || len(ds) * len(es) * len(p) > 20000 { ds, es = []int{1}, []int{1} }
	for j in es {
		for i in ds {
			for sign in ([2]int{1, -1}) {
				r := n.frac(sign * i, j)
				if n.zero(p_eval(p, r).n) { return r, true }
			}
		}}
	return {}, false
}

// factors splits each multiplicity layer into irreducible factors over Q.
//
// Mathematical definition:
//   The product of the monic irreducible factors with multiplicities equals the monic part.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed []Factor value.
factors :: proc(p: Poly) -> []Factor {
	out: [dynamic]Factor
	for layer in square_free(p) {
		split_layer(layer.p, layer.power, &out)
	}
	return out[:]
}

// factor_expr restores the leading coefficient and multiplicities of a polynomial.
//
// Mathematical definition:
//   Leading coefficient times the product of the monic factors with their multiplicities.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - x: Symbolic argument or indeterminate.
//   - only_square_free: Stop at multiplicity layers when true.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
factor_expr :: proc(p: Poly, x: E, only_square_free := false) -> E {
	if len(p) == 0 { return int_e(0) }
	v: [dynamic]E
	append(&v, number(p[len(p) - 1]))
	fs := square_free(p) if only_square_free else factors(p)
	for f in fs { append(&v, powi(from_poly(f.p, x), f.power)) }
	return product(v[:])
}

// rational_parts reduces an element of Q(x) and normalizes its denominator to monic.
//
// Mathematical definition:
//   a = p/q with q monic and gcd(p,q)=1 on the original domain.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The numerator, denominator and recognition flag.
rational_parts :: proc(a, x: E) -> (Poly, Poly, bool) {
	u, v := together_parts(a)
	p, ok := polynomial(u, x)
	if !ok { return nil, nil, false }
	q, valid := polynomial(v, x)
	if !valid || len(q) == 0 { return nil, nil, false }
	g := p_gcd(p, q)
	p, q = p_quo(p, g), p_quo(q, g)
	scale := n.divide(n.q(1), q[len(q) - 1])
	return p_scale(p, scale), p_scale(q, scale), true
}

// cancel divides a rational expression by its polynomial gcd when possible.
//
// Mathematical definition:
//   Remove common polynomial factors on the original domain.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
cancel :: proc(a, x: E) -> E {
	p, q, ok := rational_parts(a, x)
	if !ok {
		u, v := together_parts(a)
		if quotient := sparse_quotient(u, v); quotient != nil {
			return quotient
		}
		return a
	}
	return div_e(from_poly(p, x), from_poly(q, x))
}

// inverse_mod_poly returns the inverse of a modulo coprime b by extended Euclid.
//
// Mathematical definition:
//   u*a = 1 mod b for coprime polynomials a and b.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
inverse_mod_poly :: proc(a, b: Poly) -> Poly {
	x, y, u, v := a, b, p_one(), Poly(nil)
	for len(y) > 0 {
		q, r := p_divmod(x, y)
		x, y = y, r
		u, v = v, p_add(u, p_mul(q, v), true)
	}
	return p_scale(u, n.divide(n.q(1), x[0]))
}

// apart expands a proper remainder in powers of each coprime denominator factor.
//
// Mathematical definition:
//   Split p/q into its quotient and fractions with powers of irreducible denominators.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - q: Polynomial in ascending coefficient order.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
apart :: proc(p, q: Poly, x: E) -> E {
	integral, rest := p_divmod(p, q)
	terms: [dynamic]E
	append(&terms, from_poly(integral, x))
	if len(rest) == 0 { return terms[0] }
	for f in factors(q) {
		modulus := p_one()
		for _ in 0 ..< f.power { modulus = p_mul(modulus, f.p) }
		inv := inverse_mod_poly(p_quo(q, modulus), modulus)
		_, t := p_divmod(p_mul(rest, inv), modulus)
		for j := f.power; j > 0; j -= 1 {
			w, r := p_divmod(t, f.p)
			append(&terms, div_e(from_poly(r, x), powi(from_poly(f.p, x), j)))
			t = w
		}
	}
	return sum(terms[:])
}

// variable chooses the lexicographically first free variable unless x occurs.
//
// Mathematical definition:
//   Prefer x when present, then the least eligible symbol by name.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
variable :: proc(a: E) -> E {
	if a.kind == .Symbol && !reserved(a.name) { return a }
	best: E
	for t in a.args {
		v := variable(t)
		if v != nil && (best == nil || v.name == "x" || best.name != "x" && v.name < best.name) { best = v }
	}
	return best
}

// poly_command validates polynomial arguments and selects a univariate operation.
//
// Mathematical definition:
//   Apply the selected univariate operation with exact rational coefficients.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
poly_command :: proc(name: string, a: []E) -> E {
	if name == "factor_mod" {
		if len(a) != 3 || a[1].kind != .Symbol { return fail("expected factor_mod(f,x,prime)") }
		return factor_mod(a[0], a[1], a[2])
	}
	binary := false
	switch name {
	case "poly_gcd", "gcd", "poly_div", "divrem", "resultant", "poly_lcm", "coeff", "quotient", "remainder":
		binary = true
	case "factor",
	     "irreducible",
	     "squarefree",
	     "degree",
	     "content",
	     "primitive",
	     "discriminant",
	     "cancel",
	     "apart",
	     "leading_coeff",
	     "coeffs":
	case:
		return nil
	}
	k := 1 + int(binary)
	if len(a) < k || len(a) > k + 1 { return fail("wrong number of polynomial arguments") }
	x := variable(a[0])
	if x == nil && binary { x = variable(a[1]) }
	if x == nil { x = sym("x") }
	if len(a) > k { x = a[k] }
	if name == "coeff" && len(a) == 3 { x = a[1] }
	if x.kind != .Symbol { return fail("expected a polynomial variable") }
	if name == "cancel" { return cancel(a[0], x) }
	if name == "apart" {
		p, q, ok := rational_parts(a[0], x)
		if !ok { return fail("expected a rational function") }
		return apart(p, q, x)
	}
	p, ok := polynomial(a[0], x)
	if !ok && name == "factor" {
		vars: [dynamic]E
		if !collect_vars(a[0], &vars) {
			return fail("factor needs polynomial input within :limit degree and :limit variables")
		}
		if len(vars) == 1 {
			if _, valid := polynomial(a[0], vars[0]); !valid { exceeded(.degree); return engine().bad }
		}
		return factor_multi(a[0])
	}
	if !ok { return fail("expected a rational polynomial within :limit degree") }
	switch name {
	case "irreducible":
		if len(p) < 2 { return sym("false") }
		fs := factors(p)
		return sym("true" if len(fs) == 1 && fs[0].power == 1 else "false")
	case "degree":
		return int_e(len(p) - 1)
	case "leading_coeff":
		return number(coeff(p, len(p) - 1))
	case "coeff":
		return number(coeff(p, small(a[len(a) - 1], -1)))
	case "coeffs":
		v := make([]E, len(p))
		for c, i in p { v[i] = number(c) }
		return list(v)
	case "factor", "squarefree":
		return factor_expr(p, x, name == "squarefree")
	case "content":
		return number(content(p))
	case "primitive":
		if len(p) == 0 { return int_e(0) }
		return from_poly(p_scale(p, n.divide(n.q(1), content(p))), x)
	case "discriminant":
		d := len(p) - 1
		if d < 1 { return int_e(0) }
		r := n.divide(resultant(p, p_derivative(p)), p[d])
		if (d * (d - 1) / 2) % 2 == 1 { r = n.opposite(r) }
		return number(r)
	}
	q, ok2 := polynomial(a[1], x)
	if !ok2 { return fail("expected a second polynomial over the rationals") }
	if name == "resultant" { return number(resultant(p, q)) }
	if name == "poly_gcd" || name == "gcd" { return from_poly(p_gcd(p, q), x) }
	if name == "poly_lcm" {
		if len(p) == 0 || len(q) == 0 { return int_e(0) }
		return from_poly(monic(p_quo(p_mul(p, q), p_gcd(p, q))), x)
	}
	if len(q) == 0 { return engine().bad }
	u, v := p_divmod(p, q)
	if name == "quotient" { return from_poly(u, x) }
	if name == "remainder" { return from_poly(v, x) }
	return list({from_poly(u, x), from_poly(v, x)})
}
