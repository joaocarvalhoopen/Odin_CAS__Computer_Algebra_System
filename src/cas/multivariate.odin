package cas

import n "../num"

// collect_vars recognizes polynomial syntax and gathers variable symbols for sparse division.
//
// Mathematical definition:
//   Only sums, products and bounded nonnegative powers of declared indeterminates qualify.
//
// Input parameters:
//   - a: Symbolic expression.
//   - vars: Variables in coordinate order.
//
// Output parameters:
//   vars receives each distinct variable once.
//
// Return values:
//   True if the stated condition holds, false otherwise.
collect_vars :: proc(a: E, vars: ^[dynamic]E) -> bool {
	#partial switch a.kind {
	case .Number:
		return true
	case .Symbol:
		if reserved(a.name) { return false }
		for v in vars^ {
			if v == a {
				return true
			}
		}
		if len(vars) >= work_limit(.variables) { return false }
		append(vars, a)
		return true
	case .Power:
		return small(a.args[1], -1, work_limit(.degree)) >= 0 && collect_vars(a.args[0], vars)
	case .Sum, .Product:
		for v in a.args {
			if !collect_vars(v, vars) {
				return false
			}
		}
		return true
	case:
		return false
	}
}

// sparse_quotient recognizes exact multivariate division over Q using a lexicographic leading term.
//
// Mathematical definition:
//   Return h when top = bot*h with h in the polynomial ring.
//
// Input parameters:
//   - top: Symbolic expression.
//   - bot: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
sparse_quotient :: proc(top, bot: E) -> E {
	vars: [dynamic]E
	if is_int(bot, 1) || !collect_vars(top, &vars) || !collect_vars(bot, &vars) || len(vars) < 2 { return nil }
	if expansion_bound(top) > 1000 || expansion_bound(bot) > 1000 { return nil }
	r := Ring {
		vars  = vars[:],
		order = "lex",
	}
	f, g := sparse_poly(&r, top), sparse_poly(&r, bot)
	if len(g) == 0 { return nil }
	q: Sparse
	h := leading(&r, g)
	for len(f) > 0 && engine().err == "" {
		m := leading(&r, f)
		if !monomial_divides(h, m) { return nil }
		c := n.divide(f[m], g[h])
		accumulate(&q, m - h, c)
		add_multiple(&r, &f, g, m - h, n.opposite(c))
	}
	return sparse_expr(&r, q)
}

// square_base recognizes syntactic squares for difference-of-squares factorization.
//
// Mathematical definition:
//   A syntactic b with b^2 = a, or nil if no such form is recognized.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
square_base :: proc(a: E) -> E {
	if a.kind == .Power {
		k := small(a.args[1], -1)
		if k > 0 && k % 2 == 0 { return powi(a.args[0], k / 2) }
	}
	if a.kind == .Number {
		r := sqrt_e(a)
		if r.kind == .Number { return r }
	}
	if a.kind == .Product {
		out := int_e(1)
		for f in a.args {
			g := square_base(f)
			if g == nil { return nil }
			out = mul(out, g)
		}
		return out
	}
	return nil
}

// factor_multi extracts common monomials before mixed-radix polynomial factorization.
//
// Mathematical definition:
//   x^2-y^2 = (x+y)*(x-y), with common monomial extraction for other sums.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
factor_multi :: proc(a: E) -> E {
	if engine().err != "" { return engine().bad }
	if a.kind == .Product {
		factors_v := make([]E, len(a.args))
		for f, i in a.args { factors_v[i] = factor_multi(f) }
		return product(factors_v)
	}
	if a.kind == .Power && integer_arg(a.args[1]) && positive(a.args[1]) {
		return pow(factor_multi(a.args[0]), a.args[1])
	}
	if a.kind != .Sum { return a }
	vars: [dynamic]E
	if !collect_vars(a, &vars) { return a }
	if len(vars) == 1 {
		if p, ok := polynomial(a, vars[0]); ok { return factor_expr(p, vars[0]) }
		return a
	}
	if len(vars) == 0 { return a }
	if len(a.args) == 2 {
		for t, i in a.args {
			if !negative(t) { continue }
			x, y := square_base(a.args[1 - i]), square_base(minus(t))
			if x != nil && y != nil { return mul(factor_multi(add(x, y)), factor_multi(sub(x, y))) }
		}
	}
	r := Ring {
		vars  = vars[:],
		order = "lex",
	}
	f := sparse_poly(&r, a)
	// Normalize the content of each decoded factor before combining repeats.
	scalars: Poly
	if len(f) > 0 {
		scalars = make(Poly, len(f))
		i := 0
		for _, c in f { scalars[i] = c; i += 1 }
	}
	scale := content(scalars)
	if n.zero(scale.n) { return int_e(0) }
	if !n.one(scale.n) || !n.one(scale.d) {
		for k, c in f { f[k] = n.divide(c, scale) }
	}
	m := leading(&r, f)
	for k in f {
		for &d, i in m {
			d = min(d, k[i])
		}
	}
	if total_degree(m) == 0 { return mul(number(scale), kronecker_factor(&r, f)) }
	u := number(scale)
	for x, i in vars { u = mul(u, powi(x, m[i])) }
	q: Sparse
	for k, c in f { q[k - m] = c }
	return mul(u, factor_multi(sparse_expr(&r, q)))
}

// decode_index recovers the exponent vector from a mixed-radix index.
//
// Mathematical definition:
//   The index equals the sum of exponents times successive radix products.
//
// Input parameters:
//   - index: Integer parameter.
//   - degrees: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed Monomial value.
decode_index :: proc(index: int, degrees: Monomial) -> Monomial {
	k := index
	m: Monomial
	for d, i in degrees {
		m[i] = k % (d + 1)
		k /= d + 1
	}
	return m
}

// encoded_degrees finds componentwise degree bounds without expanding an expression.
//
// Mathematical definition:
//   Coordinatewise maximum of the decoded exponents at nonzero coefficients.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - degrees: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed Monomial value.
encoded_degrees :: proc(a: Poly, degrees: Monomial) -> Monomial {
	d: Monomial
	for c, i in a {
		if !n.zero(c.n) {
			d = monomial_lcm(d, decode_index(i, degrees))
		}
	}
	return d
}

// decode_poly reconstructs a polynomial in the ordered variables of r.
//
// Mathematical definition:
//   Each encoded power is replaced by the corresponding product of variable powers.
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - degrees: Exponent vector.
//   - r: Polynomial ring, ordering and work counter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
decode_poly :: proc(a: Poly, degrees: Monomial, r: ^Ring) -> E {
	v: Sparse
	for c, i in a {
		if !n.zero(c.n) {
			v[decode_index(i, degrees)] = c
		}
	}
	return sparse_expr(r, v)
}

// recombine_encoded groups univariate factors until multiplication introduces no digit carries.
//
// Mathematical definition:
//   Componentwise degree sums equal the original degrees for a carry-free factorization.
//
// Input parameters:
//   - f: Polynomial in ascending coefficient order.
//   - fs: Irreducible factors with multiplicities.
//   - i: Integer parameter.
//   - candidate: Polynomial in ascending coefficient order.
//   - degrees: Exponent vector.
//   - trials: Subset search work counter.
//
// Output parameters:
//   trials counts the attempted subsets.
//
// Return values:
//   A verified factor pair, or two empty polynomials if the branch fails.
recombine_encoded :: proc(
	f: Poly,
	fs: []Factor,
	i: int,
	candidate: Poly,
	degrees: Monomial,
	trials: ^int,
) -> (
	Poly,
	Poly,
) {
	if len(candidate) - 1 > (len(f) - 1) / 2 || engine().err != "" { return nil, nil }
	if i == len(fs) {
		if len(candidate) <= 1 { return nil, nil }
		trials^ += 1
		if trials^ > work_limit(.subsets) { exceeded(.subsets); fail(engine().exhausted); return nil, nil }
		other, rem := p_divmod(f, candidate)
		if len(rem) == 0 && encoded_degrees(candidate, degrees) + encoded_degrees(other, degrees) == degrees {
			return candidate, other
		}
		return nil, nil
	}
	v := candidate
	for j in 0 ..= fs[i].power {
		if len(v) - 1 > (len(f) - 1) / 2 { break }
		u, w := recombine_encoded(f, fs, i + 1, v, degrees, trials)
		if u != nil { return u, w }
		if j < fs[i].power { v = p_mul(v, fs[i].p) }
	}
	return nil, nil
}

// kronecker_factor encodes distinct monomials injectively and recursively splits verified products.
//
// Mathematical definition:
//   Substitute x[i] = t^stride[i], multiplying consecutive strides by degree[i]+1.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - f: Sparse polynomial.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
kronecker_factor :: proc(r: ^Ring, f: Sparse) -> E {
	degrees: Monomial
	for m in f { degrees = monomial_lcm(degrees, m) }
	size := 1
	for d in degrees {
		size *= d + 1
		if size > work_limit(.degree) + 1 { exceeded(.degree); return engine().bad }
	}
	p := zeros(size)
	for m, c in f {
		k := 0
		for i := len(degrees) - 1; i >= 0; i -= 1 { k = k * (degrees[i] + 1) + m[i] }
		p[k] = c
	}
	p = trim_poly(p)
	if len(p) <= 2 { return sparse_expr(r, f) }
	fs := factors(p)
	trials := 0
	a, b := recombine_encoded(p, fs, 0, p_one(), degrees, &trials)
	if a == nil { return sparse_expr(r, f) }
	return mul(factor_multi(decode_poly(a, degrees, r)), factor_multi(decode_poly(b, degrees, r)))
}
