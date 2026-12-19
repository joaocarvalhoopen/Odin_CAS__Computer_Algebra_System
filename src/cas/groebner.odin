package cas

import n "../num"

Monomial :: [32]int
Sparse :: map[Monomial]n.Q
Ring :: struct {
	vars:  []E,
	order: string,
	steps: int,
}
Pair :: struct {
	i, j, degree: int,
}

// total_degree sums the exponents of a multivariate monomial.
//
// Mathematical definition:
//   Sum of all exponents of m.
//
// Input parameters:
//   - m: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
total_degree :: proc(m: Monomial) -> int {
	d := 0
	for k in m { d += k }
	return d
}

// precedes compares monomials in descending lex, graded lex or graded reverse lex order.
//
// Mathematical definition:
//   True when a is greater than b under the ring's monomial order.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - a: Exponent vector.
//   - b: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
precedes :: proc(r: ^Ring, a, b: Monomial) -> bool {
	if r.order != "lex" {
		x, y := total_degree(a), total_degree(b)
		if x != y { return x > y }
		if r.order == "grevlex" {
			for i := len(r.vars) - 1; i >= 0; i -= 1 {
				if a[i] != b[i] {
					return a[i] < b[i]
				}
			}
		}
	}
	for i in 0 ..< len(r.vars) {
		if a[i] != b[i] {
			return a[i] > b[i]
		}
	}
	return false
}

// monomial_divides tests componentwise divisibility.
//
// Mathematical definition:
//   a divides b exactly when a[i] <= b[i] for every i.
//
// Input parameters:
//   - a: Exponent vector.
//   - b: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
monomial_divides :: proc(a, b: Monomial) -> bool {
	for d, i in a {
		if d > b[i] {
			return false
		}
	}
	return true
}

// monomial_lcm takes the coordinatewise maximum exponent.
//
// Mathematical definition:
//   The i-th exponent is max(a[i],b[i]).
//
// Input parameters:
//   - a: Exponent vector.
//   - b: Exponent vector.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed Monomial value.
monomial_lcm :: proc(a, b: Monomial) -> Monomial {
	c := a
	for &d, i in c { d = max(d, b[i]) }
	return c
}

// leading returns the exponent vector of the greatest present monomial.
//
// Mathematical definition:
//   Maximum exponent vector of a nonzero term in the active order.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - p: Sparse polynomial.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed Monomial value.
leading :: proc(r: ^Ring, p: Sparse) -> Monomial {
	best: Monomial
	for key in p {
		if precedes(r, key, best) {
			best = key
		}
	}
	return best
}

// accumulate adds one sparse term, deleting coefficients that vanish.
//
// Mathematical definition:
//   p[m] becomes p[m]+c, omitting a zero result.
//
// Input parameters:
//   - p: Sparse polynomial.
//   - m: Exponent vector.
//   - c: Reduced rational number.
//
// Output parameters:
//   p receives the updated coefficient.
//
// Return values:
//   None.
accumulate :: proc(p: ^Sparse, m: Monomial, c: n.Q) {
	v := c
	if old, ok := p[m]; ok {
		v = n.plus(old, c)
	}
	if n.zero(v.n) { delete_key(p, m) } else { p[m] = v }
}

// sparse_poly converts the expanded terms of a polynomial over the specified variables.
//
// Mathematical definition:
//   A coefficient map represents sum(c_m * product(x_i^m_i)).
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A sparse polynomial with zero coefficients omitted.
sparse_poly :: proc(r: ^Ring, a: E) -> Sparse {
	p: Sparse
	for t in flatten(.Sum, {expand(equation_zero(a))}) {
		c := n.q(1)
		m: Monomial
		for f in flatten(.Product, {t}) {
			if f.kind == .Number {
				c = n.times(c, f.value)
				continue
			}
			x, d := f, 1
			if f.kind == .Power {
				x = f.args[0]
				d = small(f.args[1], -1, 1024)
			}
			matched := false
			for y, i in r.vars {
				if y == x && d >= 0 {
					matched = true
					m[i] += d
					break
				}
			}
			if !matched {
				fail("expected a rational polynomial in the given variables")
				return nil
			}
		}
		accumulate(&p, m, c)
	}
	return p
}

// sparse_expr converts the coefficient map back to canonical symbolic terms.
//
// Mathematical definition:
//   Sum the nonzero monomials with the variables in ring order.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - p: Sparse polynomial.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
sparse_expr :: proc(r: ^Ring, p: Sparse) -> E {
	v: [dynamic]E
	for m, c in p {
		t := number(c)
		for x, i in r.vars {
			if m[i] != 0 {
				t = mul(t, powi(x, m[i]))
			}
		}
		append(&v, t)
	}
	return sum(v[:])
}

// add_multiple adds c*x^offset*p into dst and limits term growth.
//
// Mathematical definition:
//   dst becomes dst + c*x^offset*p.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - dst: Sparse polynomial.
//   - p: Sparse polynomial.
//   - offset: Monomial exponent increment.
//   - c: Reduced rational number.
//
// Output parameters:
//   dst receives the sum and the ring work count increases.
//
// Return values:
//   None.
add_multiple :: proc(r: ^Ring, dst: ^Sparse, p: Sparse, offset: Monomial, c: n.Q) {
	r.steps += len(p)
	if r.steps > work_limit(.reductions) {
		exceeded(.reductions)
		fail(engine().exhausted)
		return
	}
	for m, v in p { accumulate(dst, m + offset, n.times(c, v)) }
}

// normal_form reduces the current leading term until no divisor applies.
//
// Mathematical definition:
//   Subtract leading multiples until the remainder has no term divisible by an active leading monomial.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - p: Sparse polynomial.
//   - basis: Ordered generator list.
//   - skip: Optional generator index excluded from reduction.
//
// Output parameters:
//   None.
//
// Return values:
//   A sparse polynomial with zero coefficients omitted.
normal_form :: proc(r: ^Ring, p: Sparse, basis: []Sparse, skip := -1) -> Sparse {
	f, out: Sparse
	add_multiple(r, &f, p, {}, n.q(1))
	for len(f) > 0 && engine().err == "" {
		m := leading(r, f)
		reduced := false
		for g, i in basis {
			if i == skip || len(g) == 0 { continue }
			h := leading(r, g)
			if monomial_divides(h, m) {
				add_multiple(r, &f, g, m - h, n.opposite(n.divide(f[m], g[h])))
				reduced = true
				break
			}
		}
		if !reduced {
			out[m] = f[m]
			delete_key(&f, m)
		}
	}
	return out
}

// normalize_sparse divides a nonzero polynomial by its leading coefficient.
//
// Mathematical definition:
//   Divide p by its leading coefficient.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - p: Sparse polynomial.
//
// Output parameters:
//   None.
//
// Return values:
//   A sparse polynomial with zero coefficients omitted.
normalize_sparse :: proc(r: ^Ring, p: Sparse) -> Sparse {
	if len(p) == 0 { return nil }
	out: Sparse
	add_multiple(r, &out, p, {}, n.divide(n.q(1), p[leading(r, p)]))
	return out
}

// s_polynomial cancels the leading terms at their least common multiple.
//
// Mathematical definition:
//   S(f,g) = (L/LT(f))*f - (L/LT(g))*g for L the lcm of leading monomials.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - f: Sparse polynomial.
//   - g: Sparse polynomial.
//
// Output parameters:
//   None.
//
// Return values:
//   A sparse polynomial with zero coefficients omitted.
s_polynomial :: proc(r: ^Ring, f, g: Sparse) -> Sparse {
	a, b := leading(r, f), leading(r, g)
	m := monomial_lcm(a, b)
	out: Sparse
	add_multiple(r, &out, f, m - a, n.divide(n.q(1), f[a]))
	add_multiple(r, &out, g, m - b, n.divide(n.q(-1), g[b]))
	return out
}

// insert_basis adds a monic generator and queues only non-coprime critical pairs.
//
// Mathematical definition:
//   Coprime leading monomials need no S-polynomial reduction.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - basis: Ordered generator list.
//   - pairs: Pending critical pairs.
//   - p: Sparse polynomial.
//
// Output parameters:
//   basis and pairs receive the generator and its pending pairs.
//
// Return values:
//   None.
insert_basis :: proc(r: ^Ring, basis: ^[dynamic]Sparse, pairs: ^[dynamic]Pair, p: Sparse) {
	if len(p) == 0 || engine().err != "" { return }
	if len(basis) >= work_limit(.basis) {
		exceeded(.basis)
		fail(engine().exhausted)
		return
	}
	m := leading(r, p)
	for f, i in basis^ {
		h := leading(r, f)
		l := monomial_lcm(h, m)
		if l != h + m { append(pairs, Pair{i, len(basis), total_degree(l)}) }
	}
	append(basis, normalize_sparse(r, p))
}

// buchberger computes a reduced basis by critical-pair completion and interreduction.
//
// Mathematical definition:
//   Every S-polynomial of the completed basis reduces to zero.
//
// Input parameters:
//   - r: Polynomial ring, ordering and work counter.
//   - generators: Sparse generator sequence.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed []Sparse value.
buchberger :: proc(r: ^Ring, generators: []Sparse) -> []Sparse {
	basis: [dynamic]Sparse
	pairs: [dynamic]Pair
	for f in generators {
		p := normal_form(r, f, basis[:])
		insert_basis(r, &basis, &pairs, p)
	}
	for len(pairs) > 0 && engine().err == "" {
		idx := 0
		for t, i in pairs {
			if t.degree < pairs[idx].degree {
				idx = i
			}
		}
		pair := pairs[idx]
		unordered_remove(&pairs, idx)
		s := s_polynomial(r, basis[pair.i], basis[pair.j])
		insert_basis(r, &basis, &pairs, normal_form(r, s, basis[:]))
	}
	if engine().err != "" { return nil }
	reduced: [dynamic]Sparse
	for f, i in basis {
		a := leading(r, f)
		keep := true
		for g, j in basis {
			if i == j { continue }
			b := leading(r, g)
			if monomial_divides(b, a) && (a != b || j < i) {
				keep = false
				break
			}
		}
		if keep { append(&reduced, f) }
	}
	for f, i in reduced {
		reduced[i] = normalize_sparse(r, normal_form(r, f, reduced[:], i))
	}
	for i in 1 ..< len(reduced) {
		for j := i; j > 0 && precedes(r, leading(r, reduced[j]), leading(r, reduced[j - 1])); j -= 1 {
			reduced[j], reduced[j - 1] = reduced[j - 1], reduced[j]
		}
	}
	return reduced[:]
}

// triangular_solutions back-substitutes rational roots of a lexicographic triangular system.
//
// Mathematical definition:
//   Each rational solution must annihilate every original basis polynomial.
//
// Input parameters:
//   - basis: Ordered generator list.
//   - vars: Variables in coordinate order.
//   - values: Values paired with the substitution targets.
//   - j: Integer parameter.
//   - out: Destination list for accepted results.
//
// Output parameters:
//   out receives the accepted results.
//
// Return values:
//   True if the stated condition holds, false otherwise.
triangular_solutions :: proc(basis, vars, values: []E, j: int, out: ^[dynamic]E) -> bool {
	if len(out) > 256 || engine().err != "" { return false }
	if j < 0 {
		for f in basis {
			if !is_int(substitute_many(f, vars, values), 0) {
				return true
			}
		}
		append(out, list(values))
		return true
	}
	for f in basis {
		p, ok := polynomial(substitute_many(f, vars[j + 1:], values[j + 1:]), vars[j])
		if !ok || len(p) == 0 { continue }
		if len(p) == 1 { return true }
		roots, done := exact_roots(p)
		if !done { return false }
		for t in roots {
			if t.kind != .Number { return false }
			values[j] = t
			if !triangular_solutions(basis, vars, values, j - 1, out) { return false }
		}
		return true
	}
	return false
}

// ideal_command validates a polynomial ring and selects completion, reduction or membership.
//
// Mathematical definition:
//   Polynomial membership is equivalent to zero normal form against a Groebner basis.
//
// Input parameters:
//   - name: Operation or function name.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
ideal_command :: proc(name: string, args: []E) -> E {
	start := 0
	switch name {
	case "groebner", "solve_poly", "eliminate":
	case "normal_form", "ideal_member", "spoly":
		start = 1
	case:
		return nil
	}
	if len(args) < start + 2 ||
	   len(args) > start + 3 ||
	   args[start + 1].kind != .List { return fail("expected generators and a variable list") }
	r := Ring {
		vars  = args[start + 1].args,
		order = "lex",
	}
	if len(r.vars) < 1 { return fail("expected a nonempty variable list") }
	if len(r.vars) > work_limit(.variables) { exceeded(.variables); return engine().bad }
	for v, i in r.vars {
		if v.kind != .Symbol || reserved(v.name) { return fail("expected variable names") }
		for u in r.vars[:i] {
			if u == v {
				return fail("duplicate variable")
			}
		}
	}
	if len(args) == start + 3 && name != "eliminate" {
		r.order = args[start + 2].name
		if r.order != "lex" &&
		   r.order != "grlex" &&
		   r.order != "grevlex" { return fail("expected lex, grlex or grevlex") }
	}
	if name == "spoly" {
		p, q := sparse_poly(&r, args[0]), sparse_poly(&r, args[1])
		if len(p) == 0 || len(q) == 0 { return fail("S-polynomial requires nonzero inputs") }
		return sparse_expr(&r, s_polynomial(&r, p, q))
	}
	if args[start].kind != .List { return fail("expected a list of polynomials") }
	g := make([]Sparse, len(args[start].args))
	for t, i in args[start].args { g[i] = sparse_poly(&r, t) }
	if engine().err != "" { return engine().bad }
	if name != "normal_form" { g = buchberger(&r, g) }
	if start == 1 {
		p := normal_form(&r, sparse_poly(&r, args[0]), g)
		if name == "ideal_member" { return sym("true" if len(p) == 0 else "false") }
		return sparse_expr(&r, p)
	}
	v: [dynamic]E
	elim := 1
	if name == "eliminate" && len(args) == 3 {
		elim = small(args[2], -1, len(r.vars))
		if elim < 0 { return fail("invalid number of elimination variables") }
	}
	for p in g {
		e := sparse_expr(&r, p)
		keep := true
		if name == "eliminate" {
			for x in r.vars[:elim] {
				if !free(e, x) {
					keep = false
				}
			}
		}
		if keep { append(&v, e) }
	}
	if name == "solve_poly" {
		out: [dynamic]E
		if triangular_solutions(
			v[:],
			r.vars,
			make([]E, len(r.vars)),
			len(r.vars) - 1,
			&out,
		) { return list(out[:]) }
		return call("solve_poly", ..args)
	}
	return list(v[:])
}
