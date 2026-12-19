package cas

import n "../num"

// Terms use increasing real exponents of w, where w approaches zero from above.
// cut is the first power whose coefficient is unknown. A nil cut means exact.
Asym_Term :: struct {
	power, coeff: E,
}
Asym_Series :: struct {
	terms:   []Asym_Term,
	cut:     E,
	invalid: bool,
}
Asym_Expansion :: struct {
	g:       ^Gruntz,
	w, logw: E,
	count:   int,
}

// constant_sign establishes a sign with exact operations or disjoint rational interval bounds.
//
// Mathematical definition:
//   A constant has a known sign if zero is excluded by a directed enclosure or exact proof.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A sign in -1, 0, 1 or 2 for unknown.
constant_sign :: proc(a: E) -> int {
	if a == nil || a == engine().bad { return 2 }
	if a.kind == .Number { return n.compare(a.value.n, n.Z{}) }
	if positive(a) { return 1 }
	if negative(a) && positive(minus(a)) { return -1 }
	if inf_sign(a) != 0 { return inf_sign(a) }
	for digits in ([2]int{20, 70}) {
		b := numeric(a, n.power(n.integer(10), digits))
		if !b.valid { break }
		if b.hi.negative { return -1 }
		if !b.lo.negative && !n.zero(b.lo) { return 1 }
	}
	return 2
}

// power_order compares constant exponents, treating an exact tail as an infinite cutoff.
//
// Mathematical definition:
//   An absent cutoff sorts after every finite exponent.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The exponent comparison, or 2 if the order is unknown.
power_order :: proc(a, b: E) -> int {
	if a == b { return 0 }
	if a == nil { return 1 }
	if b == nil { return -1 }
	if a.kind == .Number && b.kind == .Number { return n.cmp(a.value, b.value) }
	return constant_sign(sub(a, b))
}

// asym_single represents one monomial or the exact zero series.
//
// Mathematical definition:
//   The series coeff*w^power with an exact tail.
//
// Input parameters:
//   - power: Symbolic expression.
//   - coeff: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_single :: proc(power, coeff: E) -> Asym_Series {
	if coeff == nil || coeff == engine().bad { return {invalid = true} }
	if is_int(coeff, 0) { return {} }
	v := make([]Asym_Term, 1); v[0] = {power, coeff}
	return {terms = v}
}

// asym_first returns the valuation or the first unknown exponent if no coefficient is known.
//
// Mathematical definition:
//   The least known power, or the boundary of the unknown tail.
//
// Input parameters:
//   - a: Truncated expansion with a known error order.
//
// Output parameters:
//   None.
//
// Return values:
//   The exponent or nil for exact zero.
asym_first :: proc(a: Asym_Series) -> E {
	if len(a.terms) > 0 { return a.terms[0].power }
	return a.cut
}

// asym_coeff simplifies coefficients before testing cancellations between comparable terms.
//
// Mathematical definition:
//   Normalize the coefficient before deciding if a given power vanishes.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
asym_coeff :: proc(a: E) -> E {
	if a.kind == .Number { return a }
	if a.cost > 600 { return a }
	v := a
	if a.kind == .Sum && expansion_bound(a) <= 80 { v = expand(a) }
	if v.kind == .Product { v = identities(v) }
	return v
}

// asym_collect drops terms beyond the first unknown coefficient and keeps the lowest powers.
//
// Mathematical definition:
//   All terms below the first omitted power have known coefficients.
//
// Input parameters:
//   - a: Coefficients keyed by exponent.
//   - cut: First unknown exponent or nil for an exact tail.
//   - count: Maximum number of retained terms.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_collect :: proc(a: map[E]E, cut: E, count: int) -> Asym_Series {
	r := Asym_Series {
		cut = cut,
	}
	u := make([]Asym_Term, count + 1)
	k := 0
	for p, c in a {
		o := power_order(p, r.cut)
		if o == 2 { return {invalid = true} }
		if o >= 0 { continue }
		v := asym_coeff(c)
		if is_int(v, 0) { continue }
		j := k
		for j > 0 {
			cmp := power_order(u[j - 1].power, p)
			if cmp == 2 || cmp == 0 { return {invalid = true} }
			if cmp < 0 { break }
			u[j] = u[j - 1]; j -= 1
		}
		u[j] = {p, v}
		k += 1
		if k > count { r.cut = u[count].power; k = count }
	}
	r.terms = u[:k]
	return r
}

// asym_merge adds or convolves two expansions while propagating both truncation boundaries.
//
// Mathematical definition:
//   Product tails start at the least sum of one unknown and one leading exponent.
//
// Input parameters:
//   - a: Truncated expansion with a known error order.
//   - b: Truncated expansion with a known error order.
//   - count: Maximum number of retained terms.
//   - times: Multiply rather than add the expansions when true.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_merge :: proc(a, b: Asym_Series, count: int, times := false) -> Asym_Series {
	if a.invalid || b.invalid || engine().err != "" { return {invalid = true} }
	left, right := a.cut, b.cut
	values: map[E]E
	if times {
		if asym_first(a) == nil || asym_first(b) == nil { return {} }
		if left != nil { left = add(left, asym_first(b)) }
		if right != nil { right = add(right, asym_first(a)) }
		for t in a.terms {
			for u in b.terms {
				p := add(t.power, u.power)
				v := mul(t.coeff, u.coeff)
				if w, ok := values[p]; ok { v = add(w, v) }
				values[p] = v
			}
		}
	} else {
		for t in a.terms { values[t.power] = t.coeff }
		for t in b.terms {
			v := t.coeff
			if w, ok := values[t.power]; ok { v = add(w, v) }
			values[t.power] = v
		}
	}
	o := power_order(left, right)
	if o == 2 { return {invalid = true} }
	return asym_collect(values, left if o <= 0 else right, count)
}

// asym_scale shifts all exponents and scales coefficients by a common factor.
//
// Mathematical definition:
//   Multiply a series by c*w^p and shift its cutoff by p.
//
// Input parameters:
//   - s: Truncated expansion with a known error order.
//   - p: Symbolic expression.
//   - c: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_scale :: proc(s: Asym_Series, p, c: E) -> Asym_Series {
	if s.invalid || c == engine().bad { return {invalid = true} }
	if is_int(c, 0) { return {} }
	v := make([]Asym_Term, len(s.terms))
	for t, i in s.terms { v[i] = {add(t.power, p), mul(t.coeff, c)} }
	return {terms = v, cut = add(s.cut, p) if s.cut != nil else nil}
}

// asym_analytic expands at a finite point or about a factored leading monomial.
// For logs and powers, input is written c*w^p*(1+u) with u tending to zero.
//
// Mathematical definition:
//   Use log(c*w^p)=log(c)+p*log(w) and Taylor expansion in a vanishing remainder.
//
// Input parameters:
//   - ctx: Scale variable, its logarithm and truncation bound.
//   - s: Truncated expansion with a known error order.
//   - name: Operation or function name.
//   - exponent: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_analytic :: proc(ctx: ^Asym_Expansion, s: Asym_Series, name: string, exponent: E = nil) -> Asym_Series {
	bad := Asym_Series {
		invalid = true,
	}
	if s.invalid { return bad }
	z, o := int_e(0), int_e(1)
	u := s
	c, p := z, z
	factored := name == "ln" || name == "power"
	if factored {
		if len(s.terms) == 0 { return bad }
		c, p = s.terms[0].coeff, s.terms[0].power
		if name == "ln" || !integer_arg(exponent) {
			if eventual_sign(ctx.g, c) != 1 { return bad }
		}
		u.terms = u.terms[1:]
		u = asym_scale(u, minus(p), powi(c, -1))
	} else if len(s.terms) > 0 {
		cmp := power_order(s.terms[0].power, z)
		if cmp < 0 || cmp == 2 { return bad }
		if cmp == 0 { c = s.terms[0].coeff; u.terms = u.terms[1:] }
	}
	if asym_first(u) != nil && power_order(asym_first(u), z) != 1 { return bad }
	base, scale, shift := o, o, z
	switch name {
	case "power":
		scale, shift = pow(c, exponent), mul(p, exponent)
	case "ln":
		base = add(unary("ln", c), mul(p, ctx.logw))
	case "exp":
		scale = unary("exp", c)
	case "sin", "cos":
		base = unary(name, c)
	case:
		return bad
	}
	out := asym_single(z, base)
	if asym_first(u) != nil {
		t := asym_single(z, o)
		q := o
		for j in 1 ..= ctx.count {
			if engine().steps > work_limit(.steps) * 4 / 5 { return bad }
			if name == "power" {
				q = mul(q, sub(exponent, int_e(j - 1)), rat(1, j))
				if is_int(q, 0) { break }
			} else if name == "ln" {
				q = rat(1 if j % 2 == 1 else -1, j)
			} else { q = mul(q, rat(1, j)) }
			t = asym_merge(t, u, ctx.count, true)
			if t.invalid { return bad }
			co := q
			if name == "sin" || name == "cos" {
				index := (j + int(name == "cos")) % 4
				co = mul(q, unary("sin" if index % 2 == 0 else "cos", c))
				if index >= 2 { co = minus(co) }
			}
			out = asym_merge(out, asym_scale(t, z, co), ctx.count)
			if out.invalid { return bad }
			if j == ctx.count {
				if name == "power" && is_int(exponent, j) { break }
				tail := mul(int_e(j + 1), asym_first(u))
				out = asym_merge(out, Asym_Series{cut = tail}, ctx.count)
			}
		}
	}
	return asym_scale(out, shift, scale)
}

// asym_series expands a rewritten expression in the positive scale variable.
//
// Mathematical definition:
//   Extract terms in increasing powers of the positive variable w near zero.
//
// Input parameters:
//   - ctx: Scale variable, its logarithm and truncation bound.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The expansion and its cutoff, marked invalid if unresolved.
asym_series :: proc(ctx: ^Asym_Expansion, a: E) -> Asym_Series {
	bad := Asym_Series {
		invalid = true,
	}
	if engine().err != "" || a == engine().bad || engine().steps > work_limit(.steps) * 4 / 5 { return bad }
	z, o := int_e(0), int_e(1)
	if a == ctx.w { return asym_single(o, o) }
	if free(a, ctx.w) { return asym_single(z, a) }
	#partial switch a.kind {
	case .Sum, .Product:
		r := asym_single(z, o if a.kind == .Product else z)
		for f in a.args {
			r = asym_merge(r, asym_series(ctx, f), ctx.count, a.kind == .Product)
			if r.invalid { return bad }
		}
		return r
	case .Power:
		if !free(a.args[1], ctx.w) { return bad }
		return asym_analytic(ctx, asym_series(ctx, a.args[0]), "power", a.args[1])
	case .Call:
		if len(a.args) != 1 { return bad }
		s := asym_series(ctx, a.args[0])
		if s.invalid { return bad }
		if a.name == "abs" || a.name == "sign" {
			if len(s.terms) == 0 { return bad }
			sign := eventual_sign(ctx.g, s.terms[0].coeff)
			if abs(sign) != 1 { return bad }
			if a.name == "sign" { return asym_single(z, int_e(sign)) }
			return asym_scale(s, z, int_e(sign))
		}
		if a.name == "tan" {
			sn := asym_analytic(ctx, s, "sin")
			cs := asym_analytic(ctx, s, "cos")
			return asym_merge(sn, asym_analytic(ctx, cs, "power", int_e(-1)), ctx.count, true)
		}
		return asym_analytic(ctx, s, a.name)
	}
	return bad
}
