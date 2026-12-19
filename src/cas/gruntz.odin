package cas


// All internal comparisons are at positive infinity. Cached answers and active
// requests are separate so a recursive comparison cannot prove itself.
Gruntz :: struct {
	x, w:      E,
	memo:      map[E]E,
	busy:      map[E]bool,
	sign_busy: map[E]bool,
	sets:      map[E][]E,
	depth:     int,
}

// exp_log_form exposes variable powers as exponentials and keeps constant powers intact.
//
// Mathematical definition:
//   For a positive base, a^b = exp(b*ln(a)).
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
exp_log_form :: proc(a, x: E) -> E {
	if a == x || free(a, x) || len(a.args) == 0 { return a }
	v := make([]E, len(a.args))
	for t, i in a.args { v[i] = exp_log_form(t, x) }
	if a.kind == .Power {
		if v[0] == sym("e") { return unary("exp", v[1]) }
		if !free(v[1], x) { return unary("exp", mul(v[1], unary("ln", v[0]))) }
	}
	if a.kind == .Call && len(v) == 1 {
		switch a.name {
		case "sinh", "cosh", "tanh":
			f, g := unary("exp", v[0]), unary("exp", minus(v[0]))
			if a.name == "tanh" { return div_e(sub(f, g), add(f, g)) }
			return mul(rat(1, 2), add(f, g) if a.name == "cosh" else sub(f, g))
		}
	}
	return rebuild(a, v)
}

// mrv_log extracts the logarithm of a positive MRV candidate.
//
// Mathematical definition:
//   Each candidate is either x or exp(u), with logarithm ln(x) or u.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
mrv_log :: proc(g: ^Gruntz, a: E) -> E {
	if a == g.x { return unary("ln", a) }
	return a.args[0]
}

// mrv_merge compares growth classes by the limiting quotient of logarithms.
//
// Mathematical definition:
//   Compare the limit of ln(left[0])/ln(right[0]) with zero and infinity.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - left: Ordered expressions.
//   - right: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The dominant class or its union in a tie, and a success flag.
mrv_merge :: proc(g: ^Gruntz, left, right: []E) -> ([]E, bool) {
	if len(left) == 0 { return right, true }
	if len(right) == 0 { return left, true }
	if left[0] != right[0] {
		u, v := mrv_log(g, left[0]), mrv_log(g, right[0])
		ratio := gruntz_inf(g, div_e(u, v))
		if ratio == nil { return nil, false }
		if inf_sign(ratio) != 0 { return left, true }
		if is_int(ratio, 0) { return right, true }
		if abs(constant_sign(ratio)) != 1 { return nil, false }
	}
	v := make([dynamic]E, 0, len(left) + len(right))
	append(&v, ..left)
	for a in right {
		found := false
		for b in left {
			if a == b {
				found = true
				break
			}
		}
		if !found { append(&v, a) }
	}
	return v[:], true
}

// mrv_set collects the most rapidly varying subexpressions, including nested exponentials.
//
// Mathematical definition:
//   Include exp(u) as a candidate only if u tends to signed infinity.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The fastest class of varying subexpressions and a success flag.
mrv_set :: proc(g: ^Gruntz, a: E) -> ([]E, bool) {
	if cached, ok := g.sets[a]; ok { return cached, true }
	if free(a, g.x) { return nil, true }
	if g.depth > work_limit(.gruntz_depth) ||
	   engine().steps > work_limit(.steps) * 4 / 5 ||
	   engine().err != "" { return nil, false }
	result: []E
	if a == g.x {
		result = make([]E, 1); result[0] = a
	} else {
		for t in a.args {
			s, ok := mrv_set(g, t)
			if !ok { return nil, false }
			result, ok = mrv_merge(g, result, s)
			if !ok { return nil, false }
		}
		if is_call(a, "exp", 1) {
			v := gruntz_inf(g, a.args[0])
			if v == nil { return nil, false }
			if inf_sign(v) != 0 {
				own := make([]E, 1); own[0] = a
				b, ok := mrv_merge(g, result, own)
				if !ok { return nil, false }
				result = b
			}
		}
	}
	g.sets[a] = result
	return result, true
}

// rewrite_mrv replaces every selected exponential by w^q times its slower correction.
//
// Mathematical definition:
//   exp(u) = w^q*exp(u-q*log(w)) where q is the limiting log ratio.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//   - ratios: Relative growth exponents for the selected class.
//   - logw: Logarithm of the positive expansion variable.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
rewrite_mrv :: proc(g: ^Gruntz, a: E, ratios: map[E]E, logw: E) -> E {
	if q, found := ratios[a]; found {
		correction := sub(a.args[0], mul(q, logw))
		if correction.cost < 100 && expansion_bound(correction) < 80 { correction = expand(correction) }
		correction = rewrite_mrv(g, correction, ratios, logw)
		return mul(pow(g.w, q), unary("exp", correction))
	}
	if len(a.args) == 0 { return a }
	v := make([]E, len(a.args))
	for f, i in a.args { v[i] = rewrite_mrv(g, f, ratios, logw) }
	return rebuild(a, v)
}

// gruntz_lead chooses a vanishing exponential, rewrites the MRV class and extracts its first term.
//
// Mathematical definition:
//   After rewriting, the first nonzero coefficient determines the leading power of w.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A coefficient and exponent pair and a success flag.
gruntz_lead :: proc(g: ^Gruntz, a: E) -> (Asym_Term, bool) {
	mrv, ok := mrv_set(g, a)
	if !ok || len(mrv) == 0 { return {}, false }
	f := a
	set := mrv
	for v in mrv {
		if v != g.x { continue }
		// Moving x to exp(x) makes log(w) a coefficient in a slower class.
		ex := unary("exp", g.x)
		f = at(a, g.x, ex)
		set = make([]E, len(mrv))
		for t, i in mrv { set[i] = at(t, g.x, ex) }
		break
	}
	base := set[0]
	for b in set {
		if !is_call(b, "exp", 1) { return {}, false }
		if b.depth < base.depth || b.depth == base.depth && b.cost < base.cost { base = b }
	}
	logw := base.args[0]
	d := gruntz_inf(g, logw)
	if d == nil || inf_sign(d) == 0 { return {}, false }
	if inf_sign(d) > 0 { logw = minus(logw) }
	ratios := make(map[E]E)
	for v in set {
		u := v.args[0]
		q: E
		if u ==
		   logw { q = int_e(1) } else if u == minus(logw) { q = int_e(-1) } else { q = gruntz_inf(g, div_e(u, logw)) }
		if q == nil || !free(q, g.x) || inf_sign(q) != 0 || abs(constant_sign(q)) != 1 { return {}, false }
		ratios[v] = q
	}
	transformed := rewrite_mrv(g, f, ratios, logw)
	capacity := work_limit(.gruntz_terms)
	for width := 2;; width = min(capacity, width * 2) {
		ctx := Asym_Expansion{g, g.w, logw, width}
		s := asym_series(&ctx, transformed)
		if len(s.terms) > 0 && !s.invalid { return s.terms[0], true }
		if !s.invalid && s.cut == nil { return Asym_Term{int_e(0), int_e(0)}, true }
		if width == capacity || engine().steps > work_limit(.steps) * 3 / 4 { break }
	}
	return {}, false
}

// eventual_sign determines the sign of a real germ even when its limit is zero.
//
// Mathematical definition:
//   The sign of a nonzero germ equals that of its first nonzero coefficient.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A sign in -1, 0, 1 or 2 for unknown.
eventual_sign :: proc(g: ^Gruntz, a: E) -> int {
	if a == nil || a == engine().bad || g.sign_busy[a] || g.depth > work_limit(.gruntz_depth) { return 2 }
	if a == g.x || is_call(a, "exp", 1) { return 1 }
	if free(a, g.x) { return constant_sign(a) }
	g.sign_busy[a] = true
	defer delete_key(&g.sign_busy, a)
	if a.kind == .Product {
		sign := 1
		for t in a.args {
			d := eventual_sign(g, t)
			if abs(d) != 1 { return d }
			sign *= d
		}
		return sign
	}
	v := gruntz_inf(g, a)
	if v != nil && !is_int(v, 0) { return constant_sign(v) }
	term, ok := gruntz_lead(g, a)
	if ok { return eventual_sign(g, term.coeff) }
	return 2
}

// gruntz_inf memoizes recursive limits and guards against unresolved comparisons.
//
// Mathematical definition:
//   A positive leading power tends to zero, a negative one diverges in magnitude.
//
// Input parameters:
//   - g: Limit variable, comparison cache and recursion guards.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The limiting expression or nil if unresolved.
gruntz_inf :: proc(g: ^Gruntz, a: E) -> (result: E) {
	if a == engine().bad ||
	   engine().err != "" ||
	   g.depth > work_limit(.gruntz_depth) ||
	   g.busy[a] ||
	   engine().steps > work_limit(.steps) * 4 / 5 { return nil }
	if free(a, g.x) { return a }
	if a == g.x { return sym("infinity") }
	if v, ok := g.memo[a]; ok { return v }
	g.depth += 1; g.busy[a] = true
	defer {
		g.depth -= 1
		delete_key(&g.busy, a)
		if result != nil { g.memo[a] = result }
	}
	if a.kind == .Power && a.args[0] == g.x {
		switch constant_sign(a.args[1]) {
		case 1:
			return sym("infinity")
		case -1:
			return int_e(0)
		}
	}
	if a.kind == .Call && len(a.args) == 1 {
		u := a.args[0]
		v := gruntz_inf(g, u)
		if v == nil { return nil }
		sign := inf_sign(v)
		switch a.name {
		case "exp":
			if sign < 0 { return int_e(0) }
			return unary("exp", v)
		case "ln":
			if sign > 0 { return v }
			if is_int(v, 0) {
				if eventual_sign(g, u) == 1 { return signed_inf(-1) }
				return nil
			}
			if sign < 0 || constant_sign(v) != 1 { return nil }
			return unary("ln", v)
		case "sin", "cos", "tan", "atan", "abs", "sign":
			if a.name == "atan" && sign != 0 { return mul(rat(sign, 2), sym("pi")) }
			if a.name == "abs" && sign != 0 { return sym("infinity") }
			if a.name == "sign" {
				s := eventual_sign(g, u)
				if abs(s) == 1 { return int_e(s) }
				return nil
			}
			if sign != 0 { return nil }
			value := unary(a.name, v)
			if value == engine().bad { return nil }
			return value
		case:
			return nil
		}
	}
	t, ok := gruntz_lead(g, a)
	if !ok { return nil }
	switch constant_sign(t.power) {
	case 1:
		return int_e(0)
	case -1:
		sign := eventual_sign(g, t.coeff)
		if abs(sign) == 1 { return signed_inf(sign) }
	case 0:
		return gruntz_inf(g, t.coeff)
	}
	return nil
}

// gruntz_limit maps a real one-sided or infinite approach to a germ at positive infinity.
//
// Mathematical definition:
//   For a finite endpoint a substitute a+side/x with x tending to positive infinity.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - point: Evaluation point.
//   - side: Approach direction.
//
// Output parameters:
//   None.
//
// Return values:
//   The limit, undefined for conflicting sides, or nil for an unresolved comparison.
gruntz_limit :: proc(a, x, point: E, side: int) -> E {
	if a == engine().bad || !free(point, x) { return nil }
	w := sym("_omega")
	for !free(a, w) || !free(point, w) { w = sym(cat(w.name, "_")) }
	g := Gruntz {
		x = x,
		w = w,
	}
	f := a
	d := inf_sign(point)
	if d < 0 { f = at(a, x, minus(x)) }
	if d == 0 {
		if side == 0 {
			l := gruntz_limit(a, x, point, -1)
			r := gruntz_limit(a, x, point, 1)
			if l == nil || r == nil { return nil }
			if l == r { return l }
			if inf_sign(l) != 0 ||
			   inf_sign(r) != 0 ||
			   l.kind == .Number && r.kind == .Number { return engine().bad }
			return nil
		}
		f = at(a, x, add(point, div_e(int_e(side), x)))
	}
	return gruntz_inf(&g, exp_log_form(f, x))
}
