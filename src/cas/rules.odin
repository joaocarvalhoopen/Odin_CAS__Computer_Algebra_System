package cas

import n "../num"

// match_pattern matches existing canonical argument positions with repeated named wildcards.
//
// Mathematical definition:
//   Repeated wildcard names require equal matched subtrees.
//
// Input parameters:
//   - a: Symbolic expression.
//   - p: Symbolic expression.
//   - keys: Patterns for simultaneous substitution.
//   - values: Values paired with the substitution targets.
//
// Output parameters:
//   keys and values collect wildcard bindings.
//
// Return values:
//   True if the stated condition holds, false otherwise.
match_pattern :: proc(a, p: E, keys, values: ^[dynamic]E) -> bool {
	if p.kind == .Symbol && len(p.name) > 1 && p.name[0] == '_' {
		for k, i in keys^ {
			if k == p {
				return values[i] == a
			}
		}
		append(keys, p)
		append(values, a)
		return true
	}
	if a == p { return true }
	if a.kind != p.kind || a.name != p.name || len(a.args) != len(p.args) || a.kind == .Number { return false }
	for f, i in a.args {
		if !match_pattern(f, p.args[i], keys, values) {
			return false
		}
	}
	return true
}

// rewrite replaces each outermost match once, avoiding self-triggering replacement loops.
//
// Mathematical definition:
//   Substitute pattern bindings in replacement at each outermost match.
//
// Input parameters:
//   - a: Symbolic expression.
//   - pattern: Expression containing named wildcards.
//   - replacement: Replacement expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
rewrite :: proc(a, pattern, replacement: E) -> E {
	keys, values: [dynamic]E
	if match_pattern(a, pattern, &keys, &values) { return substitute_many(replacement, keys[:], values[:]) }
	if len(a.args) == 0 { return a }
	v := make([]E, len(a.args))
	for f, i in a.args { v[i] = rewrite(f, pattern, replacement) }
	return rebuild(a, v)
}

// compare_sign tests a relation against a known comparison sign.
//
// Mathematical definition:
//   Apply the requested relation to sign and zero.
//
// Input parameters:
//   - name: Operation or function name.
//   - sign: Signed orientation.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
compare_sign :: proc(name: string, sign: int) -> bool {
	switch name {
	case "=":
		return sign == 0
	case "!=":
		return sign != 0
	case "<":
		return sign < 0
	case "<=":
		return sign <= 0
	case ">":
		return sign > 0
	case ">=":
		return sign >= 0
	}
	return false
}

// truth returns 1 for proved truth, -1 for proved falsehood and 0 for undecided conditions.
//
// Mathematical definition:
//   A known truth maps to 1, a known falsehood to -1, otherwise 0.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
truth :: proc(a: E) -> int {
	if a == sym("true") { return 1 }
	if a == sym("false") { return -1 }
	if a.kind != .Relation { return 0 }
	x, y := a.args[0], a.args[1]
	if x == engine().bad || y == engine().bad { return 0 }
	sign := 0
	if x == y { sign = 0 } else if x.kind == .Number && y.kind == .Number {sign = n.cmp(x.value, y.value)
	} else if x.kind == .Symbol && y.kind == .Number {
		if bounds, ok := engine().bounds[x.name]; ok {
			if n.cmp(bounds[0].value, y.value) >=
			   0 { sign = 1 } else if n.cmp(bounds[1].value, y.value) <= 0 { sign = -1 } else { return 0 }
		} else if is_int(y, 0) && positive(x) {sign = 1
		} else if is_int(y, 0) && engine().facts[x.name] == "negative" {sign = -1
		} else { return 0 }
	} else { return 0 }
	return 1 if compare_sign(a.name, sign) else -1
}

// set_assumption accepts a domain, sign relation or strict rational interval.
//
// Mathematical definition:
//   A strict interval lo < x < hi implies a sign when it excludes zero.
//
// Input parameters:
//   - a: Ordered expressions.
//
// Output parameters:
//   The active session receives the new fact.
//
// Return values:
//   The resulting expression in the active arena.
set_assumption :: proc(a: []E) -> E {
	if len(a) == 2 {
		x, y := a[0], a[1]
		if x.kind != .Symbol ||
		   y.kind != .Symbol ||
		   reserved(x.name) { return fail("expected assume(variable, property)") }
		switch y.name {
		case "positive", "negative", "integer", "real", "complex", "nonzero", "even", "odd":
			engine().facts[x.name] = y.name
			delete_key(&engine().bounds, x.name)
			return x
		}
	}
	if len(a) == 1 && a[0].kind == .Relation {
		rel := a[0]
		l, r := rel.args[0], rel.args[1]
		if l.kind == .Symbol && is_int(r, 0) && (rel.name == ">" || rel.name == "<") {
			return set_assumption({l, sym("positive" if rel.name == ">" else "negative")})
		}
		if rel.name == "<" && l.kind == .Relation && l.name == "<" && r.kind == .Number {
			lo, x := l.args[0], l.args[1]
			if lo.kind == .Number && x.kind == .Symbol && !reserved(x.name) && n.cmp(lo.value, r.value) < 0 {
				prop := "real"
				if !negative(lo) { prop = "positive" } else if negative(r) || is_int(r, 0) { prop = "negative" }
				engine().facts[x.name] = prop
				engine().bounds[x.name] = {lo, r}
				return x
			}
		}
	}
	return fail("expected assume(x, property), assume(x > 0) or assume(lo < x < hi)")
}

// rule_command evaluates conditional expressions, structural matching and assumption queries.
//
// Mathematical definition:
//   Apply one structural or conditional rule under the active facts.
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
rule_command :: proc(name: string, args: []E) -> E {
	switch name {
	case "assume":
		return set_assumption(args)
	case "forget":
		if len(args) != 1 || args[0].kind != .Symbol { return fail("expected forget(variable)") }
		delete_key(&engine().facts, args[0].name)
		delete_key(&engine().bounds, args[0].name)
		return args[0]
	case "ask":
		if len(args) != 1 { return fail("expected one relation") }
		switch truth(args[0]) {
		case 1:
			return sym("true")
		case -1:
			return sym("false")
		}
		return sym("unknown")
	case "piecewise":
		if len(args) != 3 { return fail("expected piecewise(condition,yes,no)") }
		v := truth(args[0])
		if v != 0 { return args[1] if v > 0 else args[2] }
		return call(name, ..args)
	case "freeof":
		if len(args) != 2 { return fail("expected freeof(expression,variable)") }
		return sym("true" if free(args[0], args[1]) else "false")
	case "match":
		if len(args) != 2 { return fail("expected match(expression,pattern)") }
		keys, values: [dynamic]E
		return sym("true" if match_pattern(args[0], args[1], &keys, &values) else "false")
	case "replace":
		if len(args) != 3 { return fail("expected replace(expression,pattern,replacement)") }
		return rewrite(args[0], args[1], args[2])
	}
	return nil
}
