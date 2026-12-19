package cas

import n "../num"

import "core:mem"
import "core:slice"

Kind :: enum {
	Number,
	Symbol,
	Power,
	Call,
	Product,
	Sum,
	Relation,
	List,
	Decimal,
}
E :: ^Expr
Expr :: struct {
	kind:        Kind,
	name:        string,
	args:        []E,
	value:       n.Q,
	hash:        u64,
	next:        E,
	depth, cost: int,
}
Engine :: struct {
	limits:                  Work_Limits,
	exhausted:               string,
	loading:                 bool,
	backing:                 mem.Allocator,
	pool:                    map[u64]E,
	bindings:                map[string]E,
	functions:               map[string]Definition,
	facts:                   map[string]string,
	bounds:                  map[string][2]E,
	err:                     string,
	precision, steps, calls: int,
	bad:                     E,
}
Definition :: struct {
	params: []E,
	body:   E,
}

// engine accesses the request-local state installed by the public evaluator.
//
// Mathematical definition:
//   Access is scoped to the current execute call.
//
// Input parameters:
//   None.
//
// Output parameters:
//   None.
//
// Return values:
//   The active engine pointer.
engine :: proc() -> ^Engine { return cast(^Engine)context.user_ptr }

// fail records the first diagnostic and returns a safe absorbing value.
//
// Mathematical definition:
//   The earliest error takes precedence over secondary failures.
//
// Input parameters:
//   - reason: Plain text.
//
// Output parameters:
//   The engine retains the first diagnostic.
//
// Return values:
//   The undefined sentinel.
fail :: proc(reason: string) -> E {
	s := engine()
	if s.err == "" { s.err = reason }
	return s.bad
}

// mix folds one machine word into a structural hash.
//
// Mathematical definition:
//   h' = (h xor x)*1099511628211 mod 2^64.
//
// Input parameters:
//   - h: u64 input.
//   - x: u64 input.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed u64 value.
mix :: proc(h, x: u64) -> u64 { return (h ~ x) * 1099511628211 }

// intern stores a single immutable node per structure and checks hash collisions.
//
// Mathematical definition:
//   Structurally equal nodes have identical pointers within one request.
//
// Input parameters:
//   - kind: Expression variant to construct or inspect.
//   - name: Operation or function name.
//   - args: Ordered argument expressions.
//   - value: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
intern :: proc(kind: Kind, name: string, args: []E = nil, value := n.Q{}) -> E {
	s := engine()
	s.steps += 1
	if s.err != "" { return s.bad }
	if !s.loading && s.steps > work_limit(.steps) { exceeded(.steps); return fail(s.exhausted) }
	h := mix(14695981039346656037, u64(kind))
	for i in 0 ..< len(name) { h = mix(h, u64(name[i])) }
	depth, cost := 1, 1
	for a in args {
		if a == nil { return fail("invalid expression") }
		h = mix(h, a.hash)
		depth = max(depth, 1 + a.depth)
		cost += a.cost
	}
	matrix_cells := work_limit(.matrix_size) * work_limit(.matrix_size)
	if !s.loading &&
	   (depth > 250 ||
			   cost >
				   max(
					   200000,
					   3 * matrix_cells + 3 * work_limit(.matrix_size) + 4,
				   )) { return fail("expression too large") }
	if kind == .Number {
		for x in value.n.limbs { h = mix(h, x) }
		h = mix(h, u64(value.n.negative))
		for x in value.d.limbs { h = mix(h, x) }
	}
	head := s.pool[h]
	for e := head; e != nil; e = e.next {
		if kind != e.kind || name != e.name || len(args) != len(e.args) { continue }
		if kind == .Number &&
		   (n.compare(e.value.n, value.n) != 0 || n.compare(e.value.d, value.d) != 0) { continue }
		same := true
		for a, i in args {
			if a != e.args[i] {
				same = false
				break
			}
		}
		if same { return e }
	}
	e := new(Expr)
	e^ = {kind, name, slice.clone(args), value, h, head, depth, cost}
	s.pool[h] = e
	return e
}

// number interns a reduced rational.
//
// Mathematical definition:
//   Each reduced rational has one canonical node per engine.
//
// Input parameters:
//   - q: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
number :: proc(q: n.Q) -> E { return intern(.Number, "", nil, q) }

// int_e constructs an exact integer expression.
//
// Mathematical definition:
//   The constant x/1.
//
// Input parameters:
//   - x: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
int_e :: proc(x: int) -> E { return number(n.q(x)) }

// rat constructs an exact fraction with nonzero denominator.
//
// Mathematical definition:
//   The reduced constant a/b, requiring b != 0.
//
// Input parameters:
//   - a: Integer parameter.
//   - b: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
rat :: proc(a, b: int) -> E { return number(n.frac(a, b)) }

// sym creates a symbol, including named constants.
//
// Mathematical definition:
//   Symbols compare by exact name.
//
// Input parameters:
//   - name: Identifier text.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
sym :: proc(name: string) -> E { return intern(.Symbol, name) }

// list constructs a vector or a nested list.
//
// Mathematical definition:
//   A finite ordered sequence of expressions.
//
// Input parameters:
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
list :: proc(args: []E) -> E { return intern(.List, "", args) }

// call constructs an unevaluated function application.
//
// Mathematical definition:
//   A formal application name(args).
//
// Input parameters:
//   - name: Operation or function name.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
call :: proc(name: string, args: ..E) -> E { return intern(.Call, name, args) }

// is_int tests equality with a small machine integer.
//
// Mathematical definition:
//   The value is integral and equals i.
//
// Input parameters:
//   - a: Symbolic expression.
//   - i: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
is_int :: proc(a: E, i: int) -> bool {
	return a.kind == .Number && n.one(a.value.d) && n.small(a.value.n, i + 1, abs(i)) == i
}

// small extracts a machine integer with an explicit size limit.
//
// Mathematical definition:
//   Extract an exact integer of magnitude at most bound, otherwise use fallback.
//
// Input parameters:
//   - a: Symbolic expression.
//   - fallback: Value for an unrepresentable result.
//   - bound: Inclusive magnitude limit.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
small :: proc(a: E, fallback: int, bound := 100000) -> int {
	if a.kind != .Number || !n.one(a.value.d) { return fallback }
	return n.small(a.value.n, fallback, bound)
}

// is_call matches a function name and optionally its arity.
//
// Mathematical definition:
//   Match the function name and optionally its argument count.
//
// Input parameters:
//   - a: Symbolic expression.
//   - name: Operation or function name.
//   - count: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
is_call :: proc(a: E, name: string, count := -1) -> bool {
	return a.kind == .Call && a.name == name && (count < 0 || len(a.args) == count)}

// free tests whether target is absent from the whole expression.
//
// Mathematical definition:
//   No subtree is structurally identical to target.
//
// Input parameters:
//   - a: Symbolic expression.
//   - target: Subtree sought.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
free :: proc(a, target: E) -> bool {
	if a == target { return false }
	for child in a.args {
		if !free(child, target) {
			return false
		}
	}
	return true
}

// degree_key ranks polynomial terms ahead of constants in sums.
//
// Mathematical definition:
//   Degrees add across products and multiply by integer exponents for ordering.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
degree_key :: proc(e: E) -> int {
	#partial switch e.kind {
	case .Number:
		return 0
	case .Product:
		d := 0
		for a in e.args { d = clamp(d + degree_key(a), -100000, 100000) }
		return d
	case .Power:
		return clamp(degree_key(e.args[0]) * small(e.args[1], 1), -100000, 100000)
	case:
		return 1
	}
}

// less defines a total structural order independent of allocation and hash order.
//
// Mathematical definition:
//   Compare kind, value or name, then argument sequences lexicographically.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
less :: proc(a, b: E) -> bool {
	if a == b { return false }
	if a.kind != b.kind { return a.kind < b.kind }
	if a.kind == .Number { return n.cmp(a.value, b.value) < 0 }
	if a.name != b.name { return a.name < b.name }
	for i in 0 ..< min(len(a.args), len(b.args)) {
		if a.args[i] != b.args[i] { return less(a.args[i], b.args[i]) }
	}
	return len(a.args) < len(b.args)
}

// term_less orders terms by decreasing degree and then by structure.
//
// Mathematical definition:
//   Sort by decreasing degree and use structural order to break ties.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
term_less :: proc(a, b: E) -> bool {
	da, db := degree_key(a), degree_key(b)
	if da != db { return da > db }
	if (a.kind == .Number) != (b.kind == .Number) { return b.kind == .Number }
	return less(a, b)
}

// pack collapses singleton and empty associative nodes.
//
// Mathematical definition:
//   The empty sum is 0 and the empty product is 1.
//
// Input parameters:
//   - kind: Expression variant to construct or inspect.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
pack :: proc(kind: Kind, a: []E) -> E {
	if len(a) == 0 { return int_e(1 if kind == .Product else 0) }
	if len(a) == 1 { return a[0] }
	return intern(kind, "", a)
}

// split_coeff separates a rational scalar from a canonical term.
//
// Mathematical definition:
//   a = c*k with a missing k interpreted as 1.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The rational scalar and the residual term, or nil for a constant.
split_coeff :: proc(a: E) -> (n.Q, E) {
	if a.kind == .Number { return a.value, nil }
	if a.kind == .Product && a.args[0].kind == .Number { return a.args[0].value, pack(.Product, a.args[1:]) }
	return n.q(1), a
}

// flatten visits one level of already normalized associative operands.
//
// Mathematical definition:
//   Associativity permits replacing a nested sum or product by its operands.
//
// Input parameters:
//   - kind: Expression variant to construct or inspect.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
flatten :: proc(kind: Kind, args: []E) -> []E {
	flat := make([dynamic]E, 0, len(args))
	for a in args {
		if a.kind == kind { append(&flat, ..a.args) } else { append(&flat, a) }
	}
	return flat[:]
}

// sum groups equal monomials and adds their rational coefficients.
//
// Mathematical definition:
//   Sum the coefficients attached to each identical residual term.
//
// Input parameters:
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
sum :: proc(args: []E) -> E {
	if engine().err != "" { return engine().bad }
	coeff: map[E]n.Q
	infinite := 0
	finite_numbers := true
	for a in flatten(.Sum, args) {
		if a == engine().bad { return a }
		if sign := inf_sign(a); sign != 0 {
			if sign == -infinite { return engine().bad }
			infinite = sign
		} else if a.kind != .Number { finite_numbers = false }
		c, k := split_coeff(a)
		if old, ok := coeff[k]; ok {
			c = n.plus(c, old)
		}
		coeff[k] = c
	}
	if infinite != 0 && finite_numbers { return signed_inf(infinite) }
	out := make([dynamic]E, 0, len(coeff))
	for k, c in coeff {
		if n.zero(c.n) { continue }
		if k == nil { append(&out, number(c)) } else { append(&out, mul(number(c), k)) }
	}
	slice.sort_by(out[:], term_less)
	return pack(.Sum, out[:])
}

// add returns the canonical sum of its operands.
//
// Mathematical definition:
//   a + b.
//
// Input parameters:
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
add :: proc(a: ..E) -> E { return sum(a) }

// minus negates a scalar expression, distributing across sums.
//
// Mathematical definition:
//   a+(-a) = 0 for finite expressions.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
minus :: proc(a: E) -> E {
	if a.kind == .Sum {
		args := make([]E, len(a.args))
		for v, i in a.args { args[i] = minus(v) }
		return sum(args)
	}
	return mul(int_e(-1), a)
}

// sub computes the canonical difference.
//
// Mathematical definition:
//   a - b.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
sub :: proc(a, b: E) -> E { return add(a, minus(b)) }

// product groups powers of the same base in the formal fraction field.
//
// Mathematical definition:
//   Product of x^p and x^q becomes x^(p+q) on their common domain.
//
// Input parameters:
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
product :: proc(args: []E) -> E {
	if engine().err != "" { return engine().bad }
	c := n.q(1)
	exps: map[E]n.Q
	for a in flatten(.Product, args) {
		if a == engine().bad { return a }
		if a.kind == .Number {
			c = n.times(c, a.value)
			continue
		}
		base, ex := a, n.q(1)
		if a.kind == .Power && a.args[1].kind == .Number { base, ex = a.args[0], a.args[1].value }
		if old, ok := exps[base]; ok {
			ex = n.plus(ex, old)
		}
		exps[base] = ex
	}
	if _, has_inf := exps[sym("infinity")]; has_inf {
		if n.zero(c.n) { return engine().bad }
		if c.n.negative { c = n.q(-1) } else { c = n.q(1) }
	}
	if n.zero(c.n) { return int_e(0) }
	out := make([dynamic]E, 0, len(exps) + 1)
	for b, p in exps {
		if n.zero(p.n) { continue }
		x := pow(b, number(p))
		if x == engine().bad { return x }
		if x.kind == .Number { c = n.times(c, x.value) } else { append(&out, x) }
	}
	if n.zero(c.n) { return int_e(0) }
	if !n.one(c.n) || !n.one(c.d) { append(&out, number(c)) }
	for a in out {
		if a.kind == .Product { return product(out[:]) }
	}
	slice.sort_by(out[:], less)
	return pack(.Product, out[:])
}

// mul returns a normalized product.
//
// Mathematical definition:
//   a*b, using (u+v)*(x+y)-u*x-v*y = u*y+v*x in the split case.
//
// Input parameters:
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
mul :: proc(a: ..E) -> E { return product(a) }

// div_e forms a quotient, propagating division by zero as undefined.
//
// Mathematical definition:
//   a/b = a*b^(-1) wherever b is nonzero.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
div_e :: proc(a, b: E) -> E { return mul(a, powi(b, -1)) }

// powi raises a base to an integral exponent.
//
// Mathematical definition:
//   a^b for an integer exponent b.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
powi :: proc(a: E, b: int) -> E { return pow(a, int_e(b)) }

// sqrt_e takes the principal square root.
//
// Mathematical definition:
//   sqrt(a) = a^(1/2) on the principal branch.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
sqrt_e :: proc(a: E) -> E { return pow(a, rat(1, 2)) }

// pow folds exact powers while respecting principal roots.
//
// Mathematical definition:
//   The principal power a^b, with undefined returned for 0^0.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
pow :: proc(a, b: E) -> E {
	bad := engine().bad
	if a == bad || b == bad { return bad }
	if sign := inf_sign(a); sign != 0 && b.kind == .Number {
		if is_int(b, 0) { return bad }
		if negative(b) { return int_e(0) }
		if sign == 1 { return a }
		if integer_arg(b) {
			if b.value.n.limbs[0] & 1 == 0 { return sym("infinity") }
			return a
		}
	}
	if inf_sign(b) != 0 && is_int(a, 1) { return bad }
	if is_int(b, 1) || is_int(a, 1) { return a }
	if is_int(b, 0) { return bad if is_int(a, 0) else int_e(1) }
	if is_int(a, 0) && b.kind == .Number { return bad if b.value.n.negative else a }
	if b.kind == .Number {
		p := b.value
		if n.one(p.d) {
			if is_call(a, "rootof", 2) {
				if v := algebraic_power(a, small(b, 0, work_limit(.degree))); v != nil { return v }
			}
			if a == sym("i") {
				_, r := n.divmod(p.n, n.integer(4))
				switch n.small(r, 0, 3) %% 4 {
				case 0:
					return int_e(1)
				case 1:
					return a
				case 2:
					return int_e(-1)
				case 3:
					return minus(a)
				}
			}
			if a.kind == .Number {
				k := small(b, 100001)
				if k > 100000 ||
				   abs(k) * max(n.bit_length(a.value.n), n.bit_length(a.value.d)) >
					   500000 { return fail("exact power too large") }
				return number(n.raise(a.value, k))
			}
			if a.kind == .Power { return pow(a.args[0], mul(a.args[1], b)) }
			if a.kind == .Product {
				v := make([]E, len(a.args))
				for f, i in a.args { v[i] = pow(f, b) }
				return product(v)
			}
		} else if n.compare(p.d, n.integer(2)) == 0 && n.one(p.n) {
			if v := denest(a); v != nil {
				return v
			}
			if a.kind == .Power &&
			   positive(a.args[0]) &&
			   real_expr(a.args[1]) { return pow(a.args[0], mul(a.args[1], b)) }
			if negative(a) && positive(minus(a)) { return mul(sym("i"), sqrt_e(minus(a))) }
			if a.kind == .Power && is_int(a.args[1], 2) && real_expr(a.args[0]) { return unary("abs", a.args[0]) }
			if a.kind == .Number {
				u, v := n.root(a.value.n, 2), n.root(a.value.d, 2)
				if n.compare(n.mul(u, u), a.value.n) == 0 &&
				   n.compare(n.mul(v, v), a.value.d) == 0 { return number(n.ratio(u, v)) }
				if !n.one(
					a.value.d,
				) { return div_e(sqrt_e(number(n.whole(n.mul(a.value.n, a.value.d)))), number(n.whole(a.value.d))) }
				k := small(a, 0, 1000000000)
				if k > 1 {
					f := 1
					for j := 2; j * j <= k; j += 1 {
						for k % (j * j) == 0 {
							f *= j
							k /= j * j
						}
					}
					if f != 1 { return mul(int_e(f), sqrt_e(int_e(k))) }
				}
			}
		} else if a.kind == .Number && !a.value.n.negative {
			if n.small(p.d, 0, 2) == 2 {
				return mul(pow(a, number(n.whole(n.floor(p)))), sqrt_e(a))
			}
			k := n.small(p.d, 0, 128)
			if k >= 2 {
				u, v := n.root(a.value.n, k), n.root(a.value.d, k)
				if n.compare(n.power(u, k), a.value.n) == 0 &&
				   n.compare(n.power(v, k), a.value.d) ==
					   0 { return pow(number(n.ratio(u, v)), number(n.whole(p.n))) }
			}
		}
	}
	return intern(.Power, "", {a, b})
}

// rebuild normalizes a node after a transformation of its children.
//
// Mathematical definition:
//   Apply the original operation to the transformed argument sequence.
//
// Input parameters:
//   - a: Symbolic expression.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
rebuild :: proc(a: E, args: []E) -> E {
	switch a.kind {
	case .Product:
		return product(args)
	case .Sum:
		return sum(args)
	case .Power:
		return pow(args[0], args[1])
	case .Call:
		if a.name == "piecewise" { return rule_command(a.name, args) }
		if len(args) == 1 { return unary(a.name, args[0]) }
	case .Symbol, .Number, .Decimal:
		return a
	case .Relation, .List:
	}
	return intern(a.kind, a.name, args)
}

// substitute_many replaces matching nodes simultaneously without revisiting replacements.
//
// Mathematical definition:
//   Simultaneous substitution keys[i] -> values[i] with no recursive replacement.
//
// Input parameters:
//   - a: Symbolic expression.
//   - keys: Patterns for simultaneous substitution.
//   - values: Values paired with the substitution targets.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
substitute_many :: proc(a: E, keys, values: []E) -> E {
	for k, i in keys {
		if a == k {
			return values[i]
		}
	}
	if len(a.args) == 0 { return a }
	v := make([]E, len(a.args))
	for e, i in a.args { v[i] = substitute_many(e, keys, values) }
	return rebuild(a, v)
}

// subst performs exact structural substitution.
//
// Mathematical definition:
//   Replace every occurrence of x in a by v.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - v: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
subst :: proc(a, x, v: E) -> E { return substitute_many(a, {x}, {v}) }
