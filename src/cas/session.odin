package cas

import n "../num"
import "core:fmt"
import "core:mem"
import "core:slice"
import "core:strconv"
import "core:strings"

Session :: struct {
	limits:        Work_Limits,
	storage:       mem.Dynamic_Arena,
	snapshot:      Engine,
	precision:     int,
	pretty_output: bool,
	last_nodes:    int,
}
Result :: struct {
	text: string,
	ok:   bool,
}

// reset releases persistent definitions. A zero-initialized session is ready to use.
//
// Mathematical definition:
//   The empty session has no bindings, facts or saved result.
//
// Input parameters:
//   - session: Persistent calculator state.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   None.
reset :: proc(session: ^Session) {
	if session.storage.block_size != 0 { mem.dynamic_arena_destroy(&session.storage) }
	session^ = {}
}

// clone_expr copies a reachable DAG to a new arena, preserving sharing and names.
//
// Mathematical definition:
//   Every original node maps to a structurally equal node in the destination arena.
//
// Input parameters:
//   - a: Symbolic expression.
//   - seen: Old-to-new node correspondence.
//
// Output parameters:
//   seen records each copied node.
//
// Return values:
//   The resulting expression in the active arena.
clone_expr :: proc(a: E, seen: ^map[E]E) -> E {
	if v, ok := seen[a]; ok {
		return v
	}
	v := make([]E, len(a.args))
	for f, i in a.args { v[i] = clone_expr(f, seen) }
	q := a.value
	if a.kind == .Number {
		q.n.limbs = slice.clone(q.n.limbs)
		q.d.limbs = slice.clone(q.d.limbs)
	}
	r := intern(a.kind, strings.clone(a.name), v, q)
	seen[a] = r
	return r
}

// restore copies only live definitions, excluding temporary nodes and computation caches.
//
// Mathematical definition:
//   Only the transitive closure of live bindings, functions and facts survives.
//
// Input parameters:
//   - source: Engine whose live values are copied.
//
// Output parameters:
//   The active engine receives the saved bindings and facts.
//
// Return values:
//   None.
restore :: proc(source: ^Engine) {
	dst := engine()
	dst.loading = true
	defer { dst.loading = false; dst.steps = 0 }
	dst.bad = sym("undefined")
	seen := new(map[E]E)
	for k, a in source.bindings { dst.bindings[strings.clone(k)] = clone_expr(a, seen) }
	for k, f in source.functions {
		params := make([]E, len(f.params))
		for p, i in f.params { params[i] = clone_expr(p, seen) }
		dst.functions[strings.clone(k)] = {params, clone_expr(f.body, seen)}
	}
	for k, f in source.facts { dst.facts[strings.clone(k)] = strings.clone(f) }
	for k, b in source.bounds { dst.bounds[strings.clone(k)] = {clone_expr(b[0], seen), clone_expr(b[1], seen)} }
}

// commit persists a successful request using the session's original backing allocator.
//
// Mathematical definition:
//   The new snapshot contains the successful evaluation's live definitions.
//
// Input parameters:
//   - session: Persistent calculator state.
//   - source: Engine whose live values are copied.
//   - allocator: Backing allocator for retained storage.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   None.
commit :: proc(session: ^Session, source: ^Engine, allocator: mem.Allocator) {
	if session.storage.block_size ==
	   0 { mem.dynamic_arena_init(&session.storage, allocator, allocator) } else { mem.dynamic_arena_reset(&session.storage) }
	session.snapshot = {}
	context.allocator = mem.dynamic_arena_allocator(&session.storage)
	context.user_ptr = &session.snapshot
	restore(source)
}

// reserved protects built-in constants from reassignment.
//
// Mathematical definition:
//   Protected constants and result names cannot be assignment targets.
//
// Input parameters:
//   - name: Identifier text.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
reserved :: proc(name: string) -> bool {
	switch name {
	case "pi", "i", "e", "infinity", "undefined", "ans", "_", "true", "false":
		return true
	}
	return false
}

// displayed_value makes explicitly rounded decimals usable as exact decimal inputs in later arithmetic.
//
// Mathematical definition:
//   A printed decimal with k places is an exact rational with denominator dividing 10^k.
//
// Input parameters:
//   - value: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
displayed_value :: proc(value: E) -> E {
	if value.kind == .List && len(value.args) > 0 && value.args[0].kind == .Decimal {
		values := make([]E, len(value.args))
		for v, i in value.args { values[i] = displayed_value(v) }
		return list(values)
	}
	if value.kind != .Decimal { return value }
	if len(value.args) == 1 { return value.args[0] }
	if strings.has_prefix(value.name, "[") { return evaluate(parse(value.name)) }
	if q, ok := n.parse(value.name); ok {
		return number(q)
	}
	return value
}

// assignment stores an evaluated value or a delayed function definition.
//
// Mathematical definition:
//   A value binding stores the right side once. A function stores its unexpanded body.
//
// Input parameters:
//   - lhs: Symbolic expression.
//   - rhs: Symbolic expression.
//
// Output parameters:
//   The current value or function table is updated on success.
//
// Return values:
//   The resulting expression in the active arena.
assignment :: proc(lhs, rhs: E) -> E {
	s := engine()
	if reserved(lhs.name) { return fail("cannot assign a built-in constant") }
	if lhs.kind == .Symbol {
		v := evaluate(rhs)
		s.bindings[lhs.name] = displayed_value(v)
		return v
	}
	if lhs.kind == .Call && len(lhs.name) > 0 && letter(lhs.name[0]) {
		for a, i in lhs.args {
			if a.kind != .Symbol || reserved(a.name) { return fail("function parameters must be variable names") }
			for b in lhs.args[:i] {
				if a == b {
					return fail("duplicate function parameter")
				}
			}
		}
		s.functions[lhs.name] = {lhs.args, rhs}
		return lhs
	}
	return fail("expected a name or function signature before :=")
}

// apply_user evaluates a function with temporary local bindings and a recursion guard.
//
// Mathematical definition:
//   Each formal parameter is temporarily bound to its corresponding argument.
//
// Input parameters:
//   - f: Function parameters and delayed body.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   Temporary parameter bindings are restored on return.
//
// Return values:
//   The resulting expression in the active arena.
apply_user :: proc(f: Definition, args: []E) -> E {
	s := engine()
	if len(f.params) != len(args) { return fail("wrong number of function arguments") }
	if s.calls >= 40 { return fail("function recursion limit exceeded") }
	s.calls += 1
	defer s.calls -= 1
	old := make([]E, len(args))
	for p, i in f.params {
		old[i] = s.bindings[p.name]
		s.bindings[p.name] = args[i]
	}
	v := evaluate(f.body)
	for p, i in f.params {
		if old[i] == nil { delete_key(&s.bindings, p.name) } else { s.bindings[p.name] = old[i] }
	}
	return v
}

// evaluate resolves a parsed tree against the bindings of the current request.
//
// Mathematical definition:
//   Leaves are resolved before application except in held definitions and conditional branches.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
evaluate :: proc(a: E) -> E {
	s := engine()
	if s.err != "" { return s.bad }
	if a.kind == .Symbol {
		if a.name == "_" { return evaluate(sym("ans")) }
		if v, ok := s.bindings[a.name]; ok {
			return v
		}
		return a
	}
	if a.kind == .Number { return a }
	if is_call(a, ":=", 2) { return fail("assignments must be top level") }
	if is_call(a, "piecewise", 3) {
		c := truth(evaluate(a.args[0]))
		if c != 0 { return evaluate(a.args[1] if c > 0 else a.args[2]) }
	}
	args := make([]E, len(a.args))
	for t, i in a.args {
		args[i] = displayed_value(evaluate(t))
		if s.err != "" { return s.bad }
	}
	if a.kind != .Call { return rebuild(a, args) }
	if f, ok := s.functions[a.name]; ok {
		return apply_user(f, args)
	}
	return dispatch(a.name, args)
}

// dispatch implements the public function vocabulary and preserves unknown functions.
//
// Mathematical definition:
//   A known command evaluates its operands. Unknown names denote formal applications.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
dispatch :: proc(name: string, a: []E) -> E {
	if v := algebraic_command(name, a); v != nil { return v }
	if v := rule_command(name, a); v != nil {
		return v
	}
	if v := complex_command(name, a); v != nil {
		return v
	}
	if v := modular(name, a); v != nil {
		return v
	}
	if v := prime_command(name, a); v != nil {
		return v
	}
	if v := differential(name, a); v != nil {
		return v
	}
	if name == "quad" || name == "nintegrate" { return quadrature(a) }
	if name == "get" {
		if len(a) < 2 { return fail("expected a list and one or more one-based indices") }
		v := a[0]
		for i in a[1:] {
			j := small(i, -1)
			if v.kind != .List || j < 1 || j > len(v.args) { return fail("list index out of bounds") }
			v = v.args[j - 1]
		}
		return v
	}
	if v := integer_form(name, a); v != nil {
		return v
	}
	if v := matrix_command(name, a); v != nil {
		return v
	}
	if len(a) == 2 && (is_matrix(a[0]) || is_matrix(a[1])) {
		if name == "+" || name == "-" || name == "*" { return matrix_binary(name, a[0], a[1]) }
		if name == "^" { return matrix_command("matpow", a) }
	}
	k := len(a)
	if k == 2 {
		x, y := a[0], a[1]
		switch name {
		case "+":
			return add(x, y)
		case "-":
			return sub(x, y)
		case "*":
			return mul(x, y)
		case "/":
			return div_e(x, y)
		case "^":
			return pow(x, y)
		}
	}
	if name == "subs" || name == "substitute" {
		if k == 3 {
			if a[1].kind == .List && a[2].kind == .List {
				if len(a[1].args) != len(a[2].args) { return fail("substitution list lengths differ") }
				return substitute_many(a[0], a[1].args, a[2].args)
			}
			return subst(a[0], a[1], a[2])
		}
		if k == 2 && a[1].kind == .Relation && a[1].name == "=" { return subst(a[0], a[1].args[0], a[1].args[1]) }
		return fail("expected subs(expression, variable, value)")
	}
	if v := discrete(name, a); v != nil {
		return v
	}
	if v := poly_command(name, a); v != nil {
		return v
	}
	if v := calculus(name, a); v != nil {
		return v
	}
	if v := solver(name, a); v != nil {
		return v
	}
	if v := ideal_command(name, a); v != nil {
		return v
	}
	if v := integrate_command(name, a); v != nil {
		return v
	}
	if v := numeric_command(name, a); v != nil {
		return v
	}
	if k == 1 {
		x := a[0]
		switch name {
		case "negate":
			return minus(x)
		case "expand":
			return expand(x)
		case "simplify", "radical_simplify", "radsimp":
			return simplify(x)
		case "trig_simplify", "trigsimp", "exp_log_simplify":
			return identities(x)
		case "expand_log":
			return expand_log(x)
		case "together", "combine_fractions":
			u, v := together_parts(x)
			return div_e(expand(u), expand(v))
		case "numerator", "denominator":
			u, v := together_parts(x)
			return u if name == "numerator" else v
		}
		return unary(name, x)
	}
	return call(name, ..a)
}

HELP :: `Odin CAS    Exact algebra and interval evaluation

Enter an expression, a := 3 or f(x) := x^2 + 1. Use ans or _ to recall a result.
  expand((x + 1)^6)               factor(x^4 - 1)
  solve(x^2 - 5x + 6 = 0, x)      nroots(x^5 - x - 1, x, 12)
  diff(exp(x)*sin(x), x)          integrate(1/(1+x^2), x)
  limit(sin(x)/x, x, 0)           series(exp(x), x, 0, 6)
  gruntz(x^(1/x), x, infinity)    risch(exp(x^2), x)
  risch(exp(a*x), x)             algroot(y^3+y-x, y, 1)
  alg_reduce(1/(sqrt(2)+1), x)    N(rootof([-2,0,1],2), 50)
  jordan([[2,0],[1,2]])           factor_mod(x^4-1, x, 5)
  det([[1, 2], [3, 4]])           groebner([x*y-1, y^2-x], [x, y])
  N(pi, 80)                       ball(sqrt(2), 25)
  quad(exp(-x^2), x, 0, 1, 12)    sum(k^2, k, 1, n)

Algebra     simplify  cancel  apart  together  subs  assume  replace  coeff  irreducible
Extensions  algroot  rootof  alg_reduce  algdiff
Matrices    inv  rank  rref  lu  qr  snf  hnf  eigenvalues  linsolve  charpoly
Spectral    jordan  jordan_decomposition  jordan_basis  diagonalize  minpoly
Calculus    grad  hessian  curl  jacobian  ode  ode2  laplace  ilaplace
Integers    gcd  lcm  egcd  modinv  powmod  crt  fib  binomial  partitions
Session     :precision N  :pretty  :clear  :mem  :time  :history  :quit
Budgets     :limits  :limit name value  :limits reset
See README.md for the command reference, conventions and limits.`

// command updates local display options or reports session statistics.
//
// Mathematical definition:
//   Session commands affect settings and stored definitions outside the expression grammar.
//
// Input parameters:
//   - s: Current calculator session.
//   - line: One input line.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   The response text and a success flag.
command :: proc(s: ^Session, line: string) -> Result {
	if line == ":limits" ||
	   line == ":limit" ||
	   strings.has_prefix(line, ":limit ") ||
	   strings.has_prefix(line, ":limits ") {
		return limits_command(s, line)
	}
	switch line {
	case ":help":
		return {HELP, true}
	case ":clear":
		reset(s)
		return {"cleared", true}
	case ":mem":
		return {fmt.aprintf("%d nodes in last evaluation, %d retained", s.last_nodes, len(s.snapshot.pool)), true}
	case ":pretty":
		s.pretty_output = !s.pretty_output
		return {"pretty on" if s.pretty_output else "pretty off", true}
	}
	if strings.has_prefix(line, ":precision ") {
		k, ok := strconv.parse_int(strings.trim_space(line[11:]), 10)
		if ok && k >= 1 && k <= work_limit(.digits) {
			s.precision = k
			return {fmt.aprintf("precision %d", k), true}}
		return {fmt.aprintf("expected a precision from 1 to %d", work_limit(.digits)), false}
	}
	return {"unknown command, try :help", false}
}

// run handles a request inside the temporary arena, committing only successful results.
//
// Mathematical definition:
//   Only a successful line may replace the saved bindings.
//
// Input parameters:
//   - session: Persistent calculator state.
//   - source: Input text.
//   - allocator: Backing allocator for retained storage.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   A result with temporary text and success flag.
run :: proc(session: ^Session, source: string, allocator: mem.Allocator) -> Result {
	s: Engine
	s.backing = allocator
	context.user_ptr = &s
	s.limits = session.limits
	for value, id in s.limits {
		if value != 0 && !valid_limit(id, value) { return {fmt.aprintf("invalid %v limit", id), false} }
	}
	restore(&session.snapshot)
	s.precision = session.precision if session.precision != 0 else min(30, work_limit(.digits))
	line := strings.trim_space(source)
	if line == "" || line[0] == '#' { return {"", true} }
	if line[0] == ':' { return command(session, line) }
	tree := parse(line)
	value: E
	if s.err == "" {
		if is_call(
			tree,
			":=",
			2,
		) { value = assignment(tree.args[0], tree.args[1]) } else { value = evaluate(tree) }
	}
	if s.exhausted != "" { return {s.exhausted, false} }
	if s.err != "" { return {s.err, false} }
	output := pretty(value) if session.pretty_output else render(value)
	if s.err != "" { return {s.err, false} }
	session.last_nodes = len(s.pool)
	if !(is_call(tree, ":=", 2) && tree.args[0].kind == .Call) { s.bindings["ans"] = displayed_value(value) }
	if s.err != "" { return {s.err, false} }
	commit(session, &s, allocator)
	return {output, true}
}

// execute evaluates one line. The caller owns result.text and must reset the session when done.
//
// Mathematical definition:
//   The calculation uses current session definitions and records successful changes.
//
// Input parameters:
//   - session: Persistent calculator state.
//   - source: Input text.
//   - allocator: Backing allocator for retained storage.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   A success flag and text owned by the supplied allocator, released with delete.
execute :: proc(session: ^Session, source: string, allocator := context.allocator) -> Result {
	arena: mem.Dynamic_Arena
	mem.dynamic_arena_init(&arena, allocator, allocator)
	defer mem.dynamic_arena_destroy(&arena)
	context.allocator = mem.dynamic_arena_allocator(&arena)
	r := run(session, source, allocator)
	return {strings.clone(r.text, allocator), r.ok}
}

// calculate evaluates one isolated expression with caller-owned output text.
//
// Mathematical definition:
//   Evaluate source in an empty session.
//
// Input parameters:
//   - source: Input text.
//   - allocator: Backing allocator for retained storage.
//
// Output parameters:
//   None.
//
// Return values:
//   A success flag and text owned by the supplied allocator, released with delete.
calculate :: proc(source: string, allocator := context.allocator) -> Result {
	session: Session
	defer reset(&session)
	return execute(&session, source, allocator)
}
