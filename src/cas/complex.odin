package cas

import n "../num"

// gaussian recognizes rational real and imaginary parts in a canonical expression.
//
// Mathematical definition:
//   a = re + im*i with re and im rational.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The rational pair and whether recognition succeeded.
gaussian :: proc(a: E) -> (n.ExactComplex, bool) {
	if a.kind == .Number { return {a.value, n.q(0)}, true }
	if a == sym("i") { return {n.q(0), n.q(1)}, true }
	if a.kind == .Sum || a.kind == .Product {
		v := n.ExactComplex{n.q(int(a.kind == .Product)), n.q(0)}
		for t in a.args {
			u, ok := gaussian(t)
			if !ok { return {}, false }
			v = n.complex_add(v, u) if a.kind == .Sum else n.complex_mul(v, u)
		}
		return v, true
	}
	return {}, false
}

// from_gaussian returns a canonical linear combination of 1 and i.
//
// Mathematical definition:
//   z.re + z.im*i.
//
// Input parameters:
//   - z: Pair of rational components.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
from_gaussian :: proc(z: n.ExactComplex) -> E {return add(number(z.re), mul(number(z.im), sym("i")))}

// conjugate recursively distributes complex conjugation over sums, products and integer powers.
//
// Mathematical definition:
//   Conjugation fixes real scalars and maps i to -i.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
conjugate :: proc(a: E) -> E {
	if real_expr(a) { return a }
	if a == sym("i") { return minus(a) }
	if a.kind == .Power && integer_arg(a.args[1]) { return pow(conjugate(a.args[0]), a.args[1]) }
	if a.kind == .Product || a.kind == .Sum {
		v := make([]E, len(a.args))
		for t, i in a.args { v[i] = conjugate(t) }
		return rebuild(a, v)
	}
	if is_call(a, "conj", 1) { return a.args[0] }
	return call("conj", a)
}

// complex_command handles exact Gaussian arithmetic and conjugate transposes.
//
// Mathematical definition:
//   Gaussian arithmetic uses i^2 = -1.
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
complex_command :: proc(name: string, args: []E) -> E {
	if len(args) == 1 {
		a := args[0]
		switch name {
		case "conj", "conjugate":
			return conjugate(a)
		case "adjoint":
			m, ok := read_matrix(a)
			if !ok { return fail("expected a matrix") }
			for row in m {
				for &v in row {
					v = conjugate(v)
				}
			}
			return as_list(transpose(m))
		case "re", "im", "abs":
			z, ok := gaussian(a)
			if ok {
				if name == "re" { return number(z.re) }
				if name == "im" { return number(z.im) }
				return sqrt_e(number(n.plus(n.times(z.re, z.re), n.times(z.im, z.im))))
			}
			if name == "re" { return mul(rat(1, 2), add(a, conjugate(a))) }
			if name == "im" { return div_e(sub(a, conjugate(a)), mul(int_e(2), sym("i"))) }
		}
	}
	if len(args) != 2 || (name != "*" && name != "/" && name != "^") { return nil }
	if args[0].kind == .Number && args[1].kind == .Number { return nil }
	if free(args[0], sym("i")) && free(args[1], sym("i")) { return nil }
	u, ok := gaussian(args[0])
	if !ok { return nil }
	if name == "^" {
		k := small(args[1], 10001, 10000)
		if k > 10000 { return nil }
		if k < 0 {
			u = n.complex_inv(u)
			k = -k
		}
		z := n.ExactComplex{n.q(1), n.q(0)}
		for ; k > 0; k /= 2 {
			if k % 2 != 0 { z = n.complex_mul(z, u) }
			if k > 1 { u = n.complex_mul(u, u) }
		}
		return from_gaussian(z)
	}
	v, valid := gaussian(args[1])
	if !valid { return nil }
	if name == "/" {
		if n.zero(v.re.n) && n.zero(v.im.n) { return engine().bad }
		v = n.complex_inv(v)
	}
	return from_gaussian(n.complex_mul(u, v))
}
