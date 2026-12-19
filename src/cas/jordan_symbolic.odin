package cas

import n "../num"
import "core:slice"

// Cyclic_Component represents a direct summand of the polynomial module of A.
Cyclic_Component :: struct {
	p:         TPoly,
	generator: []E,
}

// matrix_polynomial_vector evaluates p(A)*v by Horner steps over the symbolic coefficient field.
//
// Mathematical definition:
//   Evaluate p(A)*v by descending powers of A.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Rectangular working matrix.
//   - p: Polynomial over the lower field.
//   - v: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
matrix_polynomial_vector :: proc(r: ^Tower, a: Matrix, p: TPoly, v: []E) -> []E {
	out := tp_zero(len(v))
	for k := len(p) - 1; k >= 0; k -= 1 {
		next := tp_zero(len(v))
		for row, j in a {
			s := mul(p[k], v[j])
			for c, l in row {
				if is_int(c, 0) || is_int(out[l], 0) { continue }
				s = add(s, mul(c, out[l]))
			}
			next[j] = constant_normal(r, s)
		}
		out = next
	}
	return out
}

// cyclic_components diagonalizes t*I-A over the polynomial ring, tracking the inverse row action.
//
// Mathematical definition:
//   An invertible left and right transformation of t*I-A gives a direct sum of cyclic modules.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The nonconstant monic annihilators and corresponding generators.
cyclic_components :: proc(r: ^Tower, a: Matrix) -> []Cyclic_Component {
	size := len(a)
	tab := make([][]TPoly, size)
	generators := identity(size)
	for row, i in a {
		tab[i] = make([]TPoly, size)
		for c, j in row {
			if i == j {
				p := tp_zero(2)
				p[0], p[1] = minus(c), int_e(1)
				tab[i][j] = p
			} else { tab[i][j] = tp_constant(minus(c)) }
		}
	}
	out: [dynamic]Cyclic_Component
	for k in 0 ..< size {
		for !tower_done(r) {
			// A pivot of minimum degree gives a strict decrease after
			// any nonzero remainder. Prefer numeric units on ties.
			pi, pj, score := k, k, max(int)
			for i in k ..< size {
				for j in k ..< size {
					p := tab[i][j]
					if len(p) == 0 { continue }
					cost := 2 * len(p) + int(p[len(p) - 1].kind != .Number)
					if cost < score { pi, pj, score = i, j, cost }
				}
			}
			if score == max(int) { r.unsupported = true; return nil }
			tab[k], tab[pi] = tab[pi], tab[k]
			generators[k], generators[pi] = generators[pi], generators[k]
			for row in tab { row[k], row[pj] = row[pj], row[k] }
			pivot := tab[k][k]
			again := false
			for i in k + 1 ..< size {
				if len(tab[i][k]) == 0 { continue }
				q, rem := tp_div(r, tab[i][k], pivot)
				tab[i][k] = rem
				for j in k + 1 ..< size { tab[i][j] = tp_add(r, tab[i][j], tp_mul(r, q, tab[k][j]), true) }
				delta := matrix_polynomial_vector(r, a, q, generators[i])
				for &c, j in generators[k] { c = constant_normal(r, add(c, delta[j])) }
				if len(rem) > 0 { again = true; break }
			}
			if again { continue }
			// The pivot column is now zero off the diagonal, so column
			// operations change only the pivot row.
			for j in k + 1 ..< size {
				if len(tab[k][j]) == 0 { continue }
				tab[k][j] = tp_mod(r, tab[k][j], pivot)
				if len(tab[k][j]) > 0 { again = true; break }
			}
			if again { continue }
			if len(pivot) > 1 {
				h := tp_scale(r, pivot, powi(pivot[len(pivot) - 1], -1))
				for c in matrix_polynomial_vector(r, a, h, generators[k]) {
					if !is_int(c, 0) { r.unsupported = true; return nil }
				}
				append(&out, Cyclic_Component{h, generators[k]})
			}
			break
		}
		if tower_done(r) { return nil }
	}
	return out[:]
}

// generic_squarefree proves separability by a degree-preserving rational specialization.
//
// Mathematical definition:
//   One square-free specialization preserving the degree proves the generic discriminant is nonzero.
//
// Input parameters:
//   - h: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
generic_squarefree :: proc(h: TPoly) -> bool {
	vars: [dynamic]E
	for e in h {
		if !collect_vars(e, &vars) {
			return false
		}
	}
	values := make([]E, len(vars))
	for trial in 0 ..< 3 {
		for &v, i in values { v = int_e((i + 2) * (i + 1 + trial) + trial) }
		p := zeros(len(h))
		valid := true
		for c, j in h {
			v := substitute_many(c, vars[:], values)
			if v.kind != .Number { valid = false; break }
			p[j] = v.value
		}
		if valid && !n.zero(p[len(p) - 1].n) && len(p_gcd(p, p_derivative(p))) == 1 { return true }
	}
	return false
}

// symbolic_root_power enforces the monic polynomial for formally indexed roots with parameters.
//
// Mathematical definition:
//   Substitute the residue of t^k modulo the defining relation for a power of its root.
//
// Input parameters:
//   - root: Symbolic expression.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
symbolic_root_power :: proc(root: E, k: int) -> E {
	h := root.args[0].args
	r := Tower {
		symbolic = true,
	}
	p := tp_constant(int_e(1))
	t := TPoly{int_e(0), int_e(1)}
	for j := k; j > 0; j /= 2 {
		if j % 2 == 1 { p = tp_mod(&r, tp_mul(&r, p, t), h) }
		if j > 1 { t = tp_mod(&r, tp_mul(&r, t, t), h) }
	}
	if tower_done(&r) { return nil }
	return tp_expr(p, root)
}

// cyclic_jordan constructs chains by successively dividing each cyclic annihilator by t-lambda.
//
// Mathematical definition:
//   The vector for chain position j is the quotient of the annihilator by (t-lambda)^j evaluated at A on a generator.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - name: Operation or function name.
//   - x: Symbolic argument or indeterminate.
//   - minimal: Select the minimal polynomial.
//   - need_basis: Request the similarity matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
cyclic_jordan :: proc(a: Matrix, name: string, x: E, minimal, need_basis: bool) -> E {
	r := Tower {
		symbolic = true,
	}
	parts := cyclic_components(&r, a)
	size := len(a)
	dimension := 0
	for part in parts { dimension += len(part.p) - 1 }
	if tower_done(&r) || dimension != size { return fail("symbolic cyclic decomposition was inconclusive") }
	if minimal {
		h := tp_constant(int_e(1))
		for part in parts { h = polynomial_lcm(&r, h, part.p) }
		if tower_done(&r) { return fail("could not normalize symbolic minimal polynomial") }
		return tp_expr(h, x)
	}
	p, j := new_matrix(size, size), new_matrix(size, size)
	col := 0
	for part in parts {
		layers: []TLayer
		if generic_squarefree(part.p) {
			layers = make([]TLayer, 1)
			layers[0] = {part.p, 1}
		} else { layers = tp_layers(&r, part.p) }
		for layer in layers {
			if name == "diagonalize" && layer.k > 1 { return fail("matrix is not diagonalizable") }
			roots: [dynamic]E
			h := layer.p
			rational := true
			f := zeros(len(h))
			for c, l in h {
				if c.kind != .Number { rational = false; break }
				f[l] = c.value
			}
			if rational {
				for factor in factors(f) { append(&roots, ..jordan_roots(factor.p)) }
			} else if len(h) == 2 { append(&roots, minus(h[0])) } else {
				for l in 1 ..< len(h) { append(&roots, call("rootof", list(h), int_e(l))) }
			}
			for lambda in roots {
				w := part.p
				for step in 0 ..< layer.k {
					if col >= size || tower_done(&r) { return fail("symbolic Jordan chain dimension mismatch") }
					j[col][col] = lambda
					if step > 0 { j[col - 1][col] = int_e(1) }
					if need_basis {
						// Synthetic division preserves the polynomial quotient
						// implied by the square-free layer and its multiplicity.
						u := tp_zero(len(w) - 1)
						v := int_e(0)
						for l := len(w) - 1; l >= 1; l -= 1 {
							v = constant_normal(&r, add(w[l], mul(lambda, v)))
							u[l - 1] = v
						}
						w = u
						for c, i in matrix_polynomial_vector(&r, a, u, part.generator) { p[i][col] = c }
					}
					col += 1
				}
			}
		}
	}
	if col != size || tower_done(&r) { return fail("could not determine the symbolic spectrum") }
	if name == "jordan_basis" { return as_list(p) }
	if need_basis { return list({as_list(p), as_list(j)}) }
	return as_list(j)
}

// diagonal_order keeps equal eigenvalues together in a deterministic order.
//
// Mathematical definition:
//   Diagonal entries use the canonical expression order.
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
diagonal_order :: proc(a, b: E) -> bool { return less(a, b) }

// diagonal_jordan constructs a permutation basis and minimal polynomial directly for diagonal inputs.
//
// Mathematical definition:
//   A diagonal matrix needs only a permutation of the standard basis.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - name: Operation or function name.
//   - x: Symbolic argument or indeterminate.
//   - minimal: Select the minimal polynomial.
//   - need_basis: Request the similarity matrix.
//
// Output parameters:
//   The working diagonal is sorted in place.
//
// Return values:
//   The requested Jordan data, or nil for a nondiagonal input.
diagonal_jordan :: proc(a: Matrix, name: string, x: E, minimal, need_basis: bool) -> E {
	diagonal := make([]E, len(a))
	for row, i in a {
		for c, j in row {
			if i != j && !is_int(c, 0) {
				return nil
			}
		}
		diagonal[i] = row[i]
	}
	slice.sort_by(diagonal, diagonal_order)
	if minimal {
		v := int_e(1)
		for e, i in diagonal {
			if i == 0 || e != diagonal[i - 1] {
				v = mul(v, sub(x, e))
			}
		}
		return expand(v)
	}
	p := new_matrix(len(a), len(a))
	used := make([]bool, len(a))
	for v, i in diagonal {
		if need_basis {
			for row, j in a {
				if used[j] || row[j] != v { continue }
				p[j][i] = int_e(1)
				used[j] = true
				break
			}
		}
	}
	for row, i in a { row[i] = diagonal[i] }
	if name == "jordan_basis" { return as_list(p) }
	if need_basis { return list({as_list(p), as_list(a)}) }
	return as_list(a)
}

// symbolic_spectrum reads eigenvalues and the bottom eigenvectors of the Jordan chains.
//
// Mathematical definition:
//   Each Jordan block contributes its eigenvalue and one eigenvector.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - vectors: Include one eigenvector per Jordan block when true.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
symbolic_spectrum :: proc(a: Matrix, vectors: bool) -> E {
	result := jordan_command("jordan_decomposition", {as_list(a)})
	if engine().err != "" || result == engine().bad { return engine().bad }
	p, j := result.args[0], result.args[1]
	values: [dynamic]E
	for row, i in j.args {
		lambda := row.args[i]
		if !vectors { append(&values, lambda); continue }
		if i > 0 && is_int(j.args[i - 1].args[i], 1) { continue }
		v := make([]E, len(a))
		for col, k in p.args { v[k] = col.args[i] }
		found := false
		for &record in values {
			if record.args[0] != lambda { continue }
			basis: [dynamic]E
			append(&basis, ..record.args[1].args)
			append(&basis, list(v))
			record = list({lambda, list(basis[:])})
			found = true; break
		}
		if !found { append(&values, list({lambda, list({list(v)})})) }
	}
	return list(values[:])
}
