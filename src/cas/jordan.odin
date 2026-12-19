package cas

import n "../num"
import "core:slice"

// An entry in a Field_Matrix is a representative in Q[t]/(f), degree below deg(f).
// Every conjugate eigenvalue of f uses the same symbolic Jordan chains.
Field_Matrix :: [][]Poly
Chain :: [][]Poly

// field_mul multiplies two canonical representatives modulo the irreducible polynomial f.
//
// Mathematical definition:
//   The residue of a*b modulo f represents multiplication in Q[t]/(f).
//
// Input parameters:
//   - a: Polynomial in ascending coefficient order.
//   - b: Polynomial in ascending coefficient order.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
field_mul :: proc(a, b, f: Poly) -> Poly {
	if len(a) == 0 || len(b) == 0 { return nil }
	v := p_mul(a, b)
	if len(v) < len(f) { return v }
	_, r := p_divmod(v, f)
	return r
}

// field_dot computes a scalar product without converting any roots to radicals.
//
// Mathematical definition:
//   The sum of a[i]*b[i] reduced modulo f.
//
// Input parameters:
//   - a: Field elements represented by polynomial residues.
//   - b: Field elements represented by polynomial residues.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
field_dot :: proc(a, b: []Poly, f: Poly) -> Poly {
	v: Poly
	for u, i in a {
		if len(u) == 0 || len(b[i]) == 0 { continue }
		t := field_mul(u, b[i], f)
		v = p_add(v, t)
	}
	return v
}

// field_vector applies the shifted matrix to a vector in its algebraic coefficient field.
//
// Mathematical definition:
//   The vector a*v with all entries reduced modulo f.
//
// Input parameters:
//   - a: Matrix over an algebraic extension of Q.
//   - v: Field elements represented by polynomial residues.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   None.
//
// Return values:
//   A vector of reduced field elements.
field_vector :: proc(a: Field_Matrix, v: []Poly, f: Poly) -> []Poly {
	r := make([]Poly, len(a))
	for row, i in a { r[i] = field_dot(row, v, f) }
	return r
}

// field_product advances the power of the nilpotent part by one step.
//
// Mathematical definition:
//   Matrix product over the algebraic extension Q[t]/(f).
//
// Input parameters:
//   - a: Matrix over an algebraic extension of Q.
//   - b: Matrix over an algebraic extension of Q.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   None.
//
// Return values:
//   A matrix over the algebraic extension.
field_product :: proc(a, b: Field_Matrix, f: Poly) -> Field_Matrix {
	r := make(Field_Matrix, len(a))
	col := make([]Poly, len(a))
	for &row in r { row = make([]Poly, len(a)) }
	for j in 0 ..< len(a) {
		for &v, i in col { v = b[i][j] }
		for row, i in a { r[i][j] = field_dot(row, col, f) }
	}
	return r
}

// field_insert inserts an independent vector into an echelon basis indexed by pivot position.
//
// Mathematical definition:
//   Eliminate every existing pivot, then normalize the first remaining nonzero entry.
//
// Input parameters:
//   - basis: Echelon vectors indexed by pivot.
//   - v: Field elements represented by polynomial residues.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   basis gains a row when the vector is independent.
//
// Return values:
//   True exactly when the vector increases the rank.
field_insert :: proc(basis: Field_Matrix, v: []Poly, f: Poly) -> bool {
	u := slice.clone(v)
	for p, i in u {
		if len(p) == 0 { continue }
		if basis[i] == nil {
			inv := inverse_mod_poly(p, f)
			for j in i ..< len(u) { u[j] = field_mul(u[j], inv, f) }
			basis[i] = u
			return true
		}
		for j in i ..< len(u) {
			if len(basis[i][j]) == 0 { continue }
			u[j] = p_add(u[j], field_mul(p, basis[i][j], f), true)
		}
	}
	return false
}

// field_kernel solves the homogeneous echelon system by one back substitution per free column.
//
// Mathematical definition:
//   One independent kernel vector per free column of the linear system.
//
// Input parameters:
//   - a: Matrix over an algebraic extension of Q.
//   - f: Irreducible modulus of the coefficient field.
//
// Output parameters:
//   None.
//
// Return values:
//   A matrix over the algebraic extension.
field_kernel :: proc(a: Field_Matrix, f: Poly) -> Field_Matrix {
	basis := make(Field_Matrix, len(a))
	for row in a { field_insert(basis, row, f) }
	out: [dynamic][]Poly
	for row, j in basis {
		if row != nil { continue }
		v := make([]Poly, len(a)); v[j] = p_one()
		for i := j - 1; i >= 0; i -= 1 {
			if basis[i] == nil { continue }
			v[i] = p_scale(field_dot(basis[i], v, f), n.q(-1))
		}
		append(&out, v)
	}
	return out[:]
}

// jordan_chains selects longest chains first by independence of their bottom eigenvectors.
//
// Mathematical definition:
//   For N = A-lambda*I, each chain satisfies N*v[0]=0 and N*v[j]=v[j-1].
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - f: Polynomial in ascending coefficient order.
//   - multiplicity: Algebraic multiplicity.
//
// Output parameters:
//   None.
//
// Return values:
//   Chains in decreasing length order, or nil if construction fails.
jordan_chains :: proc(a: Matrix, f: Poly, multiplicity: int) -> []Chain {
	size := len(a)
	shifted := make(Field_Matrix, size)
	_, lambda := p_divmod(Poly{n.q(0), n.q(1)}, f)
	for row, i in a {
		shifted[i] = make([]Poly, size)
		for e, j in row {
			c := constant_poly(e.value)
			if i == j { c = p_add(c, lambda, true) }
			shifted[i][j] = c
		}
	}
	power := shifted
	kernels: [dynamic]Field_Matrix
	for _ in 1 ..= multiplicity {
		kernel := field_kernel(power, f)
		append(&kernels, kernel)
		if len(kernel) == multiplicity { break }
		if len(kernel) > multiplicity || len(kernel) == 0 { return nil }
		power = field_product(power, shifted, f)
	}
	bottoms := make(Field_Matrix, size)
	chains: [dynamic]Chain
	total := 0
	for k := len(kernels); k >= 1; k -= 1 {
		for top in kernels[k - 1] {
			v := make(Chain, k)
			v[k - 1] = top
			for i := k - 2; i >= 0; i -= 1 { v[i] = field_vector(shifted, v[i + 1], f) }
			if !field_insert(bottoms, v[0], f) { continue }
			append(&chains, v)
			total += k
			if total == multiplicity { return chains[:] }
		}
	}
	return nil
}

// rational_characteristic uses the trace recurrence to compute a monic characteristic polynomial.
//
// Mathematical definition:
//   With B[0]=I, use c[k]=-trace(A*B[k-1])/k and B[k]=A*B[k-1]+c[k]*I.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
rational_characteristic :: proc(a: Matrix) -> Poly {
	d := len(a)
	b := make([]Poly, d)
	for &row, i in b { row = zeros(d); row[i] = n.q(1) }
	c := zeros(d + 1)
	c[d] = n.q(1)
	for k in 1 ..= d {
		next := make([]Poly, d)
		trace := n.q(0)
		for row, i in a {
			next[i] = zeros(d)
			for v, l in row {
				if n.zero(v.value.n) { continue }
				for w, j in b[l] {
					if !n.zero(w.n) { next[i][j] = n.plus(next[i][j], n.times(v.value, w)) }
				}
			}
			trace = n.plus(trace, next[i][i])
		}
		c[d - k] = n.divide(n.opposite(trace), n.q(k))
		for row, i in next { row[i] = n.plus(row[i], c[d - k]) }
		b = next
	}
	return c
}

// jordan_roots materializes the conjugates as radicals or indexed formal roots.
//
// Mathematical definition:
//   Each conjugate is a distinct solution of f(lambda)=0 in characteristic zero.
//
// Input parameters:
//   - f: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
jordan_roots :: proc(f: Poly) -> []E {
	if len(f) <= 5 {
		roots, ok := exact_roots(f)
		if ok && len(roots) == len(f) - 1 { return roots }
	}
	coefficients := make([]E, len(f))
	for c, i in f { coefficients[i] = number(c) }
	v := make([]E, len(f) - 1)
	for &z, j in v { z = call("rootof", list(coefficients), int_e(j + 1)) }
	return v
}

// jordan_order puts rational eigenvalues in ascending order before non-linear factors.
//
// Mathematical definition:
//   Degree is primary. Opposite constant coefficients order monic linear factors by root.
//
// Input parameters:
//   - a: Monic factor and multiplicity.
//   - b: Monic factor and multiplicity.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
jordan_order :: proc(a, b: Factor) -> bool {
	if len(a.p) != len(b.p) { return len(a.p) < len(b.p) }
	for i := len(a.p) - 2; i >= 0; i -= 1 {
		if c := n.cmp(a.p[i], b.p[i]); c != 0 { return c > 0 }
	}
	return false
}

// jordan_command builds the canonical block matrix and optionally a similarity transformation.
//
// Mathematical definition:
//   A*P=P*J and each Jordan block has ones on its first superdiagonal.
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
jordan_command :: proc(name: string, args: []E) -> E {
	switch name {
	case "jordan",
	     "jordan_form",
	     "jordan_decomposition",
	     "jordan_basis",
	     "diagonalize",
	     "minpoly",
	     "minimal_polynomial":
	case:
		return nil
	}
	minimal := name == "minpoly" || name == "minimal_polynomial"
	need_basis := name == "diagonalize" || name == "jordan_basis" || name == "jordan_decomposition"
	if len(args) == 2 && !minimal && name == "jordan" && args[1] == sym("transform") { need_basis = true }
	if len(args) != 1 &&
	   !(len(args) == 2 &&
			   (minimal && args[1].kind == .Symbol ||
					   name == "jordan" &&
						   need_basis)) { return fail("expected a square matrix with optional minpoly variable or jordan transform") }
	a, ok := read_matrix(args[0])
	if !ok || len(a) != cols(a) { return fail("expected a square matrix") }
	size := len(a)
	shift := int_e(0)
	if size > 0 && a[0][0].kind != .Number {
		for term in flatten(.Sum, {a[0][0]}) {
			if term.kind != .Number {
				shift = add(shift, term)
			}
		}
	}
	x := sym("x")
	if minimal && len(args) == 2 { x = args[1] }
	if v := diagonal_jordan(a, name, x, minimal, need_basis); v != nil { return v }
	for row, i in a {
		for v, l in row {
			e := sub(v, shift) if i == l else v
			if e.kind != .Number { return symbolic_jordan(a, name, x, minimal, need_basis) }
		}
	}
	for row, i in a { row[i] = sub(row[i], shift) }
	j, p := new_matrix(size, size), new_matrix(size, size)
	poly := p_one()
	col := 0
	fs := factors(rational_characteristic(a))
	slice.sort_by(fs, jordan_order)
	for factor in fs {
		if engine().err != "" { return engine().bad }
		chains := jordan_chains(a, factor.p, factor.power)
		if len(chains) == 0 { return fail("could not construct a complete generalized eigenspace") }
		if minimal {
			for _ in 0 ..< len(chains[0]) { poly = p_mul(poly, factor.p) }
			continue
		}
		if name == "diagonalize" && len(chains[0]) > 1 { return fail("matrix is not diagonalizable") }
		for eigenvalue in jordan_roots(factor.p) {
			for chain in chains {
				for vector, l in chain {
					j[col][col] = add(eigenvalue, shift)
					if l > 0 { j[col - 1][col] = int_e(1) }
					if need_basis {
						for c, i in vector { p[i][col] = from_poly(c, eigenvalue) }
					}
					col += 1
				}
			}
		}
	}
	if minimal { return expand(from_poly(poly, sub(x, shift))) }
	if col != size { return fail("Jordan dimension mismatch") }
	if name == "jordan_basis" { return as_list(p) }
	if need_basis { return list({as_list(p), as_list(j)}) }
	return as_list(j)
}

// algebraic_power reduces positive powers of indexed roots modulo their monic defining polynomial.
//
// Mathematical definition:
//   For a root a of f, a^k is the evaluation of the remainder of t^k modulo f.
//
// Input parameters:
//   - root: Symbolic expression.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced expression or nil if no reduction applies.
algebraic_power :: proc(root: E, k: int) -> E {
	v := root.args[0]
	d := len(v.args) - 1
	if v.kind != .List || d < 1 || d > k || !is_int(v.args[d], 1) { return nil }
	if j := small(root.args[1], 0, d); j <= 0 { return nil }
	f := zeros(d + 1)
	for c, i in v.args {
		if c.kind != .Number { return symbolic_root_power(root, k) }
		f[i] = c.value
	}
	u := p_one()
	t := Poly{n.q(0), n.q(1)}
	for j := k; j > 0; j /= 2 {
		if j % 2 == 1 { u = field_mul(u, t, f) }
		if j > 1 { t = field_mul(t, t, f) }
	}
	return from_poly(u, root)
}

// symbolic_chain_basis selects independent chains over a symbolic field with generic nonzero pivots.
//
// Mathematical definition:
//   From longest to shortest, keep chains whose bottom vectors increase the eigenvector rank.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - lambda: Symbolic expression.
//   - multiplicity: Algebraic multiplicity.
//
// Output parameters:
//   None.
//
// Return values:
//   Chains in decreasing length order, or nil if construction fails.
symbolic_chain_basis :: proc(a: Matrix, lambda: E, multiplicity: int) -> []Matrix {
	size := len(a)
	nmat := new_matrix(size, size)
	for row, i in a {
		copy(nmat[i], row)
		nmat[i][i] = sub(row[i], lambda)
	}
	power := nmat
	kernels: [dynamic][]E
	for _ in 0 ..< multiplicity {
		work := new_matrix(size, size)
		for row, i in power {
			for v, j in row {
				work[i][j] = simplify(v)
			}
		}
		kernel := nullspace(work)
		if len(kernel.args) == 0 || engine().err != "" { return nil }
		append(&kernels, kernel.args)
		if len(kernel.args) == multiplicity { break }
		power = matmul(power, nmat)
	}
	chains: [dynamic]Matrix
	count := 0
	for k := len(kernels); k >= 1; k -= 1 {
		for top in kernels[k - 1] {
			v := new_matrix(k, size)
			copy(v[k - 1], top.args)
			for j := k - 2; j >= 0; j -= 1 {
				for row, i in nmat { v[j][i] = simplify(dot(row, v[j + 1])) }
			}
			basis := new_matrix(len(chains) + 1, size)
			for c, j in chains { copy(basis[j], c[0]) }
			copy(basis[len(chains)], v[0])
			if len(echelon(basis, size)) <= len(chains) { continue }
			append(&chains, v); count += k
			if count == multiplicity { return chains[:] }
		}
	}
	return nil
}

// symbolic_jordan extends the exact rational path to split triangular and two-dimensional symbolic matrices.
//
// Mathematical definition:
//   Verify A*P=P*J with generic symbolic pivots before exposing the decomposition.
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
symbolic_jordan :: proc(a: Matrix, name: string, x: E, minimal, need_basis: bool) -> E {
	size := len(a)
	upper, lower := true, true
	for row, i in a {
		for v, j in row {
			if is_int(v, 0) { continue }
			if j < i { upper = false }
			if j > i { lower = false }
		}
	}
	values: [dynamic]E
	multiplicities: map[E]int
	if upper || lower {
		for row, i in a {
			v := row[i]
			if multiplicities[v] == 0 { append(&values, v) }
			multiplicities[v] += 1
		}
	} else if size == 2 {
		b := minus(add(a[0][0], a[1][1]))
		c := simplify(sub(mul(a[0][0], a[1][1]), mul(a[1][0], a[0][1])))
		rad := sqrt_e(simplify(sub(powi(b, 2), mul(int_e(4), c))))
		for sign in ([2]int{-1, 1}) {
			v := mul(rat(1, 2), sub(mul(int_e(sign), rad), b))
			if multiplicities[v] == 0 { append(&values, v) }
			multiplicities[v] += 1
		}
	} else { return cyclic_jordan(a, name, x, minimal, need_basis) }
	j, p := new_matrix(size, size), new_matrix(size, size)
	col := 0
	poly := int_e(1)
	for lambda in values {
		chains: []Matrix
		if !upper && !lower {
			// For a 2 by 2 matrix with both off-diagonal entries nonzero,
			// use a column of the adjugate or a chain generated by e2.
			k := multiplicities[lambda]
			v := new_matrix(k, 2)
			v[0][0] = a[0][1]
			if k == 1 { v[0][1] = sub(lambda, a[0][0]) } else {
				v[0][1] = sub(a[1][1], lambda)
				v[1][1] = int_e(1)
			}
			chains = make([]Matrix, 1)
			chains[0] = v
		} else { chains = symbolic_chain_basis(a, lambda, multiplicities[lambda]) }
		if len(chains) == 0 { return fail("could not establish symbolic Jordan chains") }
		poly = mul(poly, powi(sub(x, lambda), len(chains[0])))
		if name == "diagonalize" && len(chains[0]) > 1 { return fail("matrix is not diagonalizable") }
		for chain in chains {
			for v, k in chain {
				j[col][col] = lambda
				if k > 0 { j[col - 1][col] = int_e(1) }
				for e, i in v { p[i][col] = e }
				col += 1
			}
		}
	}
	if col != size { return fail("symbolic Jordan dimension mismatch") }
	left, right := matmul(a, p), matmul(p, j)
	for row, i in left {
		for e, k in row {
			u, _ := together_parts(sub(e, right[i][k]))
			if !is_int(simplify(expand(u)), 0) { return fail("symbolic Jordan chain identity was inconclusive") }
		}
	}
	if minimal { return expand(poly) }
	if name == "jordan_basis" { return as_list(p) }
	if need_basis { return list({as_list(p), as_list(j)}) }
	return as_list(j)
}
