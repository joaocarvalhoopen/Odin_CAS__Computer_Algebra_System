package cas

import "core:fmt"

Matrix :: [][]E

// new_matrix allocates a rectangular array of symbolic zeros.
//
// Mathematical definition:
//   Each entry of the m by k working matrix starts at zero.
//
// Input parameters:
//   - m: Integer parameter.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting rectangular array.
new_matrix :: proc(m, k: int) -> Matrix {
	a := make(Matrix, m)
	data := make([]E, m * k)
	z := int_e(0)
	for &e in data { e = z }
	for &row, i in a { row = data[i * k:(i + 1) * k] }
	return a
}

// identity constructs the square identity of dimension k.
//
// Mathematical definition:
//   Entry (i,j) equals 1 when i=j and 0 otherwise.
//
// Input parameters:
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting rectangular array.
identity :: proc(k: int) -> Matrix {
	a := new_matrix(k, k)
	for i in 0 ..< k { a[i][i] = int_e(1) }
	return a
}

// is_matrix distinguishes nested row lists from vectors.
//
// Mathematical definition:
//   Matrices are represented by a list of rows, including the empty matrix.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
is_matrix :: proc(e: E) -> bool {
	return e.kind == .List && (len(e.args) == 0 || e.args[0].kind == .List)}

// read_matrix validates a rectangular list and creates a mutable working copy.
//
// Mathematical definition:
//   Every row must have the same number of scalar entries.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The mutable matrix and whether validation succeeded.
read_matrix :: proc(e: E) -> (Matrix, bool) {
	if !is_matrix(e) { return nil, false }
	if len(e.args) == 0 { return nil, true }
	m, k := len(e.args), len(e.args[0].args)
	if m > work_limit(.matrix_size) || k > work_limit(.matrix_size) { exceeded(.matrix_size); return nil, false }
	if k == 0 { return nil, false }
	a := new_matrix(m, k)
	for row, i in e.args {
		if row.kind != .List || len(row.args) != k { return nil, false }
		for f in row.args {
			if f.kind == .List || f == engine().bad {
				return nil, false
			}
		}
		copy(a[i], row.args)
	}
	return a, true
}

// cols reads the common column count of a rectangular array.
//
// Mathematical definition:
//   The common row length, zero for an empty matrix.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
cols :: proc(a: Matrix) -> int { return len(a[0]) if len(a) > 0 else 0 }

// as_list freezes mutable rows as an immutable nested list.
//
// Mathematical definition:
//   One immutable list per row, retaining row order.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
as_list :: proc(a: Matrix) -> E {
	v := make([]E, len(a))
	for row, i in a { v[i] = list(row) }
	return list(v)
}

// transpose interchanges row and column indices.
//
// Mathematical definition:
//   B[j,i] = A[i,j].
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting rectangular array.
transpose :: proc(a: Matrix) -> Matrix {
	b := new_matrix(cols(a), len(a))
	for row, i in a {
		for e, j in row {
			b[j][i] = e
		}
	}
	return b
}

// dot computes the bilinear scalar product of equal-length vectors.
//
// Mathematical definition:
//   Sum of a[i]*b[i] for vectors of the same length.
//
// Input parameters:
//   - a: Ordered expressions.
//   - b: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
dot :: proc(a, b: []E) -> E {
	v: [dynamic]E
	for x, i in a {
		if !is_int(x, 0) && !is_int(b[i], 0) { append(&v, mul(x, b[i])) }
	}
	return sum(v[:])
}

// matmul computes matrix multiplication for conformable inputs.
//
// Mathematical definition:
//   C[i,j] = sum(A[i,k]*B[k,j]) for conformable matrices.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - b: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting rectangular array.
matmul :: proc(a, b: Matrix) -> Matrix {
	bt := transpose(b)
	c := new_matrix(len(a), len(bt))
	for row, i in a {
		for col, j in bt {
			c[i][j] = dot(row, col)
		}
	}
	return c
}

// pivot_row finds the first nonzero pivot under the generic symbolic convention.
//
// Mathematical definition:
//   Least i >= k with A[i,j] nonzero, or -1.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - k: Integer parameter.
//   - j: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
pivot_row :: proc(a: Matrix, k, j: int) -> int {
	for i in k ..< len(a) {
		if !is_int(a[i][j], 0) {
			return i
		}
	}
	return -1
}

// reduce_entry cancels rational functions after fraction-free updates.
//
// Mathematical definition:
//   Divide out common factors before expanding the resulting entry.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
reduce_entry :: proc(e: E) -> E {
	if e.kind == .Number { return e }
	v := variable(e)
	if v != nil { return expand(cancel(e, v)) }
	return expand(e)
}

// determinant performs Bareiss elimination with pivoting and exact previous-pivot division.
//
// Mathematical definition:
//   Bareiss update A[i,j] = (pivot*A[i,j]-A[i,k]*A[k,j])/previous_pivot.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   The resulting expression in the active arena.
determinant :: proc(a: Matrix) -> E {
	m := len(a)
	if m == 0 { return int_e(1) }
	upper, lower := true, true
	for row, i in a {
		for v, j in row {
			if i == j || is_int(v, 0) { continue }
			if j < i { upper = false } else { lower = false }
		}
		if !upper && !lower { break }
	}
	if upper || lower {
		diagonal := make([]E, m)
		for row, i in a { diagonal[i] = row[i] }
		result := product(diagonal)
		if expansion_bound(result) < 1000 { return expand(result) }
		return result
	}
	last := int_e(1)
	sign := 1
	for k in 0 ..< m - 1 {
		r := pivot_row(a, k, k)
		if r < 0 { return int_e(0) }
		if r != k {
			a[r], a[k] = a[k], a[r]
			sign = -sign
		}
		for i in k + 1 ..< m {
			for j in k + 1 ..< m {
				num := sub(mul(a[k][k], a[i][j]), mul(a[i][k], a[k][j]))
				a[i][j] = reduce_entry(div_e(num, last))
			}
			a[i][k] = int_e(0)
		}
		last = a[k][k]
		if engine().err != "" { return engine().bad }
	}
	return mul(int_e(sign), a[m - 1][m - 1])
}

// echelon eliminates pivot columns in place and returns their indices.
//
// Mathematical definition:
//   Pivot columns increase strictly and entries below each pivot vanish.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - width: Integer parameter.
//   - reduced: Also eliminate above each pivot when true.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   The ordered pivot column indices.
echelon :: proc(a: Matrix, width: int, reduced := true) -> []int {
	pivots: [dynamic]int
	for j in 0 ..< width {
		k := len(pivots)
		r := pivot_row(a, k, j)
		if r < 0 { continue }
		a[k], a[r] = a[r], a[k]
		pivot := a[k][j]
		for h in j ..< cols(a) { a[k][h] = div_e(a[k][h], pivot) }
		for row, i in a {
			if i == k || !reduced && i < k || is_int(row[j], 0) { continue }
			f := row[j]
			for h in j ..< cols(a) { row[h] = reduce_entry(sub(row[h], mul(f, a[k][h]))) }
		}
		append(&pivots, j)
		if engine().err != "" { break }
	}
	return pivots[:]
}

// inverse extracts the right block after reducing [A | I].
//
// Mathematical definition:
//   Row reduction of [A | I] gives [I | A^(-1)] for invertible A.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The inverse matrix and whether every column had a pivot.
inverse :: proc(a: Matrix) -> (Matrix, bool) {
	m := len(a)
	b := new_matrix(m, 2 * m)
	for row, i in a {
		copy(b[i], row)
		b[i][m + i] = int_e(1)
	}
	if len(echelon(b, m)) != m { return nil, false }
	for &row in b { row = row[m:] }
	return b, true
}

// nullspace returns a list of basis vectors indexed by the free columns.
//
// Mathematical definition:
//   The span of returned vectors is the set of v with A*v = 0.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   The resulting expression in the active arena.
nullspace :: proc(a: Matrix) -> E {
	p := echelon(a, cols(a))
	free_col := make([]bool, cols(a))
	for &b in free_col { b = true }
	for k in p { free_col[k] = false }
	out: [dynamic]E
	for b, i in free_col {
		if !b { continue }
		v := new_matrix(1, cols(a))[0]
		v[i] = int_e(1)
		for j, r in p { v[j] = minus(a[r][i]) }
		append(&out, list(v))
	}
	return list(out[:])
}

// characteristic forms det(x*I - A) over the polynomial ring.
//
// Mathematical definition:
//   det(x*I-A).
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
characteristic :: proc(a: Matrix, x: E) -> E {
	b := new_matrix(len(a), len(a))
	for row, i in a {
		for t, j in row { b[i][j] = sub(x, t) if i == j else minus(t) }
	}
	return expand(determinant(b))
}

// spectral finds eigenvalues with multiplicity or a basis of each eigenspace.
//
// Mathematical definition:
//   Eigenpairs satisfy A*v = lambda*v with nonzero v.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - vectors: Include eigenspace bases when true.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
spectral :: proc(a: Matrix, vectors: bool) -> E {
	out: [dynamic]E
	for row in a {
		for v in row {
			if v.kind != .Number { return symbolic_spectrum(a, vectors) }
		}
	}
	p := rational_characteristic(a)
	for f in factors(p) {
		roots := jordan_roots(f.p)
		chains: []Chain
		if vectors && len(f.p) > 2 { chains = jordan_chains(a, f.p, f.power) }
		for r in roots {
			if !vectors {
				for _ in 0 ..< f.power {
					append(&out, r)
				}
				continue
			}
			if len(chains) > 0 {
				basis: [dynamic]E
				for chain in chains {
					v := make([]E, len(a))
					for c, i in chain[0] { v[i] = from_poly(c, r) }
					append(&basis, list(v))
				}
				append(&out, list({r, list(basis[:])}))
				continue
			}
			b := new_matrix(len(a), len(a))
			for row, i in a {
				copy(b[i], row)
				b[i][i] = sub(b[i][i], r)
			}
			append(&out, list({r, nullspace(b)}))
		}
	}
	return list(out[:])
}

// lu decomposes a square matrix with partial row permutations so P*A = L*U.
//
// Mathematical definition:
//   P*A = L*U with unit lower triangular L.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   The list [P,L,U].
lu :: proc(a: Matrix) -> E {
	m := len(a)
	p, l := identity(m), identity(m)
	for j in 0 ..< m {
		r := pivot_row(a, j, j)
		if r < 0 { continue }
		if r != j {
			p[j], p[r] = p[r], p[j]
			a[j], a[r] = a[r], a[j]
			for z in 0 ..< j { l[j][z], l[r][z] = l[r][z], l[j][z] }
		}
		for i in j + 1 ..< m {
			l[i][j] = div_e(a[i][j], a[j][j])
			for t in j ..< m { a[i][t] = sub(a[i][t], mul(l[i][j], a[j][t])) }
		}
	}
	return list({as_list(p), as_list(l), as_list(a)})
}

// qr uses unnormalized Gram-Schmidt vectors to delay square roots until the final scaling.
//
// Mathematical definition:
//   A = Q*R and transpose(Q)*Q = I for independent real columns.
//
// Input parameters:
//   - a: Rectangular working matrix.
//
// Output parameters:
//   None.
//
// Return values:
//   The list [Q,R].
qr :: proc(a: Matrix) -> E {
	k := cols(a)
	v := transpose(a)
	r := identity(k)
	d := make([]E, k)
	for col, j in v {
		for i in 0 ..< j {
			r[i][j] = div_e(dot(v[i], col), d[i])
			for &c, t in col { c = sub(c, mul(r[i][j], v[i][t])) }
		}
		d[j] = dot(col, col)
		if is_int(d[j], 0) { return fail("QR needs independent columns") }
	}
	for col, i in v {
		z := sqrt_e(d[i])
		for &c in col { c = div_e(c, z) }
		for &c in r[i] { c = mul(c, z) }
	}
	return list({as_list(transpose(v)), as_list(r)})
}

// linear_system handles matrix-vector systems and lists of linear equations.
//
// Mathematical definition:
//   Solve A*v = b, assigning one fresh parameter per free column.
//
// Input parameters:
//   - lhs: Symbolic expression.
//   - rhs: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
linear_system :: proc(lhs, rhs: E) -> E {
	if lhs.kind != .List || rhs.kind != .List { return fail("expected two lists for a linear system") }
	m, k := len(lhs.args), len(rhs.args)
	vars := rhs.args
	b: Matrix
	if is_matrix(lhs) {
		a, ok := read_matrix(lhs)
		if !ok || len(a) != len(rhs.args) { return fail("matrix and vector dimensions differ") }
		k = cols(a)
		b = new_matrix(m, k + 1)
		for row, i in a {
			copy(b[i], row)
			b[i][k] = rhs.args[i]
		}
	} else {
		for v in vars {
			if v.kind != .Symbol {
				return fail("expected a list of unknowns")
			}
		}
		b = new_matrix(m, k + 1)
		zeros_v := new_matrix(1, k)[0]
		for eq, i in lhs.args {
			f := expand(equation_zero(eq))
			constant := substitute_many(f, vars, zeros_v)
			b[i][k] = minus(constant)
			for x, j in vars {
				c := derivative(f, x)
				for v in vars {
					if !free(c, v) {
						return fail("nonlinear system, use groebner")
					}
				}
				b[i][j] = c
			}
		}
	}
	p := echelon(b, k)
	for i in len(p) ..< m {
		if !is_int(b[i][k], 0) {
			return list(nil)
		}
	}
	v := make([]E, k)
	for j in p { v[j] = b[0][0] }
	t := 0
	for &c, j in v {
		if c == nil {
			t += 1
			c = sym(fmt.aprintf("t%d", t))
			for h, i in p {
				if j > h {
					b[i][k] = sub(b[i][k], mul(b[i][j], c))
				}
			}
		}
	}
	for j, i in p { v[j] = b[i][k] }
	return list(v)
}

// matrix_binary dispatches matrix arithmetic, scalar scaling and Kronecker products.
//
// Mathematical definition:
//   Products contract matching dimensions, while Kronecker products form scaled blocks.
//
// Input parameters:
//   - name: Operation or function name.
//   - left: Symbolic expression.
//   - right: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
matrix_binary :: proc(name: string, left, right: E) -> E {
	if !is_matrix(left) || !is_matrix(right) {
		if name != "*" && name != "matmul" { return fail("expected two matrices") }
		m, c := left, right
		if !is_matrix(m) { m, c = c, m }
		a, ok := read_matrix(m)
		if !ok { return fail("invalid matrix") }
		if c.kind == .List {
			if m == right { a = transpose(a) }
			if cols(a) != len(c.args) { return fail("matrix and vector dimensions differ") }
			v := make([]E, len(a))
			for row, i in a { v[i] = dot(row, c.args) }
			return list(v)
		}
		for row in a {
			for &e in row {
				e = mul(e, c)
			}
		}
		return as_list(a)
	}
	a, ok := read_matrix(left)
	b, valid := read_matrix(right)
	if !ok || !valid { return fail("expected rectangular matrices") }
	switch name {
	case "matmul", "*":
		if cols(a) != len(b) { return fail("matrix product dimensions differ") }
		return as_list(matmul(a, b))
	case "kronecker", "kron":
		if len(a) * len(b) > work_limit(.matrix_size) || cols(a) * cols(b) > work_limit(.matrix_size) {
			exceeded(.matrix_size); return engine().bad
		}
		c := new_matrix(len(a) * len(b), cols(a) * cols(b))
		for row, i in a {
			for t, j in row {
				for v, u in b {
					for z, w in v {
						c[i * len(b) + u][j * cols(b) + w] = mul(t, z)
					}
				}
			}
		}
		return as_list(c)
	}
	if len(a) != len(b) || cols(a) != cols(b) { return fail("matrix sizes differ") }
	for row, i in a {
		for &e, j in row {
			e = add(e, b[i][j]) if name == "+" else sub(e, b[i][j])
		}
	}
	return as_list(a)
}

// matrix_command validates dimensions and routes exact matrix and linear system operations.
//
// Mathematical definition:
//   Apply the selected operation after shape validation.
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
matrix_command :: proc(name: string, args: []E) -> E {
	if v := jordan_command(name, args); v != nil { return v }
	k := len(args)
	if k == 2 {
		switch name {
		case "linsolve", "linear_solve":
			return linear_system(args[0], args[1])
		case "solve":
			if args[0].kind == .List && args[1].kind == .List { return linear_system(args[0], args[1]) }
		case "matmul", "kronecker", "kron":
			return matrix_binary(name, args[0], args[1])
		case "dot":
			if args[0].kind != .List ||
			   args[1].kind != .List ||
			   len(args[0].args) != len(args[1].args) { return fail("expected vectors of equal lengths") }
			return dot(args[0].args, args[1].args)
		}
	}
	switch name {
	case "identity", "eye":
		if k != 1 { return fail("expected a dimension") }
		size := small(args[0], -1, work_limit(.matrix_size))
		if size < 0 { return fail("expected nonnegative dimension within :limit matrix_size") }
		return as_list(identity(size))
	case "det",
	     "determinant",
	     "inv",
	     "inverse",
	     "transpose",
	     "trace",
	     "rank",
	     "rref",
	     "ref",
	     "nullspace",
	     "kernel",
	     "rowspace",
	     "colspace",
	     "lu",
	     "qr",
	     "charpoly",
	     "eigenvalues",
	     "eigenvectors",
	     "matpow":
	case:
		return nil
	}
	if k != 1 &&
	   !(k == 2 && (name == "charpoly" || name == "matpow")) { return fail("wrong number of matrix arguments") }
	a, ok := read_matrix(args[0])
	if !ok { return fail("expected a rectangular matrix") }
	switch name {
	case "transpose":
		return as_list(transpose(a))
	case "rank":
		return int_e(len(echelon(a, cols(a))))
	case "nullspace", "kernel":
		return nullspace(a)
	case "ref", "rref":
		echelon(a, cols(a), name == "rref")
		return as_list(a)
	case "rowspace":
		r := len(echelon(a, cols(a)))
		return as_list(a[:r])
	case "colspace":
		t := transpose(a)
		p := echelon(a, cols(a))
		v: [dynamic]E
		for i in p { append(&v, list(t[i])) }
		return list(v[:])
	case "qr":
		return qr(a)
	}
	if len(a) != cols(a) { return fail("expected a square matrix") }
	switch name {
	case "det", "determinant":
		return determinant(a)
	case "lu":
		return lu(a)
	case "trace":
		t := int_e(0)
		for row, i in a { t = add(t, row[i]) }
		return t
	case "charpoly":
		x := args[1] if k == 2 else sym("x")
		return characteristic(a, x)
	case "eigenvalues", "eigenvectors":
		return spectral(a, name == "eigenvectors")
	case "matpow":
		if k != 2 { return fail("expected a matrix and an exponent") }
		p := small(args[1], 10001, 10000)
		if p > 10000 { return fail("expected an integer matrix exponent up to 10000") }
		if p < 0 {
			a, ok = inverse(a)
			if !ok { return fail("singular matrix") }
			p = -p
		}
		r := identity(len(a))
		for ; p > 0; p /= 2 {
			if p % 2 != 0 { r = matmul(r, a) }
			if p > 1 { a = matmul(a, a) }
		}
		return as_list(r)
	}
	inv, exists := inverse(a)
	if !exists { return fail("singular matrix") }
	return as_list(inv)
}
