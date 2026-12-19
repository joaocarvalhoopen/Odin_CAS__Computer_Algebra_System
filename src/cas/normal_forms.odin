package cas

import n "../num"

// row_axpy adds a signed integer multiple of one row to another.
//
// Mathematical definition:
//   Row dest becomes row dest + factor*row source.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - dest: Index to update.
//   - source: Source index.
//   - factor: Signed arbitrary-precision integer.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   None.
row_axpy :: proc(a: Matrix, dest, source: int, factor: n.Z) {
	for &v, j in a[dest] { v = number(n.whole(n.add(v.value.n, n.mul(factor, a[source][j].value.n)))) }
}

// column_axpy adds a signed integer multiple of one column to another.
//
// Mathematical definition:
//   Column dest becomes column dest + factor*column source.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - dest: Index to update.
//   - source: Source index.
//   - factor: Signed arbitrary-precision integer.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   None.
column_axpy :: proc(a: Matrix, dest, source: int, factor: n.Z) {
	for row in a { row[dest] = number(n.whole(n.add(row[dest].value.n, n.mul(factor, row[source].value.n)))) }
}

// swap_columns exchanges two columns in place.
//
// Mathematical definition:
//   Exchange columns i and j without changing the other columns.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - i: Integer parameter.
//   - j: Integer parameter.
//
// Output parameters:
//   a is modified in place.
//
// Return values:
//   None.
swap_columns :: proc(a: Matrix, i, j: int) {
	for row in a { row[i], row[j] = row[j], row[i] }
}

// clear_below runs Euclid by unimodular row operations, tracking the left transformation.
//
// Mathematical definition:
//   Row operations place a positive gcd at (k,j) and zero the entries underneath.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - left: Rectangular working matrix.
//   - k: Integer parameter.
//   - j: Integer parameter.
//
// Output parameters:
//   a and left receive the same row operations.
//
// Return values:
//   None.
clear_below :: proc(a, left: Matrix, k, j: int) {
	for i in k + 1 ..< len(a) {
		for !is_int(a[i][j], 0) && engine().err == "" {
			q := n.neg(n.quo(a[k][j].value.n, a[i][j].value.n))
			row_axpy(a, k, i, q)
			row_axpy(left, k, i, q)
			a[k], a[i] = a[i], a[k]
			left[k], left[i] = left[i], left[k]
		}
	}
	if a[k][j].value.n.negative {
		for &v in a[k] { v = minus(v) }
		for &v in left[k] { v = minus(v) }
	}
}

// hermite produces row Hermite normal form H and U satisfying U*A = H.
//
// Mathematical definition:
//   H = U*A with unimodular U and reduced entries above the pivots.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - transform: Include the unimodular transformations in the result.
//
// Output parameters:
//   a is reduced in place.
//
// Return values:
//   The resulting expression in the active arena.
hermite :: proc(a: Matrix, transform: bool) -> E {
	u := identity(len(a))
	k := 0
	for j in 0 ..< cols(a) {
		if pivot_row(a, k, j) < 0 { continue }
		clear_below(a, u, k, j)
		if engine().err != "" { return engine().bad }
		for i in 0 ..< k {
			q := n.neg(n.directed(a[i][j].value.n, a[k][j].value.n, .Down))
			row_axpy(a, i, k, q)
			row_axpy(u, i, k, q)
		}
		k += 1
	}
	if transform { return list({as_list(a), as_list(u)}) }
	return as_list(a)
}

// smith alternates row and column reduction until each pivot divides its trailing block.
//
// Mathematical definition:
//   D = U*A*V, with nonnegative diagonal entries each dividing the next.
//
// Input parameters:
//   - a: Rectangular working matrix.
//   - transform: Include the unimodular transformations in the result.
//
// Output parameters:
//   a is reduced in place.
//
// Return values:
//   The resulting expression in the active arena.
smith :: proc(a: Matrix, transform: bool) -> E {
	u, v := identity(len(a)), identity(cols(a))
	for k in 0 ..< min(len(a), cols(a)) {
		found := false
		for j in k ..< cols(a) {
			if pivot_row(a, k, j) >= 0 {
				swap_columns(a, k, j)
				swap_columns(v, k, j)
				found = true
				break
			}
		}
		if !found { break }
		for engine().err == "" {
			clear_below(a, u, k, k)
			if engine().err != "" { return engine().bad }
			for j in k + 1 ..< cols(a) {
				for !is_int(a[k][j], 0) && engine().err == "" {
					q := n.neg(n.quo(a[k][j].value.n, a[k][k].value.n))
					column_axpy(a, j, k, q)
					column_axpy(v, j, k, q)
					if !is_int(a[k][j], 0) {
						swap_columns(a, k, j)
						swap_columns(v, k, j)
					}
				}
			}
			if engine().err != "" { return engine().bad }
			if pivot_row(a, k + 1, k) >= 0 { continue }
			offender := -1
			for i in k + 1 ..< len(a) {
				for j in k + 1 ..< cols(a) {
					_, r := n.divmod(a[i][j].value.n, a[k][k].value.n)
					if !n.zero(r) {
						offender = i
						break
					}
				}
				if offender >= 0 { break }
			}
			if offender < 0 { break }
			row_axpy(a, k, offender, n.integer(1))
			row_axpy(u, k, offender, n.integer(1))
		}
		if engine().err != "" { return engine().bad }
	}
	if transform { return list({as_list(a), as_list(u), as_list(v)}) }
	return as_list(a)
}

// integer_form checks that all matrix entries belong to Z before integer elimination.
//
// Mathematical definition:
//   Only integral entries permit these unimodular transformations.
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
integer_form :: proc(name: string, args: []E) -> E {
	if name != "snf" && name != "hnf" && name != "smith" && name != "hermite" { return nil }
	if len(args) != 1 { return fail("expected one integer matrix") }
	a, ok := read_matrix(args[0])
	if !ok { return fail("expected a rectangular matrix") }
	for row in a {
		for e in row {
			if e.kind != .Number || !n.one(e.value.d) { return fail("normal forms require integer entries") }
		}}
	if name == "snf" || name == "smith" { return smith(a, name == "smith") }
	return hermite(a, name == "hermite")
}
