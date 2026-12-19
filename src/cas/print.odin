package cas

import n "../num"
import "core:strings"

// cat concatenates plain text in the active request arena.
//
// Mathematical definition:
//   Preserve part order with no separator.
//
// Input parameters:
//   - parts: Text segments in output order.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
cat :: proc(parts: ..string) -> string { return strings.concatenate(parts) }

// negative recognizes a leading minus on a number or product.
//
// Mathematical definition:
//   Recognize a negative rational coefficient, independently of other factor signs.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
negative :: proc(a: E) -> bool {
	return(
		a.kind == .Number && a.value.n.negative ||
		a.kind == .Product && a.args[0].kind == .Number && a.args[0].value.n.negative \
	)
}

// fraction splits products into numerator and denominator without expanding sums.
//
// Mathematical definition:
//   a = u/v where negative powers are moved to v.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The numerator and denominator expressions.
fraction :: proc(a: E) -> (E, E) {
	if a.kind == .Number { return number(n.whole(a.value.n)), number(n.whole(a.value.d)) }
	if a.kind == .Power && negative(a.args[1]) { return int_e(1), pow(a.args[0], minus(a.args[1])) }
	if a.kind == .Product {
		top, bot: [dynamic]E
		for f in a.args {
			u, v := fraction(f)
			if !is_int(u, 1) { append(&top, u) }
			if !is_int(v, 1) { append(&bot, v) }
		}
		return pack(.Product, top[:]), pack(.Product, bot[:])
	}
	return a, int_e(1)
}

// render emits a reparsable expression, adding parentheses for a stronger parent.
//
// Mathematical definition:
//   Group a subexpression when its precedence falls below parent.
//
// Input parameters:
//   - a: Symbolic expression.
//   - parent: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
render :: proc(a: E, parent := 0) -> string {
	if a == nil { return "undefined" }
	bp := 9
	s: string
	switch a.kind {
	case .Symbol, .Decimal:
		s = a.name
	case .Number:
		s = n.show(a.value)
		if a.value.n.negative { bp = 5 }
		if !n.one(a.value.d) { bp = 4 }
	case .Power, .Product:
		u, v := fraction(a)
		if !is_int(v, 1) {
			bp = 4
			s = cat(render(u, 4), " / ", render(v, 5))
		} else if a.kind == .Power {
			if a.args[1] == rat(1, 2) { s = cat("sqrt(", render(a.args[0]), ")") } else {
				bp = 6
				s = cat(render(a.args[0], 7), "^", render(a.args[1], 6))
			}
		} else {
			bp = 4
			parts: [dynamic]string
			for f, i in a.args {
				if i == 0 && is_int(f, -1) {
					s = "-"
					continue
				}
				append(&parts, render(f, 4))
			}
			s = cat(s, strings.join(parts[:], " * "))
		}
	case .Sum:
		bp = 3
		b := strings.builder_make()
		for t, i in a.args {
			piece := render(t, 3)
			if i > 0 {
				if strings.has_prefix(piece, "-") {
					strings.write_string(&b, " - ")
					piece = piece[1:]
				} else {
					strings.write_string(&b, " + ")
				}
			}
			strings.write_string(&b, piece)
		}
		s = strings.to_string(b)
	case .Call, .List:
		pieces := make([]string, len(a.args))
		for f, i in a.args { pieces[i] = render(f) }
		body := strings.join(pieces, ", ")
		if a.kind == .Call { s = cat(a.name, "(", body, ")") } else { s = cat("[", body, "]") }
	case .Relation:
		bp = 2
		s = cat(render(a.args[0], 3), " ", a.name, " ", render(a.args[1], 3))
	}
	if bp < parent { return cat("(", s, ")") }
	return s
}

// center pads a line to the left for an ASCII fraction.
//
// Mathematical definition:
//   Left padding is floor((width-len(s))/2).
//
// Input parameters:
//   - s: Plain text.
//   - width: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
center :: proc(s: string, width: int) -> string {return cat(strings.repeat(" ", (width - len(s)) / 2), s)}

// pretty renders matrices, powers, and stacked fractions in plain text.
//
// Mathematical definition:
//   The layout preserves the represented expression and matrix row order.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
pretty :: proc(a: E) -> string {
	if a.kind == .List && len(a.args) > 0 && a.args[0].kind == .List {
		widths := make([]int, len(a.args[0].args))
		for row in a.args {
			if row.kind != .List || len(row.args) != len(widths) { return render(a) }
			for v, j in row.args { widths[j] = max(widths[j], len(render(v))) }
		}
		rows := make([]string, len(a.args))
		for row, i in a.args {
			parts := make([]string, len(widths))
			for v, j in row.args {
				s := render(v)
				parts[j] = cat(strings.repeat(" ", widths[j] - len(s)), s)
			}
			rows[i] = cat("[ ", strings.join(parts, "  "), " ]")
		}
		return strings.join(rows, "\n")
	}
	u, v := fraction(a)
	if !is_int(v, 1) {
		top, bot := render(u), render(v)
		w := max(len(top), len(bot))
		return cat(center(top, w), "\n", strings.repeat("-", w), "\n", center(bot, w))
	}
	if a.kind == .Power {
		s := render(a.args[0], 7)
		return cat(strings.repeat(" ", len(s)), render(a.args[1]), "\n", s)
	}
	return render(a)
}
