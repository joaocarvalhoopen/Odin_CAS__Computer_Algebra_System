package cas

import n "../num"
import "core:mem"
import "core:slice"

// smooth_formula admits analytic real elementary expressions whose interval evaluation checks domains.
//
// Mathematical definition:
//   Require supported smooth operations, leaving pole checks to interval evaluation.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
smooth_formula :: proc(a, x: E) -> bool {
	if free(a, x) || a == x { return true }
	#partial switch a.kind {
	case .Call:
		switch a.name {
		case "sin", "cos", "exp", "ln", "atan", "sinh", "cosh":
		case:
			return false
		}
		if len(a.args) != 1 { return false }
	case .Power:
		if a.args[1].kind != .Number || !n.one(a.args[1].value.d) { return false }
	case .Sum, .Product:
	case:
		return false
	}
	for t in a.args {
		if !smooth_formula(t, x) {
			return false
		}
	}
	return true
}

// copy_ball retains only the two immutable endpoints of a panel calculation.
//
// Mathematical definition:
//   The copy represents exactly the original lower and upper endpoints.
//
// Input parameters:
//   - b: Outward-rounded interval.
//   - allocator: Backing allocator for retained storage.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
copy_ball :: proc(b: n.Ball, allocator: mem.Allocator) -> n.Ball {
	v := b
	v.lo.limbs = slice.clone(b.lo.limbs, allocator)
	v.hi.limbs = slice.clone(b.hi.limbs, allocator)
	return v
}

// panel integrates even Taylor terms about a midpoint and bounds the even-order remainder over the panel.
//
// Mathematical definition:
//   For even k, the integral of z^k from -h to h is 2*h^(k+1)/(k+1).
//
// Input parameters:
//   - ds: Ordered expressions.
//   - x: Symbolic argument or indeterminate.
//   - mid: Panel midpoint.
//   - radius: Panel half-width.
//   - scale: Positive grid units per unit of real value.
//   - scratch: Workspace allocator for this panel.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
panel :: proc(ds: []E, x: E, mid, radius: n.Q, scale: n.Z, scratch: mem.Allocator) -> n.Ball {
	output := context.allocator
	context.allocator = scratch
	c, h := n.enclosure(mid, scale), n.enclosure(radius, scale)
	domain := n.b_widen(c, n.b_max(h))
	if !numeric(ds[0], scale, x, domain).valid { return {} }
	h2 := n.b_mul(h, h, scale)
	result := n.point(n.Z{})
	for j := len(ds) - 1; j >= 0; j -= 1 {
		at_point := domain if j == len(ds) - 1 else c
		d := numeric(ds[j], scale, x, at_point)
		if !d.valid { return {} }
		result = n.b_add(n.b_mul(result, h2, scale), n.b_div_int(d, 2 * j + 1))
	}
	return copy_ball(n.b_mul(result, n.b_scale(h, n.integer(2)), scale), output)
}

// quadrature integrates by panel doubling with interval Taylor remainders and a fixed work ceiling.
//
// Mathematical definition:
//   Add panel enclosures until both endpoints round to the same decimal.
//
// Input parameters:
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
quadrature :: proc(args: []E) -> E {
	if len(args) != 5 ||
	   args[1].kind != .Symbol ||
	   args[2].kind != .Number ||
	   args[3].kind != .Number { return fail("expected quad(f,x,lo,hi,places)") }
	f, x := args[0], args[1]
	lo, hi := args[2].value, args[3].value
	digits := small(args[4], -1, work_limit(.quad_digits))
	if digits < 0 { return fail("expected decimal places within :limit quad_digits") }
	if !smooth_formula(f, x) { return fail("quadrature needs a smooth supported real expression") }
	if n.cmp(lo, hi) == 0 { return intern(.Decimal, n.decimal(n.Z{}, digits)) }
	reverse := n.cmp(lo, hi) > 0
	if reverse { lo, hi = hi, lo }
	ds: [dynamic]E
	append(&ds, f)
	d := f
	// Raise the Taylor order along with the requested precision.
	order := min(128, max(16, 2 * ((digits + 3) / 4)))
	for j in 1 ..= order {
		d = derivative(d, x)
		if d.cost > 5000 || expansion_bound(d) > 1500 { return fail("quadrature derivative budget exceeded") }
		d = expand(div_e(d, int_e(j)))
		if engine().err != "" { return engine().bad }
		if j % 2 == 0 {
			append(&ds, d)
			if is_int(d, 0) { break }
		}
	}
	scale := n.power(n.integer(10), digits + 18)
	unit := n.power(n.integer(10), 18)
	arena: mem.Dynamic_Arena
	backing := engine().backing
	mem.dynamic_arena_init(&arena, backing, backing)
	defer mem.dynamic_arena_destroy(&arena)
	scratch := mem.dynamic_arena_allocator(&arena)
	panels := work_limit(.panels)
	for count := 1;; count = min(2 * count, panels) {
		h := n.divide(n.minus(hi, lo), n.q(2 * count))
		total := n.point(n.Z{})
		for i in 0 ..< count {
			mid := n.plus(lo, n.times(n.q(2 * i + 1), h))
			v := panel(ds[:], x, mid, h, scale, scratch)
			mem.dynamic_arena_reset(&arena)
			total = n.b_add(total, v)
			if !total.valid { break }
		}
		if !total.valid {
			if count == panels { break }
			continue
		}
		if reverse { total = n.b_neg(total) }
		u, v := n.directed(total.lo, unit, .Nearest), n.directed(total.hi, unit, .Nearest)
		if n.compare(u, v) == 0 { return intern(.Decimal, n.decimal(u, digits)) }
		if count == panels { break }
	}
	return fail("quadrature could not certify these digits within :limit panels")
}
