package cas

import n "../num"
import "core:mem"

Root_Interval :: struct {
	lo, hi: n.Q,
}
Dyadic_Panel :: struct {
	lo, hi, den: n.Z,
	left, right: int,
}

// panel_signs evaluates Sturm data with short-lived arithmetic that belongs to a reusable arena.
//
// Mathematical definition:
//   The variation count ignores zero entries in the Sturm chain.
//
// Input parameters:
//   - chain: Sturm chain with integral coefficients.
//   - x: Reduced rational number.
//   - full: Also compute the full variation count.
//   - scratch: Workspace allocator for this panel.
//
// Output parameters:
//   None.
//
// Return values:
//   The sign and optionally the variation count.
panel_signs :: proc(chain: []Poly, x: n.Q, full: bool, scratch: mem.Allocator) -> (int, int) {
	context.allocator = scratch
	s := sign_at(chain[0], x)
	return s, variations(chain, x) if full else 0
}

// root_intervals bisects using dyadic integers until every closed bracket has a certified width.
// The pending stack contains only intervals with positive variation difference.
//
// Mathematical definition:
//   V(lo)-V(hi) counts distinct roots in (lo,hi].
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   Certified disjoint-root brackets in increasing order.
root_intervals :: proc(p: Poly, scale: n.Z) -> []Root_Interval {
	if len(p) < 2 { return nil }
	if len(p) - 1 > work_limit(.root_degree) { exceeded(.root_degree); return nil }
	chain := sturm(p)
	right := root_bound(p)
	left := n.opposite(right)
	pending: [dynamic]Dyadic_Panel
	append(
		&pending,
		Dyadic_Panel{left.n, right.n, n.integer(1), variations(chain, left), variations(chain, right)},
	)
	intervals: [dynamic]Root_Interval
	scratch: mem.Dynamic_Arena
	mem.dynamic_arena_init(&scratch, engine().backing, engine().backing)
	defer mem.dynamic_arena_destroy(&scratch)
	alloc := mem.dynamic_arena_allocator(&scratch)
	for len(pending) > 0 && engine().err == "" {
		panel := pop(&pending)
		if panel.left <= panel.right { continue }
		min_width := n.mul(n.sub(panel.hi, panel.lo), scale)
		ls, _ := panel_signs(chain, {panel.lo, panel.den}, false, alloc)
		rs, _ := panel_signs(chain, {panel.hi, panel.den}, false, alloc)
		for {
			if engine().steps >= work_limit(.steps) { exceeded(.steps); return nil }
			engine().steps += 1
			mem.dynamic_arena_reset(&scratch)
			single := panel.left - panel.right == 1
			if single && rs == 0 {
				x := n.ratio(panel.hi, panel.den)
				append(&intervals, Root_Interval{x, x})
				break
			}
			if single && ls != 0 && n.compare(panel.den, min_width) >= 0 {
				append(&intervals, Root_Interval{n.ratio(panel.lo, panel.den), n.ratio(panel.hi, panel.den)})
				break
			}
			mid := n.add(panel.lo, panel.hi)
			panel.den = n.shift(panel.den, 1)
			panel.lo = n.shift(panel.lo, 1); panel.hi = n.shift(panel.hi, 1)
			s, vm := panel_signs(chain, {mid, panel.den}, !single || ls == 0, alloc)
			if single && ls != 0 {
				vm = panel.left if s == ls else panel.right
			}
			if vm == panel.left {
				panel.lo = mid
				ls = s
			} else {
				if vm > panel.right {
					append(&pending, Dyadic_Panel{mid, panel.hi, panel.den, vm, panel.right})
				}
				panel.hi = mid; rs = s; panel.right = vm
			}
		}
	}
	return intervals[:]
}

// real_algebraic_value encloses an indexed real root or a finite logarithmic sum over entirely real roots.
//
// Mathematical definition:
//   Treat the real indices as increasing real roots and use local real logarithms in a real sum.
//
// Input parameters:
//   - a: Symbolic expression.
//   - scale: Positive grid units per unit of real value.
//   - variable: Optional free variable for interval substitution.
//   - argument: Enclosure for the free variable.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
real_algebraic_value :: proc(a: E, scale: n.Z, variable: E, argument: n.Ball) -> n.Ball {
	coeffs := a.args[0]
	if coeffs.kind != .List || len(coeffs.args) < 2 { return {} }
	p := zeros(len(coeffs.args))
	for v, i in coeffs.args {
		if v.kind != .Number { return {} }
		p[i] = v.value
	}
	if n.zero(p[len(p) - 1].n) { return {} }
	intervals := root_intervals(p, n.shift(scale, 6))
	if engine().exhausted != "" { return {} }
	if a.name == "rootof" {
		index := small(a.args[1], 0, len(intervals))
		if index < 1 { return {} }
		root := intervals[index - 1]
		return {n.enclosure(root.lo, scale).lo, n.enclosure(root.hi, scale).hi, true}
	}
	if len(intervals) != len(p) - 1 || a.args[1].kind != .List { return {} }
	t := numeric(a.args[2], scale, variable, argument)
	weights := a.args[1].args
	result := n.point(n.Z{})
	for root in intervals {
		alpha := n.Ball{n.enclosure(root.lo, scale).lo, n.enclosure(root.hi, scale).hi, true}
		w := n.point(n.Z{})
		for i := len(weights) - 1;
		    i >= 0;
		    i -= 1 { w = n.b_add(n.b_mul(w, alpha, scale), numeric(weights[i], scale, variable, argument)) }
		d := n.b_sub(t, alpha)
		if n.contains_zero(d) { return {} }
		if d.hi.negative { d = n.b_neg(d) }
		result = n.b_add(result, n.b_mul(w, n.b_ln(d, scale), scale))
	}
	return result
}
