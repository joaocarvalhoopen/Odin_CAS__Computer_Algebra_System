package tests

import "../src/cas"
import "core:fmt"
import "core:testing"

@(test)
linear_algebra :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"A:=[[1,2],[3,4]]", "[[1, 2], [3, 4]]"},
			{"det(A)", "-2"},
			{"det([])", "1"},
			{"A*inv(A)", "[[1, 0], [0, 1]]"},
			{"A^0", "[[1, 0], [0, 1]]"},
			{"charpoly(A,x)", "x^2 - 5 * x - 2"},
			{"eigenvalues([[2,1],[1,2]])", "[1, 3]"},
			{"eigenvectors([[2,1],[1,2]])", "[[1, [[-1, 1]]], [3, [[1, 1]]]]"},
			{"trace(A)", "5"},
			{"rank([[1,2],[2,4]])", "1"},
			{"nullspace([[1,2,3],[2,4,6]])", "[[-2, 1, 0], [-3, 0, 1]]"},
			{"det([[x,y],[a,b]])", "-a * y + b * x"},
			{"det([[0,1,1],[2,3,4],[5,6,7]])", "3"},
			{"linsolve(A,[2,3])", "[-1, 3/2]"},
			{"solve([x+y=5,x-y=1],[x,y])", "[3, 2]"},
			{"linsolve([x+y=1],[x,y])", "[-t1 + 1, t1]"},
			{"linsolve([x+y=1,x+y=2],[x,y])", "[]"},
			{"snf([[2,0],[0,3]])", "[[1, 0], [0, 6]]"},
			{"hnf([[2,4,4],[-6,6,12],[10,-4,-16]])", "[[2, 4, 4], [0, 6, 0], [0, 0, 12]]"},
			{"get(qr(A),1)*get(qr(A),2)", "[[1, 2], [3, 4]]"},
		},
	)
}

@(test)
matrix_invariants :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 1000 {
		mem_reset(&h)
		a, b, c, d :=
			int(random(&h) % 41) -
			20,
			int(random(&h) % 41) -
			20,
			int(random(&h) % 41) -
			20,
			int(random(&h) % 41) -
			20
		s: cas.Session
		defer cas.reset(&s)
		r := cas.execute(&s, fmt.aprintf("A:=[[%d,%d],[%d,%d]]", a, b, c, d))
		testing.expect(t, r.ok)
		det := cas.execute(&s, "det(A)")
		testing.expect_value(t, det.text, fmt.aprintf("%d", a * d - b * c))
		if a * d != b * c {
			v := cas.execute(&s, "A*inv(A)")
			testing.expect_value(t, v.text, "[[1, 0], [0, 1]]")
		}
		v := cas.execute(&s, "det(A*[[3,5],[-7,1]])-38*det(A)")
		testing.expect_value(t, v.text, "0")
		if i < 200 {
			for line in ([]string{"get(smith(A),2)*A*get(smith(A),3)-snf(A)", "get(hermite(A),2)*A-hnf(A)", "get(lu(A),1)*A-get(lu(A),2)*get(lu(A),3)"}) {
				tr := cas.execute(&s, line)
				testing.expectf(
					t,
					tr.ok && tr.text == "[[0, 0], [0, 0]]",
					"%s with %s gave %s",
					line,
					r.text,
					tr.text,
				)
			}
		}
	}
}

@(test)
ideals :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"G:=groebner([x*y-1,y^2-x],[x,y],grevlex)", "[x^2 - y, x * y - 1, y^2 - x]"},
			{"normal_form(spoly(get(G,1),get(G,2),[x,y],grevlex),G,[x,y],grevlex)", "0"},
			{"normal_form(spoly(get(G,1),get(G,3),[x,y],grevlex),G,[x,y],grevlex)", "0"},
			{"normal_form(spoly(get(G,2),get(G,3),[x,y],grevlex),G,[x,y],grevlex)", "0"},
			{"ideal_member(x^3-1,[x*y-1,y^2-x],[x,y])", "true"},
			{"ideal_member(x,[x*y-1,y^2-x],[x,y])", "false"},
			{"eliminate([x^2+y^2-1,x-y],[x,y])", "[y^2 - 1/2]"},
			{"solve_poly([x^2+y^2=5,x+y=3],[x,y])", "[[2, 1], [1, 2]]"},
		},
	)
}

@(test)
random_ideals :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 200 {
		mem_reset(&h)
		a, b := random(&h) % 24 + 1, random(&h) % 24 + 1
		line := fmt.aprintf(
			"normal_form(x^2*y^2-%d,groebner([x*y-%d,y^2-%d*x],[x,y]),[x,y])",
			a * a,
			a,
			b,
		)
		r := cas.calculate(line)
		testing.expect_value(t, r.text, "0")
	}
}
