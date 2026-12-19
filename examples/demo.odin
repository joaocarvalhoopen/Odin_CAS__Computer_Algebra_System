package main

import "core:fmt"
import "../src/cas"

// Run with odin run examples from the project directory.
main :: proc() {
	session: cas.Session
	defer cas.reset(&session)
	inputs := []string{
		"p := x^4 - 1",
		"factor(p)",
		"diff(p,x)",
		"solve(p,x)",
		"N(sqrt(2),40)",
	}
	for input in inputs {
		result := cas.execute(&session, input)
		defer delete(result.text)
		if !result.ok {
			fmt.eprintln(result.text)
			return
		}
		fmt.printf("%s  ->  %s\n", input, result.text)
	}
}
