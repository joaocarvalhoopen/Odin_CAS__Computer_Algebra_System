package main

import "cas"
import "core:bufio"
import "core:fmt"
import "core:io"
import "core:os"
import "core:strings"
import "core:time"

// process evaluates one line and prints diagnostics on the error stream.
//
// Mathematical definition:
//   One source line produces either a value or a diagnostic.
//
// Input parameters:
//   - session: Persistent calculator state.
//   - line: One input line.
//   - timing: Whether to print elapsed time.
//
// Output parameters:
//   Updated session state.
//
// Return values:
//   True if evaluation succeeded.
process :: proc(session: ^cas.Session, line: string, timing: bool) -> bool {
	start := time.tick_now()
	result := cas.execute(session, line)
	defer delete(result.text)
	if !result.ok {
		fmt.eprintln(result.text)
		return false
	}
	if result.text != "" { fmt.println(result.text) }
	if timing { fmt.eprintf("%.3f ms\n", time.duration_milliseconds(time.tick_since(start))) }
	return true
}

// shell accepts command arguments or a stream, with prompts only on terminals.
//
// Mathematical definition:
//   The same session evaluates successive input lines.
//
// Input parameters:
//   None.
//
// Output parameters:
//   None.
//
// Return values:
//   The command exit status.
shell :: proc() -> int {
	s: cas.Session
	defer cas.reset(&s)
	if len(os.args) > 1 {
		line := strings.join(os.args[1:], " ")
		defer delete(line)
		if line == "--help" || line == "-h" {
			fmt.println(cas.HELP)
			return 0
		}
		return 0 if process(&s, line, false) else 1
	}
	tty := os.is_tty(os.stdin)
	reader: bufio.Reader
	bufio.reader_init(&reader, io.to_reader(os.to_stream(os.stdin)))
	defer bufio.reader_destroy(&reader)
	history: [dynamic]string
	defer {
		for entry in history { delete(entry) }
		delete(history)
	}
	timing := false
	code := 0
	if tty { fmt.println("Odin CAS    :help for commands    :quit to exit") }
	for {
		if tty { fmt.print("cas> ") }
		input, err := bufio.reader_read_string(&reader, '\n')
		defer delete(input)
		line := strings.trim_space(input)
		if line == ":quit" || line == ":q" || line == ":exit" { break }
		if line == ":history" {
			for h, i in history { fmt.printf("%d  %s\n", i + 1, h) }
		} else if line == ":time" {
			timing = !timing
			fmt.println("timing on" if timing else "timing off")
		} else if line != "" {
			if tty { append(&history, strings.clone(line)) }
			if !process(&s, line, timing) && !tty { code = 1 }
		}
		if err != nil { break }
	}
	return code
}

// main returns a failing process status for invalid batch input.
//
// Mathematical definition:
//   Success maps to exit status zero.
//
// Input parameters:
//   None.
//
// Output parameters:
//   None.
//
// Return values:
//   None.
main :: proc() {
	if code := shell(); code != 0 {
		os.exit(code)
	}
}
