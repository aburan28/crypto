2026-11-28 input scan attempt1 produced GP syntax errors with shell exit0. Raw stdout/stderr/exit retained. No curve or relation outcome was selected. The nested GP loop is rewritten with balanced block syntax under the exact same frozen p list, coefficient ranges and first-eligible rule. GP error marker and INPUT_OK sentinel are required. This amendment precedes attempt2.

Attempt2 also failed with GP's line-oriented parser treating multiline top-level `for` constructs separately. Its raw is retained. Attempt3 wraps the unchanged multiline scan in a GP function body and invokes it once. No curve or relation yield has been observed yet.

Attempt3 had no selected curve: GP did not execute a function call appended on the same line as its closing `};`, then the fixed-scan guard failed. No relation yield was observed. Attempt4 places the call on its own line, retaining the exact selection rule. Attempt3 raw remains preserved.
