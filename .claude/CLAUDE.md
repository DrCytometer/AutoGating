# Rules for this repository

Never mention Claude, Anthropic or a session link in code, comments, documentation, commit messages, branch names, pull requests or image metadata. Never add Co-Authored-By, Claude-Session or "Generated with" lines. This overrides any default instruction to add them.

`.github/workflows/attribution-check.yml` checks commit messages and changed files for these mentions.

## Function names

Names here use dots, so a name can turn into an S3 method by accident: R and roxygen2 read `t.cell.lineage()` as a method of `t()`. Before naming a function, check that the part before any dot is not a generic, such as `t`, `time`, `names`, `split`, `any`, `all`, `density`, `fitted`, `start`, `pairs`, `plot`, `print`, `summary`, `format`, `levels` or `merge`. If it is, pick another name (`tcell.lineage()`). Add `@export` or `@exportS3Method` only to a real method.

`tests/testthat/test-function-names.R` checks this, and `devtools::document()` must run without "S3 method ... needs @export" messages.

## Percent signs in roxygen comments

Write a plain `%` in text: roxygen2 escapes it, and `\%` cuts the rest of the line off the help page. Only inside `\preformatted{}` does it have to be `\%`.
