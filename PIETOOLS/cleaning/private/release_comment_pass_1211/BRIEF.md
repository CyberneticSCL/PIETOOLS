# Release comment pass for the beta – 12/11/2026

Maintainer, 12/11/2026: beta release Sunday 12/13; "The comments need cleaning again, obviously since
several sessions have added comments"; pass scheduled for 18:53 after the usage reset.

Repository `C:\Users\mpeet\OneDrive\Documents\GitHub\PIETOOLS` (toolbox `PIETOOLS/`), branch ndopvar at
b21a58ee (= origin). Git Bash: use `git -C <repo>`, absolute paths, never `cd`.

## Scope

`lists/group_<g>.tsv`: release .m files changed since 2d9bc49f (11/21 23:22, the base of the last pass);
columns: change (A added, M modified, R renamed), status (new / 2025), path, path before the rename.
Status: key @class/method (else basename) present in origin/PIETOOLS-2025 = 2025; renamed files keep the
status of their name before the rename; PIESOS is all new.

| group | folders | files |
|---|---|---|
| a | PIESOS | 220 new |
| b | PIETOOLS_examples | 32 new, 55 2025 |
| c | sopvar | 106 new |
| d | executives, lpi_programming, settings | 67 new, 28 2025 |
| e | parser, converters, GUI | 18 new, 39 2025 |
| f | PIESIM, root scripts, PIETOOLS_demos (not cuadmm, lowrank_2d_stability) | 8 new, 25 2025 |

## Rules – read first

`../release_comment_pass/BRIEF.md` and `RESUME.md` (rules of the 11/19 pass, from
`PIETOOLS_documentation/for_developers.txt`, "Special Rules for public releases"), and
`../comment_pass_1121/BRIEF.md` with `REVIEW.md` (section "Rules decided in the pass"). In short:

- **New files:** no developer notes. Delete the dated log entries after the 'Initial coding' line, every
  column-77 marker, every (was) line and commented-out development code. Keep: the header (what the
  function does, formulas, INPUT, OUTPUT), the license block, authors/contact, the 'Initial coding' line.
- **2025 files:** keep ONE note `% <initials>, <date>: Changes since PIETOOLS 2025: ...` (at most about 9
  lines). Fold the entries added since 11/21 into it (what changed in the content; no rename-only
  content), date 12/11/2026, initials = authors of the content changes since 2025 (`git log -w`, not
  imports or moves). Markers of lines changed since 2025 carry that same initials and date at column 77;
  (was) lines of 2025 code stay; other dated notes go.
- **Everywhere:** every function and subfunction has a header; every step of the body is commented; no
  run of 20 or more code lines without a comment (`runs.awk`); comments say what the code does, terse;
  no references to records (cleaning/), external documents, other sessions or agents, test numerics,
  or dates other than the log; no rename-only notes (maintainer, 11/29).
- **Other authors' files** (DJ, DB, YP, Dan Braghini, SS, AT, CR): the release rules only – no restyle
  of their prose, no code change.
- **Never:** change code (comments only); change line endings; mention PIETOOLS in SOSTOOLS400; edit a
  file with uncommitted changes of another session (`git -C <repo> diff --quiet -- <file>` before
  editing; if dirty, skip it and list it as deferred); edit the file-title version tag (`% X.m
  PIETOOLS 2025` and the like): left for the maintainer's decision.
- Do not stage, commit or push. Do not run tests or examples.

## Checks – every edited file, before reporting

- `../release_comment_pass/codeident.sh` (read its header): code with comments removed identical to
  HEAD – OK for every file.
- `../release_comment_pass/runs.awk`: no run of 20 or more uncommented code lines.
- 2025 files: `../comment_pass_1121/cpass.pl check` (single note, markers tagged, at column 77).
- At the end, one MATLAB parse check of your edited files with `../release_comment_pass/syntax_check.m`
  (`"/c/Program Files/MATLAB/R2025b/bin/matlab.exe" -sd <your scratch folder> -batch "..."`, under 20
  minutes).

## Record

`ledger_<g>.md` in this folder: per file what was done; deferred files; candidate bugs seen (not fixed);
questions for the maintainer. Final reply to the coordinator: at most 200 words – files done, deferred,
check results (codeident OK n of n, runs, cpass, parse), open questions.
