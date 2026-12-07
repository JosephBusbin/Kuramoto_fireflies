"""Check that the LaTeX in this repository's markdown actually renders on GitHub.

Three rounds of "the dollar signs are showing" went into this file. Each round had a
different cause, and the check written after round two could not have caught round
three, so the rules below are the ones verified against what github.com actually
renders -- not against what a LaTeX compiler would accept.

  A. An inline span will not open when the character before its "$" is a letter, a
     digit or a hyphen. "finite $N$" renders; "finite-$N$" prints its dollars. When a
     span fails to open, every later "$" in the block re-pairs offset by one, so a
     single bad span corrupts correct spans downstream -- which is why this looks
     like scattered damage rather than one fault.

  B. The spacing macros "\\," "\\;" and "\\!" are not supported. They come out as a
     literal comma, semicolon and exclamation mark inside the equation.

  C. "\\%" is dropped silently. "$22\\%$ low" renders as "22 low". This one is the
     worst of the three, because the sentence still reads as English and only the
     number is wrong. Write the percent sign outside the math instead.

  D. Odd inline-"$" parity on a line, and "$" inside a heading. Round two's rules,
     kept because they are cheap.

Code spans and fenced code blocks are exempt: a literal "$" is fine there.

Usage:  python check_markdown_math.py [path ...]
Exit 0 if every file is clean, 1 otherwise.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

BAD_MACROS = ("\\,", "\\;", "\\!", "\\%")
# A "$" is a safe opener after whitespace, start of line, or an opening bracket.
UNSAFE_BEFORE = re.compile(r"[A-Za-z0-9-]")
INLINE_CODE = re.compile(r"`[^`]*`")


def tracked_markdown(root: Path) -> list[Path]:
    """Every tracked .md file, or every .md file if this is not a git checkout."""
    try:
        out = subprocess.run(["git", "ls-files", "*.md"], cwd=root, check=True,
                             capture_output=True, text=True).stdout
        files = [root / line for line in out.splitlines() if line.strip()]
        if files:
            return files
    except (OSError, subprocess.CalledProcessError):
        pass
    return sorted(p for p in root.rglob("*.md") if ".git" not in p.parts)


def blank_code(line: str) -> str:
    """Replace inline code spans with spaces, keeping every column in place."""
    return INLINE_CODE.sub(lambda m: " " * len(m.group(0)), line)


def dollar_positions(line: str) -> list[int]:
    """Columns of single "$" characters, with "$$" display delimiters skipped."""
    out, i = [], 0
    while i < len(line):
        if line[i] == "$":
            if i + 1 < len(line) and line[i + 1] == "$":
                i += 2
                continue
            out.append(i)
        i += 1
    return out


def check_file(path: Path) -> list[str]:
    problems: list[str] = []
    fenced = False
    for number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if raw.lstrip().startswith("```"):
            fenced = not fenced
            continue
        if fenced:
            continue
        line = blank_code(raw)
        where = f"{path.as_posix()}:{number}"

        for macro in BAD_MACROS:
            if macro in line:
                shown = "percent sign is dropped" if macro == "\\%" else "renders literally"
                problems.append(f"{where}: {macro!r} {shown}")

        columns = dollar_positions(line)
        if len(columns) % 2:
            problems.append(f"{where}: odd number of inline '$' ({len(columns)})")
        else:
            for column in columns[::2]:          # openers only
                if column and UNSAFE_BEFORE.match(line[column - 1]):
                    context = line[max(0, column - 12):column + 12].strip()
                    problems.append(
                        f"{where}: '$' opens after {line[column - 1]!r} "
                        f"and will not render -- ...{context}...")

        if raw.startswith("#") and "$" in line:
            problems.append(f"{where}: '$' in a heading (anchor hazard)")
    return problems


def main(argv: list[str]) -> int:
    root = Path(__file__).resolve().parent
    files = [Path(a) for a in argv[1:]] or tracked_markdown(root)
    problems: list[str] = []
    for path in files:
        problems.extend(check_file(path))

    for problem in problems:
        print(problem)
    print(f"\n{len(files)} markdown files checked, {len(problems)} problems found.")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
