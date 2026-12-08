"""Check that the LaTeX in this repository's markdown actually renders on GitHub.

Four rounds of "the dollar signs are showing" went into this file. Each round had a
different cause, and the check written after round two could not have caught round
three, so the rules below are the ones verified against what github.com actually
renders -- not against what a LaTeX compiler would accept. Round four was verified
against GitHub's own markdown renderer (the POST /markdown endpoint, which emits the
<math-renderer> elements the page later turns into equations), because the browser
pane would not run GitHub's client-side math script.

  A. An inline span will not open unless the character before its "$" is whitespace,
     the start of the line, "(" or "*". "finite $N$" renders; "finite-$N$" prints its
     dollars, and so does the second half of a range written "$0.86$--$0.89$" with an
     en dash. When a span fails to open, every later "$" in the block re-pairs offset
     by one, so a single bad span corrupts correct spans downstream -- which is why
     this looks like scattered damage rather than one fault.

  B. The spacing macros "\\," "\\;" and "\\!" are not supported. They come out as a
     literal comma, semicolon and exclamation mark inside the equation.

  C. "\\%" is dropped silently. "$22\\%$ low" renders as "22 low". This one is the
     worst of the three, because the sentence still reads as English and only the
     number is wrong. Write the percent sign outside the math instead.

  D. Odd inline-"$" parity on a line. An inline span may not cross a line break:
     "$\\tau \\propto\\n(\\hat K - 1)^{-1}$" renders nothing at all. Also "$" inside a
     heading, which does render but puts the dollars and the backslashes into the
     generated anchor id.

  F. A span will not close when the character after its "$" is a letter or a digit.
     "$\\mid$RHS$\\mid$" prints all four dollars. "%", "-" and a quote are fine.

  G. A literal "|" inside a span inside a table row splits the cell, and the whole
     table silently stops being a table -- it renders as one paragraph, with the
     math itself intact, so nothing on the page looks like a LaTeX fault. Write
     "\\mid" or "\\vert" instead. The same is true of a "|" inside a code span in a
     table row, where the cell is split and its tail dropped; there, escape it as
     "\\|", which is the one place a backslash survives inside code.

  E. Single-asterisk emphasis around math does not render: "*the first $K$ with
     $r > 0.25$*" prints every dollar inside it and then eats the next span on the
     way past. Double-asterisk bold is fine -- "**$r$ is not zero**" renders. The
     paragraph is the unit, not the line: the emphasis that caused this one opened
     on one line and closed on the next.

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
# A "$" is a safe opener only after whitespace, start of line, "(" or "*" (bold).
# Everything else -- a letter, a digit, a hyphen, an en dash -- stops it opening.
SAFE_BEFORE = re.compile(r"[\s(*]")
# ...and it will not close against a letter or a digit.  "$x$%" and "$N$-fold" work.
UNSAFE_AFTER = re.compile(r"[A-Za-z0-9]")
INLINE_CODE = re.compile(r"`[^`]*`")
LIST_BULLET = re.compile(r"^(\s*)\*(\s)")
LONE_STAR = re.compile(r"(?<!\*)\*(?!\*)")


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


def blank_math(line: str) -> str:
    """Blank what sits between paired "$", keeping the delimiters and the columns.

    Asterisks live inside equations too -- "r^{*2}" -- and they are not emphasis.
    """
    out = list(line)
    columns = dollar_positions(line)
    for opener, closer in zip(columns[::2], columns[1::2]):
        for i in range(opener + 1, closer):
            out[i] = " "
    return "".join(out)


def check_emphasis(lines: list[str], first_number: int, where: str) -> list[str]:
    """Flag single-asterisk emphasis that contains math, across a whole paragraph."""
    problems: list[str] = []
    text, numbers = [], []
    for offset, raw in enumerate(lines):
        line = blank_math(blank_code(LIST_BULLET.sub(r"\1 \2", raw)))
        text.append(line)
        numbers.extend([first_number + offset] * (len(line) + 1))
    joined = " ".join(text)
    stars = [m.start() for m in LONE_STAR.finditer(joined)]
    for opener, closer in zip(stars[::2], stars[1::2]):
        if "$" in joined[opener:closer]:
            line_number = numbers[opener] if opener < len(numbers) else first_number
            problems.append(
                f"{where}:{line_number}: single-asterisk emphasis around math will "
                f"not render -- ...{joined[opener:closer + 1].strip()[:60]}...")
    return problems


def check_file(path: Path) -> list[str]:
    problems: list[str] = []
    fenced = False
    paragraph: list[str] = []
    paragraph_start = 1
    for number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        is_fence = raw.lstrip().startswith("```")
        if is_fence or fenced or not raw.strip():
            if paragraph:
                problems.extend(
                    check_emphasis(paragraph, paragraph_start, path.as_posix()))
                paragraph = []
            if is_fence:
                fenced = not fenced
            continue
        if not paragraph:
            paragraph_start = number
        paragraph.append(raw)

        line = blank_code(raw)
        where = f"{path.as_posix()}:{number}"

        if raw.lstrip().startswith("|"):
            for cell in re.split(r"(?<!\\)\|", raw):
                if cell.count("`") % 2:
                    problems.append(
                        f"{where}: a code span crosses a table cell boundary, so an "
                        f"unescaped '|' inside it splits the row -- ...{cell.strip()[:30]}...")
                    break

        for macro in BAD_MACROS:
            if macro in line:
                shown = "percent sign is dropped" if macro == "\\%" else "renders literally"
                problems.append(f"{where}: {macro!r} {shown}")

        columns = dollar_positions(line)
        if len(columns) % 2:
            problems.append(f"{where}: odd number of inline '$' ({len(columns)})")
        else:
            for column in columns[::2]:          # openers only
                if column and not SAFE_BEFORE.match(line[column - 1]):
                    context = line[max(0, column - 12):column + 12].strip()
                    problems.append(
                        f"{where}: '$' opens after {line[column - 1]!r} "
                        f"and will not render -- ...{context}...")
            if raw.lstrip().startswith("|"):
                for opener, closer in zip(columns[::2], columns[1::2]):
                    if "|" in line[opener:closer]:
                        problems.append(
                            f"{where}: '|' inside math in a table row breaks the "
                            f"table -- ...{line[opener:closer + 1][:30]}...")
            for column in columns[1::2]:        # closers only
                after = line[column + 1] if column + 1 < len(line) else ""
                if after and UNSAFE_AFTER.match(after):
                    context = line[max(0, column - 12):column + 12].strip()
                    problems.append(
                        f"{where}: '$' closes before {after!r} "
                        f"and will not render -- ...{context}...")

        if raw.startswith("#") and "$" in line:
            problems.append(f"{where}: '$' in a heading (anchor hazard)")

    if paragraph:
        problems.extend(check_emphasis(paragraph, paragraph_start, path.as_posix()))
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
