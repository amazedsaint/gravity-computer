"""Check the repository's GitHub math delimiters, tables and TeX grouping.

Run with no arguments for all Markdown pages, or pass explicit paths. This
uses Python's standard library. It catches markup damage before rendering.
It does not evaluate TeX macros, render images or check mathematical claims.
"""
from pathlib import Path
import argparse
import json
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
FENCE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")
SPAN = re.compile(r"\$`([^`$]*)`\$|(`+).*?\2")
TEX = re.compile(r"\\(begin|end)\{([^{}]+)\}|\\(left|right)\b|\\[a-zA-Z]+|\\.|[{}]")


def check_tex(source):
    if not source.strip():
        raise ValueError("empty formula")
    if "`" in source or "$" in source:
        raise ValueError("nested math or code delimiters")
    if re.search(r"(?<!\\)%", source):
        raise ValueError(r"escape percent signs with \%")
    if any(line.endswith(r"\\") for line in source.splitlines()):
        raise ValueError(r"use \\[2pt] at a line break to avoid GitHub adding a backslash")
    stack = []
    for token in TEX.finditer(source):
        word = token[0]
        if token[1] == "begin":
            stack.append(r"\end{" + token[2] + "}")
        elif token[3] == "left":
            stack.append(r"\right")
        elif word == "{":
            stack.append("}")
        elif word == "}" or token[1] == "end" or token[3] == "right":
            if not stack or stack.pop() != word:
                raise ValueError(f"mismatched {word}")
    if stack:
        raise ValueError(f"missing {stack[-1]}")


def expressions(path):
    """Yield (line, display, TeX), skipping shell examples and other code."""
    lines = path.read_text(encoding="utf-8").splitlines()
    fence = None
    body = []
    table = None
    for i, line in enumerate(lines, 1):
        try:
            opening = FENCE.match(line)
            if fence:
                if line.strip() == fence:
                    fence = None
                    if math:
                        if i < len(lines) and lines[i].strip():
                            raise ValueError("add a blank line after the math block")
                        source = "\n".join(body)
                        check_tex(source)
                        yield start, True, source
                elif math:
                    body.append(line)
                continue
            if opening:
                fence, info = opening[1], opening[2].strip()
                start, math, body, table = i, info.lower() == "math", [], None
                if math and (fence != "```" or info != "math"):
                    raise ValueError("use a ```math fence")
                if math and i > 1 and lines[i-2].strip():
                    raise ValueError("add a blank line before the math block")
                continue
            # GFM may split a row on a vertical bar even inside a code span.
            is_row = line.lstrip().startswith("|")
            for span in SPAN.finditer(line):
                if span[1] is not None:
                    if is_row and "|" in span[1]:
                        raise ValueError(r"use \lvert and \rvert inside tables")
                    if "<" in span[1] or ">" in span[1]:
                        raise ValueError(r"use \lt and \gt to avoid entity escaping in inline TeX")
                    check_tex(span[1])
                    yield i, False, span[1]
            prose = SPAN.sub("", line)
            if re.search(r"(?<!\\)\$|\\[()\[\]]", prose):
                raise ValueError("use $`...`$ for inline math or a ```math block")
            count = len(re.findall(r"(?<!\\)\|", line)) if is_row else None
            if table is not None and is_row and count != table:
                raise ValueError("table column count changed")
            table = count
        except ValueError as exc:
            raise ValueError(f"{path}:{i}: {exc}") from exc
    if fence:
        raise ValueError(f"{path}:{start}: unclosed code fence")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", type=Path)
    parser.add_argument("--json", action="store_true", help="export formulas for a local renderer")
    args = parser.parse_args()
    paths = args.paths or sorted(p for p in (ROOT/"tools/math-source").rglob("*.md.in")
                                 if not any(x.startswith(".") or x == "node_modules"
                                            for x in p.relative_to(ROOT).parts))
    if not paths:
        sys.exit("No Markdown pages found.")
    equations = []
    for path in paths:
        try:
            for line, display, tex in expressions(path):
                name = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
                equations.append(dict(file=str(name), line=line, display=display, tex=tex))
        except ValueError as exc:
            sys.exit(str(exc))
    if args.json:
        print(json.dumps(equations))
    else:
        n = sum(e["display"] for e in equations)
        print(f"Math markup passed for {len(paths)} pages, {len(equations)-n} inline and {n} display formulas.")


if __name__ == "__main__":
    main()
