#!/usr/bin/env python3
"""Check templates/*.html.jinja for artisanal-HTML style violations.

Enforces the subset of the "handwritten artisanal HTML" style that is
mechanically checkable: no optional closing tags, no default
type=text/css|text/javascript, no redundant html/head/body wrappers, and no
unnecessarily quoted single-token attribute values.

Does not touch anything inside {{ }} or {% %} Jinja delimiters. Run with no
args to check all templates/*.html.jinja; exits non-zero if any violation is
found.
"""

import re
import sys
from pathlib import Path

TEMPLATES_DIR = Path(__file__).parent

OPTIONAL_CLOSING_TAGS = [
    "li", "dt", "dd", "p", "tr", "td", "th",
    "colgroup", "col", "thead", "tbody", "tfoot", "option", "optgroup",
]
CLOSING_TAG_RE = re.compile(
    r"</(" + "|".join(OPTIONAL_CLOSING_TAGS) + r")\s*>", re.IGNORECASE
)
# <html lang=en> as the first line is the sanctioned document template opener
# (it carries the lang attribute); everything else - closing tags, and bare
# opening <head>/<body> - is redundant per the artisanal-HTML doc template.
REDUNDANT_WRAPPER_RE = re.compile(
    r"</(html|head|body)\s*>|<(head|body)\b[^>]*>", re.IGNORECASE
)
DEFAULT_TYPE_RE = re.compile(
    r'type\s*=\s*["\']?text/(css|javascript)["\']?', re.IGNORECASE
)

TAG_SPAN_RE = re.compile(r"<[^>]+>")
JINJA_SPAN_RE = re.compile(r"\{\{.*?\}\}|\{%.*?%\}")
QUOTED_ATTR_RE = re.compile(r'(\w[\w-]*)\s*=\s*"([^"\s=<>`{}]+)"')


def find_violations(text, filename):
    violations = []
    for lineno, line in enumerate(text.splitlines(), start=1):
        for m in CLOSING_TAG_RE.finditer(line):
            violations.append((lineno, f"optional closing tag {m.group(0)!r}"))
        for m in REDUNDANT_WRAPPER_RE.finditer(line):
            violations.append((lineno, f"redundant wrapper tag {m.group(0)!r}"))
        for m in DEFAULT_TYPE_RE.finditer(line):
            violations.append((lineno, f"default type attribute {m.group(0)!r}"))

        for tag_match in TAG_SPAN_RE.finditer(line):
            tag = tag_match.group(0)
            if JINJA_SPAN_RE.search(tag):
                continue
            for m in QUOTED_ATTR_RE.finditer(tag):
                attr, value = m.group(1), m.group(2)
                if attr.lower() == "type":
                    continue
                violations.append(
                    (lineno, f"unnecessarily quoted attribute {attr}=\"{value}\"")
                )
    return violations


def main():
    paths = sys.argv[1:] or sorted(TEMPLATES_DIR.glob("*.html.jinja"))
    had_violations = False
    for path in paths:
        path = Path(path)
        text = path.read_text()
        for lineno, message in find_violations(text, path.name):
            had_violations = True
            print(f"{path}:{lineno}: {message}")
    if had_violations:
        return 1
    print(f"OK: {len(paths)} template(s) clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
