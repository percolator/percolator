#!/usr/bin/env python3
"""Release notes of a release tag, from src/ChangeLog.

  release_notes.py <tag> [<owner/repository>]

Checks that <tag> is rel-X-YY or rel-X-YY-ZZ and that its version is the
one of CommonCMake.txt, and prints the section of that version in
src/ChangeLog (vX.YY or vX.YY.Z) as Markdown on stdout: without the line
of the version, a line that ends with a colon (such as "Fixes:") as a
heading, a bullet and an indented line as they are, any other line as a
paragraph, and at the end a link to src/ChangeLog at the tag. The link
goes to <owner/repository>, by default $GITHUB_REPOSITORY or else
percolator/percolator. Run from the top of the source tree, as
.github/workflows/release.yml does.

Python standard library only. Exits with status 1, and prints nothing on
stdout, if the tag is of another form, its version differs from
CommonCMake.txt, or src/ChangeLog has no section of it or an empty one.
"""

import os
import re
import sys

TAG = re.compile(r"rel-([0-9]{1,9})-([0-9]{1,9})(?:-([0-9]{1,9}))?")
CMAKE_VERSION = re.compile(r'^\s*set\(CPACK_PACKAGE_VERSION_(MAJOR|MINOR|PATCH) "([0-9]+)"\)', re.MULTILINE)
SECTION = re.compile(r"v([0-9]+)\.([0-9]+)(?:\.([0-9]+))?")


def name(version):
    """4.00 or 4.00.3, as in src/ChangeLog."""
    major, minor, patch = version
    return f"{major}.{minor:02d}" + (f".{patch}" if patch else "")


def fail(message):
    print(f"release_notes.py: {message}", file=sys.stderr)
    sys.exit(1)


def tag_version(tag):
    match = TAG.fullmatch(tag)
    if not match:
        fail(f"{tag} is not a tag rel-X-YY or rel-X-YY-ZZ")
    return tuple(int(part or 0) for part in match.groups())


def cmake_version(path="CommonCMake.txt"):
    with open(path, encoding="utf-8") as cmake:
        found = CMAKE_VERSION.findall(cmake.read())
    parts = dict(found)
    if len(found) != 3 or set(parts) != {"MAJOR", "MINOR", "PATCH"}:
        fail(f"{path} does not set CPACK_PACKAGE_VERSION_MAJOR, _MINOR and _PATCH once each")
    return tuple(int(parts[key]) for key in ("MAJOR", "MINOR", "PATCH"))


def section(version, path="src/ChangeLog"):
    """The lines of the section of version, without its first line."""
    lines = None
    with open(path, encoding="utf-8") as changelog:
        for line in changelog:
            line = line.rstrip()
            match = SECTION.fullmatch(line)
            if match:
                if lines is not None:
                    break
                if tuple(int(part or 0) for part in match.groups()) == version:
                    lines = []
            elif lines is not None:
                lines.append(line)
    if lines is None:
        fail(f"{path} has no section v{name(version)}")
    if not any(lines):
        fail(f"the section v{name(version)} of {path} is empty")
    return lines


def escape(line):
    """Escapes, outside `code`, what Markdown would take for HTML or emphasis:
    <, \\, a * other than the one of a bullet, and a _ that is not inside a
    word, so that <vector> stays visible and (branch-*) ... (rel-*) is not
    set in italics."""
    match = re.match(r"\s*[*-] ", line)
    start = match.end() if match else 0
    parts = re.split(r"(`[^`]*`)", line[start:])
    for i in range(0, len(parts), 2):
        part = re.sub(r"([\\<*])", r"\\\1", parts[i])
        parts[i] = re.sub(r"(?<![A-Za-z0-9])_|_(?![A-Za-z0-9])", r"\\_", part)
    return line[:start] + "".join(parts)


def markdown(lines):
    """Headings and paragraphs separated by blank lines, lists kept together,
    fenced code (```) as it is."""
    out = []
    in_list = False
    in_code = False
    for line in lines:
        if line.lstrip().startswith("```"):
            in_code = not in_code
            out.append(line)
            continue
        if in_code:
            out.append(line)
            continue
        line = escape(line)
        if not line:
            in_list = False
            out.append("")
        elif line.startswith(("* ", "- ")) or (in_list and line[0].isspace()):
            if not in_list:
                out.append("")
            in_list = True
            out.append(line)
        else:
            in_list = False
            if line.endswith(":"):
                out += ["", f"## {line[:-1]}", ""]
            else:
                out += ["", line, ""]
    text = re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip()
    return text + "\n"


def main():
    if len(sys.argv) not in (2, 3):
        fail("usage: release_notes.py <tag> [<owner/repository>]")
    tag = sys.argv[1]
    repository = (sys.argv[2] if len(sys.argv) == 3
                  else os.environ.get("GITHUB_REPOSITORY") or "percolator/percolator")
    version = tag_version(tag)
    if version != cmake_version():
        fail(f"tag {tag} is version {name(version)}, but CommonCMake.txt "
             f"gives {name(cmake_version())}")
    notes = markdown(section(version))
    notes += ("\nThe complete list of changes is in "
              f"[src/ChangeLog](https://github.com/{repository}/blob/{tag}/src/ChangeLog).\n")
    sys.stdout.write(notes)


if __name__ == "__main__":
    main()
