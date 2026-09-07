#!/usr/bin/env python3
"""
Validate the AI content overlay against the real documentation sources.

The AI build does not copy files: conf.py replaces a usersguide page's *source
text* at read time with the matching file from tools/docAI/ai_content/, while
the set of documents Sphinx knows about still comes from documentation/sphinx/.
So every toctree entry written into an overlay must resolve to a document that
actually exists in the real tree.

That invariant breaks quietly. Several usersguide pages under tutorials/ are
generated at build time and are gitignored, yet their AI counterparts are
committed — so the generated source moves on while the overlay stays frozen,
and the AI build renders a page pointing at documents that were removed. The
standard build is unaffected, so nothing surfaces locally, and CI consumes the
committed overlay without ever running doc_ai.py.

Run from the repository root:
  python3 tools/docAI/check_ai_content.py [--strict]

Exit status is 1 when broken references are found and --strict is given.
"""

import argparse
import re
import sys
from pathlib import Path

_SCRIPT_DIR = Path(__file__).parent.resolve()
REPO_ROOT = _SCRIPT_DIR.parent.parent.resolve()

SPHINX_SRC = REPO_ROOT / "documentation" / "sphinx"
AI_USERSGUIDE = _SCRIPT_DIR / "ai_content" / "documentation" / "sphinx" / "usersguide"

DOC_SUFFIXES = (".rst", ".md")

_RST_TOCTREE_RE = re.compile(r'^(\s*)\.\. toctree::\s*$')
_MYST_TOCTREE_RE = re.compile(r'^(\s*)(?:`{3,}|:{3,})\{toctree\}\s*$')
_FENCE_CLOSE_RE = re.compile(r'^\s*(?:`{3,}|:{3,})\s*$')


def _toctree_entries(text: str) -> list[str]:
    """
    Return the document paths listed in a page's toctree blocks.

    Indentation is tracked properly rather than scanning until the next blank
    line: a loose parser would pick up ordinary prose following the directive
    and report it as a missing document, and this check is allowed to fail a
    build, so false positives matter more than missed ones.
    """
    entries: list[str] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        rst = _RST_TOCTREE_RE.match(lines[i])
        myst = _MYST_TOCTREE_RE.match(lines[i])
        if not rst and not myst:
            i += 1
            continue

        base_indent = len((rst or myst).group(1))
        i += 1
        while i < len(lines):
            raw = lines[i]
            stripped = raw.strip()
            if myst and _FENCE_CLOSE_RE.match(raw):
                i += 1
                break
            if not stripped:                      # blank lines are allowed inside
                i += 1
                continue
            indent = len(raw) - len(raw.lstrip())
            if not myst and indent <= base_indent:  # dedent ends an RST directive
                break
            if stripped.startswith(":"):          # directive option
                i += 1
                continue
            entries.append(stripped)
            i += 1
    return entries


def _entry_target(entry: str) -> str | None:
    """Extract the document path from a toctree entry, or None if unresolvable."""
    m = re.match(r'^.*<([^>]+)>$', entry)         # "Title <path>"
    target = m.group(1).strip() if m else entry.strip()
    if not target:
        return None
    if target.startswith(("http://", "https://", "mailto:")):
        return None
    if "*" in target or "?" in target:            # :glob: pattern
        return None
    if target == "self":
        return None
    return target


def _resolves(target: str, source_page: Path) -> bool:
    """
    True if `target`, as written on `source_page`, names a real document.

    Sphinx resolves a leading '/' against the source root and everything else
    against the directory of the page holding the toctree.
    """
    if target.startswith("/"):
        base = SPHINX_SRC / target.lstrip("/")
    else:
        base = source_page.parent / target

    for suffix in DOC_SUFFIXES:
        if base.with_suffix(suffix).is_file():
            return True
        if (base / f"index{suffix}").is_file():
            return True
    return False


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Check ai_content toctree entries resolve to real documents"
    )
    parser.add_argument("--strict", action="store_true",
                        help="Exit 1 when broken references are found")
    args = parser.parse_args()

    if not AI_USERSGUIDE.exists():
        print(f"AI content overlay not found at {AI_USERSGUIDE} — nothing to check.")
        return 0

    overlays = sorted(
        p for p in AI_USERSGUIDE.rglob("*")
        if p.is_file() and p.suffix in DOC_SUFFIXES
    )

    problems: list[tuple[Path, str, str]] = []
    orphans: list[Path] = []
    checked_entries = 0

    for overlay in overlays:
        rel = overlay.relative_to(_SCRIPT_DIR / "ai_content" / "documentation" / "sphinx")
        source_page = SPHINX_SRC / rel

        # An overlay whose source page is gone is never read by Sphinx, so it
        # cannot break the build — but it is dead weight and a sign of drift.
        if not source_page.is_file():
            orphans.append(rel)
            continue

        # Compare against the source page rather than judging the overlay alone.
        # Two things make an absolute check wrong here: part of the document set
        # (cppapi/generated/) is a build artifact that gets rewritten midway
        # through the pipeline, so a lone check run at the wrong moment sees
        # files that briefly do not exist; and an entry inherited unchanged from
        # the source is a source problem the standard build shares, not overlay
        # drift. Reporting only what the overlay breaks *and the source does not*
        # isolates the actual drift and is immune to both.
        source_broken = {
            t for t in (
                _entry_target(e)
                for e in _toctree_entries(source_page.read_text(encoding="utf-8", errors="ignore"))
            )
            if t is not None and not _resolves(t, source_page)
        }

        for entry in _toctree_entries(overlay.read_text(encoding="utf-8", errors="ignore")):
            target = _entry_target(entry)
            if target is None:
                continue
            checked_entries += 1
            if not _resolves(target, source_page) and target not in source_broken:
                problems.append((rel, entry, target))

    print(f"Checked {len(overlays)} AI overlay pages, {checked_entries} toctree entries.")

    if orphans:
        print(f"\n{len(orphans)} overlay page(s) with no corresponding source "
              f"(never rendered; safe to delete):")
        for rel in orphans[:20]:
            print(f"  {rel}")
        if len(orphans) > 20:
            print(f"  ... and {len(orphans) - 20} more")

    if problems:
        print(f"\nBROKEN: {len(problems)} toctree entr(ies) in the AI overlay do not "
              f"resolve to any document:")
        for rel, entry, target in problems:
            print(f"  {rel}")
            print(f"      entry  : {entry}")
            print(f"      target : {target}  (no {'/'.join(DOC_SUFFIXES)} file)")
        print("\nThe AI build renders these pages with dangling references while the "
              "standard build is unaffected.")
        print("Regenerate the overlay with:  python3 tools/docAI/doc_ai.py --mode guide "
              "--output-dir tools/docAI/ai_content")
        return 1 if args.strict else 0

    print("All AI overlay toctree entries resolve.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
