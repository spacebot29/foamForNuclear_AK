#==============================================================================*
# Imports

import filecmp
import os
import re
import shutil
import sys


#==============================================================================*
# Functions

def write_if_changed(path: str, text: str) -> None:
    """
    Write text only if it differs from the current file content, so that
    unchanged files keep their mtime and Sphinx skips re-reading them.
    """
    if os.path.exists(path):
        with open(path, "r") as f:
            if f.read() == text:
                return
    with open(path, "w") as f:
        f.write(text)


def camel_case_split(identifier):
    matches = re.finditer('.+?(?:(?<=[a-z])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])|$)', identifier)
    return(' '.join([m.group(0).capitalize() for m in matches]))


def getTitleFromMarkdown(text: str) -> str:
    for line in text.split('\n'):
        if (line[:2] == '# '):
            return(line[2:])
    return('')


def getTagsFromMarkdown(text: str, tutorialName: str) -> list[str]:
    for line in text.split('\n'):
        if ("Tags: " == line[:6]):
            tags = line[6:].replace('[![badge](', '').replace('.svg)]()', '').split()
            tags = [
                (
                    f"|{tutorialName}-{'-'.join(tag.split('badge/')[1].split('-')[:2])}-badge|",
                    f".. |{tutorialName}-{'-'.join(tag.split('badge/')[1].split('-')[:2])}-badge| image:: {tag}"
                )
                for tag in tags
            ]
            return(tags)
    return([])


def _parse_alltest_cases(alltest_path: str):
    """
    Parse tutorials/Alltest and return (all_cases, fast_cases).

    all_cases: list of case path strings from the main tutorials=() array.
    fast_cases: set of case path strings from the --fast override array.
    Entries from tutorials+=() (FMU conditional) are not included.
    """
    with open(alltest_path) as f:
        content = f.read()

    # Match only plain tutorials=( ... ) blocks, not tutorials+=(
    blocks = re.findall(r'(?<!\+)tutorials=\(\s*\n(.*?)\n\s*\)', content, re.DOTALL)

    def _extract_paths(block: str) -> list[str]:
        paths = []
        for line in block.split('\n'):
            line = line.strip().strip('"')
            if line and not line.startswith('#'):
                parts = line.split()
                if parts:
                    paths.append(parts[0])
        return paths

    all_cases  = _extract_paths(blocks[0]) if blocks else []
    fast_cases = set(_extract_paths(blocks[1])) if len(blocks) > 1 else set()
    return all_cases, fast_cases


def _gen_regression_rst(alltest_path: str) -> str:
    """Build the RST fragment listing all Alltest cases grouped by category."""
    all_cases, fast_cases = _parse_alltest_cases(alltest_path)

    _group_order = ['../tests', 'guidedCases', 'featureCases', 'reactorCases', 'offbeat']
    _group_titles = {
        '../tests':    'Unit tests',
        'guidedCases': 'Guided cases',
        'featureCases': 'Feature cases',
        'reactorCases': 'Reactor cases',
        'offbeat':     'OFFBEAT verification',
    }

    groups: dict[str, list[str]] = {k: [] for k in _group_order}
    for path in all_cases:
        key = path if path.startswith('../') else path.split('/')[0]
        if key not in groups:
            groups[key] = []
        groups[key].append(path)

    rst  = "The following cases are registered in the standard test suite.\n"
    rst += "Cases also included in the ``--fast`` subset are marked *(fast)*.\n"

    for key in _group_order:
        if not groups.get(key):
            continue
        title = _group_titles[key]
        rst += f"\n.. rubric:: {title}\n\n"
        for path in groups[key]:
            fast = " *(fast)*" if path in fast_cases else ""
            rst += f"- ``{path}``{fast}\n"

    return rst

#==============================================================================*


# Construct the correct path to the tutorials directory
tutorials_dir = os.path.abspath("tutorials")

# Destination base directory for documentation (relative to repo root)
docs_base_dir = os.path.abspath("documentation/sphinx/usersguide")
docs_tutorials_dir = os.path.join(docs_base_dir, "tutorials")

# Ensure the tutorials documentation directory exists
os.makedirs(docs_tutorials_dir, exist_ok=True)

# ── Accumulate table rows and badge definitions ───────────────────────────────

# Tables: header + rows (badges appended separately at the end)
_table_header = """\
.. raw:: html

   <input type="text" class="tableFilter" placeholder="Search...">

.. list-table::
    :widths: 50 50 20
    :header-rows: 1
    :class: wy-table-responsive filterable-table

    * - Title
      - Tags
      - Link
"""
rows_tutorials    = ""
rows_verification = ""
badges_tutorials    = ""
badges_verification = ""

# toctree entries for _gen_tutorials_toctree.rst (section indices)
cases_toctree_entries = ""

# toctree entries for _gen_verification_toctree.rst (direct case pages)
verif_toctree_entries = ""

# Track generated paths so stale pages (removed tutorials/sections) can be cleaned
expected_sections: set[str] = set()
expected_pages: set[str] = set()


def _process_case(
    case_name: str,
    case_path: str,
    docs_parent_path: str,
    section: str,
    sub_path: str | None = None,
    *,
    is_verification: bool = False,
) -> None:
    """
    Process one tutorial/verification case directory.

    Creates the Sphinx .md page, copies images, and appends a row to the
    appropriate table (tutorials or verification).

    sub_path: optional extra path segment between section and case_name that
    forms the :doc: path (e.g. "Verification" for offbeat/Verification/*).
    """
    global rows_tutorials, rows_verification, badges_tutorials, badges_verification

    readme_path = os.path.join(case_path, "README.md")
    case_rst_path = os.path.join(docs_parent_path, f"{case_name}.md")
    expected_pages.add(os.path.abspath(case_rst_path))

    # :doc: path is relative to docs_tutorials_dir (usersguide/tutorials/)
    if sub_path:
        doc_path = f"{section}/{sub_path}/{case_name}"
    else:
        doc_path = f"{section}/{case_name}"

    if os.path.exists(readme_path):
        with open(readme_path, "r") as f:
            readme_content = f.read()

        write_if_changed(case_rst_path, readme_content)

        tags  = getTagsFromMarkdown(readme_content, doc_path)
        title = getTitleFromMarkdown(readme_content)
        tags_label = '| ' + '\n        | '.join([label for label, _ in tags])
        badge_defs = '\n\n'.join([tag for _, tag in tags])

        row  = f"    * - {title}\n"
        row += f"      - {tags_label}\n"
        row += f"      - :doc:`Link <{doc_path}>`\n"

        if is_verification:
            rows_verification   += row
            badges_verification += badge_defs + '\n\n'
        else:
            rows_tutorials    += row
            badges_tutorials  += badge_defs + '\n\n'
    else:
        write_if_changed(
            case_rst_path,
            f"# {case_name}\n\n"
            "**This tutorial does not have a description yet.**\n"
        )

    # Copy images if present
    src_images = os.path.join(case_path, "images")
    if os.path.isdir(src_images):
        dst_images = os.path.join(docs_parent_path, "images")
        os.makedirs(dst_images, exist_ok=True)
        for image in os.listdir(src_images):
            src = os.path.join(src_images, image)
            dst = os.path.join(dst_images, image)
            if not (os.path.exists(dst) and filecmp.cmp(src, dst, shallow=False)):
                shutil.copyfile(src, dst)


# ── Main loop over sections ──────────────────────────────────────────────────

for section in sorted(os.listdir(tutorials_dir)):
    section_path = os.path.join(tutorials_dir, section)
    if not os.path.isdir(section_path):
        continue

    docs_section_path = os.path.join(docs_tutorials_dir, section)
    os.makedirs(docs_section_path, exist_ok=True)
    expected_sections.add(os.path.abspath(docs_section_path))

    cases_toctree_entries += f"    {section}/index\n"

    section_title = camel_case_split(section) + " Tutorials"
    section_text  = f"{section_title}\n"
    section_text += f"{'=' * len(section_title)}\n\n"
    section_text += ".. toctree::\n"
    section_text += "    :maxdepth: 1\n\n"

    for case_name in sorted(os.listdir(section_path)):
        case_path = os.path.join(section_path, case_name)
        if not os.path.isdir(case_path):
            continue

        # ── Skip specific offbeat cases excluded from docs ────────────────────
        if section == "offbeat" and case_name in {"restart"}:
            continue

        # ── Special case: offbeat/testCases — group of sub-cases ─────────────
        # Each sub-directory (with a README.md) is listed individually in the
        # offbeat section index.  deprecated/ and exerciseOFFBEAT/ are excluded.
        if section == "offbeat" and case_name == "testCases":
            docs_testcases_path = os.path.join(docs_section_path, "testCases")
            os.makedirs(docs_testcases_path, exist_ok=True)
            expected_sections.add(os.path.abspath(docs_testcases_path))

            _TESTCASES_SKIP = {"deprecated", "exerciseOFFBEAT"}
            for sub_case in sorted(os.listdir(case_path)):
                sub_case_path = os.path.join(case_path, sub_case)
                if not os.path.isdir(sub_case_path):
                    continue
                if sub_case in _TESTCASES_SKIP:
                    continue
                if not os.path.exists(os.path.join(sub_case_path, "README.md")):
                    continue

                _process_case(sub_case, sub_case_path, docs_testcases_path,
                              section, sub_path="testCases")
                section_text += f"    testCases/{sub_case}\n"

            continue

        # ── Special case: offbeat/Verification — group of sub-cases ──────────
        # Verification pages are NOT added to the offbeat section toctree;
        # they nest directly under the Verification sub-page via
        # _gen_verification_toctree.rst (no intermediate index level).
        if section == "offbeat" and case_name == "Verification":
            docs_verif_path = os.path.join(docs_section_path, "Verification")
            os.makedirs(docs_verif_path, exist_ok=True)
            expected_sections.add(os.path.abspath(docs_verif_path))

            # Remove stale index.rst if present from a previous generator run
            old_index = os.path.join(docs_verif_path, "index.rst")
            if os.path.exists(old_index):
                os.remove(old_index)

            for sub_case in sorted(os.listdir(case_path)):
                sub_case_path = os.path.join(case_path, sub_case)
                if not os.path.isdir(sub_case_path):
                    continue

                _process_case(
                    sub_case,
                    sub_case_path,
                    docs_verif_path,
                    section,
                    sub_path="Verification",
                    is_verification=True,
                )
                verif_toctree_entries += f"    offbeat/Verification/{sub_case}\n"

            continue

        # ── Regular tutorial case ─────────────────────────────────────────────
        _process_case(case_name, case_path, docs_section_path, section)
        section_text += f"    {case_name}\n"

    index_rst = os.path.join(docs_section_path, "index.rst")
    expected_pages.add(os.path.abspath(index_rst))
    write_if_changed(index_rst, section_text)


#==============================================================================*

# Remove stale generated content for tutorials/sections that no longer exist
for entry in os.listdir(docs_tutorials_dir):
    entry_path = os.path.join(docs_tutorials_dir, entry)
    if os.path.isdir(entry_path) and os.path.abspath(entry_path) not in expected_sections:
        shutil.rmtree(entry_path)

for section_dir in expected_sections:
    for name in os.listdir(section_dir):
        if name.endswith((".md", ".rst")):
            page_path = os.path.abspath(os.path.join(section_dir, name))
            if page_path not in expected_pages:
                os.remove(page_path)


#==============================================================================*

# ── Write generated fragments (tables, toctrees, regression list) ─────────────

write_if_changed(
    os.path.join(docs_tutorials_dir, "_gen_tutorials_table.rst"),
    _table_header + rows_tutorials + "\n\n" + badges_tutorials,
)

write_if_changed(
    os.path.join(docs_tutorials_dir, "_gen_verification_table.rst"),
    _table_header + rows_verification + "\n\n" + badges_verification,
)

# Hidden toctree included in tutorials/tutorials.rst — drives sidebar nesting of
# tutorial case pages.  offbeat/Verification is intentionally excluded here; it
# is nested under the Verification sub-page via _gen_verification_toctree.rst.
tutorials_toctree = ".. toctree::\n    :hidden:\n    :maxdepth: 2\n\n"
tutorials_toctree += cases_toctree_entries

write_if_changed(
    os.path.join(docs_tutorials_dir, "_gen_tutorials_toctree.rst"),
    tutorials_toctree,
)

# Hidden toctree included in tutorials/verification.rst — lists verification
# case pages directly (no intermediate index level).
verification_toctree = ".. toctree::\n    :hidden:\n    :maxdepth: 2\n\n"
verification_toctree += verif_toctree_entries

write_if_changed(
    os.path.join(docs_tutorials_dir, "_gen_verification_toctree.rst"),
    verification_toctree,
)

# Regression case list parsed from tutorials/Alltest
alltest_path = os.path.join(tutorials_dir, "Alltest")
if os.path.exists(alltest_path):
    write_if_changed(
        os.path.join(docs_tutorials_dir, "_gen_regression_list.rst"),
        _gen_regression_rst(alltest_path),
    )


#==============================================================================*

print(f"python3 {sys.argv[0]} ... End")


#==============================================================================*
