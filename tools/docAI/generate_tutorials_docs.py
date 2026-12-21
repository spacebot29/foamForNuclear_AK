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

# ── README rendering for the verification case pages ─────────────────────────

# Figure block of the tutorial READMEs (AGENT_RULES / mechanics style):
# <div ...><figure><img src=".." alt=".." width=".."><figcaption>..</figcaption>
# </figure></div>. Raw HTML is not processed by Sphinx (the image would not be
# copied), so it becomes a MyST figure directive.
_FIGURE_BLOCK = re.compile(
    r'<div[^>]*>\s*<figure>\s*<img\s+([^>]*?)/?>\s*'
    r'(?:<figcaption>(.*?)</figcaption>)?\s*</figure>\s*</div>',
    re.DOTALL,
)
_IMG_TAG = re.compile(r'(<img\s[^>]*?src=")([^"]+)(")')
_MD_IMAGE = re.compile(r'(!\[[^\]]*\]\()([^)\s]+)(\))')
_README_LINK = re.compile(r'(?<!!)(\[[^\]]*\]\()([^)\s]*README\.md)(\))')


# Math in the READMEs written as \( .. \) and \[ .. \]: Markdown reads "\(" as
# an escaped bracket, so Sphinx would show "( \mu )". MyST renders $..$ and
# $$..$$ (dollarmath). Code blocks and inline code are left as they are.
_MATH_OR_CODE = re.compile(
    r'(?P<fence>^(?P<f>```|~~~).*?^(?P=f)[ \t]*$)'
    r'|(?P<code>`[^`\n]+`)'
    r'|\\\[(?P<display>(?:(?!\n[ \t]*\n).)*?)\\\]'
    r'|\\\((?P<inline>(?:(?!\n[ \t]*\n).)*?)\\\)',
    re.DOTALL | re.MULTILINE,
)


def _dollar_math(text: str) -> str:
    def convert(m):
        if m.group('display') is not None:
            return '$$' + m.group('display') + '$$'
        if m.group('inline') is not None:
            return '$' + m.group('inline').strip() + '$'
        return m.group(0)

    return _MATH_OR_CODE.sub(convert, text)


def _is_local(path: str) -> bool:
    return not re.match(r'^[a-z]+://', path) and not path.startswith('/')


def _copy_figure(src: str, src_dir: str, dst_dir: str, prefix: str,
                 expected: set) -> str | None:
    """
    Copy one figure file referenced by a README into the docs tree. Returns
    the path to write in the page, or None when the file does not exist (a
    result plot that only the run produces).
    """
    src_file = os.path.normpath(os.path.join(src_dir, src))
    if not os.path.isfile(src_file):
        return None

    # Keep sub-folders (images/x.png); files outside the case folder by name
    rel = src if '..' not in src.split('/') else os.path.basename(src)
    rel = os.path.normpath(os.path.join(prefix, rel))
    dst = os.path.join(dst_dir, rel)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if not (os.path.exists(dst) and filecmp.cmp(src_file, dst, shallow=False)):
        shutil.copyfile(src_file, dst)
    expected.add(os.path.abspath(dst))
    return rel


def _render_readme(text: str, src_dir: str, page_path: str, prefix: str,
                   page_map: dict, expected: set) -> str:
    """
    README text for a docs page: figure blocks as MyST figures, local images
    copied next to the page (under prefix), links to other READMEs pointing
    to their pages.
    """
    dst_dir = os.path.dirname(page_path)

    def figure(m):
        attrs, caption = m.group(1), (m.group(2) or '').strip()
        src = re.search(r'src="([^"]*)"', attrs)
        if not src:
            return m.group(0)
        src = src.group(1)
        width = re.search(r'width="([^"]*)"', attrs)
        path = _copy_figure(src, src_dir, dst_dir, prefix, expected) \
            if _is_local(src) else src
        if path is None:
            name = os.path.basename(src)
            return (f"*Figure `{name}` ({caption.rstrip('.')}) is produced "
                    "when the case is run.*")
        opts = f":width: {width.group(1)}\n" if width else ""
        return (f"```{{figure}} {path}\n{opts}:align: center\n\n"
                f"{caption}\n```")

    def image(m):
        src = m.group(2)
        if not _is_local(src):
            return m.group(0)
        path = _copy_figure(src, src_dir, dst_dir, prefix, expected)
        return m.group(1) + (path or src) + m.group(3)

    def link(m):
        target = os.path.normpath(
            os.path.join(src_dir, os.path.dirname(m.group(2))))
        page = page_map.get(target)
        if page is None:
            return m.group(0)
        return m.group(1) + os.path.relpath(page, dst_dir) + m.group(3)

    # Tag badges as plain images (the tags are read from the README itself;
    # the empty link target only gives a warning)
    text = re.sub(r'\[(!\[badge\]\([^)]*\))\]\(\)', r'\1', text)

    text = _FIGURE_BLOCK.sub(figure, text)
    text = _IMG_TAG.sub(image, text)
    text = _MD_IMAGE.sub(image, text)
    text = _README_LINK.sub(link, text)
    return text


def _case_dirs(group_path: str) -> list[str]:
    """All folders below group_path that hold a README.md, sorted."""
    found = []
    for root, dirs, files in os.walk(group_path):
        dirs.sort()
        if root != group_path and "README.md" in files:
            found.append(root)
    return found


def _parent_page_dir(case_dir: str, pages: dict, group_path: str) -> str:
    """Nearest ancestor folder with a page (the group folder at the top)."""
    parent = os.path.dirname(case_dir)
    while parent != group_path and parent not in pages:
        parent = os.path.dirname(parent)
    return parent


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

# Verification case pages: README folder -> page, generated files, groups
verif_pages: dict = {}
verif_page_map: dict = {}
verif_files: set = set()
verif_groups: list = []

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
    render=None,
) -> None:
    """
    Process one tutorial/verification case directory.

    Creates the Sphinx .md page, copies images, and appends a row to the
    appropriate table (tutorials or verification).

    sub_path: optional extra path segment between section and case_name that
    forms the :doc: path (e.g. "Verification" for offbeat/Verification/*).
    render: optional function of the README text giving the page text.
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
            readme_content = _dollar_math(f.read())

        write_if_changed(
            case_rst_path,
            render(readme_content) if render else readme_content
        )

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
        text = (
            f"# {case_name}\n\n"
            "**This tutorial does not have a description yet.**\n"
        )
        write_if_changed(case_rst_path, render(text) if render else text)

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
    # Tutorials that do not run with the current version: not in the guide
    if section == "unmaintainedCases":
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

        # ── verificationAndValidation: one page per validation case ──────────
        # validation/<module>/<case>/README.md, listed in the section index;
        # the verification cases are described in the verification pages of
        # the modules, so verification/ and common/ get no page.
        if section == "verificationAndValidation":
            if case_name != "validation":
                continue
            for module in sorted(os.listdir(case_path)):
                module_path = os.path.join(case_path, module)
                if not os.path.isdir(module_path):
                    continue
                docs_module_path = os.path.join(
                    docs_section_path, "validation", module)
                os.makedirs(docs_module_path, exist_ok=True)
                expected_sections.add(os.path.abspath(docs_module_path))
                for sub_case in sorted(os.listdir(module_path)):
                    sub_case_path = os.path.join(module_path, sub_case)
                    if not os.path.isfile(
                            os.path.join(sub_case_path, "README.md")):
                        continue
                    _process_case(sub_case, sub_case_path, docs_module_path,
                                  section, sub_path=f"validation/{module}")
                    section_text += f"    validation/{module}/{sub_case}\n"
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

                # Case pages below the group page: every folder with a
                # README.md, at Verification/<group>/<path>/index.md, nested
                # under the nearest ancestor page
                group_page = os.path.join(docs_verif_path, f"{sub_case}.md")
                pages = {sub_case_path: group_page}
                for case_dir in _case_dirs(sub_case_path):
                    rel = os.path.relpath(case_dir, sub_case_path)
                    pages[case_dir] = os.path.join(
                        docs_verif_path, sub_case, rel, "index.md")
                verif_pages.update(pages)

                children = {d: [] for d in pages}
                for case_dir in pages:
                    if case_dir != sub_case_path:
                        children[_parent_page_dir(
                            case_dir, pages, sub_case_path)].append(case_dir)

                # Defaults bind this group's values (called after the loop)
                def render(text, case_dir, page, children=children,
                           pages=pages, group=sub_case,
                           group_path=sub_case_path):
                    prefix = group if case_dir == group_path else ""
                    text = _render_readme(text, case_dir, page, prefix,
                                          verif_page_map, verif_files)
                    if children[case_dir]:
                        text = text.rstrip("\n") + "\n\n```{toctree}\n"
                        text += ":hidden:\n:maxdepth: 1\n\n"
                        for child in children[case_dir]:
                            entry = os.path.relpath(
                                pages[child], os.path.dirname(page))
                            text += entry[:-len(".md")] + "\n"
                        text += "```\n"
                    return text

                verif_groups.append(
                    (sub_case, sub_case_path, pages, render))

            # Pages are written once all are known (links between groups)
            verif_page_map.update(verif_pages)

            for sub_case, sub_case_path, pages, render in verif_groups:
                _process_case(
                    sub_case,
                    sub_case_path,
                    docs_verif_path,
                    section,
                    sub_path="Verification",
                    is_verification=True,
                    render=lambda t, d=sub_case_path, p=pages[sub_case_path],
                        r=render: r(t, d, p),
                )
                verif_toctree_entries += f"    offbeat/Verification/{sub_case}\n"

                for case_dir, page in pages.items():
                    if case_dir == sub_case_path:
                        continue
                    os.makedirs(os.path.dirname(page), exist_ok=True)
                    with open(os.path.join(case_dir, "README.md")) as f:
                        text = _dollar_math(f.read())
                    write_if_changed(page, render(text, case_dir, page))
                    verif_files.add(os.path.abspath(page))

            # Remove generated case files and folders that are gone
            for root, dirs, files in os.walk(docs_verif_path, topdown=False):
                if root == docs_verif_path:
                    continue
                for name in files:
                    path = os.path.abspath(os.path.join(root, name))
                    if path not in verif_files:
                        os.remove(path)
                if not os.listdir(root):
                    os.rmdir(root)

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
