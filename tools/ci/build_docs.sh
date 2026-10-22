#!/usr/bin/env bash
# Build foamForNuclear docs (Sphinx standard, Sphinx AI, Doxygen) from the
# current working directory (must be the repo root) into <output_dir>.
#
# Usage: bash tools/ci/build_docs.sh <output_dir> <sphinx_deploy_branch>
#   sphinx_deploy_branch: "stable" or "latest"
set -euo pipefail

OUT="$1"
SPHINX_BRANCH="$2"
export SPHINX_DEPLOY_BRANCH="${SPHINX_BRANCH}"

echo ">>> Building ${SPHINX_BRANCH} docs → ${OUT}"

# Python API package (editable install from current repo root)
cd pythonapi && pip3 install -q -e . && cd ..

python3 tools/caseFormatting/AllcheckYamlDoc.py
python3 tools/docAI/generate_tutorials_docs.py

# Standard Sphinx build → <out>/standard/
python3 tools/docAI/generate_cpp_docs.py
# -E forces a fresh environment. The AI build injects ai_content through a
# source-read hook that Sphinx does not track for cache invalidation, so a
# reused doctree cache would silently serve pre-AI pages. Ephemeral CI
# containers make that safe today only by accident; -E makes it explicit.
# Kept on the standard build too so both variants stay consistent.
SPHINX_DEPLOY_BRANCH="${SPHINX_BRANCH}" \
  sphinx-build -q -E -d "/tmp/doctrees-${SPHINX_BRANCH}-std" \
  -b html documentation/sphinx "${OUT}/standard"

# Validate the committed AI overlay before rendering it. CI never runs
# doc_ai.py, so a stale overlay left behind by a local run reaches the published
# site unchecked. Reported, not fatal: a dangling toctree entry should not cost
# the whole documentation deployment.
python3 tools/docAI/check_ai_content.py

# AI-enhanced Sphinx build → <out>/ai/
python3 tools/docAI/generate_cpp_docs.py --ai-content-dir tools/docAI/ai_content
SPHINX_DEPLOY_BRANCH="${SPHINX_BRANCH}" SPHINX_AI=1 \
  sphinx-build -q -E -d "/tmp/doctrees-${SPHINX_BRANCH}-ai" \
  -b html documentation/sphinx "${OUT}/ai"

# Doxygen → <out>/doxygen/
# Stamp the version header for develop/latest builds.
if [ "${SPHINX_BRANCH}" = "latest" ]; then
  sed -i 's|^\(PROJECT_NUMBER\s*=\s*\)\(.*\)|\1\2 — develop/latest|' \
    documentation/doxygen/Doxygen/Doxyfile
fi
cd documentation/doxygen/Doxygen && doxygen && cd ../../../
mv documentation/doxygen/Doxygen/html/ "${OUT}/doxygen"
