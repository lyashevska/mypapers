#!/bin/bash
# Local test script to verify publications workflow
# Run this before pushing changes to ensure CI will pass

set -e

echo "🔍 Testing publications workflow..."
echo

cd "$(dirname "$0")"

echo "1️⃣  Checking Python environment..."
if [ ! -x .venv/bin/python ]; then
    if ! command -v python3 &> /dev/null; then
        echo "❌ Python not found. Please install Python 3."
        exit 1
    fi
    echo "Creating virtual environment in .venv..."
    python3 -m venv .venv
fi
echo "✅ Python found: $(.venv/bin/python --version) (.venv)"
echo

echo "2️⃣  Installing dependencies into .venv..."
.venv/bin/python -m pip install -q -r requirements.txt
echo "✅ Dependencies installed"
echo

echo "3️⃣  Running bib_to_md.py..."
.venv/bin/python bib_to_md.py
echo "✅ publications.md generated"
echo

echo "4️⃣  Updating README..."
awk '/<!-- PUBLICATIONS START -->/,/<!-- PUBLICATIONS END -->/ {next} 1' README.md > tmp.md
echo '<!-- PUBLICATIONS START -->' >> tmp.md
echo '## 📚 Publications' >> tmp.md
tail -n +2 publications.md >> tmp.md
echo '<!-- PUBLICATIONS END -->' >> tmp.md
mv tmp.md README.md
echo "✅ README updated"
echo

echo "5️⃣  Verifying all bib keys are in README..."
.venv/bin/python scripts/verify_readme_bibs.py
echo

echo "✅ All checks passed! Safe to commit and push."
