#!/bin/bash
# Open the family tree page in your browser. Needs nothing installed, and doesn't use your cats' DNA or cats.json.
page=$(cd "$(dirname "$0")/../visualization" && pwd)/index.html
[ -s "$page" ] || { echo "Can't find the page: $page" >&2; exit 1; }
if [ -e /.dockerenv ]; then echo "Docker can't open your browser. Double-click index.html in the project's visualization folder, or run scripts/family_tree.sh without Docker." >&2; exit 1; fi
if [ "$(uname)" = Darwin ]; then open "$page"
elif command -v wslpath > /dev/null; then explorer.exe "$(wslpath -w "$page")" || true     # Windows (WSL); explorer.exe reports failure even when it works
elif command -v xdg-open > /dev/null; then xdg-open "$page" > /dev/null 2>&1
else false; fi && echo "Opened the family tree in your browser." || { echo "Couldn't open a browser. Open this file yourself: $page" >&2; exit 1; }
