#!/usr/bin/env bash
cd "$(dirname "$0")"
if [ -x .venv/bin/python ]; then
  PY=.venv/bin/python
elif command -v python3 >/dev/null 2>&1; then
  python3 -m venv .venv || exit 1
  .venv/bin/pip install --quiet biopython
  PY=.venv/bin/python
else
  echo "run.sh: python3 nie znaleziony"; exit 1
fi
"$PY" server.py &
sleep 1
if command -v open >/dev/null 2>&1; then open http://localhost:8000
elif command -v xdg-open >/dev/null 2>&1; then xdg-open http://localhost:8000
fi
