#!/bin/sh
set -eu
PYTHONDONTWRITEBYTECODE=1 python3 verify.py
if find . -name '*.pyc' -o -name '__pycache__' | grep -q .; then
  echo "ERROR: bytecode artifacts detected" >&2
  exit 1
fi
