#!/bin/sh
# Runs every check. Exits with a non-zero status if one of them fails.
# PYTHON=/path/to/python3 sh run_all.sh   (Python 3.9 or later; numpy for check_b.py)
cd "$(dirname "$0")" || exit 1
PY="${PYTHON:-python3}"
mkdir -p logs
bad=0
for f in check_exponents check_lemmas check_b; do
  if "$PY" -I "code/$f.py" > "logs/$f.log" 2>&1 && tail -n 1 "logs/$f.log" | grep -q "^OK $f\$"; then
    echo "OK   $f"
  else
    echo "FAIL $f (see logs/$f.log)"; bad=1
  fi
done
[ "$bad" -eq 0 ] && echo "ALL OK"
exit "$bad"
