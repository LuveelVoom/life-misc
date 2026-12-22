#!/bin/sh
# Known-answer test, a few seconds (run build.sh first; needs kissat). test/period.py checks the patterns found.
# Exits 1 if anything differs from the expected answer.
cd "$(dirname "$0")/.." || exit 1
ROOT=$PWD
[ -x native/llsbt ] || { echo "build it first: ./build.sh"; exit 1; }
command -v kissat > /dev/null || { echo "kissat not found"; exit 1; }
OUT=$(mktemp -d); trap 'rm -rf "$OUT"' EXIT
fail=0
expect() { # name expected got
    if [ "$2" = "$3" ]; then echo "ok   $1: $3"; else echo "FAIL $1: got '$3', expected '$2'"; fail=1; fi
}
check() { # file rule expected extra-args...
    f=$1; r=$2; e=$3; shift 3
    (cd lls && python3 lls "$ROOT/test/$f" --rule "$r" -S kissat --population '>0' "$@" -o "$OUT/$f.rle" -v 0) || fail=1
    expect "$f $r" "$e" "$(python3 test/period.py "$OUT/$f.rle" "$r")"
}
python3 test/wrap_agreement.py "$ROOT" || fail=1
check glider_nw.jdf B3/S23 "spaceship, period 4, dx -1, dy -1"
check flip_vertical.jdf B3/S23 "spaceship, period 4, dx 2, dy 0"   # p2 glide reflection
check p3.jdf B3/S23-a4 "oscillator, period 3, dx 0, dy 0" --force_change 0 1
python3 backtrack.py test/glider_nw.jdf --threads 2 --rule B3/S23 --population '>0' -o "$OUT/bt.rle" > /dev/null || fail=1
expect backtracker "spaceship, period 4, dx -1, dy -1" "$(python3 test/period.py "$OUT/bt.rle" B3/S23)"
[ $fail = 0 ] && echo "all passed"
exit $fail
