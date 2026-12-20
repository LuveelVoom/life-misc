"""Known-answer tests: python3 test_ascii_rle.py"""
import contextlib
import io
import base64

import numpy as np

import ascii_rle as A

C = A.C


def run(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        A.main(list(args))
    return out.getvalue(), err.getvalue().strip()


# Default (one cell, spacing 2, B3/S23): exact output.
out, err = run("Hi")
assert out == ("#C Hi\nx = 28, y = 19, rule = B3/S23\n"
               "o11bo11bo3$o11bo3$o11bo8bo2bo3$o2bo2bo2bo2bo11bo3$o11bo11bo3$o11bo11bo\n"
               "3$o11bo8bo2bo2bo!\n"), out
assert err == "copies independent; each dies at gen 1", err

# Orientation: an asymmetric tile on one pixel comes back unchanged, and 'F'
# puts its bar on top and its stem on the left (x right, y down).
tile = "2o$o!"
out, _ = run(".", "-p", tile, "--no-check")
assert C.parse_rle(out).coords() == [(0, 0), (1, 0), (0, 1)], out
b = A.text_bitmap("F")
assert b[0].tolist() == [1, 1, 1, 1, 1] and b[:7, 0].all() and not b[6, 1:].any()

# Pitch: pattern width + spacing.
cells, offs = A.render(np.array([[1, 1]], np.uint8), np.ones((2, 2), np.uint8), 3)
assert offs == [(0, 0), (5, 0)] and cells.shape == (2, 7)

# Interaction check verdicts.
assert run("Hi", "-p", "2o$2o")[1] == "copies independent; whole text is a still life, period 1"
assert run("Hi", "-p", "2o$2o", "-s", "0")[1].startswith("copies interact")
assert run("Hi", "-p", "3o", "-s", "2")[1] == "copies interact by gen 2"
assert run("Hi", "-p", "3o", "-s", "3")[1] == "copies independent; whole text is an oscillator, period 2"
# Non-totalistic: block cells have 3a neighbourhoods, which B3/S23-a5 removes.
assert run("A", "-p", "xs4_33", "-r", "B3/S23-a5")[1] == "copies independent; each dies at gen 1"
assert run("A", "-p", "xs4_33", "-r", "B2-a3/S23")[1].endswith("still life, period 1")
# MAP: a rule that copies each cell's E neighbour moves everything west.
table = [1 if i & 8 else 0 for i in range(512)]
bits = "".join(map(str, table))
shift = "MAP" + base64.b64encode(int(bits, 2).to_bytes(64, "big")).decode().rstrip("=")
v = run("x", "-p", "2o$o", "-r", shift)[1]
assert v == "copies independent; whole text is a spaceship, period 1, moving (-1, 0)", v

print("ok")
