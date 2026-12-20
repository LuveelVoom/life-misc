#!/usr/bin/env python3
"""Write text as RLE: each pixel of a 5x7 bitmap font becomes one copy of a pattern.

Copies sit on a grid with pitch (pattern width + spacing, pattern height + spacing),
so `spacing` is the number of empty cells between neighbouring copies. Glyphs are
5 pixels wide, 7 tall above the baseline plus one descender row (g j p q y , ;).

Unless --no-check is given, the result is simulated with casim (bundled in ../../lib)
and stderr says whether the copies evolve independently, and what the whole is.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("CASIM", os.path.join(HERE, "..", "..", "lib")))
import casim as C  # noqa: E402

# Rows top to bottom, '#' = pixel. 7 rows, or 8 with a descender row.
FONT = {
    " ": ".....|.....|.....|.....|.....|.....|.....",
    "!": "..#..|..#..|..#..|..#..|..#..|.....|..#..",
    '"': ".#.#.|.#.#.|.#.#.|.....|.....|.....|.....",
    "#": ".#.#.|.#.#.|#####|.#.#.|#####|.#.#.|.#.#.",
    "$": "..#..|.####|#.#..|.###.|..#.#|####.|..#..",
    "%": "##...|##..#|...#.|..#..|.#...|#..##|...##",
    "&": ".##..|#..#.|#.#..|.#...|#.#.#|#..#.|.##.#",
    "'": "..#..|..#..|..#..|.....|.....|.....|.....",
    "(": "...#.|..#..|.#...|.#...|.#...|..#..|...#.",
    ")": ".#...|..#..|...#.|...#.|...#.|..#..|.#...",
    "*": ".....|..#..|#.#.#|.###.|#.#.#|..#..|.....",
    "+": ".....|..#..|..#..|#####|..#..|..#..|.....",
    ",": ".....|.....|.....|.....|.....|..#..|..#..|.#...",
    "-": ".....|.....|.....|#####|.....|.....|.....",
    ".": ".....|.....|.....|.....|.....|.....|..#..",
    "/": ".....|....#|...#.|..#..|.#...|#....|.....",
    "0": ".###.|#...#|#..##|#.#.#|##..#|#...#|.###.",
    "1": "..#..|.##..|..#..|..#..|..#..|..#..|.###.",
    "2": ".###.|#...#|....#|...#.|..#..|.#...|#####",
    "3": "#####|...#.|..#..|...#.|....#|#...#|.###.",
    "4": "...#.|..##.|.#.#.|#..#.|#####|...#.|...#.",
    "5": "#####|#....|####.|....#|....#|#...#|.###.",
    "6": "..##.|.#...|#....|####.|#...#|#...#|.###.",
    "7": "#####|....#|...#.|..#..|.#...|.#...|.#...",
    "8": ".###.|#...#|#...#|.###.|#...#|#...#|.###.",
    "9": ".###.|#...#|#...#|.####|....#|...#.|.##..",
    ":": ".....|.....|..#..|.....|.....|..#..|.....",
    ";": ".....|.....|..#..|.....|.....|..#..|..#..|.#...",
    "<": "...#.|..#..|.#...|#....|.#...|..#..|...#.",
    "=": ".....|.....|#####|.....|#####|.....|.....",
    ">": ".#...|..#..|...#.|....#|...#.|..#..|.#...",
    "?": ".###.|#...#|....#|...#.|..#..|.....|..#..",
    "@": ".###.|#...#|....#|.##.#|#.#.#|#.#.#|.###.",
    "A": ".###.|#...#|#...#|#####|#...#|#...#|#...#",
    "B": "####.|#...#|#...#|####.|#...#|#...#|####.",
    "C": ".###.|#...#|#....|#....|#....|#...#|.###.",
    "D": "###..|#..#.|#...#|#...#|#...#|#..#.|###..",
    "E": "#####|#....|#....|####.|#....|#....|#####",
    "F": "#####|#....|#....|####.|#....|#....|#....",
    "G": ".###.|#...#|#....|#.###|#...#|#...#|.####",
    "H": "#...#|#...#|#...#|#####|#...#|#...#|#...#",
    "I": ".###.|..#..|..#..|..#..|..#..|..#..|.###.",
    "J": "..###|...#.|...#.|...#.|...#.|#..#.|.##..",
    "K": "#...#|#..#.|#.#..|##...|#.#..|#..#.|#...#",
    "L": "#....|#....|#....|#....|#....|#....|#####",
    "M": "#...#|##.##|#.#.#|#.#.#|#...#|#...#|#...#",
    "N": "#...#|#...#|##..#|#.#.#|#..##|#...#|#...#",
    "O": ".###.|#...#|#...#|#...#|#...#|#...#|.###.",
    "P": "####.|#...#|#...#|####.|#....|#....|#....",
    "Q": ".###.|#...#|#...#|#...#|#.#.#|#..#.|.##.#",
    "R": "####.|#...#|#...#|####.|#.#..|#..#.|#...#",
    "S": ".####|#....|#....|.###.|....#|....#|####.",
    "T": "#####|..#..|..#..|..#..|..#..|..#..|..#..",
    "U": "#...#|#...#|#...#|#...#|#...#|#...#|.###.",
    "V": "#...#|#...#|#...#|#...#|#...#|.#.#.|..#..",
    "W": "#...#|#...#|#...#|#.#.#|#.#.#|#.#.#|.#.#.",
    "X": "#...#|#...#|.#.#.|..#..|.#.#.|#...#|#...#",
    "Y": "#...#|#...#|.#.#.|..#..|..#..|..#..|..#..",
    "Z": "#####|....#|...#.|..#..|.#...|#....|#####",
    "[": ".###.|.#...|.#...|.#...|.#...|.#...|.###.",
    "\\": ".....|#....|.#...|..#..|...#.|....#|.....",
    "]": ".###.|...#.|...#.|...#.|...#.|...#.|.###.",
    "^": "..#..|.#.#.|#...#|.....|.....|.....|.....",
    "_": ".....|.....|.....|.....|.....|.....|#####",
    "`": ".#...|..#..|.....|.....|.....|.....|.....",
    "a": ".....|.....|.###.|....#|.####|#...#|.####",
    "b": "#....|#....|####.|#...#|#...#|#...#|####.",
    "c": ".....|.....|.###.|#....|#....|#...#|.###.",
    "d": "....#|....#|.####|#...#|#...#|#...#|.####",
    "e": ".....|.....|.###.|#...#|#####|#....|.###.",
    "f": "..##.|.#..#|.#...|###..|.#...|.#...|.#...",
    "g": ".....|.....|.####|#...#|#...#|.####|....#|.###.",
    "h": "#....|#....|####.|#...#|#...#|#...#|#...#",
    "i": "..#..|.....|.##..|..#..|..#..|..#..|.###.",
    "j": "...#.|.....|..##.|...#.|...#.|...#.|#..#.|.##..",
    "k": "#....|#....|#..#.|#.#..|##...|#.#..|#..#.",
    "l": ".##..|..#..|..#..|..#..|..#..|..#..|.###.",
    "m": ".....|.....|##.#.|#.#.#|#.#.#|#.#.#|#.#.#",
    "n": ".....|.....|####.|#...#|#...#|#...#|#...#",
    "o": ".....|.....|.###.|#...#|#...#|#...#|.###.",
    "p": ".....|.....|####.|#...#|#...#|####.|#....|#....",
    "q": ".....|.....|.####|#...#|#...#|.####|....#|....#",
    "r": ".....|.....|#.##.|##..#|#....|#....|#....",
    "s": ".....|.....|.####|#....|.###.|....#|####.",
    "t": ".#...|.#...|###..|.#...|.#...|.#..#|..##.",
    "u": ".....|.....|#...#|#...#|#...#|#..##|.##.#",
    "v": ".....|.....|#...#|#...#|#...#|.#.#.|..#..",
    "w": ".....|.....|#...#|#...#|#.#.#|#.#.#|.#.#.",
    "x": ".....|.....|#...#|.#.#.|..#..|.#.#.|#...#",
    "y": ".....|.....|#...#|#...#|#...#|.####|....#|.###.",
    "z": ".....|.....|#####|...#.|..#..|.#...|#####",
    "{": "...#.|..#..|..#..|.#...|..#..|..#..|...#.",
    "|": "..#..|..#..|..#..|..#..|..#..|..#..|..#..",
    "}": ".#...|..#..|..#..|...#.|..#..|..#..|.#...",
    "~": ".....|.....|.#...|#.#.#|...#.|.....|.....",
}
GLYPH_W, GLYPH_H = 5, 8  # 7 rows + descender


def glyph(ch, proportional=False):
    """Bitmap for one character as a GLYPH_H x w uint8 array."""
    if ch not in FONT:
        raise ValueError(f"no glyph for {ch!r} (printable ASCII only)")
    rows = FONT[ch].split("|")
    rows += ["." * GLYPH_W] * (GLYPH_H - len(rows))
    g = np.array([[c == "#" for c in r] for r in rows], np.uint8)
    if proportional:
        if ch == " ":
            return g[:, :3]
        cols = np.flatnonzero(g.any(axis=0))
        g = g[:, cols[0]:cols[-1] + 1]
    return g


def text_bitmap(text, char_gap=1, line_gap=1, proportional=False):
    """Pixel bitmap of (possibly multi-line) text; gaps are in font pixels."""
    lines = []
    for line in text.split("\n"):
        gs = [glyph(c, proportional) for c in line]
        w = sum(g.shape[1] for g in gs) + char_gap * max(len(gs) - 1, 0)
        row = np.zeros((GLYPH_H, w), np.uint8)
        x = 0
        for g in gs:
            row[:, x:x + g.shape[1]] = g
            x += g.shape[1] + char_gap
        lines.append(row)
    w = max(r.shape[1] for r in lines)
    out = np.zeros((len(lines) * GLYPH_H + line_gap * (len(lines) - 1), w), np.uint8)
    for i, r in enumerate(lines):
        y = i * (GLYPH_H + line_gap)
        out[y:y + GLYPH_H, :r.shape[1]] = r
    return out


def load_pattern(spec, rule):
    """Pattern from an RLE file, an RLE body ('2o$2o!'), or an apgcode ('xs4_33')."""
    if os.path.isfile(spec):
        p = C.parse_rle(open(spec).read(), rule)
    elif spec.startswith(("xs", "xp", "xq")) and "_" in spec:
        p = C.parse_apgcode(spec, rule)
    else:
        body = spec if spec.rstrip().endswith("!") else spec + "!"
        if "x =" not in body:
            body = f"x = 0, y = 0, rule = {rule}\n" + body
        p = C.parse_rle(body, rule)
    if not p:
        raise ValueError(f"pattern {spec!r} is empty")
    return p


def render(bitmap, tile, spacing):
    """Place a copy of tile (2-D 0/1 array) at every set pixel. Returns (cells, offsets)."""
    th, tw = tile.shape
    py, px = th + spacing, tw + spacing
    h, w = bitmap.shape
    out = np.zeros((h * py - spacing, w * px - spacing), np.uint8)
    offsets = []
    for y, x in zip(*np.nonzero(bitmap)):
        out[y * py:y * py + th, x * px:x * px + tw] |= tile
        offsets.append((int(x * px), int(y * py)))
    return out, offsets


def check(cells, tile, offsets, rule, max_gen):
    """Compare the full pattern with independently evolved copies until the lone
    tile's cycle closes; equality up to that point means equality forever."""
    lone = C.Pattern(rule, tile)
    info = lone.period(max_gen)
    if info is None:
        return f"lone pattern has no cycle within {max_gen} generations; not checked"
    horizon = info["start"] + info["period"]
    whole = C.Pattern(rule, cells)
    ref = C.Pattern(rule, tile)
    for g in range(1, horizon + 1):
        whole.step(1)
        ref.step(1)
        if ref.bg != whole.bg:
            return f"copies interact (background differs at gen {g})"
        coords = {(x + ox, y + oy) for ox, oy in offsets for x, y in ref.coords()}
        if set(whole.coords()) != coords:
            return f"copies interact by gen {g}"
    kind = info["kind"]
    if kind == "dies":
        return f"copies independent; each dies at gen {info['start']}"
    art = "an" if kind == "oscillator" else "a"
    s = f"copies independent; whole text is {art} {kind}, period {info['period']}"
    if info["dx"] or info["dy"]:
        s += f", moving ({info['dx']}, {info['dy']})"
    if info["start"]:
        s += f" after a {info['start']}-gen transient"
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("text", help="text to write; '\\n' (two characters) or a real newline starts a line")
    ap.add_argument("-r", "--rule", default="B3/S23", help="rule for the header and check (default B3/S23)")
    ap.add_argument("-p", "--pattern", default="o",
                    help="pattern per pixel: RLE file, RLE body or apgcode (default: one cell)")
    ap.add_argument("-s", "--spacing", type=int, default=2,
                    help="empty cells between neighbouring copies (default 2)")
    ap.add_argument("--char-gap", type=int, default=1, help="empty font columns between characters (default 1)")
    ap.add_argument("--line-gap", type=int, default=1, help="empty font rows between lines (default 1)")
    ap.add_argument("--proportional", action="store_true", help="trim glyphs to their inked width")
    ap.add_argument("-o", "--output", default="-", help="output file (default stdout)")
    ap.add_argument("--no-check", action="store_true", help="skip the casim interaction check")
    ap.add_argument("--max-gen", type=int, default=10000, help="period search limit for the check")
    a = ap.parse_args(argv)

    try:
        if a.spacing < 0 or a.char_gap < 0 or a.line_gap < 0:
            raise ValueError("spacing and gaps must be >= 0")
        rule = C.Rule(a.rule)
        text = a.text.replace("\\n", "\n")
        tile = load_pattern(a.pattern, a.rule).cells
        bitmap = text_bitmap(text, a.char_gap, a.line_gap, a.proportional)
        if not bitmap.any():
            raise ValueError("text has no visible characters")
        cells, offsets = render(bitmap, tile, a.spacing)
    except (C.RuleError, ValueError, OSError) as e:
        sys.exit(f"ascii_rle: {e}")

    comment = "".join(f"#C {line}\n" for line in text.split("\n"))
    ys, xs = np.nonzero(cells)  # crop to live cells (blank glyph margins)
    rle = comment + C.to_rle(cells[ys.min():ys.max() + 1, xs.min():xs.max() + 1], a.rule)
    if a.output == "-":
        sys.stdout.write(rle)
    else:
        with open(a.output, "w") as f:
            f.write(rle)

    if not a.no_check:
        print(check(cells, tile, offsets, rule, a.max_gen), file=sys.stderr)


if __name__ == "__main__":
    main()
