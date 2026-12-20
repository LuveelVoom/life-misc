# ascii-rle

`ascii_rle.py TEXT` writes TEXT as RLE in a built-in 5×7 font (plus a descender row for
`g j p q y , ;`), with one copy of a pattern per font pixel. Printable ASCII only.

```
python3 ascii_rle.py "Hello"                              # one cell per pixel, 2 empty cells between, B3/S23
python3 ascii_rle.py "Hello" -p xs4_33 -s 3 -o hello.rle  # blocks, 3 empty cells between
python3 ascii_rle.py 'two\nlines' -p 3o -s 3 -r B2-a3/S23 --proportional
```

| Option | Default | |
|---|---|---|
| `-r RULE` | `B3/S23` | any rule casim reads: Life-like, Hensel, MAP, B0 |
| `-p PATTERN` | `o` (one cell) | RLE file, RLE body (`2o$2o`) or apgcode (`xs4_33`) |
| `-s N` | 2 | empty cells between neighbouring copies; pitch = pattern size + N |
| `--char-gap N` | 1 | empty font columns between characters |
| `--line-gap N` | 1 | empty font rows between lines (`\n` in TEXT) |
| `--proportional` | off | trim each glyph to its inked columns (space = 3) |
| `-o FILE` | stdout | output file |
| `--no-check` | off | skip the interaction check |

The pattern is placed with its bounding box's top-left corner on the grid, unrotated (x right,
y down). The output is cropped to the live cells and starts with the text as `#C` lines.

## Interaction check

After writing, the script reports on stderr whether the copies evolve independently, using
casim (bundled in `../../lib`, override with `$CASIM`). It finds the lone pattern's transient
`s` and period `p`, then compares the full text with the superposition of independently
evolved copies for `s + p` generations. Agreement up to there means agreement forever, so
"copies independent" is exact. It is skipped if the lone pattern has no cycle within
`--max-gen` (10000). For B0 rules the cells are written as Golly stores them (for B0 with S8,
relative to a live background).

`python3 test_ascii_rle.py` covers exact output, orientation with an asymmetric tile, pitch,
and check verdicts in B3/S23, B3/S23-a5, B2-a3/S23 and a non-isotropic MAP shift rule.
