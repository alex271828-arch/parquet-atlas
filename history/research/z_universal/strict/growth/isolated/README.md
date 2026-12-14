# Isolated rectangle at d = 3

[Proof](proof.tex) · [Result](../../../../../output/z-universal/strict/terminal-growth/isolated/result.json)

The inputs are the angular alphabet and d = 3. The root numbers are zero-based in the rectangle menu. No prior maps enter the computation. Run this from the project root to regenerate the menu and all local checks. The optional --menu parameter accepts the rectangle generator’s menu.json with the same 437 entries. The benchmark on -01 used this file, then a separate local regeneration checked equality of all 437 words.

```sh
G=research/z_universal/strict/growth/isolated
python3.10 "$G/replay.py" --workers 32 --output tmp/z-universal/isolated-check.json
cmp tmp/z-universal/isolated-check.json output/z-universal/strict/terminal-growth/isolated/result.json
```

The C++20 code extends [the deficit-two solver](../../rectangles/collar.cpp). Each invocation checks its original positive control with two opposite short bases before testing the supplied case. The broad tests exclude 91 roots including all fourteen side starts of 201. The 19 remaining roots each have five tests with the off-rectangle exceptional type fixed. Those exclude 68 combinations, including every occurrence of 553 among the 19. The result retains 27 cases on 12 roots. No test exhausted the 300,000 node cap. Each open verdict requires further work.

The side test chooses the greatest fold of a rectangle with all four stars 43333. Its first tip sector is 3 for a triangle and 6 on the short base for a trapezoid. Sector order starts with that face, the last sector cannot be 5, and the next sector cannot be 5 for the triangle. Reflection interchanges the two rays at a triangle tip. The interval and sign arguments are in [the original collar proof](../../rectangles/remaining.tex) and [the four-corner proof](../../rectangles/four.tex).
