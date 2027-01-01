# A test of sizing across a model change

**Two identical width increments give opposite delay changes.** For the input rising on inv_1, a 0.002 nm increase of the N width decreased the 50% delay by 0.001003–0.001182 ps. The next 0.002 nm increase raised it by 0.484851–0.485023 ps. The latter change is over 410 times the former in magnitude. This is a counterexample to monotone interpolation of this binned schematic delay over the three specified widths. The increments probe a numerical selection rule. They are not proposed fabrication tolerances.

| N width (nm) | N card | First delay (ps), outward | ngspice 47 (ps) |
|---:|---|---:|---:|
| 650.997 | n98 | 80.580539–80.580629 | 80.580556399 |
| 650.999 | n98 | 80.579447–80.579536 | 80.579464882 |
| 651.001 | n89 | 81.064387–81.064470 | 81.064409935 |

All other inputs are identical. Use TT 25 °C, 1.8 V, 10 ps 20–80% slew, falling output and 25.4232 fF. The P card is p89. These three experiments are additional to the 60 published-cell rows. The control and interpretation were [specified before each stage](BEFORE.md). The original windows gave the changes [−0.002259, 0.000076] and [0.483774, 0.486163] ps. This separated the two magnitudes but left the sign of the first change open. Reducing the maximum proposed step by a factor of four gave the displayed results using the same checker. For consecutive windows [a,b] and [c,d], the change is enclosed by [c−b,d−a]. Numerical simulation does not enter this argument.

The shared nominal N width boundary is 650 nm. Card n98 is still eligible at 650.999 nm under the selection tolerance and wins by declaration order. At 651.001 nm it is ineligible. The tool declines exactly 651 nm because the floating-point comparison there is sensitive to parsing. The three-point result alone does not give a one-sided limit or establish a discontinuity of an underlying physical delay. It suggests checking both card selection and local timing before using smooth interpolation or a sizing gradient across an eligibility change.

## Reproduce

From the package directory, replay the original and refined witnesses with no simulator. Each script checks the exact modified bytes, the fixed experiment and the three individual certificates. Omit --proof-only for the full-deck ngspice comparisons. See the [original](evidence/width.log) and [refined](evidence/width-fine.log) transcripts.

    python3 -B width.py --proof-only
    python3 -B width.py fine --proof-only

To regenerate the refined witnesses with fresh filenames, use

    for w in 650997 650999 651001
    do
        HD_STEP=0.25 python3 -B cell.py demo/w$w.spice --arc A:rise --slew-ps 10 --load-ff 25.4232 --cert my-$w-fine.hd
    done

Omit HD_STEP for the initial run and choose new filenames. The transcripts include [generation resources](evidence/width-fine-proposals.log). User-supplied decks can be compared with bench.py as in the [main instructions](README.md).
