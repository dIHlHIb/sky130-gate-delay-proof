# Checked 50% delay intervals for SkyWater HD cell schematics

**At TT, 25 °C and 1.80 V, 60 of 60 cases have a machine-checked interval for the 50% delay under the BSIM4.5 schematic equations. The widest is 0.0415% of its lower end.** A case is one of ten published combinational schematics with one switching input, the other inputs held at a rail, a linear 10 ps 20–80% input ramp and one grounded capacitor of 2.35427 to 331.431 fF, in both directions at three loads. There are no extracted wires and no drawn diffusion area or perimeter. **Proved under those conditions:** every solution starting within ±1 nV of a checked DC equilibrium first reaches 0.9 V at the output inside the interval, counted from the input midpoint. **Trusted, not proved:** our transcription of the BSIM4.5 equations, the netlist and card reader, the written argument in [PROOF.md](PROOF.md), the compiler and binary64 arithmetic. The widest interval in time is 0.097660 ps. See [all 60 measurements](evidence/TABLE.tsv).

**Scope matters.** These are first 0.9 V crossings of the specified real, charge-derived BSIM4.5 equations at TT, 25 °C and ideal 1.80 V, with a 10 ps 20–80% linear input and held side pins. All local body nodes are dynamic. These are drawn schematics with no extracted interconnect or diffusion geometry. The equations can be evaluated outside the published bias range. They do not certify a simulator integration, physical silicon, extracted layout, every arc of a cell or a characterization library. [Assumptions](DEVICE.md) · [Proof](PROOF.md) · [Format](FORMAT.md) · [Sources and prior work](SOURCES.md)

**Numerical cross-check.** All 60 ngspice 47 delays at 0.025 ps maximum step fall inside the displayed windows. At 0.1 ps, three inverter estimates fall just below. [Additional step tests](evidence/convergence.txt) put those three inside at 0.05 and 0.0125 ps. No simulator output enters the proof. The equations themselves were transcribed from the simulator source.

**Library comparison.** The printed entry is above the window on 49 rows and below on 11. The slower output edge changes in four of 30 pairs, including all three nand3_1 loads. [Tests of a fixed additive correction and a fixed multiplier](evidence/diagnostics.log) separately exclude both for each of the 20 directed arcs across the three loads. We did not reproduce extraction, the original bench or how alternative side assignments were combined. These discrepancies do not identify a cause or show a library error.

**Model sensitivity.** [An additional three-width test](WIDTH.md) proves opposite delay changes for equal increments of inverter width, one crossing a model-selection threshold. [Every main output passes its starting rail](evidence/excursions.tsv) before first contact. The largest excursion is 223.473–223.557 mV above VDD for nor3_1. Extrapolation of the specified equations limits physical interpretation.

## Resource measurements

Each row sums the two directions at load columns 2, 4 and 6 counted from zero. The columns correspond to different physical loads for different cells. Width is a percentage of the positive lower endpoint. The peak is the maximum Darwin footprint of either native executable, measured per case. Queueing before admission, compilation, Python and simulation are excluded. See the [summary](evidence/summary.txt) and [individual measurements](evidence/TABLE.tsv) for load values and the alternate replay.

| Cell | Cases | Max width (%) | Generate (s) | Check (s) | Peak (bytes) |
|---|---:|---:|---:|---:|---:|
| inv_1 | 6 | 0.0076081 | 5.123 | 2.525 | 2,244,920 |
| inv_2 | 6 | 0.0110236 | 8.511 | 5.535 | 2,228,536 |
| buf_1 | 6 | 0.0167515 | 11.204 | 6.285 | 2,244,920 |
| nand2_1 | 6 | 0.0313912 | 8.810 | 6.208 | 2,244,920 |
| nor2_1 | 6 | 0.0146677 | 9.095 | 5.922 | 2,244,920 |
| nand3_1 | 6 | 0.0058838 | 36.188 | 27.385 | 2,244,920 |
| nor3_1 | 6 | 0.0059751 | 31.290 | 25.880 | 2,244,920 |
| a21oi_1 | 6 | 0.0128972 | 13.666 | 11.588 | 2,277,688 |
| o21ai_1 | 6 | 0.0277087 | 11.946 | 10.242 | 2,244,920 |
| a22oi_1 | 6 | 0.0414960 | 21.914 | 14.467 | 2,261,304 |
| all | 60 | 0.0414960 | 157.748 | 116.036 | 2,277,688 |

## One command on a cell

Use a writable copy of this directory on a little-endian LP64 system with IEEE binary64, Python 3.10+ and clang++ with C++20 support. Run inside this directory. No simulator or package download is needed for proof generation or verification. Set CXX to select the compiler.

The native programs require more than 5 GB of free disk at startup. The first run builds in build/. A complete example is

    python3 -B cell.py data/nand2_1.spice --corner tt_025C_1v80 --arc A:rise --side B=1 --slew-ps 10 --load-ff 24.0345 --cert my-nand.hd

The command builds the producer and standalone checker on demand. It writes to a new filename only after replay. It prints the input, output direction, card choices and the outward delay interval. A failure exits nonzero with NOT PROVED and the failing condition. The search stops at 20000 ps, 120000 steps or 600 s, so large loads on weak stacks can end that way. For dynamic failures, at_tick is the last completed time in 1/3000000 ps ticks from the start of the ramp. Run the reader separately with

    python3 -B check.py data/nand2_1.spice my-nand.hd

To check a supplied result directly, replace my-nand.hd with certs/nand2_1-rise-4.hd. The standalone reader gets the experiment from the statement, checks the supplied schematic and both complete model files, and prints what was verified. It never invokes the search. A file for a new experiment must be verified against that experiment. A claim in a log alone has no standing.

The NAND2 command above gave **120.314885–120.321824 ps**. To create a matching ngspice input for any replayable cell, including an edited one, use the next command. Leave off --run for a deck without a simulation. With just two positional arguments bench.py runs the comparison without writing a deck. It replays the proof first, uses the full model file order and verifies each selected card. For exported decks run ngspice from this directory. Comparison exit codes are 0 for inside, 1 for outside and 2 for failure.

    python3 -B bench.py data/nand2_1.spice my-nand.hd --deck my-nand.cir --run

The output defaults to the last subcircuit pin. Use --out to specify it explicitly. The input edge is rise or fall. For multiple side pins use a single argument such as --side A1=0,A2=1,B2=1. The slew is the 20–80% time in ps in either direction. The only supported corner is tt_025C_1v80. [Supported SPICE subset](DEVICE.md) includes changed transistor connectivity, pin names and widths subject to the stated guards. The tool does not look up a proof by cell name.

### Changed example

[resized.spice](demo/resized.spice) changes the inverter N width from 650 to 651.5 nm and renames the cell. It crosses a model-bin edge. The altered schematic uses n89 instead of n98. This separate run also changes the slew and load.

    python3 -B cell.py demo/resized.spice --arc A:rise --slew-ps 18 --load-ff 10 --cert my-resized.hd
    python3 -B check.py demo/resized.spice demo/resized.hd

The checked result is **40.237352–40.238966 ps**, with the [numerical estimate](evidence/demo_check.log) at 40.238245 ps. The [width-only study](WIDTH.md) holds the stimulus and load fixed and includes six more certificates. None of these changed cells is included in the primary count.

## Replay the table from the files alone

    sh replay.sh
    sh replay.sh alternate

The first command checks the manifest, builds only the reviewer, reconstructs every statement, replays every slab and checks the exact table endpoints against the actual files. The second uses different interval arithmetic and the same dynamical reviewer. Expect zero status and **60 checked statements, 188251 records**. The two arithmetic runs and the numerical comparisons are distinct tests. The reviewer and producer are separately written but share the model interpretation, card and netlist binding, device equations and the basic interval implementation in the standard build. The reviewer has its own initial contraction check, energy bounds, signal-set propagation, handoffs, two-node invariant and termination test. The alternate reviewer uses a different arithmetic implementation. These tests cannot detect all shared mistakes.

For individual batch stages run the following in a scratch copy. The solve batch **replaces** the certificate files there. A failed run can leave a partial file that the reader rejects. A different compiler may produce different valid certificate bytes. To reproduce the recorded comparisons, use ngspice 47 on PATH and leave the model decks in their original order.

    sh build.sh
    sh build.sh alternate
    mkdir -p build/run
    python3 -B batch.py solve > build/run/solve.log
    python3 -B batch.py check > build/run/check.log
    python3 -B batch.py alternate > build/run/alternate.log
    ngspice -n --version > build/run/version.txt
    python3 -B spice.py > build/run/spice.log
    python3 -B table.py --logs build/run --output build/run/TABLE.tsv
    python3 -B diagnostics.py build/run/TABLE.tsv
    python3 -B edge.py
    python3 -B rejections.py
    python3 -B stack_test.py
    python3 -B excursions.py build/run/TABLE.tsv
    python3 -B demo_check.py
    python3 -B convergence.py > build/run/convergence.log
    python3 -B convergence.py build/run/convergence.log

Require zero exit status after each stage. Build the table only from successful runs on unchanged files. table.py checks geometry and consistency with transcripts. Actual dynamical verification occurs in the check batch. The convergence follow-up selects the three misses from the supplied evidence/TABLE.tsv. Retain the per-case progress logs. No solver or checker uses the simulator output to select or accept a witness.

## Checking a characterization flow

Use the same voltage, temperature, schematic, model order, grounded load, side pins, 20–80% slew and 50% crossing definitions. With ngspice, keep scale=1u and the full wrapper cards. Use [spice.py](spice.py) to inspect or regenerate the decks. Read the requested delay from the **output** edge in Liberty. The cell name in the table is the short name. All columns and the binary layout are described in [FORMAT.md](FORMAT.md).

    python3 -B compare.py evidence/TABLE.tsv --column ngspice_0p025_ps
    python3 -B compare.py my-flow.tsv

For a custom TSV copy the first seven identification columns plus load_fF and add delay_ps. Rows can be a subset. Each experiment must appear at most once. The command returns 0 for all inside, 1 for any outside and 2 for invalid or unknown experiments. It applies no tolerance or interpolation. A discrepancy calls for checking the model and test bench and numerical convergence. The library is a different comparison context.

The binned model rule is consequential. Exact 650 nm N and 1000 nm HVT P use n98 and p89 in the measured configuration. A half-open lookup would select n89 and p80. All 300 instances were checked by model-range output. Another [514 probes](evidence/edges.log) cover all 29 N and P width edges in the accepted range in original and reversed order, including distances 0.999 and 1.001 nm from shared boundaries. The tool refuses the floating-point-sensitive outer edge of the 1 nm selection tolerance. [Rejection tests](evidence/rejections.log) cover false timing claims, malformed streams, changed loads and ramps, wrong bins, unsupported syntax and unsensitized arcs.

The [source record](SOURCES.md) credits the two earlier calculations and explains what changed. The proofs depend on the transcription and the floating-point contract. This is a computer-assisted proof, not a proof-assistant proof.

AI systems from two makers wrote and reviewed it.
