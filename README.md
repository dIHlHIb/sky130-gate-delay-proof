# Two SKY130 falling-delay bounds

For the specified real quasi-static SKY130 TT equations, input ramp and initial voltage boxes, a computer-assisted proof bounds the first 0.9 V output crossing to 516.29–529.12 ps after the input midpoint for inv_1 driving 181.284 fF and to 736.59–786.33 ps after it for nand2_1 driving 166.636 fF.

**New: a tool for cells you choose, [cell-tool](cell-tool/).** One command takes a SKY130 cell schematic, a switching input, a slew and a load, and returns a checked interval for the 50% delay. 60 of 60 cases (ten published cells, both directions, three loads) are proved, each to within 0.0415%, at TT, 25 °C and 1.80 V under the BSIM4.5 schematic equations. The whole set is checked in about two minutes. Its limits stand in [its own README](cell-tool/README.md).

| sky130_fd_sc_hd cell | Switching arc | Grounded load | Bound (ps) | Liberty entry (ps) |
|---|---|---:|---:|---:|
| inv_1 | A rises, Y falls | 181.284 fF | 516.29–529.12 | 616.8033 |
| nand2_1 | A rises, B held high, Y falls | 166.636 fF | 736.59–786.33 | 862.8026 |

The separate seven-voltage calculation gives a tighter inverter interval of **520.33–525.09 ps**, rounded outward. The table reports the two bounds obtained by the common charge method.

The result concerns the shipped schematic connections, ideal 1.8 V supplies, 25 °C, nominal device parameters and zero mismatch. A rises from 0 to 1.8 V in 50/3 ps (10 ps from 20% to 80%) and holds. The printed two-segment driver ramp is covered too. At ramp start Y is within 0.1 mV of 1.8 V, the NAND internal stack node within 0.1 mV of ground and every local body node within 1 mV of its contact. The model uses the mathematical derivatives of terminal charges and the continuation at ties defined in [PROOF.md](PROOF.md). Both possible width-edge fits are enclosed at each device.

These are computer-assisted mathematical bounds conditional on the transcription, arithmetic and continuation rules. They do not certify physical silicon, extracted layout, floating-point simulation, a particular initialization algorithm or Liberty characterization. The boxes permit biases outside the manufacturer's stated range. The last two loads also exclude **one constant nonnegative capacitor per gate** as a complete explanation of the timing difference under these assumptions.

## One replay

Use a clean, writable copy of this directory, with Python 3.10 or newer and clang++ with C++20 support. Include ngspice 47 on PATH to repeat the model-selection experiment. Tested with Python 3.14.8 and Apple clang 21 on arm64. Run inside this directory. A fresh Git clone works as it is: the `.git` folder is ignored, and any other extra file stops the check.

```sh
python3 -I -B verify.py
```

Expect exit status zero and the final line `ALL PROOFS REGENERATED`. Keep any redirected output **outside** this directory. The command checks [SHA256SUMS](SHA256SUMS) and the exact file set, runs five rejection tests on temporary copies, verifies the schematics and timing data, rebuilds coefficients from the raw cards, compiles and runs all proofs serially, then removes the temporary build. The range checks run on unrounded interval endpoints. A missing ngspice skips only the empirical observation with an explicit message. If installed, the simulator must identify itself as version 47 and pass the probe.

No recorded timing, executable or sibling project is an input. The five rejected files imitate a scalar delay, two inconsistent delays, an inverter pass, a NAND pass with a check count and a voltage-solver pass. Extra files or directories, modified contents and disabled assertions are errors. The manifest detects changes relative to a trusted copy. It cannot authenticate a replacement package or protect against a compromised compiler or runtime.

## Reading the result

* [DEVICE.md](DEVICE.md) describes model reduction, arithmetic and why ngspice 47 selects N98 and HVT P89 in source order. Exchanging the matching model blocks gives N89 and HVT P80.
* [PROOF.md](PROOF.md) derives both charge bounds, proves existence of an admissible static state for each gate and explains the two-load capacitor tests.
* [VOLTAGE.md](VOLTAGE.md) gives a separate inverter calculation with seven voltage states and a time grid.
* [SOURCES.md](SOURCES.md) links the models, cells, library tables, device equations and related research. [NOTICE](NOTICE) and [data/LICENSE](data/LICENSE) cover the SKY130 data.

The research code and text are under the [MIT license](LICENSE), the SKY130 data under Apache 2.0.

AI systems wrote the mathematics, the programs and this text, including the separate inverter calculation. That second program is an independent implementation by code path. It shares the model interpretation and was developed with knowledge of the first calculation. Two AI systems from different makers then reviewed the package adversarially: one replayed the command, tried altered files and checked both delays with its own rough floating-point program.
