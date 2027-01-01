# From SKY130 TT cards to real device equations

Use [the shipped data](SOURCES.md) with a micrometre scale on wrapper instances. The cell syntax 650000u gives a drawn width of 0.65 µm after scaling. Every device is a single finger of drawn length 150 nm. The terminal order in the cell file is drain, gate, source, bulk. For the rail-based calculation we may swap source and drain with their two junction bodies. Zero areas, perimeters, series squares and stress distances, symmetric overlap and junction data, the five equal body resistors and the effective-orientation convention make that relabelling harmless. In particular X3 of the NAND is the upper N with gate A. X2 has gate B at 1.8 V.

## Exact width edges

| Device | W (nm) | Bin starting at W | Bin ending at W | Effective entries differing |
|---|---:|---|---|---:|
| N | 650 | 89 (650–740) | 98 (640–650) | 18 |
| HVT P | 1000 | 80 (1000–1120) | 89 (940–1000) | 34 |

All four bins have length range 150–180 nm. [probe.py](probe.py) runs unflattened instances at their exact drawn dimensions with scale=1u and mismatch slopes zero. It matches the quadruple of limits reported by ngspice 47 `showmod` to a unique suffix within the appropriate primitive. In the supplied order every device uses the bin ending at W. Exchanging just the two matching model blocks per primitive changes every choice to the bin starting there. These observations apply to this version, invocation and input order. They do not require a guess from rounded delays or a general rule for parser tolerances.

The proof is independent of that choice. [verify.py](verify.py) enumerates all closed matches, reads every model decimal as a rational and checks the two specializations. It reduces the two fits **separately**, then spans each effective value with binary64 endpoints. Mixing raw polynomial coefficients before cancellation would be a different calculation. Agreement of the fixed hypotheses and the inclusion of each effective vector cover either choice independently on every transistor. There is no tolerance band in physical width.

These cards have binunit 2 and zero geometry powers' coefficients. Thus L and W for the current calculation are drawn dimensions minus twice lint and wint. For CV replace those corrections with dlc and dwc. For binned parameters the expression is p + lp/L + wp/W + pp/(LW), with all dimensions in metres. Each rational becomes either an exact binary64 value or two bracketing neighbors, written as hexadecimal endpoints in the temporary bins.hpp. Temperature is 298.15 K and nominal device temperature is 303.15 K. No drawn stress distances, well proximity inputs, statistical variation, nonquasistatic dynamics, gate tunneling, extrinsic gate resistance or external source and drain series resistors are enabled. The intrinsic bias-dependent series resistance remains. The active settings include mobMod 0, capMod 2, xpart 0, rbodyMod 1 and dioMod 1. The generator checks the fixed switches and the symmetry assumptions on the shipped cards. The code is specific to these cards.

## Inclusion argument

The mathematical inputs to [bsim.hpp](bsim.hpp) are polarity-normalized source-referenced g, d, b and zero instance delvto. On these cards no vfb override is given. Reverse mode uses (g−d, −d, b−d) and interchanges drain and source for physical terminals. The intrinsic simulator observables use effective orientation.

The value equations use the following line ranges in [the cited b4v5ld.c](SOURCES.md). [cv.hpp](cv.hpp) differentiates the charge values afresh. Simulator capacitance matrix entries used in a Newton iteration need not equal those derivatives.

| Lines | Evaluation and handling of regions |
|---|---|
| 999–1241, 5220–5242 | Two smooth body limits, depletion length, short and narrow channel terms, DIBL, subthreshold factor and gate depletion. Equivalent radical forms join the lower body branches. Positive part selects the poly-depletion branch. |
| 1242–1439 | Two clipped exponential expressions for effective overdrive, smoothed width, Rds, both bulk coefficients and mobility. The piecewise rational continuations of eta, n, width, Abulk, keta and the mobility denominator are retained. |
| 1440–1665 | With a1 zero and positive Rds, evaluate the smaller saturation root as 2c/(b+sqrt(b²−2ac)). The positive-root and domain conditions are checked. The effective drain bias and the CV version use the smaller solution of (s−x)(d−x)=δx. This solution is in [0,min(s,d)], increasing in both s and d and decreasing in δ. Rationalization also covers d=0. |
| 1666–1964 | Centroid-dependent capacitance, channel conductance, channel-length modulation including its 1e−10 V switch, DIBL output conductance, disabled DITS sentinel, substrate current and SCBE. The model's finite exponential sentinels are retained. |
| 3014–3049, 3231–3512 | CV overdrive and flatband smoothing, accumulation, depletion with its linear extension, two charge centroids, surface-potential correction, effective CV bias and 40/60 partition. |
| 2131–2210, 3545–3670, 3750–3845, 3991–4035 | [timing.hpp](timing.hpp) and [cv.hpp](cv.hpp) add leakage bounds, junctions and the nonlinear overlap terms when forming terminal quantities. |

For the CV partition let G be VgDP, r = AbulkCV·VdseffCV/G, u = 1−r, D = 1+u+2·10⁻²⁰/G. The smooth-min identity gives 0 ≤ r ≤ 1. With C the effective oxide capacitance times CV area, the source term is

    Qs = −CG/2 · [ (4/5)((1+u)/D)² + (4/15)(u/D)²(1+2u) ].

This is the expanded cubic in the source file after factoring out G³ and cancelling G² in the denominator. It avoids cancellation near saturation. Qd follows by charge conservation. The 10⁻²⁰ term is important at orientation exchange. [PROOF.md](PROOF.md) explains how to integrate through that boundary.

A test whose sign is uncertain evaluates both clipped branches and takes their hull. Disabled options are specialized only when fixed by the cards. Other unsupported branches, zero divisors, nonfinite values or failed domain checks stop the enclosure. A broad box can need subdivision. Passing narrow boxes does not justify one interval over the entire supply cube.

## Arithmetic

[interval.hpp](interval.hpp) assumes IEEE binary64 round-to-nearest, gradual underflow, correctly rounded elementary arithmetic and square root, with reassociation, fast math and contraction disabled. The code checks the rounding mode and subnormals. Assume correctly rounded decimal conversion. Each arithmetic endpoint moves to the next representable value outwards, including zero. Single decimal literals are widened unless exactly integral below 2⁵³ in magnitude. Explicit endpoint pairs denote binary numbers. In poly depletion the elementary charge can be fixed anywhere between the enclosed reference value 1.6021766208·10⁻¹⁹ C and the SI value 1.602176634·10⁻¹⁹ C. The separate device constant Charge_q is 1.60219·10⁻¹⁹ C.

* For exp, divide by 128 exactly with a check, on |x| ≤ 64. Horner degree 16 on |x/128| ≤ 1/2 has absolute remainder at most 2/(2¹⁷·17!) < 10⁻¹⁹. Widen before seven squarings.
* For log, reduce exactly to m·2ᵏ with 1 ≤ m < 2. Sum twice the odd atanh series through degree 35 at z=(m−1)/(m+1). The remaining tail is at most 2z³⁷/(37(1−z²)) < 2·10⁻¹⁹. Use the same proof for log 2. Small log(1+x) uses z=x/(2+x) with the residual scaled by z. Powers use exp and log.
* The arithmetic guarantees concern real formulas. Code and proofs are human-auditable and rely on the compiler and hardware. There is no proof assistant certificate or enclosure of all rounding errors in the separate simulator.
