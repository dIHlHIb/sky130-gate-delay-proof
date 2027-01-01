# Continuous-time gate proof

The result is for the first falling crossing of 0.9 V, measured from the input midpoint, on the TT schematics and loads in [README.md](README.md). This document supplies the mathematical argument behind the interval tests in [inverter.cpp](inverter.cpp), [stack.hpp](stack.hpp), [nand.cpp](nand.cpp), [cv.hpp](cv.hpp) and [timing.hpp](timing.hpp). The proof depends on the equation transcription and the arithmetic assumptions in [DEVICE.md](DEVICE.md).

## Statement and dynamics

Time zero is the beginning of the applied ramp. A rises linearly from 0 to 1.8 V in 50/3 ps and then remains at 1.8 V. B is high throughout the NAND test. The alternative printed ramp passes 0.9 V at 8.3333333 ps and 1.8 V at 16.666667 ps, with straight segments. In both cases the reciprocal input slope times 1.8 belongs to T, the hull of 50/3, 2·8.3333333 and 2·(16.666667−8.3333333) ps. A slice covering 1/n of the input voltage takes time in T/n, even across the corner by a weighted average. Total ramp duration belongs to T and time from midpoint to ramp end belongs to T/2. The C++ interval named ramp encloses T. Y starts in [1.7999,1.8001] V and the NAND stack X in [−0.0001,0.0001] V. Every local body node starts within 1 mV of its contact. Supplies and input sources are ideal. The load is exactly the listed grounded capacitance. The circuit proof uses nominal delvto. No DC initialization proof is needed for this initial-value statement.

Use V, ps, fF, fC and mA, so each node satisfies Q′ = −I with I positive outward. Q includes all incident terminal charges and explicit capacitors. On smooth regions use the derivative of the real quasi-static charge law and the branch currents. We cover piecewise classical trajectories and specify a continuation for ties below. There is no claim of uniqueness or certification of a particular time discretization.

## Terminals and the tiny charge jump

Work first in the local polarity, taking all PMOS potential differences with opposite sign. Convert signed current and charge back to physical units after evaluating the device. A nonnegative effective drain sees Id and Isub. Its effective source sees −Id. At each diffusion add gate-induced leakage toward the center body and subtract current flowing from its local junction body. The gate conduction switches are off. Leakage is zero for N. For P the gate depletion drop is between 0 and 1.12 V. This upper bounds positive GIDL field by (Vdiff−Vgate+1.12−egidl)₊/(3 tox). Bound the exponential at the upper field with the magnitude of its negative argument capped at 60 to also cover the underflow sentinel. Multiply by the nonnegative cubic body factor. Negative or disabled branches include zero.

For zero area and perimeter the diode saturation-current fallback is 10⁻¹⁴ A. Over checked normalized junction biases [−2.4,0.18] V with n ≥ 1.2556 at 25 °C, the diode plus 10⁻¹² S gmin is within ±10 pA, far below the forward continuation threshold. The junction gate-edge charge remains. For reverse junction voltage v its primitive is ΦC(1−(1−v/Φ)^(1−M))/(1−M). The forward primitive is Cv(1+Mv/(2Φ)). Include the possible nonpositive legacy perimeter term in the forward formula. The bounds hull the clamped and unclamped versions. Both have positive differential capacitance on the checked domains. Nonlinear overlap on each gate edge and the gate-to-body term are included. The checks use the fixed symmetric overlaps of these bins.

There is a mathematical trap at source/drain exchange. The implementation adds ε = 10⁻²⁰ V in the partition denominator. At zero bias the one-sided intrinsic drain and source charges differ by

    Δ = −C G [1 − (G/(G+ε))²].

One cannot simply telescope the raw pieces over arbitrarily many changes of orientation. For a terminal that can reverse, use the usual orientation on one side and add the signed zero-bias difference Δ(g,b) on the other to make a continuous observable. The choice of sign matches the two limits. This changes the observable only. Device values and the branch differential equations are unchanged.

At a zero surface the derivative checks in [cv.hpp](cv.hpp) enclose G > 10⁻¹⁰ V, C < 3 fF, |∂G| < 100 and |∂C| < 100 fF/V for gate and body. The magnitude of the factor multiplying C is ≤ 2ε and its G derivative is (1−r)²(1+2r) ≤ 3(ε/G)² for r = G/(G+ε). Use the correction on the reverse side, with the zero-bias function evaluated at the same rail-referenced gate and body. The checked zero tiles cover all relevant gate and body values. The reversing NAND bottom device has constant gate. Center slopes are bounded by 100 V/ps and the largest relevant input slope is less than 0.109 V/ps. The charge allowance of 10⁻¹² fC and rate allowance of 10⁻⁸ mA per terminal in the code exceed these errors by large factors. On the NAND output the upper N never reverses. The correction on X concerns only the bottom device. This convention does not certify a hybrid model imposing literal continuity of a discontinuous terminal charge at a mode change.

## Continuation at a tie

Use the **continuous signal charges** just defined and the individual body voltages as local state coordinates. At each smooth point solve the original branch differential equations. Transform the resulting rates into these coordinates, including the tiny correction rate. At a switching surface allow the closed convex hull of the limiting rates *in these coordinates*. Thus the inequalities on charge rates and on body-face directions survive the hull. Bounds on voltage speeds in the code are bounds on each original branch used to establish those inequalities. We do not need an independent assumption about motion along a tie.

Here is the local invertibility check. Hold the bodies and the known input fixed and let L map signal voltages to the continuous signal charges. The zero-bias correction depends only on gate and body for each reversing device, so its signal Jacobian vanishes. Before eliminating any body derivative, include each incident junction capacitance in the diagonal. All one-sided signal Jacobians have positive diagonal and strict row diagonal dominance. The computed diagonal minus absolute off-diagonal sum exceeds 181 fF for the inverter, 0.724 and 166 fF for X and Y in the NAND.

For small positive τ, the fixed-point map v ↦ v + τ(w−L(v)) has maximum-row-sum norm of its derivative strictly below one on every adjacent region. By continuity, integrating the bound along short segments gives a local contraction even across faces. A sufficiently small change in target w, input or body positions keeps the map inside a small closed ball. This proves a local Lipschitz inverse without a global injectivity assumption. The inverse can be continued along each trajectory.

For the two gate tests the checked positive pivots give bounded continuous branch fields with finite one-sided limits. The closed convexified field has nonempty compact convex values and is upper semicontinuous on each constant-slope input segment. Local existence follows by taking a uniformly convergent subsequence of bounded-speed Euler polygons in a coordinate neighborhood. On sufficiently short intervals upper semicontinuity confines their average velocities to any thickening of the local convex rate set, so a derivative at a limit point belongs to that set almost everywhere. Strict margins allow local continuation up to a first exit. Restart at the input corner. The first-exit tests below preclude escape except through the target, and strict discharge forces arrival. These arguments concern the specified real branch dynamics.

## Body-node confinement

Each device has a center body B and diffusion bodies J,K, measured from the contact. Five conductances are equal to H = 20 + 10⁻⁹ mA/V. The center has inward resistive current H(J+K−3B) and each diffusion body H(B−2J) or H(B−2K). Its junction charge depends on J minus the incident terminal potential. Add the local body equation to its diffusion equation to cancel that charge and diode current. The remaining terminal charge is intrinsic minus the corresponding overlap. The center charge is intrinsic bulk minus the gate-body overlap.

For a rail-tied device let subscripts denote partial derivatives of the terminal charges with respect to Y, gate and B. Eliminate B′ with r = Qd,B / Qb,B. The output coefficients become Qd,Y−r Qb,Y and Qd,g−r Qb,g. The force includes the diffusion resistor current and subtracts r times the center's force. The interval tests bound the drive by absolute values, divide by a positive load-plus-device coefficient, then check the body faces. For central and diffusion radii R and Jmax the respective inward margins are bounded below by

    H(3R−2Jmax) − |body injection| − |Qb,Y|·max|Y′| − |Qb,g|·max|g′|
    H(2Jmax−R) − |diode| − max(Cjunction)·max|Y′|.

The inverter and each pull-up use 5 and 3.5 mV. In the inverter run the output coefficient exceeds 181 fF and |Y′| is below 0.0081 V/ps. The smallest reported body margin exceeds 0.037 mA.

The NAND NMOS pair shares X. Each device uses radii 6 mV at B and at J adjacent to X, 3.5 mV at the far body K. The upper transistor sees (A−X,Y−X,B−X). Differentiate its X terminal with respect to X by taking the negative sum of the three derivatives. For the bottom device split at X=0. Eliminate each B′ as above. In the resulting X equation the coefficients of (B,J,K) in the resistive force are

    H · (1+3r, −2−r, −r),   r = Qx,B / Qb,B.

Keep these signed coefficients when substituting X′ back into the face tests. At the face of a variable take its own coefficient with sign and all others in absolute value. This is what Margins in stack.hpp checks, including substrate injection, the input slope, the cross derivative in Y and both junction capacitances. If a margin is inconclusive, bisect with full coverage. A surviving row must pass every test. The extra depth limit is a failure condition.

The assumed |Y′| ≤ 0.025 V/ps in that elimination is discharged by a separate check. After eliminating centers, with coefficients Cxx,Cxy,Cyx,Cyy, the bound on |Cyx Cxy|/Cxx is less than Cyy. Substituting the bound for X′ obtained at the trial Y speed gives a strict upper bound for Y speed below the trial value. Equivalently, the two linear inequalities have loop gain below one and the trial speed is a supersolution. The nominal run verifies Cxx > 0.484 fF, Cyy > 166.54 fF, coupling below 0.00549 fF, |Y′| < 0.01165 V/ps and strictly positive inward margins, the smallest above 7.7·10⁻⁷ mA.

## Confining X without assuming a waveform

The 225 ramp slabs use closed intervals for input, X and Y. Within a slab every tile supplies an interval for Qx and for v = Qx′, which is the difference of channel currents with the applicable substrate and leakage terms. For any candidate slope a, let p be the least lower charge of tiles that could have v ≤ a. Below p the rate must exceed a. Hence for duration t,

    Qx(t) ≥ min(Qx(0) lower + at, p + min(0,at)).

This follows by integrating since the last visit to p or since the start. The opposite inequality uses the highest upper charge where v ≥ a. Intersect the bounds for 161 candidate slopes. Using the whole time interval encloses the entire slab, and the endpoint alone supplies the next initial set. An X wall is forbidden if none of its tiles intersects the attainable charge. The next search range contains every surviving X interval. After the ramp a constant charge interval follows from the sign of v on its two sides. Progress lines show selected endpoint Qx bounds in fC and whole-slab X bounds in volts. Post-ramp X is enclosed in [0.218,0.346] V to the displayed precision.

These tests and the body and Y tests are simultaneous. Apply them up to a hypothetical first exit from the trial domains. They exclude an X wall by charge, a body wall by inward speed, and Y escape by the integrated output bound. A joint first exit is excluded by the same closed-box checks.

## Delay from charge

Over the ramp integrate the enclosed output current on each input slab. Separately use a bound for every prefix and the range of non-load charge to exclude any early crossing or upper escape. The proved ramp Y ranges are inside [1.766,1.811] V and [1.773,1.811] V for inverter and NAND. Afterward use W = Qy for the inverter and W = Qy + 0.42 Qx for the NAND, including the load in Qy. The latter combines the two series channel currents with weights 0.58 and 0.42 under discharge. This is an exact linear combination of node equations. The current bound intersects the direct calculation and the algebraically combined one, splitting body and X ranges for the latter.

Every remaining tile has strictly positive −W′. The W range at the upper Y wall lies above the entire initial post-ramp W interval. This excludes upward exit. Compactness and strictly positive discharge force Y to reach 0.9 V. Y itself need not be monotone. At the first hit, W is enclosed by the threshold tiles.

For every possible start S and finish F, parameterize intermediate charge by (1−u)F+uS. Split [0,1] into 256 parts. On each take the hull of currents from every tile whose charge intersects the interval. Integrate reciprocal current by interval rectangle sums and multiply by S−F. Add half the input ramp for delay from the input midpoint. The charge intervals must also cover the entire mandatory range from the largest F to the smallest S without a gap. This extra check does not replace the physical tile loops. The code checks both unrounded endpoints against the stated limits.

## Static existence

[equilibrium.cpp](equilibrium.cpp) separately checks a DC state at A = 0. Use droop D = 1.8 − Y in [6.67, 6.79] nV, stack voltage X in [0.09, 0.12] nV where present, and each local body in ±10 nV. On each device the orientation is fixed. The static build refuses boxes spanning an IV switch except for algebraically continuous forms such as gate depletion. Near zero drain bias it also intersects d−de with δ de/(ds−de) when the denominator is positive, from the smooth-min equation. Both edge currents vanish here. The diode uses the reverse exponential floor where applicable and the body conductances use amperes per volt.

Consider all signed current residuals at once, with droop residual equal to the output's net outward current, X residual equal to its net inward current and body residuals inward in local polarity. On the two droop faces the signs are respectively positive and negative. The same holds on the X faces. On any body face the inward resistive term is at least H times the common radius, even if all neighboring bodies are at their adverse extremes. This exceeds the magnitude of any opposing injection on that face. The residual map is continuous on the box and has a zero by the multidimensional intermediate value theorem. Equivalently, take a fixed point of the continuous map that adds a positive multiple of these residuals and projects onto the box. Strict inward signs exclude all boundary fixed points. Existence gives a possible starting state and says nothing about uniqueness, stability or the DC point a simulator will find. Two deliberately displaced faces and an interval spanning an IV switch serve as negative controls.

## Can one fixed extra capacitor fit the last two loads?

At the same input slew, add a constant K ≥ 0 fF to both entries **of one gate**. Retain every other hypothesis. Let D denote total capacitance in fF and let P denote the non-load portion of W. Work in Z = Y + ξP, ξ = 1/D. The ramp estimate is Y₀ + ξ(P₀ − transferred − current non-load Y charge), using the initial and instantaneous output parasitics before adding the X term. After the ramp −Z′ = current/D. Thus the positive integral of 1/current over Z gets one explicit factor D. The current and the trajectory may depend on D. The enclosure uses the entire reciprocal range for the coordinate and only the lower bound on D in all positive diagonal and speed checks. Every larger D increases the relevant pivot. The X barrier and its feedback test still use the same Y speed bound.

| Gate | K split (fF) | Last load, K up to split | Previous load, K from split |
|---|---:|---|---|
| inv | 23 | 181.284 fF, delay < 595.21 ps vs 616.8033 | 67.8883 fF, delay > 261.31 ps vs 239.6302 |
| nand2 | 15.5 | 166.636 fF, delay < 858.73 ps vs 862.8026 | 63.2852 fF, delay > 348.62 ps vs 337.9392 |

The upper case multiplies by the largest D and the lower case by the smallest D. Including ξ = 0 in the latter only enlarges the enclosure for finite K. Neither case assumes delay monotonicity. The two cases exclude a common nonnegative shunt under these hypotheses. The printed Liberty values come from [the shipped JSON](SOURCES.md). Other sources of characterization differences remain possible.
