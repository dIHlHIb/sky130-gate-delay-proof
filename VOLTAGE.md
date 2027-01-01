# A second inverter calculation in voltage coordinates

[voltage.cpp](voltage.cpp) evolves seven physical voltages in time. It does not call the charge integrator, use a timing trace, import any project header or read the generated parameter header. It uses the same hypotheses and charge-coordinate convention at ties as [the main argument](PROOF.md). The main argument supplies local existence. This check independently bounds first-hit times for those trajectories.

## Separate evaluation

The program parses both TT model files directly. It brackets the decimal tokens by adjacent doubles on either side of the conversion and checks the dimensions against the size limits. For the two matches of each type it computes the binned value as

    base + Lterm/L + (Wterm + cross/L)/W

with interval coefficients and effective dimensions in metres, then takes the hull. The file-level checks on fixed switches, terminal symmetry and zero mismatch are shared hypotheses. Voltage derivatives are computed by propagating three first variations through a separate transcription. For example the source partition uses the original cubic in x = AbulkCV·VdseffCV/G with numerator 1 − 4x/3 + 2x²/3 − 2x³/15 and denominator (1 − x/2 + ε/G)². The voltage calculation needs the partial derivatives of charges, including overlap and junctions. It never steps the output charge.

Under the [floating-point assumptions](DEVICE.md), arithmetic uses nextafter outward, including all four division endpoint combinations. The exponential sums terms through degree 12 at x/1024 before ten squarings. On |x| ≤ 64 the absolute remainder before squaring is below 2/(16¹³·13!) < 10⁻²⁴. For log, write x = m·2ᵏ and evaluate twice the odd series at z = (m−1)/(m+1). With |z| < 0.18 the tail after degree 23 is at most 2·0.18²⁵/(25·(1−0.18²)) < 10⁻¹⁸. For log 2 use z = 1/3 and degree 41 with tail below 10⁻²⁰. The polynomial arguments and tails are enclosed. Checked domains exclude unsupported branches. The channel length modulation and exponential switch intervals include all applicable pieces.

## Voltage dynamics

Use local sign s = +1 for N and −1 for P. The local output and gate have rates sY′ and sA′. Denote the centre body by B, the junction at the output by J and that at the supply by K. Write q and b for the diffusion and centre charges excluding junctions. Subscripts g,d,B are local partials. Let i be output channel current including any substrate component at that terminal and its edge leakage, u total centre injection, r = q_B/b_B, H the common body conductance. Summations below span both devices. After eliminating the two centre rates and cancelling the output junction currents, each regular branch satisfies

    (C + Σ(q_d − r b_d)) Y′ =
        Σ s [−i − r u + H((1+3r)B − (2+r)J − rK)] − A′ Σ(q_g − r b_g).

The six body voltages satisfy v′ = a(T−v). With c_J and c_K the positive junction capacitances and d_J,d_K currents from the corresponding body into the diffusion, the rates and targets are

| v | a | T |
|---|---|---|
| B | 3H/b_B | (J+K)/3 + (u − s(b_g A′ + b_d Y′))/(3H) |
| J | 2H/c_J | B/2 + (s c_J Y′ − d_J)/(2H) |
| K | 2H/c_K | B/2 − d_K/(2H) |

Use branch speeds in these targets. The scalar comparison inequalities below survive a convex combination of branch rates at a fixed state. In particular, the combined target is an average weighted by the positive rates.

At a source exchange or output junction kink the inverse map from continuous signal charge can change derivative. On a box meeting either surface we additionally enclose the speed from the signal-charge identity itself,

    (C + Σ(q_d + c_J)) Y′ =
        Σ s (−i + d_J − q_B B′ + c_J J′ + error) − A′ Σ q_g .

Here B′,J′ range over the body-rate hulls. The error interval allows both the correction in the continuous charge rate and its derivative on the voltage side, each at most 10⁻⁸ mA by the zero-surface bounds in the main proof. At almost every time spent on a continuous piece boundary its defining function has zero derivative, so the one-sided derivatives along the path agree there. Off those surfaces the coordinate change is differentiable and affine in the rates at each state. This is why using only the regular speed formula at every tie would need additional justification.

## Time slabs and comparison

Split each ramp half into 256 equal voltage changes. Use intervals for their durations covering both ramp definitions. Start elapsed delay at the remaining half-ramp duration when A reaches the rail. After that use 0.25 ps steps. Begin each slab with trial bounds for all seven voltages. The whole-step Y displacement is enclosed by [0,h] times its speed range. Each body stays in the hull of its initial interval and all its targets. Strict containment of these bounds in the trial box rules out first exit. Repeat the enclosures on successively smaller boxes, preserving the whole slab. At the endpoint the scalar solution is a convex combination of its initial value and a weighted average of its targets, with initial weight exp(−∫a dt) between zero and (1+h·min(a)/4)⁻⁴. Take the hull at the two weight endpoints. This comparison handles stiff body relaxation without assuming a constant rate.

Finally let [l,u] enclose Y at slab entry and [m,M] enclose Y′ on the slab. Evaluate the lower speed again on the strip l + [0,h]·[m,M], intersected with the slab. A trajectory cannot fall below the line from l with that lower slope. During any putative undershoot it lies above l+mt by the global bound and below that line, hence inside the strip where the lower rate applies. Integrating since last contact gives a contradiction. Use the symmetric argument from u. This tightens the endpoint even when the interior voltage range is wide.

The shipped run gives Y in [1.79539, 1.80228] V at the ramp end. After 2,067 post-ramp steps, the outward delay bound is **520.33–525.09 ps**. The program prints integer hundredths with directed rounding. It checks containment in the original 516.29–529.12 ps window.

The first whole-step box touching 0.9 V gives a lower time from the slab start. The first endpoint entirely below 0.9 V gives an upper time. Tests apply up to first hit, so the latter check can equivalently be read as a contradiction for a path still above threshold. No monotonicity of Y is needed.
