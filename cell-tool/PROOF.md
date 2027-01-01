# What an accepted file proves

Fix the original bytes and the numerical experiment in the first line of the certificate. Use the exact TT schematic law in [DEVICE.md](DEVICE.md). The input changes linearly over 5/3 times the stated slew and then holds. Side pins and power contacts stay fixed. The unknowns are all signal voltages, output first, followed by one central body and two junction bodies per MOS. There are at most 6 signals and 12 devices. The result applies to **every** trajectory in the continuation below from the entire recorded ramp-start box, including an equilibrium proved to be in it. It asserts existence through the certified time and brackets the first contact with 0.9 V. No global DC or transient uniqueness assumption is needed.

This argument extends an earlier unpublished latch calculation. The implementations of the two propagation tests have separate sources. The checker starts in [check.cpp](check.cpp), [dc.hpp](dc.hpp) and [review.hpp](review.hpp). Denote the input by D, the unknowns by v, the selector of body coordinates by P, their voltages by b, and their contacts by b*. Use V, ps, mA, fC and fF. F is inward conductive current apart from body resistors. C is the branch differential of the unadjusted terminal charges. Cb selects its body rows on unknown columns. On a smooth branch

    C v' + C_D D' = F(v,D) − R Pᵀ H (b − b*)
    R = 20 + 10⁻⁹
    H = block diagonal copies of [[3,−1,−1],[−1,2,0],[−1,0,2]].

The load contributes to C₀₀. Both signal and driven columns include the gate, channel, overlap and junction terms. C generally lacks symmetry.

## Initialization

Switch propagation determines an expected output polarity and a Newton guess. The calculation that establishes DC takes only the proposed binary vector and rebuilt model as inputs. For the held start, use a cube of radius 2⁻³⁹ V about the proposal a. Bound the Jacobian J of the complete DC current G including leakage and resistors there. Require separation from every discontinuous IV cutoff. At a diffusion reversal the channel and substrate currents vanish, so integrating the two one-sided derivatives along segments suffices. The leakage derivative includes the poly-depleted field, its active exponential factor and the derivative 900x²/(300+x³)² of the cubic fraction. With a candidate matrix U, check

    α ≥ ‖I − U J‖∞,     β ≥ ‖U G(a)‖∞,     α < 1,     β/(1 − α) < 2⁻³⁹.

Thus U is invertible, and v ↦ v − U G(v) is a contraction mapping the cube strictly inside itself. Its unique fixed point in the cube is an equilibrium. The actual transient initial radius is a larger 10⁻⁹ V on each unknown. This argument makes no claim about the basin selected by a particular simulator.

## Interfaces and existence

Admit the closed convex hull of limiting branch rates in **all continuous charge coordinates** q. Restart at the known ramp corner with the new slope. Retain the unadjusted branch differential laws. The following small adjustment defines the coordinates only.

The partition denominator ε = 10⁻²⁰ V in the CV equation leaves a raw intrinsic drain-minus-source jump at normalized effective drain bias d = 0. Substituting zero in the charge expressions gives Δ = −c G [1 − (G/(G+ε))²], with inversion capacitance c in fF and final CV overdrive G. In reverse orientation add polarity times Δ max(0,1−d/0.001) to drawn drain and subtract the same amount from drawn source, using effective-mode c and G at d. This makes the charge map continuous. The rate in these coordinates for a limiting branch includes the derivative of the adjustment along its branch velocity. There is no correction to body or gate charge.

The guards for d ≤ 0.0011 give G > 10⁻¹⁰, c < 3 and all three partials of each bounded by 100. For r = G/(G+ε), G(1−r²) ≤ 2ε and its derivative is (1−r)²(1+2r). Hence each correction is at most 6·10⁻²⁰ fC and each partial before cutoff at most 1.1·10⁻¹⁷ fF. The cutoff adds at most 6·10⁻¹⁷ fF in d. Including the source reference and up to 12 devices gives a row-sum bound below 4·10⁻¹⁵ fF. Use 10⁻¹⁴ fC for differences of values and 2·10⁻⁹ mA for rate errors.

The positive-definiteness test below controls a local inverse. Pivot lower bound 10⁻⁴, eliminated body-to-signal row sum below 100, and inverse signal Schur norm below 200/10⁻⁵ give an inverse norm for the full symmetric lower bound below

    10⁴ + (1 + 36·100²)·200/10⁻⁵ < 1.1·10¹³.

The correction norm is at most √6 times its row-sum bound. Thus the symmetric part of the corrected differential remains strictly positive. Integrate along local segments, using the common tangential derivative on interfaces. For fixed D this gives strong monotonicity and a local Lipschitz bound. Subtracting a sufficiently small multiple of the charge residual from the identity is a contraction by expansion of the squared distance. Perturbing the charge target and D slightly preserves a self-map on a small closed ball, giving a local Lipschitz inverse. Strict guards and the two-sided bounds give a neighborhood for this argument.

The convexified rates have locally bounded nonempty compact convex values and an upper semicontinuous graph. For local existence take Euler polygons in charge space on a common short interval and a uniformly convergent subsequence. On sufficiently short intervals around any limiting point, the polygon slopes lie in any fixed convex thickening of its rate set. Passing to difference quotients gives the inclusion almost everywhere. The inverse gives absolutely continuous voltages. On an occupied interface, almost everywhere there the defining scalar has derivative zero. All adjacent charge differentials agree on such tangent velocities. The current combination stays in the interval estimates, including any IV sentinel differences.

The branch speed check uses the original force and allows the small conversion error. It bounds each unknown speed by 50000 V/ps, with reference and input slopes below 10000. To bound an actual tangent speed m above 100000, scale the uncorrected equation by 100000/m. Every force box contains zero after taking its hull with zero. The two correction rates still fit the 2·10⁻⁹ budget since (100000+50000)·4·10⁻¹⁵ < 2·10⁻⁹. The same bound gives speed below 50000 for the scaled equation, a contradiction. These arguments also cover ties occurring together. Strict enclosure and local boundedness allow continuation to each subsequent endpoint.

## Body estimate

Let p be the straight reference over a slab, e = b − Pp, w = v' − p' and E = eᵀ H e. Each block of H has eigenvalues 1, 2 and 4. For a body row with entries x,y,z on a triple, the squared support factor in H⁻¹ is

    ((x + (y+z)/2)² + y² + z²)/2.

The coordinate factors are below .708 and .791 for center and junction. The initial energy upper bound 216·10⁻¹⁸ covers even 54 bodies. With r including the actual currents, reference resistor force, C times negative reference and input velocities, and conversion error,

    C w = r − R Pᵀ H e.
    a = 0.85,    D₀ = sym C − a Cbᵀ Cb
    (R/2) E' + a R² E
       ≤ rᵀ w − wᵀ C w + a ‖r_b − Cb w‖²
       ≤ a ‖r_b‖² + (r − 2a Cbᵀr_b)ᵀ D₀⁻¹ (r − 2a Cbᵀr_b)/4.

The first inequality uses H² ≥ H. The second completes the square in w. For a body diagonal c, its body row on signals uᵀ and signal column v, the pivot is t=c(1−ac), the cross column x=(u+v)/2−acu, and the signal Schur update beyond sym C_ss is −a uuᵀ−xxᵀ/t. Evaluate these terms per device and orientation before taking hulls. Each junction with a free diffusion has u=v=−c times the corresponding basis vector. Its entire Schur contribution including the signal diagonal cancels. A fixed diffusion has no unknown column.

Four times the last scalar bound equals

    W = Σ r_k²/t_k + yᵀ S⁻¹ y
    y = r_s − Σ [u_k + (1−2ac_k)v_k] r_k/(2t_k)

with S the signal Schur complement. In y a junction adds its r_k to the diffusion row. The two displacement currents in that sum are exact opposites. The implementation omits them from this sum while retaining them individually in the body sum and signal charge dynamics. Each branch product with the path velocity is evaluated before hulling and intersected with the ordinary interval product. These operations remove losses from counting the same uncertain displacement twice.

For a proposed inverse Cholesky factor L, check L S Lᵀ ≥ diag(g) by diagonal lower bounds minus sums of off-diagonal absolute bounds. This follows from 2|xy| ≤ x²+y² and proves nonsingularity of L as well. Bound yᵀ S⁻¹ y by Σ (Ly)_i²/g_i. The checker uses the individual margins. With A ≥ W/(4aR²), E' ≤ 2aR(A−E). Thus E_end ≤ A+(E_start−A) exp(−2aRh), and the larger endpoint bound controls all prefixes.

For an ordinary solve C w = f, wᵀ D₀w ≤ fᵀ D₀⁻¹ f by Cauchy-Schwarz. Use the same elimination with cross column x in place of the bracketed coefficient divided by two. Bound the signal norm by the square root of this dual bound times √(Σ ‖L_i‖²/g_i), then bound each body by completing its square. This supplies the speed check above.

## Signal errors

During one slab fix Wₛ=[I B] and track z=Wₛ(q(v,D)−q(p,D)). A guess B≈(J_sb−J_ss C_ss⁻¹ C_sb)H⁻¹/R compensates for fast body motion, where J excludes the resistors. Any point coefficients suffice. At a change of B bound the new initial z by the old set plus (B_new−B_old) times the body charge error using the prior voltage handoff. No body charge correction is needed. B starts at zero.

Let d be the reference endpoint difference including D. Use interval Jacobian J of the continuous current proxy and bounds err on the difference from the real current. Relative to the endpoint current average on p, the actual current differs by at most

    support(J, trial) + max|J d|/2 + 2 err.

Integrate from each endpoint and average. The support is a sum of absolute signal coefficients times radii plus body support in H⁻¹. Intersect with direct current evaluation. For the energy use the actual capacitance multiplied by reference slopes. For z' the capacitance is the reference differential, also inside the enclosure. Include B times the body residual and the actual resistor error. Write V=h times this rate box, including observer corrections. The increment of z through any fraction θ of the slab is in θV.

On the segment from p to v, Dq=Wₛ C on unknown columns satisfies z=Dq(v−p) up to the value allowance, with segment averages understood. For any candidate U the signal errors are

    U z + ([I 0]−U Dq)(v−p)

up to that same allowance passed through U. For every prefix the support must be strictly below each trial radius. Separately enforce the energy bound and the handoff from previously proved signal bounds.

For endpoints let Jw=Wₛ(J−R Pᵀ H P). Choose any point A approximating its signal block times U. Integrate Jw(v−p)=Az+(Jw−A Dq)(v−p) with the correction allowance. The average z lies in its starting set plus V/2. The endpoint trapezoid error for the proxy along p is bounded by one quarter of the sum of the absolute deviations of J from a fixed midpoint times |d|. This follows by integrating against 1/2−θ, whose integral vanishes and whose absolute integral is 1/4. Reference resistors integrate exactly. Use the actual endpoint charge differences. This gives a signed transport by I+hA plus the interval sum of reset, reference imbalance, residual, trapezoid, hAV/2 and error terms.

The solver transports linear images of boxes. The checker instead transports columns with scales folded in, adding all rounding residuals into a fresh box. Older groups may be merged into enclosing boxes. These operations only enlarge the sets. The initial charge error follows from the voltage box by the same mean-value estimate.

## A second invariant for two internal nodes

This additional test is important on long holds when two conducting series devices approach zero drain bias together. Independently hulling the exchanged capacitance derivatives on every step can make the transported error grow even as the physical nodes settle. A marked slab requires exactly two internal signals after the ramp. Set their rows of B to zero. Let y be their physical charge errors, u their voltage errors and

    K = [[2,−1],[−1,1]],   G = K⁻¹ = [[1,1],[1,2]]
    V = yᵀ G y = (y₁+y₂)² + y₂²,    ρ = 1/4000 fC.

Prove V < ρ² at entry including the coordinate reset. Require every remaining slab to pass the test. For some averaged internal differential Cᵢ and any positive g chosen by the checker,

    y = Cᵢ u + w,      y' = −g K u + r.

The external voltage columns and observer value allowance bound w. For r use the current deviation estimate above with gK added to the internal Jacobian only in the trial support. Add the endpoint-average current minus path displacement current and the observer rate allowance. These bounds include output and body feedback. There is no assertion that the actual current law is linear.

Write M = sym Cᵢ and k for the single upper off-diagonal of its skew part. Check M ≥ m I with m>0 and det M>0. By two-by-two multiplication Cᵢ M⁻¹ Cᵢᵀ = (1+k²/det M) M. Consequently

    ‖Cᵢu‖_G² ≤ L uᵀM u,    L = (1+k²/det M) trace(G M).

Indeed the largest eigenvalue of the corresponding positive matrix is no larger than its trace. At the proposed wall, √(uᵀM u) ≥ T = (ρ−‖w‖_G)/√L. With P₀=‖w‖₂/√m require T>P₀. Then

    V'/2 = −g yᵀu + yᵀG r ≤ −g T(T−P₀) + ρ ‖r‖_G < 0.

The checker verifies this strictly with interval upper bounds on w and r. The inequality persists in a thin inner collar by the same bounds with a slightly smaller radius. Integration excludes first contact even for absolutely continuous paths. Project the invariant to |y₁|≤√2ρ, |y₂|≤ρ, intersect the ordinary prefix and endpoint sets, and rebox the endpoint. The ellipse is retained as a separate invariant across these reboxings.

## No exit and timing

At the start of each slab the last proved bounds fit strictly. On any closed prefix until a first contact, every domain used above is valid, including for the reference and all intervening segments. The energy, signal and optional ellipse tests jointly exclude any first exit, including simultaneous contacts. Strict local guards allow continuation. Induction covers all slabs.

The checker requires an initial box strictly on the specified side, a complete stream ending with the first forced opposite endpoint, and an integer claim covering the last safe prefix through that endpoint. Its width must be below 2% of the positive lower delay. The additional rational calculation in [check.py](check.py) works on the same accepted bytes. Put D₀(t) equal to the signed straight output center relative to 0.9, positive on the target side. On a slab of output radius r, the first possible contact is bounded below by the first D₀+r ≥ 0. A time with D₀−r ≥ 0 forces a contact by then. These are scalar linear inequalities on each closed slab. Solve with exact rational interpolation, subtract the input midpoint and round outward first to ticks and then to 10⁻⁶ ps. No monotonicity of the true voltage is assumed.
