# File and replay contract

## Statement

The first line of an HD1 file is canonical ASCII JSON with a single LF. It binds the schematic SHA-256, both complete model digests, subcircuit name, pin assignment, input edge, exact decimal slew and load, corner, ordered signal labels, output direction and ordered card names. [check.py](check.py) derives the statement from the supplied netlist and the experiment in this line. It rechecks the canonical form byte for byte and prints the experiment it verified. For a preselected grid the independent batch path uses the experiment in [cases.py](cases.py) and compares the header against that, so a swapped load or changed polarity cannot redefine a grid job.

The numerical problem sent to a native executable comes from [bind.py](bind.py). The public checker entry points are check.py and batch.py check. Calling the internal executable on arbitrary handwritten coefficient input would bypass the association with the original files. Never accept a standalone log or an externally supplied job file as proof. Run the checker and use its exit status. A proof is portable across compatible environments subject to the numerical guards. Compiler-dependent proposals can differ, and a marginal certificate could be rejected on another implementation.

## Binary payload

Let s be the number of free signal nodes, m the number of transistors, and n=s+3m. The first signal is the output. The remaining signals are internal nodes in order of first occurrence among instance terminals. Each body triple is the center, drawn drain junction and drawn source junction, in instance order. Input, ground and supply are known externally. After the header use little-endian signed 64-bit integers and IEEE binary64 numbers with no padding.

| Data | Layout |
|---|---|
| Reference DC center | n doubles, V |
| Conservative first-delay claim | two integers, ticks after the input midpoint |
| Each successive slab | one integer end time, n doubles for endpoint voltages, s doubles for signal radii and one double for body energy radius |

The absolute time unit is 1/3000000 ps since ramp start. Bit 50 of an end time marks use of the two-node charge ellipse. Subtract that bit before using the time. The maximum unmarked time is 20000 ps. The previous endpoint and this endpoint determine the straight reference on the slab. A signal radius applies to its entire straight line. The body radius bounds the square root of the quadratic energy E. Each record occupies 8(n+s+2) bytes. EOF must occur immediately after the record forcing an output hit. The standalone reader checks positive, finite radii, the ramp corner, time order, DC inclusion, all dynamic bounds and a positive claim with strict width below 2% of its lower endpoint. It reports the last successful tick and number of records on failure. The additional exact interpolation narrows this claim as explained in [PROOF.md](PROOF.md).

## Grid and timing diagnostics

Columns in TABLE.tsv identify the arc by **input** transition. The output_edge selects the Liberty table. Inputs labeled side use a comma-separated pin assignment, or a dash for none. The primary result is the closed interval lower_ps to upper_ps. width_pct_of_lower uses its smaller endpoint. The two ngspice columns give delay in ps at maximum time steps 0.1 ps and 0.025 ps. Neither numerical estimate enters proof acceptance. The library difference columns are the range of Liberty minus the schematic value. mid_minus_lib_pct_of_lib uses the schematic midpoint and divides by the printed library value.

Native time is elapsed wall time per case in a fresh process image, including numeric input decoding, DC work, all slabs and file I/O. It excludes scheduling before admission, compilation, Python front-end and table processing, and simulation. Pauses after admission can inflate it. Peak footprint is Darwin ledger_phys_footprint_peak. Peak RSS is getrusage, in bytes after platform conversion. On systems without the Darwin counter the footprint field is zero. Resource numbers describe the measured executables on this host. They are empirical. Small Python helpers also need memory. The package stores all coefficients and witness data locally and requires no prior simulation for proof replay.

The margin, speed, extrema and DC error fields in logs are rounded diagnostics. Signal extrema enclose the trial tubes, including overshoot and undershoot. They are not assertions that the trajectory attains a trial extremum. Acceptance tests operate on the internal endpoints before printing. The proof claims in TABLE.tsv use exact rational and outward timing conversion, with hashes identifying the precise witnesses. SHA256SUMS detects changes relative to a trusted copy and cannot authenticate an entire replacement package.

## Starting-rail excursions

[excursions.py](excursions.py) computes an additional consequence of the accepted tubes. For output rise, use minus the output voltage. For output fall, use the output voltage minus 1.8 V. The excursion is the positive part of the maximum of this quantity before first contact. At each endpoint strictly before the earliest possible contact, the signed center less its radius gives a lower bound. Store the best such time. Over each full slab the greater signed endpoint plus its radius bounds the entire straight tube from above. Taking the maximum over every slab also covers the period up to the first contact. Round the two results outward in microvolts. Unlike the raw signal extrema from the log, these lower witnesses establish actual excursions for every admitted history.

The demonstration transcripts omit the local home directory and replace a random temporary directory name with a placeholder.
