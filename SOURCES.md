# Sources and comparison points

## SKY130 data

The SkyWater PDK Authors supply the [primitive models](https://github.com/google/skywater-pdk-libs-sky130_fd_pr) and [high-density cells](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd). The files under [data](data/) are unchanged in content. Local names are abbreviated. See [NOTICE](NOTICE) and the [Apache 2.0 terms](data/LICENSE). The links identify the upstream paths. [SHA256SUMS](SHA256SUMS) identifies the exact local inputs, independent of later branch changes.

| Local | Public source |
|---|---|
| n.spice | [nfet_01v8 TT](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/blob/main/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.pm3.spice) |
| p.spice | [pfet_01v8_hvt TT](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/blob/main/cells/pfet_01v8_hvt/sky130_fd_pr__pfet_01v8_hvt__tt.pm3.spice) |
| inv.spice and inv.json | [inv_1 schematic](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/cells/inv/sky130_fd_sc_hd__inv_1.spice) and [timing](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/cells/inv/sky130_fd_sc_hd__inv_1__tt_025C_1v80.lib.json) |
| nand2.spice and nand2.json | [nand2_1 schematic](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/cells/nand2/sky130_fd_sc_hd__nand2_1.spice) and [timing](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/cells/nand2/sky130_fd_sc_hd__nand2_1__tt_025C_1v80.lib.json) |
| common.json and base.json | [shared units, indices and thresholds](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/timing/sky130_fd_sc_hd__common.lib.json) and [ramp and TT conditions](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/timing/sky130_fd_sc_hd__tt_025C_1v80.lib.json) |
| LICENSE | [primitive library](https://github.com/google/skywater-pdk-libs-sky130_fd_pr/blob/main/LICENSE) and [cell library terms](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/main/LICENSE) |

The SkyWater PDK Authors give [device operating ranges](https://github.com/google/skywater-pdk/blob/main/docs/rules/device-details.rst#L163-L175). In particular the HVT P model lists Vds between −1.95 and 0 V. The mathematical domain here allows reversal and can extend beyond specified ranges. The proof makes no physical extrapolation claim.

## Equations and program used for the selection experiment

Weidong Liu, Xuemei Xi, Mohan Dunga, Ali Niknejad and Chenming Hu are credited on the Berkeley BSIM4.5.0 files. We use the real value equations in the ngspice project's [load calculation](https://github.com/ngspice/ngspice/blob/master/src/spicelib/devices/bsim4v5/b4v5ld.c), [temperature and size reduction](https://github.com/ngspice/ngspice/blob/master/src/spicelib/devices/bsim4v5/b4v5temp.c), [defaults](https://github.com/ngspice/ngspice/blob/master/src/spicelib/devices/bsim4v5/b4v5set.c), [model input](https://github.com/ngspice/ngspice/blob/master/src/spicelib/devices/bsim4v5/b4v5mpar.c) and [constants](https://github.com/ngspice/ngspice/blob/master/src/include/ngspice/const.h). The references corresponding to [DEVICE.md](DEVICE.md) have these SHA-256 digests.

```
b997b51352c16708c92b133f55637da4d83baaf786a55fafe7c85f35712ed0a2  b4v5ld.c
af61aa44cf5c3fcf02ad32b97b681d1b26c5dc8631d202cebe97a3d5574e137d  b4v5mpar.c
4f9818c9689148755a9521e57cfdad17369611fcef1f9bae9bc1830ecce0be81  b4v5set.c
0ef2200e451b37661f9017b12ef90130cb7bc4328b5d3c86f7ce87ca620bf445  b4v5temp.c
000d6dda4b539e748c8aeabcea866c866dd7f5145aa745dcb575eb2a83947551  const.h
```

The two C++ implementations evaluate specialized real formulas. The reference C sources are neither bundled nor compiled here. The ngspice team's [release 47](https://sourceforge.net/projects/ngspice/files/ng-spice-rework/old-releases/47/) is a separate empirical check of model selection, using [ngspice control commands](https://ngspice.sourceforge.io/docs.html). No equality between a particular release's integration method and the real dynamics is assumed.

## Related work

* Anas A. Hamoui and Nicholas C. Rumin, [An Analytical Model for Current, Delay, and Power Analysis of Submicron CMOS Logic Circuits](https://www.ece.mcgill.ca/~hamoui/FILES/PUBLICATIONS/00877142.pdf), IEEE TCAS II, 2000, analyze inverter behavior using a modified power law.
* Goran Frehse, Bruce H. Krogh, Rob A. Rutenbar and Oded Maler, [Time Domain Verification of Oscillator Circuit Properties](https://users.ece.cmu.edu/~krogh/papers/FKRM06.pdf), 2006, study transient verification using hybrid models.
* Merritt Miller and Forrest Brewer, [Formal Verification of Analog Circuit Parameters Across Variation Utilizing SAT](https://past.date-conference.com/proceedings-archive/2013/PDFFILES/10.5_3.PDF), DATE 2013, address steady-state verification with variation.
* Itrat A. Akhter, Justin Reiher and Mark R. Greenstreet, [Finding All DC Operating Points Using Interval Arithmetic Based Verification Algorithms](https://past.date-conference.com/proceedings-archive/2019/pdf/0959.pdf), DATE 2019, investigate CMOS equilibria and oscillator start-up.

This limited search establishes no priority claim. The contribution evaluated here is a reproducible bound on first crossings for these two card-level specializations and the associated check of an added-load explanation.
