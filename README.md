# Conditional bounds on droplet spectra

[PC-6320](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6320) asks when entrainment changes spectral width and shape. The [proof and sources](proof.md) give worst-case pairing bounds for the additive squared-radius growth law with an evaporation barrier. They require supplied histories, a specified survivor cohort and a separate cohort of new droplets. They give a diagnostic for parcel models. Realistic cumulus forcing and vapour feedback remain open.

Run `sh verify.sh` with Python 3 and GNU g++ with C++17 support. The script compares the greedy rules against exhaustive enumeration, then compiles and runs a deterministic synthetic parcel example. Compare [check_output.txt](check_output.txt). Columns after the case ID are continuing and reactivated counts, minimum, actual and maximum radius standard deviations, then the same three statistics for counts at or below 10. Empty samples have no width. Standard library implementations of Gaussian draws may differ.

Text and data under CC BY 4.0. Code under Apache-2.0.
