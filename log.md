# Work log, 19 December 2026 UTC

- Audited the parcel model. A sample with no active drops originally reported zero width from a guarded denominator. Removed those values from local conditional summaries. In this self-contained reproduction an empty sample is marked explicitly.
- Derived extremal assignments with the minimum of the whole growth history as a survival barrier. Tested both variance and threshold objectives separately. An assignment extremizing the variance need not optimize a particular threshold.
- Replayed a specified synthetic realization of eight controls. At 17:14 UTC ran sh verify.sh. All 14,031 feasible permutations across the small test cases were included in the exhaustive comparison. All nonempty toy controls lay within both sets of bounds. The recorded verification excerpt uses Python and GNU C++ on Linux.
