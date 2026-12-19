# Cross-platform reproducibility

OncoMOSAIC guarantees identical results on Linux and Windows by:

1. **Same tool set and pinned versions everywhere** ([tools.yaml](../src/oncomosaic/data/tools.yaml)).
   No platform-specific aligner or caller paths.
2. **Thread-independent alignment:** `bwa mem -K` fixed batch size; `hisat2 --reorder`.
3. **Deterministic GATK:** Java pair-HMM (`LOGLESS_CACHING`) and Java Smith-Waterman instead of
   CPU-dependent AVX/Intel native libraries.
4. **Fixed random seeds** for every stochastic step.
5. **One reference bundle** (GRCh38 + GENCODE) verified by SHA-256.
6. **CI parity test:** the same test dataset is run on Linux and Windows runners and output
   VCFs/count matrices/beta values are compared record by record.
