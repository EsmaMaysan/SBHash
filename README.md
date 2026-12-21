# SBHash: Supplementary Materials and Reproducibility

This reproducibility package accompanies the manuscript **SBHASH: COEFFICIENT-VALUED SYNDROME-BASED HASHING OVER PRIME FIELDS**. It contains the EasyCrypt formal model, computational security estimators, local rank experiments, archived numerical results, and instructions for checking the proof locally.

The EasyCrypt development proves that a whole-hash collision implies a collision in the round function and then in the compression function, **under the explicit interface assumptions of the formal model**. 

## Archive contents

* `SBHash.ec` — EasyCrypt specification and proof source.
* `README.md` — Overview, proof scope, and reproducibility checklist (this file).
* `INSTALLATION_WSL.md` — Step-by-step WSL/Ubuntu installation and compilation guide.
* `security_estimators/` — Computational estimators, archived numerical results, and [documentation](security_estimators/README.md).
* `Local Rank tests/` — Public-matrix generation, modular rank experiments, statistical results, and [documentation](Local%20Rank%20tests/README.md).

## EasyCrypt model and parameters

The instantiated parameters are

|Parameter|Value|Meaning|
|-|-:|-|
|`p`|5|Prime field size|
|`ell`|64|Number of positions per sparse block|
|`r`|528|Chaining-state dimension over `F_5`|
|`m`|192|Number of alphabet symbols per compression input|
|`s`|176|Number of bytes/symbols for the packed state|
|`q`|16|Fresh message symbols per compression call|

The model has `s + q = m`, `2*m < r`, and `16*q = 256`. A round input concatenates the state encoding and a fresh message block. The compression function is represented by an abstract operation with a validity interface.

The key lemmas are:

```text
round_collision_implies_compression_collision
hash_collision_implies_round_collision
hash_collision_implies_compression_collision
```

## Assumptions and limits of formal verification

The formal model declares the following interface axioms:

```text
symbol_of_byte_spec
pack_state_valid
pack_state_injective
compress_valid
iv_valid
preprocess_valid
preprocess_aligned_suffix_free
```

In particular, `preprocess_aligned_suffix_free` is **assumed inside EasyCrypt**. In the paper we argue this property mathematically for the preprocessing design, but the uploaded EasyCrypt development does not establish it from a fully implemented SHA-2-style padding/scheduling routine. Similarly, `pack_state_injective` is axiomatized rather than proved from a concrete byte-list packing implementation. The results are conditional on these assumptions.

## Quick proof check under WSL

For initial installation and full instructions, follow `INSTALLATION_WSL.md`. From an Ubuntu terminal with the `easycrypt` OPAM switch already installed and configured:

```bash
eval "$(opam env --switch=easycrypt)"
easycrypt compile SBHash.ec
printf 'EasyCrypt exit code: %s\n' "$?"
```

A return code of `0` indicates that this invocation completed successfully; save the output and ensure the intended theorem statements were checked under the expected solver configuration. If EasyCrypt or its prover is unavailable, follow the installation guide first.

## Reproducibility



For better reproducibility, archive the actual version manifest and compilation transcript:

```bash
cat /etc/os-release
opam --version
opam switch show
opam list --installed --short
opam pin list
easycrypt why3config
set -o pipefail
easycrypt compile SBHash.ec 2>&1 | tee easycrypt-compile.log
```

If a pipeline is used, inspect its exit status carefully (for example, `set -o pipefail` before running the last command). This archive does not contain such a log or a lockfile.

## Computational materials

The security estimators evaluate conditional algorithm-cost models rather than execute actual collision or preimage searches. The archived comparison CSVs cover an earlier twelve-row version of the manuscript table; see the estimator README for coverage and limitations.

The local rank experiments compare submatrices of a fixed deterministically generated public matrix with independent uniform reference matrices. These are empirical diagnostics, not a proof of uniformity or cryptographic security.
