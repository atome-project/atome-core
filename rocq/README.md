# `atome-core/rocq/` — Layer 1 Machine-Checked Proofs (`AtomeCore`)

Out-of-tree **Dune** (`3.21` / `rocq 0.11`) Rocq `9.3.1` + Flocq `4.2.2` + Interval `4.11.5` build for the `7` physics-agnostic Layer 1 theory modules (`50` audited headline theorems, **`191` total `Qed.`** including internal helper lemmas, `0 Admitted`).

## Provisioning the Pinned Opam Switch

By default, all Atome repositories share the single `atome-rocq` `opam` switch locked to the identical `atome-rocq.opam.switch` manifest (saving several GB of disk space and CI cache time). If you need a separate switch, override `ROCQ_SWITCH=<name>`.

```bash
opam switch create atome-rocq ocaml-base-compiler.5.3.0
opam repo add --all-switches --set-default coq-released https://rocq-prover.org/opam/released
opam switch import --switch=atome-rocq rocq/atome-rocq.opam.switch
```

## Build & Audit Commands (from repo root)

```bash
make rocq                 # Out-of-tree Dune build under rocq/_build/
make check-rocq-switch    # Verify opam versions match rocq/atome-rocq.opam.switch
make check-axioms-strict  # Zero Admitted/admit./Abort./Axiom/Parameter/Conjecture
make check-assumptions    # Print Assumptions audit across 50 headline theorems (300s timeout)
make rocq-clean           # Remove rocq/_build/ and stray artifacts
```

## Modules

| File | Domain | Headline Theorems | Total `Qed.` |
| :--- | :--- | :---: | :---: |
| `theories/L1_1_Ozaki.v` | Ozaki multi-slice INT8/FP64 arithmetic (`atg_dyadic.rs`) | `12` | `40` |
| `theories/L1_2_TTQuant.v` | TT-SVD projectors & dyadic quantization (`atg_layout.rs`, `atg_codec.rs`) | `8` | `34` |
| `theories/L1_3_PAV.v` | Isotonic Pool-Adjacent-Violators (`atg_pav.rs`) | `7` | `47` |
| `theories/L1_4_WilksScreen.v` | Wilks screening & Bonferroni bound (`wilks.rs`, `atg_screen.rs`) | `6` | `26` |
| `theories/L1_5_F32Precond.v` | `binary32` block-Jacobi cast safety (`bsr.rs`) | `3` | `10` |
| `theories/L1_6_GpuReductions.v` | Subnormal addition, CTA-perm invariance & SpMV trees (`tdma.rs`, `transpose.rs`) | `6` | `18` |
| `theories/L1_7_PrefixPerm.v` | Exclusive prefix sums & permutation bijections (`prefix.rs`, `perm.rs`) | `8` | `16` |
| **Total** | | **`50`** | **`191`** |
