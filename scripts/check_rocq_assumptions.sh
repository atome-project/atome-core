#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Runs `Print Assumptions` on every headline Layer 1 theorem compiled by Dune
# under rocq/_build/default/theories/ and fails closed if any assumption
# appears outside standard Rocq/Flocq/Interval classical-reals axioms or if
# the exact audited theorem count drifts from EXPECTED_THEOREMS.
# Never writes temporary files into rocq/ or rocq/theories/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_THEORIES="${ROOT_DIR}/rocq/_build/default/theories"
ROCQ_SWITCH="${ROCQ_SWITCH:-atome-rocq}"
EXPECTED_THEOREMS="${EXPECTED_THEOREMS:-60}"

if [[ ! -d "${BUILD_THEORIES}" ]]; then
  echo "error: Dune build output not found at '${BUILD_THEORIES}' — run 'make rocq' first." >&2
  exit 1
fi

ROCQ_ASSUMPTIONS_TIMEOUT="${ROCQ_ASSUMPTIONS_TIMEOUT:-300}"

run_rocq_compile() {
  local vfile="$1"
  local outfile="$2"
  python3 - "${BUILD_THEORIES}" "${ROCQ_SWITCH}" "${vfile}" "${outfile}" "${ROCQ_ASSUMPTIONS_TIMEOUT}" <<'PY'
import os, shutil, subprocess, sys

build_theories, rocq_switch, vfile, outfile, timeout_s = sys.argv[1:6]
timeout = int(timeout_s)

if shutil.which("rocq"):
    cmd = ["rocq", "compile", "-Q", build_theories, "AtomeCore", vfile]
elif shutil.which("coqc"):
    cmd = ["coqc", "-Q", build_theories, "AtomeCore", vfile]
elif shutil.which("opam"):
    switches = subprocess.run(
        ["opam", "switch", "list", "--color=never", "--short"],
        capture_output=True, text=True, check=False,
    ).stdout.splitlines()
    if rocq_switch not in switches:
        print(f"error: opam switch '{rocq_switch}' not found.", file=sys.stderr)
        sys.exit(1)
    cmd = [
        "opam", "exec", f"--switch={rocq_switch}", "--", "sh", "-c",
        "if command -v rocq >/dev/null 2>&1; then rocq compile -Q \"$1\" AtomeCore \"$2\"; else coqc -Q \"$1\" AtomeCore \"$2\"; fi",
        "_", build_theories, vfile,
    ]
else:
    print(f"error: neither 'rocq'/'coqc' nor opam switch '{rocq_switch}' found.", file=sys.stderr)
    sys.exit(1)

try:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)
except subprocess.TimeoutExpired as exc:
    partial = exc.stdout or ""
    if isinstance(partial, bytes):
        partial = partial.decode("utf-8", errors="replace")
    with open(outfile, "w", encoding="utf-8") as f:
        f.write(partial)
    print(f"error: Rocq assumptions probe timed out after {timeout}s (override with ROCQ_ASSUMPTIONS_TIMEOUT).", file=sys.stderr)
    sys.exit(124)

with open(outfile, "w", encoding="utf-8") as f:
    f.write(proc.stdout)
if proc.returncode != 0:
    sys.stderr.write(proc.stdout)
    sys.exit(proc.returncode)
PY
}

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

PROBE_FILE="${TMP_DIR}/_assumption_probe.v"
cat > "${PROBE_FILE}" <<'EOF'
From AtomeCore Require Import
  L1_1_Ozaki
  L1_2_TTQuant
  L1_3_PAV
  L1_4_WilksScreen
  L1_5_F32Precond
  L1_6_GpuReductions
  L1_7_PrefixPerm
  L1_8_XyzIndexing
  L1_9_ContinuumAdjoint.

Print Assumptions OzakiZ.ozaki_guard_bits_ge_b_plus_2.
Print Assumptions OzakiZ.ozaki_i32_slice_no_overflow.
Print Assumptions OzakiZ.ozaki_i32_max_k_sharp.
Print Assumptions OzakiZ.ozaki_i64_cross_slice_wraparound_free.
Print Assumptions OzakiZ.ozaki_mma_sync_eq_dp4a_integer_sum.
Print Assumptions OzakiFP64.ozaki_splitting_invariant_R.
Print Assumptions OzakiFP64.ozaki_triangular_truncation_bound_R.
Print Assumptions OzakiFP64.ozaki_dot_triangular_bound_R.
Print Assumptions OzakiFP64.ozaki_diag_acc_eq_triang_dot.
Print Assumptions OzakiFP64.ozaki_inv_127_sq_f64_err.
Print Assumptions OzakiFP64.ozaki_ldexp_exact_normal.
Print Assumptions OzakiFP64.ozaki_ldexp_reconstruction_bound.

Print Assumptions orth_projector_error_orthogonal.
Print Assumptions proj_first_k_is_orth_projector.
Print Assumptions proj_first_k_is_w_orth_projector.
Print Assumptions tt_svd_eckart_young_tail.
Print Assumptions tt_svd_weighted_eckart_young_tail.
Print Assumptions mat_vec_normF_le.
Print Assumptions tt_dyadic_core_quantization_bound.
Print Assumptions anti_bloat_fallback_exact.

Print Assumptions pav_length.
Print Assumptions pav_in_monotone_cone.
Print Assumptions pav_preserves_range_clamp.
Print Assumptions pav_variational_inequality.
Print Assumptions pav_l2_optimal.
Print Assumptions pav_cone_nonexpansive.
Print Assumptions pav_firmly_nonexpansive.

Print Assumptions wilks_partition_disjoint_cover.
Print Assumptions wilks_upper_exact_under_deterministic_residual_bound.
Print Assumptions wilks_lower_exact_under_deterministic_residual_bound.
Print Assumptions wilks_two_sided_exact_under_deterministic_residual_bound.
Print Assumptions wilks_conformal_union_bound_risk.
Print Assumptions finite_uniform_prob_bonferroni.

Print Assumptions binary32_normal_reciprocal_finite_normal.
Print Assumptions binary64_to_binary32_normal_safe.
Print Assumptions block2x2_diag_precond_f32_rel_err.

Print Assumptions b64_plus_rel_error_exact_subnormal.
Print Assumptions two_pass_reduction_cta_perm_independent.
Print Assumptions tree_sum_error_bound.
Print Assumptions two_pass_block_seq_sum_error_bound.
Print Assumptions spmv_row_fma_depth_d_bound.
Print Assumptions spmv_row_nofmad_depth_d1_bound.

Print Assumptions exclusive_prefix_sum_length.
Print Assumptions exclusive_prefix_sum_step.
Print Assumptions exclusive_prefix_sum_monotone.
Print Assumptions exclusive_prefix_sum_last.
Print Assumptions perm_pair_symmetric.
Print Assumptions perm_pair_injective.
Print Assumptions perm_pair_bijection_count.
Print Assumptions perm_pair_out_of_range_count.

Print Assumptions xyz_index_lt_count.
Print Assumptions xyz_coords_index_roundtrip.
Print Assumptions xyz_index_coords_roundtrip.
Print Assumptions xyz_index_injective.
Print Assumptions xyz_face_count_exact.

Print Assumptions deform_volume_scaling_pos.
Print Assumptions deform_idempotent_from_ref.
Print Assumptions contact_penalty_signorini_nonneg_compl.
Print Assumptions sparse_adjoint_dot_duality.
Print Assumptions sparse_vjp_directional_deriv.
EOF

OUT_FILE="${TMP_DIR}/assumptions.out"
run_rocq_compile "${PROBE_FILE}" "${OUT_FILE}"

python3 - "${OUT_FILE}" "${EXPECTED_THEOREMS}" <<'PY'
import pathlib
import re
import sys

text = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
expected_count = int(sys.argv[2])

ALLOWED_STDLIB_PREFIXES = (
    "ClassicalDedekindReals.",
    "Classical_Prop.",
    "Classical_Pred_Type.",
    "FunctionalExtensionality.",
    "IndefiniteDescription.",
    "ProofIrrelevance.",
    "Choice.",
    "Epsilon.",
    "RelationalChoice.",
    "Logic.",
    "Stdlib.Reals.",
    "Coq.Reals.",
    "Stdlib.Logic.",
    "Coq.Logic.",
)

ALLOWED_PRIM_PREFIXES = (
    "PrimFloat.",
    "FloatAxioms.",
    "PrimInt63.",
    "Uint63Axioms.",
    "Sint63Axioms.",
    "PrimArray.",
)

ALLOWED_EXACT = {
    "classic",
    "functional_extensionality_dep",
    "constructive_indefinite_description",
    "sig_forall_dec",
    "sig_not_dec",
    "dependent_unique_choice",
    "proof_irrelevance",
}

def classify(name: str) -> str:
    if name.startswith("AtomeCore."):
        return "FORBIDDEN"
    if name in ALLOWED_EXACT or name.startswith(ALLOWED_STDLIB_PREFIXES):
        return "OK-STDLIB"
    if name.startswith(ALLOWED_PRIM_PREFIXES):
        return "OK-PRIM"
    if any(tok in name for tok in (
        "ClassicalDedekindReals",
        "functional_extensionality",
        "constructive_indefinite_description",
        "sig_forall_dec",
        "sig_not_dec",
        "proof_irrelevance",
    )):
        return "OK-STDLIB"
    return "FORBIDDEN"

lines = text.splitlines()
stdlib_axioms = set()
prim_prefix_counts = {}
disallowed = []
closed_count = 0
stdlib_only_count = 0
prim_count = 0
in_axioms = False
cur_uses_prim = False

def finish_block():
    global stdlib_only_count, prim_count, in_axioms, cur_uses_prim
    if in_axioms:
        if cur_uses_prim:
            prim_count += 1
        else:
            stdlib_only_count += 1
    in_axioms = False
    cur_uses_prim = False

for line in lines:
    stripped = line.strip()
    if stripped == "Closed under the global context":
        finish_block()
        closed_count += 1
        continue
    if stripped == "Axioms:":
        finish_block()
        in_axioms = True
        cur_uses_prim = False
        continue
    if in_axioms:
        if not stripped:
            finish_block()
            continue
        m = re.match(r"^([A-Za-z0-9_'.]+)\s*:", stripped)
        if m:
            ax = m.group(1)
            cat = classify(ax)
            if cat == "OK-STDLIB":
                stdlib_axioms.add(ax)
            elif cat == "OK-PRIM":
                cur_uses_prim = True
                prefix = ax.split(".", 1)[0] + ".*"
                prim_prefix_counts.setdefault(prefix, set()).add(ax)
            else:
                disallowed.append(ax)

finish_block()
total_checked = closed_count + stdlib_only_count + prim_count
print(
    f"checked {total_checked} headline theorems "
    f"({closed_count} closed, {stdlib_only_count} stdlib-classical, {prim_count} stdlib-classical+kernel-prim)"
)
if stdlib_axioms:
    print("stdlib classical-reals axioms:")
    for ax in sorted(stdlib_axioms):
        print(f"  [OK-STDLIB] {ax}")
if prim_prefix_counts:
    print("kernel machine primitives:")
    for prefix in sorted(prim_prefix_counts):
        print(f"  [OK-PRIM]   {prefix} ({len(prim_prefix_counts[prefix])} symbols)")
if disallowed:
    print("disallowed axioms:", file=sys.stderr)
    for ax in sorted(set(disallowed)):
        print(f"  [FORBIDDEN] {ax}", file=sys.stderr)

if disallowed:
    print(f"FAIL: {len(disallowed)} disallowed axiom(s)", file=sys.stderr)
    sys.exit(1)
if total_checked != expected_count:
    print(
        f"FAIL: expected exactly {expected_count} audited headline theorems, found {total_checked}",
        file=sys.stderr,
    )
    sys.exit(1)

print("PASS: zero custom or unapproved axioms, exact theorem count verified.")
PY
