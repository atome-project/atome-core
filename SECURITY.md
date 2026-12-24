# Security Policy (`atome-core`)

## Supported Versions

| Version | Status |
| :--- | :--- |
| `0.1.x` | Supported (active security & correctness fixes) |
| `< 0.1.0` | Unsupported |

## Reporting a Vulnerability

Please report security issues privately by emailing **contact@buzzybis.com**. Do **not** open a public GitHub issue or pull request for an unpatched vulnerability.

Include:
- Affected crate, module, and version (`0.1.x`).
- Minimal reproduction case or malformed input triggering the issue.
- Impact assessment (panic/DoS on untrusted input, incorrect numeric invariant, file-path traversal, etc.).

We aim to acknowledge reports within **72 hours** and coordinate disclosure once a fix is verified.

## Security Scope & Safety Posture

- **Zero `unsafe` code:** `atome-core` enforces `#![forbid(unsafe_code)]` across all workspace crates (`atome-kernel`, `atome-mesh`, `atome-uq`, `atome-viz`) and `layer2_rust/simd_lane` (`0` `unsafe` blocks, `0` `#[trusted]` methods inside `crates/`).
- **In scope:** Panics, integer overflows, or memory-exhaustion issues on untrusted inputs passed to mesh constructors, CSR/BSR validators, UQ sampling/covariance parsers, or VTK/SVG/CSV exporters; path handling flaws in `atome-viz`; bypasses of Creusot/Kani/Rocq verification gates.
- **Out of scope:** Regulatory or nuclear reactor safety-licensing qualification (see [`doc/TCB-BOUNDARIES.md`](doc/TCB-BOUNDARIES.md)); vulnerabilities in downstream physics models or external consumers outside this repository.
