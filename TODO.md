# TODO

## Port the homomorphic-rotation decode onto the current pipeline

**Status (2026-12-04).** Superseded by the import of kwon76/RLWE-OKVS-rotation
(b7f13a1): the code in `src/` and `variants/` implements the two-row
(H = N/2) decode with `OutputSwap` / `OutputWrap` modes. The notes below
describe the pre-import plan and refer to the old `rlwe-okvs/` layout.

**Idea.** Alternative to the current pre-rotated (sequenced band) layout:
the receiver ships two Galois keys (row `+1`, column swap) and the sender
applies `rotate_rows` / `rotate_columns` during the encrypted decode, so the
receiver no longer sends shifted copies. Per the followup note's analysis
(git history: `af2d47c:docs/kkls-followup-note.tex`), the refined output-swap
schedule needs `L/2 + (w-1)/2` receiver rotations under the two keys and cuts
communication by roughly 38% against the pre-rotated layout's U-shaped
optimum at `eps = 0.2`.

**Where the design lives.** This branch (`he-rot-version`) carries the
restored note as `docs/he-rotation-note.tex`: Section 3 has the dense
two-row BGV decode, and Section 3.3 the input-swap (`m/N + (w-1)`
rotations) vs output-swap (`L/2 + (w-1)/2`) schedule comparison.
The old rpmt-era implementation branch was discarded (2026-08-12) — the
port will be a fresh implementation of the note's construction. The LOCAL
branch `real-okvs-experiments` (095050c) still has `homdecode_bfv`, a
standalone pre-rotated vs homomorphic-rotation compare test, useful for
verification.

**Port plan.** Add a mode flag to `sspmtParams` (pre-rot | hom-rot) and
branch only the setup (Galois keygen/serialize/receive) and the
`encrypted_decode` path in `sspmt.cpp`. The GMW/secret-sharing layer, the
PSO layer, and the benchmark infrastructure are unaffected; `benchmark.sh`
then measures both modes with the same harness.

**Why parked (2026-08-12).** Rotation key-switching consumes noise budget:
the current parameters decrypt with only ~3 bits of margin, and
`he-rot-version` compensates by bumping the last coeff-modulus prime
(50 -> 60 bits). Reviving this needs a modulus re-selection with a security
re-check, then a joint (m/n, span) re-sweep tuned for the rotation mode.
The sweep methodology is in the followup note.
