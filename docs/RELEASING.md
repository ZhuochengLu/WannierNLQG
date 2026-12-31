# Release procedure

Current local software identity: **1.3.0**. This is the public source profile; remote publication is separate.

This document defines the reusable public release procedure used for the
WannierNLQG v1 release line. The current feature release is 1.3.0. It is not a
historical checklist and does not assert that an unfinished candidate has
passed any gate.

## Identities

Record software version, all independent storage identifiers from
[the schema inventory](STORAGE_SCHEMAS.md), retained internal contract identifiers,
source digest, test-contract digest, and campaign-tool digest separately. Never
mechanically change scientific schema or provenance versions when changing the
software version.

## Candidate gate

1. Work in an isolated candidate copied from a frozen formal source tree.
2. Verify each independent writer version and supported reader-version set
   against [the schema inventory](STORAGE_SCHEMAS.md) and its source constants.
   All three Band readers must accept only wire `1.0` and reject non-`1.0`
   input. Keep supported historical reads for other formats and retain Band
   historical fixtures as rejection evidence. Run the
   formatter, architecture contracts, documentation audit, version
   consistency, and exact release whitelist.
3. Run the default self-contained Fast suite.
4. Run every self-contained Full-only shard and the independent MPI-only suite.
   The local `python3 scripts/run_tests.py full --cpu-budget 17 --output-dir /tmp/wnlqg-release`
   combines Fast, all Full-only shards, and MPI-only exactly once; use this in
   place of steps 3 and 4 when running the aggregate entry point.
5. Run the fresh-process first-use `cold-call` precompile gate against the
   frozen public candidate tree (clean offline `Pkg.precompile(; strict=true)`
   with single-process per-unit peak RSS `<= 4.5 GiB` under
   `JULIA_NUM_PRECOMPILE_TASKS=1`, full `examples/tasks/` inventory, concrete-type,
   and lazy HDF5 extension activation guards in `Fast`, and fresh-process cold
   compilation verification with bit-for-bit numerical parity against the
   reference build; see [the precompilation guide](PRECOMPILATION.md)).
6. Record performance observations independently. Performance measurements are
   evidence, not a hard promotion gate for this release line.
7. Freeze the unchanged candidate and regenerate `SOURCE_MANIFEST.tsv` and
   `SHA256SUMS`.
8. Scan for secrets, private absolute paths, material data, oversized files,
   and prohibited licensing content.

Recommended commands are:

```bash
julia --project=. scripts/check_format.jl
julia --project=. scripts/check_structure_boundaries.jl
julia --project=. scripts/check_documentation.jl
julia --project=. scripts/check_release_whitelist.jl
julia --project=. -e 'using Pkg; Pkg.test()'
for shard in interfaces-and-symmetry wannier-core scientific-contracts \
  thread-determinism; do
  WANNIERNLQG_TEST_MODE=full-shard WANNIERNLQG_TEST_SHARD="$shard" \
    julia --project=. -e 'using Pkg; Pkg.test()'
done
WANNIERNLQG_TEST_MODE=mpi-only julia --project=. -e 'using Pkg; Pkg.test()'
```

## Qualification reporting

Report Engineering, Numerical, Physics, and Production independently. A package
test pass does not qualify a material, a physical model, or production use.
`NOT_RUN`, environment invalidity, retained holds, and user waivers must remain
explicit and must not be rewritten as PASS.

## GitHub Release description and Draft

The GitHub Release description follows
[the maintained template](../.github/RELEASE_NOTE_TEMPLATE.md): a version
heading, one positioning sentence, `Changes`, and `Compatibility`. Keep it
short and version-specific. Do not add validation or integrity sections or
checksum details to the Release description. Report CI and source-inventory
checks in the Actions run summary and release preparation evidence instead.

The public repository retains the automated Draft workflow described below.
Synchronizing maintenance source and pushing a branch does not create a tag or
a GitHub Release. A future release must verify the workflow at its actual
publication target.

After an exact successful main-push CI run exists for the release commit, push
the approved version tag. The tag gate reuses that CI run before its second job
selects the previous published ancestor, reads the tagged changelog, gathers
commit and associated-PR evidence, verifies the committed source inventory,
and creates a Draft Release. It never edits an existing Draft or published
Release. A missing CI match, source checksum failure, or missing GitHub access
stops Draft creation. Uploaded assets are absent at initial Draft creation;
check any assets attached later separately before publication.

Review the generated change bullets against the tagged source, replace the
one-sentence positioning and compatibility TODOs, and remove every TODO before
manually publishing the Draft. Confirm API, reader/writer formats, migration,
numerical behavior, benchmarks, method correctness, and material or production
limits from their own evidence; the workflow does not infer these claims.

## Documentation-only revisions

For a revision that changes only release documentation, preserve the frozen
acceptance evidence and the complete pre-edit source inventory. Record the
scoped diff, source commit, new source inventory and payload digest in a new
revision receipt. Recheck affected links, version and schema statements, and
manifest completeness. Prior runtime tests and first-use measurements apply
only to the unchanged runtime, test, fixture, dependency and workload bytes;
they are not measurements of the new whole-payload digest. A documentation
revision does not grant additional numerical, physical or production eligibility.

## Promotion and remote publication

Before local promotion, present the exact scoped diff, frozen hashes, complete
test evidence, qualification matrix, backup destination, and rollback command.
Before any tag, push, or GitHub Release, present the exact tag, release notes,
remote commands, repository status, and formal-source digest and wait for
explicit approval. Preserve the previous formal source and its evidence.
