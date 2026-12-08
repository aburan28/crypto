# Executable receipt

`EXECUTABLE_RECEIPT.json` binds the three release binaries to source commit
`9dbf64a4a3`, the locked dependency graph, compiler/CMake versions, and exact
source/provenance hashes. The custody runner verifies this receipt and refuses
registered fixture generation unless both the repository and receipt are
clean and committed. `[pcc:unverified]`

The release build completed before any registered fixture, formula or
candidate solver call. Binaries remain ignored build products at the paths in
the receipt; they are reproducible from the committed source and lockfile.
All experiment evidence is retained in Git, with no S3 action. `[pcc:unverified]`
