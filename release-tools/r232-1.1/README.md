# GTDB R232 release 1.1 representative packs

The distributed Genopack executable was frozen at 978810e. Its SHA-256 is
`302d14b66ff7fed879f8343c06e1433af7636aa8e5487aa69ae4a6548586c7cc`.
The earlier executable used to append and verify source identity sections
has SHA-256 `61e8eaa6a26d533b36e2729c0c08a0733052da391933f2eb02fac2fd2a6b9026`.
The source for that earlier build is preserved in `identity-engine.patch`
against commit `2dbf1d2`. To reconstruct it from the repository root:

```sh
git worktree add --detach ../r232-identity-engine 2dbf1d2
git -C ../r232-identity-engine apply "$PWD/release-tools/r232-1.1/identity-engine.patch"
```

With the original dependencies and compiler, the recovered source reproduced
the frozen executable byte for byte (SHA-256
`94a62aa95d1269b5c7a9fe456a9130c4ee905723792ce9a04a7f667df2367e75`).
The deployed copy uses the relative library search path `$ORIGIN/../lib`.
Restoring that field reproduced its full digest. Both identity exports on the
29-genome fixture matched the archived results byte for byte.

The physical representative pack contains 1,278,669 accessions in 12 parts.
The digest of the ordered reference accession list is
`02701937afdfdfffcf0f9b78caec87b57cc2f7a4d07b65959cf608f222367d15`.

The subset helper used two modified library sources. From a disposable checkout
of this repository, apply `git apply release-tools/r232-1.1/subset-exact.patch`.
Compile `subset-exact-main.cpp` with the patched `src/subset.cpp` and
`src/txdb.cpp`, adding this directory to the include path and linking the
Genopack static library and its dependencies. Arguments are the input archive,
new output archive, accession list, thread count and lineage override TSV.

The other three sources are standalone programs linked against Genopack.
`export-live.cpp` enumerates live records. `quality.cpp` compares selected
quality values between archives. `preserve.cpp` checks or repairs the selected
quality rows. These files preserve the helpers used during production.
