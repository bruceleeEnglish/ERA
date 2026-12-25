# Third-party code

The repository ships none of these sources. The scripts in [`scripts/setup/`](../scripts/setup) fetch fixed versions into this folder and check RaBitQ-Library, E8Q and the dependencies of SAQ against hashes; nothing is modified.

| folder | version | license | used for | fetched by |
|---|---|---|---|---|
| `RaBitQ-Library/` | commit [`9121a79`](https://github.com/VectorDB-NTU/RaBitQ-Library/tree/9121a79ae0f5e23d3c5f5aef2431e872b89afd92) | Apache-2.0 | baseline "RaBitQ-Library" (Extended RaBitQ); ERA uses its grid encoder, its fast rotation and its distance kernels for the stored codes | `get_third_party.sh` |
| `faiss-1.15.0/` | [v1.15.0](https://github.com/facebookresearch/faiss/tree/v1.15.0) | MIT | headers for the PQ and OPQ FastScan baselines; the library is that of the pip package `faiss-cpu` 1.15.0 | `get_third_party.sh` |
| `SAQ/` | commit [`2163ebc`](https://github.com/howarlii/SAQ/tree/2163ebcedd0ad9c9f4de326e6ca7a860f9eafe52) | Apache-2.0 | baselines SAQ and CAQ; its PCA and its segment plans | `get_saq.sh` |
| `E8Q/` | version 1.0.0, commit [`489d6a8`](https://github.com/LuShuhang/E8Q/tree/489d6a864831b7a3b7607b65f99d40de2da27bb5) | Apache-2.0 | baseline E8Q | `get_e8q.sh` |
| `saq_deps/`, `saq_prefix/` | fmt 10.2.1, gflags 2.2.2, glog 0.6.0 | MIT, BSD-3, BSD-3 | dependencies of SAQ | `get_saq.sh` |

- `RaBitQ-Library.9121a79.tree.txt` is the output of `git ls-tree -r` for the pinned commit. `get_third_party.sh` hashes all 1,028 files of the downloaded copy and stops if one differs.
- `E8Q.489d6a8.tree.txt` is the same for E8Q; `get_e8q.sh` hashes all 396 files.
- `saq_deps/SHA256SUMS` holds the checksums of the three archives; `methods/saq/build_saq.sh` verifies them.
- SAQ is compiled with the flags of its own `CMakeLists.txt` into a shared library with hidden symbols, because it bundles another version of Eigen than RaBitQ-Library. The benchmark reaches it through a small C interface (`methods/saq/saq_arm.h`).
- E8Q is built by its own `CMakeLists.txt` and linked into a shared library that exports only the C interface in `methods/e8q/e8q_arm.h`.
